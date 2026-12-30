# AGENTS.md

Guidance for coding agents working in this repository.

## What this project is

GBWT (Graph Burrows-Wheeler Transform) is a C++17 library implementing a multi-string
FM-index over collections of paths (node sequences) in a variation graph. It is used
by the vg ecosystem to embed haplotypes in graphs. Everything is in namespace `gbwt`;
the library builds as `lib/libgbwt.a` and consumers link with `-lgbwt`.

Core idea: the BWT is built over the **reverse** of each path, so **LF-mapping moves
forward** along paths. The BWT is split into **records**, one per node; each record
stores incoming/outgoing edges, the run-length encoded BWT body, and sampled path
identifiers. Node `0` is the `ENDMARKER` that terminates every path; it is not a real
graph node, and LF-mapping does not work across it (multi-string BWT).

## Build and test (verified on this machine)

Dependencies: vgteam fork of SDSL (expected at `../sdsl-lite`, override `SDSL_DIR` in
the Makefile), GoogleTest, libzstd (found via `pkg-config`), OpenMP. On Apple Clang,
libomp must be installed via Homebrew/MacPorts; the Makefile detects this
(keg-only libomp at `/opt/homebrew/opt/libomp` works).

```bash
make -j8            # build library + tools into lib/, bin/, obj/
make test           # build and run the full GoogleTest suite in tests/
cd tests && make test   # equivalent; runs each test binary, stops on first failure
./install.sh [prefix] [jobs]   # build and install headers + lib (default prefix: $HOME)
```

Test binaries are `tests/test_*` (GoogleTest). Shared helpers and test paths live in
`tests/test_common.h`. Many tests are typed tests parameterized over `GBWT` and
`DynamicGBWT` — when changing query behavior, both index types must keep working.

## Repository layout

- `include/gbwt/*.h` — public headers; `src/*.cpp` — implementations (same basename).
- `utils.h` — core type aliases, constants, `Verbosity`, `Version`, `Range`.
- `support.h` — `Node`/`Path` orientation encoding, `DynamicRecord`, `CompressedRecord`,
  `DecompressedRecord`, `MergeParameters`.
- `internal.h` — internal encoding: `DiskIO`, `ByteCode`, `Run`, record iterators.
  Not a stable public interface.
- `gbwt.h` / `dynamic_gbwt.h` — compressed index (queries) / dynamic index (construction).
- `algorithms.h` — `SearchState`, `BidirectionalState`, generic `find`/`extend` etc.
- `cached_gbwt.h` — `CachedGBWT` cache layer (not thread-safe; one per query thread).
- `fast_locate.h` / `sequence_locate.h` — r-index locate structures (`FastLocate`,
  and `SequenceLocate` with base-pair offsets).
- `bwtmerge.h` — parallel BWT-merge machinery (rank arrays, gap encoding, merge buffers).
- `metadata.h` — `Metadata`, `PathName`, `FullPathName`, `FragmentMap`.
- `variants.h` — haplotype generation from VCF-style variant data.
- `files.h` — `GBWTHeader`, `MetadataHeader`, serialization helpers.
- `src/build_gbwt.cpp`, `merge_gbwt.cpp`, `build_ri.cpp`, `remove_seq.cpp`,
  `metadata_tool.cpp`, `benchmark.cpp` — command-line tools (built into `bin/`).
- `tests/` — GoogleTest suite with its own Makefile.
- `wiki/` — git submodule with the full documentation (see below).
- `SERIALIZATION.md` — normative spec of the simple-sds file format.
- `VERSION2.md` — plans for a breaking v2.0 redesign.

## Documentation

The `wiki/` submodule (https://github.com/jltsiren/gbwt.wiki.git) is the authoritative
documentation. Read these before changing behavior:

- `wiki/Data-Model.md`, `wiki/Data-Types.md`, `wiki/Identifiers.md` — concepts and types.
- `wiki/File-Formats.md` + top-level `SERIALIZATION.md` — record layout and file format.
- `wiki/Construction-Interface.md`, `wiki/GBWT-Merging.md`, `wiki/Removing-Sequences.md`.
- `wiki/Query-Interface.md`, `wiki/Search-Interface.md`, `wiki/Fast-Locate.md`,
  `wiki/Cached-GBWT.md`, `wiki/Metadata.md`, `wiki/Haplotype-Generation.md`.
- `wiki/Version-History.md` — what changed in each release.

If you change a documented interface or the file format, update the wiki and
`SERIALIZATION.md` accordingly. The wiki is a submodule: commit inside `wiki/` and
then update the submodule pointer in the main repo.

## Domain invariants and gotchas

These cause subtle bugs if ignored:

- **Types** (`utils.h`): `size_type` = uint64; `node_type`, `comp_type` (compacted
  record id), `rank_type` (edge rank in a record's local alphabet) are aliases of it.
  `GBWT_SAVE_MEMORY` is defined by default, making `edge_type`/`run_type`/`sample_type`
  pairs of 32-bit integers and `vector_type` = `std::vector<uint32_t>`. Consequence:
  `vector_type` cannot be initialized from an initializer list of `node_type` values —
  use `text_type` (`sdsl::int_vector<0>`) or explicit casts.
- **Ranges are closed** `[first, second]`. The empty range is `range_type(1, 0)`
  (`Range::empty_range()`); emptiness is tested as `first + 1 > second + 1` so that
  `(0, -1)` also counts as empty. Always use `Range::length()` / `Range::empty()`.
- **Orientation encoding** (`support.h`): the low-order bit stores orientation for both
  nodes and paths: `Node::encode(id, rev)`, `Node::id()`, `Node::is_reverse()`,
  `Node::reverse()` (xor with 1); same for `Path`. The endmarker is always forward.
  In a bidirectional index, original path `i` is stored as sequences `2*i` (forward)
  and `2*i+1` (reverse), and corresponds to metadata path `i`.
- **Errors as sentinel values**: `invalid_node()`, `invalid_offset()`,
  `invalid_sequence()`, `invalid_edge()`, `Range::empty_range()`. The low-level query
  interface assumes valid parameters (check with `contains()`); the high-level
  interface (`find`/`extend`/`locate`/`extract`) validates and returns empty/sentinel
  values on error.
- **Construction is single-threaded** (some methods use a background worker thread) and
  calls `std::exit(EXIT_FAILURE)` on unrecoverable errors. Construction is incremental:
  sequences are inserted in batches into a `DynamicGBWT`; `GBWTBuilder` buffers
  sequences and builds in a worker thread. `finish()` must be called before
  serializing (it recodes/sorts outgoing edges).
- **Merging** (`DynamicGBWT::merge`, fast constructor `GBWT(vector<GBWT>)`, parallel
  algorithm, `GBWT::split`) merges metadata but **discards tags**. The fast algorithm
  requires non-overlapping node ids (or at least non-empty records).
- **Serialization**: two formats — SDSL (`serialize`/`load`) and simple-sds
  (`simple_sds_serialize`/`simple_sds_load`). Tools write simple-sds by default
  (`-O` selects SDSL). Loaders auto-detect both. Current file format version is 6
  (zstd-compressed BWT); version 5 is written by default, versions 1–5 can be read.
  Header tags: GBWT `0x6B376B37`, metadata `0x6B375E7A`. Bump `Version` constants in
  `utils.h` and document in `wiki/Version-History.md` when changing the format.
  `DiskIO` reads/writes in 1 MB blocks to avoid a >2 GB read bug in GCC on macOS —
  keep using it for raw I/O.
- **FastLocate / SequenceLocate** are built over a specific GBWT and must be rebuilt
  when it changes; after loading, call `setGBWT()`. The r-index is incompatible with
  bidirectional search (see `wiki/Other-Ideas.md`).
- **Metadata**: path names are `(sample, contig, phase, count)`; sample/contig may have
  string names via `Dictionary`. Removing samples/contigs invalidates ids — remove one
  at a time (see `wiki/Metadata.md`).
- **Temp files**: `TempFile::setDirectory()`; naming schemes `phasing_host_pid_counter`
  and `ranks_host_pid_counter`. Files are deleted on clean exit but may remain after
  a crash.

## Code style

- C++17, OpenMP (`-fopenmp -pthread`); compiler flags come from SDSL's `Make.helper`.
  GCC's parallel-mode `std::sort` is used where available (`#ifdef __GLIBCXX__`).
- Header guards `#ifndef GBWT_X_H`; files start with a `/* file.h: one-line description */`
  comment inside `namespace gbwt { ... }`.
- Section separators `//----...` (78 dashes) divide headers/sources into blocks.
- Member access is consistently `this->member`. Moves and swaps are marked `noexcept`.
- Functions are documented with `/* ... */` comment blocks above them describing
  behavior, parameters, and error behavior — match this when adding public functions.
- Status output goes to `stderr` gated by `Verbosity::level` (default `SILENT`); use
  `if(Verbosity::level >= Verbosity::BASIC)` etc. rather than unconditional prints.
- Prefer the existing type aliases (`size_type`, `node_type`, `vector_type`, ...)
  over plain `uint64_t`/`std::vector<...>` in interfaces.

## Testing conventions

- Tests use GoogleTest; each `tests/test_*.cpp` builds into a separate binary listed in
  `tests/Makefile` (`PROGRAMS`). Add new test files to that list.
- `tests/test_common.h` provides shared test paths (`alt_path`, `short_path`,
  `createPaths`, ...), index builders (`buildWithBuilder`, ...), and metadata helpers.
  Reuse them; note the conventions documented at the top of that file (bidirectional
  path id mapping, index-level sample interval).
- Tests are small and fast (the whole suite runs in seconds). If you change construction,
  queries, or serialization, run `make test` from the repo root before considering the
  work done. For serialization changes, round-trip both formats and both index types.
