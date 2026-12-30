#ifndef GBWT_TEST_COMMON_H
#define GBWT_TEST_COMMON_H

#include <set>
#include <unordered_map>

#include <gtest/gtest.h>

#include <gbwt/cached_gbwt.h>
#include <gbwt/dynamic_gbwt.h>

namespace gbwt
{

/*
  test_common.h: Shared helpers for the GBWT index tests.

  Conventions used throughout the tests:
  * In a bidirectional index, path i corresponds to sequences 2*i (forward
    orientation) and 2*i+1 (reverse orientation), and to metadata path i.
  * The sample interval is an index-level parameter: the same (small) value is
    used for every batch and every merge when constructing an index.
*/

//------------------------------------------------------------------------------

// Test paths copied from the VG gbwt_helper.cpp unit tests.
inline const vector_type alt_path
{
  static_cast<vector_type::value_type>(Node::encode(1, false)),
  static_cast<vector_type::value_type>(Node::encode(2, false)),
  static_cast<vector_type::value_type>(Node::encode(4, false)),
  static_cast<vector_type::value_type>(Node::encode(5, false)),
  static_cast<vector_type::value_type>(Node::encode(6, false)),
  static_cast<vector_type::value_type>(Node::encode(8, false)),
  static_cast<vector_type::value_type>(Node::encode(9, false))
};

inline const vector_type short_path
{
  static_cast<vector_type::value_type>(Node::encode(1, false)),
  static_cast<vector_type::value_type>(Node::encode(4, false)),
  static_cast<vector_type::value_type>(Node::encode(5, false)),
  static_cast<vector_type::value_type>(Node::encode(6, false)),
  static_cast<vector_type::value_type>(Node::encode(7, false)),
  static_cast<vector_type::value_type>(Node::encode(9, false))
};

inline const vector_type empty_path;

//------------------------------------------------------------------------------

// This is the components_ref test case from GBWTGraph, except we have added a
// gap (node 24) into the node id space of the second component.
inline vector_type
createPath(const std::vector<std::pair<node_type, bool>>& nodes)
{
  vector_type result;
  for(const std::pair<node_type, bool>& node_visit : nodes)
  {
    result.push_back(Node::encode(node_visit.first, node_visit.second));
  }
  return result;
}

inline std::vector<vector_type>
createPaths(bool first_component, bool second_component)
{
  std::vector<vector_type> result;
  if(first_component)
  {
    result.push_back(createPath({ { 11, false }, { 13, false }, { 14, false}, { 15, false }, { 17, false } }));
    result.push_back(createPath({ { 11, false }, { 12, false }, { 14, false}, { 15, false }, { 17, false } }));
    result.push_back(createPath({ { 11, false }, { 13, false }, { 14, false}, { 16, false }, { 17, false } }));
  }
  if(second_component)
  {
    result.push_back(createPath({ { 21, false }, { 23, false }, { 25, true }, { 22, true }, { 21, true } }));
    result.push_back(createPath({ { 21, false }, { 22, false }, { 25, false }, { 23, true }, { 21, true } }));
    result.push_back(createPath({ { 21, false }, { 22, false }, { 25, false }, { 26, false } }));
  }
  return result;
}

inline std::vector<FullPathName>
createPathNames(bool first_component, bool second_component)
{
  std::vector<FullPathName> result;
  if(first_component)
  {
    result.push_back(FullPathName { "ref", "A", 0, 0 });
    result.push_back(FullPathName { "sample", "A", 1, 0 });
    result.push_back(FullPathName { "sample", "A", 2, 0 });
  }
  if(second_component)
  {
    result.push_back(FullPathName { "ref", "B", 0, 0 });
    result.push_back(FullPathName { "sample", "B", 1, 0 });
    result.push_back(FullPathName { "sample", "B", 2, 0 });
  }
  return result;
}

// Path names for merge tests, with partially overlapping sample/contig name
// sets between the components, so that metadata merging by name is exercised.
// When both inputs have full metadata, the expected full path names in the
// merged index are simply the concatenation of the input name lists.
inline std::vector<FullPathName>
createMergePathNames(bool first_component, bool second_component)
{
  std::vector<FullPathName> result;
  if(first_component)
  {
    result.push_back(FullPathName { "ref", "A", 0, 0 });
    result.push_back(FullPathName { "sample", "A", 1, 0 });
    result.push_back(FullPathName { "sample", "A", 2, 0 });
  }
  if(second_component)
  {
    result.push_back(FullPathName { "ref", "B", 0, 0 });
    result.push_back(FullPathName { "sample2", "B", 1, 0 });
    result.push_back(FullPathName { "sample2", "A", 2, 0 });
  }
  return result;
}

//------------------------------------------------------------------------------

// Number of bits needed to store the node identifiers in the paths.
inline size_type
requiredWidth(const std::vector<vector_type>& paths)
{
  size_type width = 1;
  for(const vector_type& path : paths)
  {
    for(node_type node : path) { width = std::max(width, size_type(sdsl::bits::length(node))); }
  }
  return width;
}

// Concatenate the paths into a single text, with an endmarker after each
// sequence. If both_orientations is set, each path is immediately followed by
// its reverse complement, so that path i corresponds to sequences 2*i and 2*i+1.
inline vector_type
pathsToText(const std::vector<vector_type>& paths, bool both_orientations)
{
  vector_type result;
  for(const vector_type& path : paths)
  {
    result.insert(result.end(), path.begin(), path.end());
    result.push_back(ENDMARKER);
    if(both_orientations)
    {
      vector_type reverse;
      reversePath(path, reverse);
      result.insert(result.end(), reverse.begin(), reverse.end());
      result.push_back(ENDMARKER);
    }
  }
  return result;
}

inline text_type
toTextType(const vector_type& text, size_type width)
{
  text_type result(text.size(), 0, width);
  for(size_type i = 0; i < text.size(); i++) { result[i] = text[i]; }
  return result;
}

//------------------------------------------------------------------------------

// Build an index with GBWTBuilder. Does not add metadata.
// Batch size 0 uses a single batch for the entire input.
template<class IndexType>
IndexType
buildWithBuilder(const std::vector<vector_type>& paths, bool bidirectional,
                 size_type sample_interval = 2, size_type batch_size = 0)
{
  size_type total_length = 0;
  for(const vector_type& path : paths) { total_length += path.size() + 1; }
  if(bidirectional) { total_length *= 2; }
  if(batch_size == 0) { batch_size = total_length; }

  Verbosity::set(Verbosity::SILENT);
  GBWTBuilder builder(requiredWidth(paths), batch_size, sample_interval);
  for(const vector_type& path : paths) { builder.insert(path, bidirectional); }
  builder.finish();

  return IndexType(builder.index);
}

// Build a DynamicGBWT by direct insertion. The text contains both orientations
// of each sequence if bidirectional is set. Does not add metadata.
inline DynamicGBWT
buildDirect(const std::vector<vector_type>& paths, bool bidirectional, size_type sample_interval = 2)
{
  Verbosity::set(Verbosity::SILENT);
  DynamicGBWT index;
  vector_type text = pathsToText(paths, bidirectional);
  if(!text.empty()) { index.insert(text, bidirectional, sample_interval); }
  return index;
}

// Add full metadata (path, sample, and contig names) to the index.
// Path i in path_names corresponds to sequence i (unidirectional) or
// sequences 2*i and 2*i+1 (bidirectional).
template<class IndexType>
void
addFullMetadata(IndexType& index, const std::vector<FullPathName>& path_names)
{
  index.addMetadata();

  std::unordered_map<std::string, size_type> sample_mapping, contig_mapping;
  std::vector<std::string> sample_names, contig_names;
  std::set<std::pair<std::string, size_type>> haplotypes;
  for(const FullPathName& name : path_names)
  {
    auto sample_result = sample_mapping.try_emplace(name.sample_name, sample_mapping.size());
    if(sample_result.second) { sample_names.push_back(name.sample_name); }
    auto contig_result = contig_mapping.try_emplace(name.contig_name, contig_mapping.size());
    if(contig_result.second) { contig_names.push_back(name.contig_name); }
    haplotypes.insert(std::make_pair(name.sample_name, name.haplotype));
  }
  index.metadata.setSamples(sample_names);
  index.metadata.setContigs(contig_names);
  index.metadata.setHaplotypes(haplotypes.size());
  for(const FullPathName& name : path_names)
  {
    size_type sample_id = sample_mapping[name.sample_name];
    size_type contig_id = contig_mapping[name.contig_name];
    index.metadata.addPath(sample_id, contig_id, name.haplotype, name.offset);
  }
}

//------------------------------------------------------------------------------

// Check that the index contains exactly the given paths, by extracting all
// sequences. In a bidirectional index, path i must be found as sequence 2*i
// (forward) and as its reverse complement in sequence 2*i+1.
template<class IndexType>
void
checkSequences(const IndexType& index, const std::vector<vector_type>& paths, bool bidirectional,
               const std::string& test_name = "")
{
  std::string test_case = (test_name.empty() ? std::string() : std::string(" in ") + test_name);
  size_type expected_sequences = (bidirectional ? 2 * paths.size() : paths.size());
  ASSERT_EQ(index.sequences(), expected_sequences) << "Wrong number of sequences" << test_case;
  for(size_type i = 0; i < paths.size(); i++)
  {
    if(bidirectional)
    {
      ASSERT_EQ(index.extract(2 * i), paths[i]) << "Wrong forward sequence " << i << test_case;
      vector_type reverse;
      reversePath(paths[i], reverse);
      ASSERT_EQ(index.extract(2 * i + 1), reverse) << "Wrong reverse sequence " << i << test_case;
    }
    else
    {
      ASSERT_EQ(index.extract(i), paths[i]) << "Wrong sequence " << i << test_case;
    }
  }
}

// Check that the metadata of the index contains exactly the given full path
// names, by extracting them with Metadata::fullPath().
template<class IndexType>
void
checkPathNames(const IndexType& index, const std::vector<FullPathName>& expected,
               const std::string& test_name = "")
{
  std::string test_case = (test_name.empty() ? std::string() : std::string(" in ") + test_name);
  ASSERT_TRUE(index.hasMetadata()) << "The index has no metadata" << test_case;
  ASSERT_EQ(index.metadata.paths(), expected.size()) << "Wrong number of path names" << test_case;
  for(size_type i = 0; i < expected.size(); i++)
  {
    FullPathName actual = index.metadata.fullPath(i);
    EXPECT_EQ(actual.sample_name, expected[i].sample_name) << "Wrong sample name for path " << i << test_case;
    EXPECT_EQ(actual.contig_name, expected[i].contig_name) << "Wrong contig name for path " << i << test_case;
    EXPECT_EQ(actual.haplotype, expected[i].haplotype) << "Wrong haplotype for path " << i << test_case;
    EXPECT_EQ(actual.offset, expected[i].offset) << "Wrong offset for path " << i << test_case;
  }
}

//------------------------------------------------------------------------------

// Deep equality comparison of two compressed GBWT indexes. Convert DynamicGBWT
// indexes to GBWT before comparing.
inline void
compareGBWTs(const GBWT& index, const GBWT& truth, const std::string& test_case_name = "")
{
  std::string test_case = (test_case_name.empty() ? std::string() : std::string(" in ") + test_case_name);

  bool same_header = (index.header == truth.header);
  if(!same_header)
  {
    EXPECT_EQ(index.header.sequences, truth.header.sequences) << "Wrong number of sequences in GBWT header" << test_case;
    EXPECT_EQ(index.header.size, truth.header.size) << "Wrong size in GBWT header" << test_case;
    EXPECT_EQ(index.header.offset, truth.header.offset) << "Wrong offset in GBWT header" << test_case;
    EXPECT_EQ(index.header.alphabet_size, truth.header.alphabet_size) << "Wrong alphabet size in GBWT header" << test_case;
    EXPECT_EQ(index.header.flags, truth.header.flags) << "Wrong flags in GBWT header" << test_case;
  }
  ASSERT_TRUE(same_header) << "Wrong GBWT header" << test_case;

  bool same_tags = (index.tags == truth.tags);
  ASSERT_TRUE(same_tags) << "Wrong GBWT tags" << test_case;

  bool same_recordarray_index = (index.bwt.index == truth.bwt.index);
  ASSERT_TRUE(same_recordarray_index) << "Wrong index for GBWT records" << test_case;
  bool same_recordarray_data = (index.bwt.data == truth.bwt.data);
  ASSERT_TRUE(same_recordarray_data) << "Wrong data for GBWT records" << test_case;

  bool same_dasamples_sampled = (index.da_samples.sampled_records == truth.da_samples.sampled_records);
  ASSERT_TRUE(same_dasamples_sampled) << "Wrong sampled records in DA samples" << test_case;
  bool same_dasamples_ranges = (index.da_samples.bwt_ranges == truth.da_samples.bwt_ranges);
  ASSERT_TRUE(same_dasamples_ranges) << "Wrong BWT ranges in DA samples" << test_case;
  bool same_dasamples_offsets = (index.da_samples.sampled_offsets == truth.da_samples.sampled_offsets);
  ASSERT_TRUE(same_dasamples_offsets) << "Wrong sampled offsets in DA samples" << test_case;
  bool same_dasamples_samples = (index.da_samples.array == truth.da_samples.array);
  ASSERT_TRUE(same_dasamples_samples) << "Wrong samples in DA samples" << test_case;

  bool same_metadata = (index.metadata == truth.metadata);
  if(!same_metadata)
  {
    EXPECT_EQ(index.metadata.samples(), truth.metadata.samples()) << "Wrong number of samples in GBWT metadata" << test_case;
    EXPECT_EQ(index.metadata.haplotypes(), truth.metadata.haplotypes()) << "Wrong number of haplotypes in GBWT metadata" << test_case;
    EXPECT_EQ(index.metadata.contigs(), truth.metadata.contigs()) << "Wrong number of contigs in GBWT metadata" << test_case;
    EXPECT_EQ(index.metadata.paths(), truth.metadata.paths()) << "Wrong number of paths in GBWT metadata" << test_case;
    EXPECT_EQ(index.metadata.hasPathNames(), truth.metadata.hasPathNames()) << "Wrong path name flag in GBWT metadata" << test_case;
    EXPECT_EQ(index.metadata.hasSampleNames(), truth.metadata.hasSampleNames()) << "Wrong sample name flag in GBWT metadata" << test_case;
    EXPECT_EQ(index.metadata.hasContigNames(), truth.metadata.hasContigNames()) << "Wrong contig name flag in GBWT metadata" << test_case;
  }
  ASSERT_TRUE(same_metadata) << "Wrong GBWT metadata" << test_case;
}

//------------------------------------------------------------------------------

} // namespace gbwt

#endif // GBWT_TEST_COMMON_H
