#include <unordered_set>

#include <gtest/gtest.h>

#include <gbwt/dynamic_gbwt.h>

#include "test_common.h"

using namespace gbwt;

namespace
{

//------------------------------------------------------------------------------

class ConstructionTest : public ::testing::Test
{
public:
  // Disjoint components for merge tests.
  std::vector<vector_type> first_paths, second_paths, all_paths;
  std::vector<FullPathName> first_names, second_names, all_names;
  // Node id sets for split tests.
  std::unordered_set<node_type> first_ids, second_ids;

  void SetUp() override
  {
    Verbosity::set(Verbosity::SILENT);

    this->first_paths = createPaths(true, false);
    this->second_paths = createPaths(false, true);
    this->all_paths = this->first_paths;
    this->all_paths.insert(this->all_paths.end(), this->second_paths.begin(), this->second_paths.end());

    this->first_names = createMergePathNames(true, false);
    this->second_names = createMergePathNames(false, true);
    this->all_names = this->first_names;
    this->all_names.insert(this->all_names.end(), this->second_names.begin(), this->second_names.end());

    this->first_ids = { 11, 12, 13, 14, 15, 16, 17 };
    this->second_ids = { 21, 22, 23, 25, 26 };
  }

  std::string testCaseName(bool bidirectional, bool metadata) const
  {
    std::string result = (bidirectional ? "bidirectional" : "unidirectional");
    result += (metadata ? " with metadata" : " without metadata");
    return result;
  }
};

//------------------------------------------------------------------------------

TEST_F(ConstructionTest, DirectInsertUnidirectional)
{
  DynamicGBWT index = buildDirect(this->all_paths, false);
  EXPECT_FALSE(index.bidirectional()) << "The index is bidirectional";
  EXPECT_FALSE(index.empty()) << "The index is empty";
  checkSequences(index, this->all_paths, false, "direct insert, unidirectional");
}

TEST_F(ConstructionTest, DirectInsertBidirectional)
{
  DynamicGBWT index = buildDirect(this->all_paths, true);
  EXPECT_TRUE(index.bidirectional()) << "The index is not bidirectional";
  EXPECT_FALSE(index.empty()) << "The index is empty";
  checkSequences(index, this->all_paths, true, "direct insert, bidirectional");
}

TEST_F(ConstructionTest, DirectInsertTextType)
{
  for(bool bidirectional : { false, true })
  {
    std::string test_case = (bidirectional ? "bidirectional" : "unidirectional");
    vector_type text = pathsToText(this->all_paths, bidirectional);
    text_type text_vector = toTextType(text, requiredWidth(this->all_paths));

    DynamicGBWT index;
    index.insert(text_vector, bidirectional, 2);

    EXPECT_EQ(index.bidirectional(), bidirectional) << "Wrong bidirectional flag in " << test_case;
    checkSequences(index, this->all_paths, bidirectional, "text_type insert, " + test_case);
  }
}

TEST_F(ConstructionTest, DirectInsertBatches)
{
  for(bool bidirectional : { false, true })
  {
    std::string test_case = (bidirectional ? "bidirectional" : "unidirectional");

    // Insert one path at a time.
    DynamicGBWT batched;
    for(const vector_type& path : this->all_paths)
    {
      std::vector<vector_type> single { path };
      vector_type text = pathsToText(single, bidirectional);
      batched.insert(text, bidirectional, 2);
    }
    checkSequences(batched, this->all_paths, bidirectional, "batched insert, " + test_case);

    // The result must be identical to inserting everything at once.
    DynamicGBWT single_call = buildDirect(this->all_paths, bidirectional);
    compareGBWTs(GBWT(batched), GBWT(single_call), "batched vs single insert, " + test_case);
  }
}

TEST_F(ConstructionTest, DirectInsertBuffer)
{
  for(bool bidirectional : { false, true })
  {
    std::string test_case = (bidirectional ? "bidirectional" : "unidirectional");

    // The file contains the forward orientations only; the builder adds the
    // reverse orientations if requested.
    vector_type text = pathsToText(this->all_paths, false);
    text_type text_vector = toTextType(text, requiredWidth(this->all_paths));

    std::string filename = TempFile::getName("text");
    sdsl::store_to_file(text_vector, filename);
    DynamicGBWT index;
    {
      text_buffer_type buffer(filename);
      // Small batch size to force multiple batches; smaller than some sequences.
      index.insert(buffer, 8, bidirectional, 2);
    }
    TempFile::remove(filename);

    EXPECT_EQ(index.bidirectional(), bidirectional) << "Wrong bidirectional flag in " << test_case;
    checkSequences(index, this->all_paths, bidirectional, "buffer insert, " + test_case);
  }
}

TEST_F(ConstructionTest, DirectInsertEmpty)
{
  // Empty text is a no-op.
  {
    DynamicGBWT index;
    vector_type empty_text;
    index.insert(empty_text, false, 2);
    EXPECT_TRUE(index.empty()) << "Inserting empty text changed the index";
    EXPECT_EQ(index.sequences(), 0) << "Inserting empty text created sequences";
  }

  // Only empty paths.
  {
    std::vector<vector_type> paths { empty_path, empty_path, empty_path };
    DynamicGBWT unidirectional = buildDirect(paths, false);
    EXPECT_FALSE(unidirectional.bidirectional()) << "The index is bidirectional";
    checkSequences(unidirectional, paths, false, "only empty paths, unidirectional");

    DynamicGBWT bidirectional = buildDirect(paths, true);
    EXPECT_TRUE(bidirectional.bidirectional()) << "The index is not bidirectional";
    checkSequences(bidirectional, paths, true, "only empty paths, bidirectional");
  }
}

//------------------------------------------------------------------------------

TEST_F(ConstructionTest, BuilderUnidirectional)
{
  DynamicGBWT index = buildWithBuilder<DynamicGBWT>(this->all_paths, false);
  EXPECT_FALSE(index.bidirectional()) << "The index is bidirectional";
  checkSequences(index, this->all_paths, false, "builder, unidirectional");
}

TEST_F(ConstructionTest, BuilderBidirectional)
{
  DynamicGBWT index = buildWithBuilder<DynamicGBWT>(this->all_paths, true);
  EXPECT_TRUE(index.bidirectional()) << "The index is not bidirectional";
  checkSequences(index, this->all_paths, true, "builder, bidirectional");
}

TEST_F(ConstructionTest, BuilderBatches)
{
  for(bool bidirectional : { false, true })
  {
    std::string test_case = (bidirectional ? "bidirectional" : "unidirectional");

    // Small batch size forces multiple flushes; smaller than some sequences.
    DynamicGBWT batched = buildWithBuilder<DynamicGBWT>(this->all_paths, bidirectional, 2, 8);
    checkSequences(batched, this->all_paths, bidirectional, "builder batches, " + test_case);

    DynamicGBWT single_batch = buildWithBuilder<DynamicGBWT>(this->all_paths, bidirectional);
    compareGBWTs(GBWT(batched), GBWT(single_batch), "builder batches vs single batch, " + test_case);
  }
}

TEST_F(ConstructionTest, BuilderSwapIndex)
{
  for(bool bidirectional : { false, true })
  {
    std::string test_case = (bidirectional ? "bidirectional" : "unidirectional");

    // Build into an existing index with swapIndex(), as
    // DynamicGBWT::insert(text_buffer_type&) does.
    DynamicGBWT index = buildWithBuilder<DynamicGBWT>(this->first_paths, bidirectional);
    {
      GBWTBuilder builder(requiredWidth(this->second_paths), 16, 2);
      builder.swapIndex(index);
      for(const vector_type& path : this->second_paths) { builder.insert(path, bidirectional); }
      builder.finish();
      builder.swapIndex(index);
    }

    EXPECT_EQ(index.bidirectional(), bidirectional) << "Wrong bidirectional flag in " << test_case;
    checkSequences(index, this->all_paths, bidirectional, "builder swapIndex, " + test_case);
  }
}

TEST_F(ConstructionTest, BuilderMixedOrientations)
{
  // One forward-only insert makes the whole index non-bidirectional.
  size_type total_length = 0;
  for(const vector_type& path : this->all_paths) { total_length += 2 * (path.size() + 1); }
  GBWTBuilder builder(requiredWidth(this->all_paths), total_length, 2);
  for(size_type i = 0; i < this->all_paths.size(); i++)
  {
    // Insert the first path in both orientations and the rest forward-only.
    builder.insert(this->all_paths[i], i == 0);
  }
  builder.finish();

  EXPECT_FALSE(builder.index.bidirectional()) << "The index is bidirectional";
  ASSERT_EQ(builder.index.sequences(), this->all_paths.size() + 1) << "Wrong number of sequences";
  ASSERT_EQ(builder.index.extract(0), this->all_paths[0]) << "Wrong forward sequence 0";
  vector_type reverse;
  reversePath(this->all_paths[0], reverse);
  ASSERT_EQ(builder.index.extract(1), reverse) << "Wrong reverse sequence 0";
  for(size_type i = 1; i < this->all_paths.size(); i++)
  {
    ASSERT_EQ(builder.index.extract(i + 1), this->all_paths[i]) << "Wrong sequence " << (i + 1);
  }
}

//------------------------------------------------------------------------------

TEST_F(ConstructionTest, MergeInsert)
{
  for(bool bidirectional : { false, true })
  {
    for(bool metadata : { false, true })
    {
      for(size_type batch_size : { 0, 2 })
      {
        std::string test_case = this->testCaseName(bidirectional, metadata) +
          ", batch size " + std::to_string(batch_size);

        DynamicGBWT target = buildWithBuilder<DynamicGBWT>(this->first_paths, bidirectional);
        GBWT source = buildWithBuilder<GBWT>(this->second_paths, bidirectional);
        if(metadata)
        {
          addFullMetadata(target, this->first_names);
          addFullMetadata(source, this->second_names);
        }

        // Batch size 0 inserts all sequences at once. The sample interval
        // matches the one used when constructing the indexes.
        target.merge(source, batch_size, 2);

        EXPECT_EQ(target.bidirectional(), bidirectional) << "Wrong bidirectional flag in " << test_case;
        checkSequences(target, this->all_paths, bidirectional, "insertion merge, " + test_case);
        if(metadata) { checkPathNames(target, this->all_names, "insertion merge, " + test_case); }
        else { EXPECT_FALSE(target.hasMetadata()) << "Unexpected metadata in " << test_case; }
      }
    }
  }
}

TEST_F(ConstructionTest, MergeInsertOverlapping)
{
  // Both indexes contain paths over the same nodes.
  std::vector<vector_type> target_paths { this->first_paths[0], this->first_paths[1] };
  std::vector<vector_type> source_paths { this->first_paths[2] };
  std::vector<vector_type> expected = target_paths;
  expected.insert(expected.end(), source_paths.begin(), source_paths.end());

  for(bool bidirectional : { false, true })
  {
    std::string test_case = (bidirectional ? "bidirectional" : "unidirectional");
    DynamicGBWT target = buildWithBuilder<DynamicGBWT>(target_paths, bidirectional);
    GBWT source = buildWithBuilder<GBWT>(source_paths, bidirectional);
    target.merge(source, 0, 2);

    EXPECT_EQ(target.bidirectional(), bidirectional) << "Wrong bidirectional flag in " << test_case;
    checkSequences(target, expected, bidirectional, "overlapping insertion merge, " + test_case);
  }
}

TEST_F(ConstructionTest, MergeInsertMetadataEdgeCases)
{
  for(bool bidirectional : { false, true })
  {
    std::string test_case = (bidirectional ? "bidirectional" : "unidirectional");

    // Only the target has metadata: the metadata is cleared.
    {
      DynamicGBWT target = buildWithBuilder<DynamicGBWT>(this->first_paths, bidirectional);
      addFullMetadata(target, this->first_names);
      GBWT source = buildWithBuilder<GBWT>(this->second_paths, bidirectional);
      target.merge(source, 0, 2);

      EXPECT_FALSE(target.hasMetadata()) << "Metadata was not cleared in " << test_case;
      checkSequences(target, this->all_paths, bidirectional, "target-only metadata, " + test_case);
    }

    // Empty target: the metadata is copied from the source.
    {
      DynamicGBWT target;
      GBWT source = buildWithBuilder<GBWT>(this->second_paths, bidirectional);
      addFullMetadata(source, this->second_names);
      target.merge(source, 0, 2);

      EXPECT_TRUE(target.hasMetadata()) << "Metadata was not copied in " << test_case;
      EXPECT_EQ(target.bidirectional(), bidirectional) << "Wrong bidirectional flag in " << test_case;
      checkSequences(target, this->second_paths, bidirectional, "empty target, " + test_case);
      checkPathNames(target, this->second_names, "empty target, " + test_case);
    }

    // Empty source: no-op.
    {
      DynamicGBWT target = buildWithBuilder<DynamicGBWT>(this->first_paths, bidirectional);
      addFullMetadata(target, this->first_names);
      GBWT source;
      target.merge(source, 0, 2);

      EXPECT_TRUE(target.hasMetadata()) << "Metadata was lost in " << test_case;
      checkSequences(target, this->first_paths, bidirectional, "empty source, " + test_case);
      checkPathNames(target, this->first_names, "empty source, " + test_case);
    }
  }
}

//------------------------------------------------------------------------------

TEST_F(ConstructionTest, MergeParallel)
{
  for(bool bidirectional : { false, true })
  {
    for(bool metadata : { false, true })
    {
      std::string test_case = this->testCaseName(bidirectional, metadata);

      DynamicGBWT target = buildWithBuilder<DynamicGBWT>(this->first_paths, bidirectional);
      DynamicGBWT source = buildWithBuilder<DynamicGBWT>(this->second_paths, bidirectional);
      if(metadata)
      {
        addFullMetadata(target, this->first_names);
        addFullMetadata(source, this->second_names);
      }

      // Parallel merging with the default parameters.
      MergeParameters parameters;
      target.merge(source, parameters);

      EXPECT_EQ(target.bidirectional(), bidirectional) << "Wrong bidirectional flag in " << test_case;
      checkSequences(target, this->all_paths, bidirectional, "parallel merge, " + test_case);
      if(metadata) { checkPathNames(target, this->all_names, "parallel merge, " + test_case); }
      else { EXPECT_FALSE(target.hasMetadata()) << "Unexpected metadata in " << test_case; }
    }
  }
}

TEST_F(ConstructionTest, MergeParallelOverlapping)
{
  // Both indexes contain paths over the same nodes.
  std::vector<vector_type> target_paths { this->first_paths[0], this->first_paths[1] };
  std::vector<vector_type> source_paths { this->first_paths[2] };
  std::vector<vector_type> expected = target_paths;
  expected.insert(expected.end(), source_paths.begin(), source_paths.end());

  for(bool bidirectional : { false, true })
  {
    std::string test_case = (bidirectional ? "bidirectional" : "unidirectional");
    DynamicGBWT target = buildWithBuilder<DynamicGBWT>(target_paths, bidirectional);
    DynamicGBWT source = buildWithBuilder<DynamicGBWT>(source_paths, bidirectional);
    MergeParameters parameters;
    target.merge(source, parameters);

    EXPECT_EQ(target.bidirectional(), bidirectional) << "Wrong bidirectional flag in " << test_case;
    checkSequences(target, expected, bidirectional, "overlapping parallel merge, " + test_case);
  }
}

TEST_F(ConstructionTest, MergeParallelMetadataEdgeCases)
{
  for(bool bidirectional : { false, true })
  {
    std::string test_case = (bidirectional ? "bidirectional" : "unidirectional");

    // Only the target has metadata: the metadata is cleared.
    {
      DynamicGBWT target = buildWithBuilder<DynamicGBWT>(this->first_paths, bidirectional);
      addFullMetadata(target, this->first_names);
      DynamicGBWT source = buildWithBuilder<DynamicGBWT>(this->second_paths, bidirectional);
      MergeParameters parameters;
      target.merge(source, parameters);

      EXPECT_FALSE(target.hasMetadata()) << "Metadata was not cleared in " << test_case;
      checkSequences(target, this->all_paths, bidirectional, "target-only metadata, " + test_case);
    }

    // Empty source: no-op.
    {
      DynamicGBWT target = buildWithBuilder<DynamicGBWT>(this->first_paths, bidirectional);
      addFullMetadata(target, this->first_names);
      DynamicGBWT source;
      MergeParameters parameters;
      target.merge(source, parameters);

      EXPECT_TRUE(target.hasMetadata()) << "Metadata was lost in " << test_case;
      checkSequences(target, this->first_paths, bidirectional, "empty source, " + test_case);
      checkPathNames(target, this->first_names, "empty source, " + test_case);
    }
  }
}

//------------------------------------------------------------------------------

TEST_F(ConstructionTest, MergeFast)
{
  for(bool bidirectional : { false, true })
  {
    for(bool metadata : { false, true })
    {
      std::string test_case = this->testCaseName(bidirectional, metadata);

      GBWT first = buildWithBuilder<GBWT>(this->first_paths, bidirectional);
      GBWT second = buildWithBuilder<GBWT>(this->second_paths, bidirectional);
      if(metadata)
      {
        addFullMetadata(first, this->first_names);
        addFullMetadata(second, this->second_names);
      }

      // Fast merging requires non-overlapping node identifiers.
      GBWT merged({ first, second });

      EXPECT_EQ(merged.bidirectional(), bidirectional) << "Wrong bidirectional flag in " << test_case;
      checkSequences(merged, this->all_paths, bidirectional, "fast merge, " + test_case);
      if(metadata) { checkPathNames(merged, this->all_names, "fast merge, " + test_case); }
      else { EXPECT_FALSE(merged.hasMetadata()) << "Unexpected metadata in " << test_case; }

      // Deep comparison against an index built directly from all paths.
      GBWT truth = buildWithBuilder<GBWT>(this->all_paths, bidirectional);
      if(metadata) { addFullMetadata(truth, this->all_names); }
      compareGBWTs(merged, truth, "fast merge deep check, " + test_case);
    }
  }
}

TEST_F(ConstructionTest, MergeFastMetadataEdgeCases)
{
  for(bool bidirectional : { false, true })
  {
    std::string test_case = (bidirectional ? "bidirectional" : "unidirectional");

    // Only one source has metadata: the merged index gets no metadata.
    GBWT first = buildWithBuilder<GBWT>(this->first_paths, bidirectional);
    addFullMetadata(first, this->first_names);
    GBWT second = buildWithBuilder<GBWT>(this->second_paths, bidirectional);
    GBWT merged({ first, second });

    EXPECT_FALSE(merged.hasMetadata()) << "Unexpected metadata in " << test_case;
    checkSequences(merged, this->all_paths, bidirectional, "fast merge partial metadata, " + test_case);
  }
}

//------------------------------------------------------------------------------

TEST_F(ConstructionTest, Split)
{
  for(bool bidirectional : { false, true })
  {
    std::string test_case = (bidirectional ? "bidirectional" : "unidirectional");

    std::vector<FullPathName> first_names = createPathNames(true, false);
    std::vector<FullPathName> second_names = createPathNames(false, true);
    std::vector<FullPathName> all_names = first_names;
    all_names.insert(all_names.end(), second_names.begin(), second_names.end());

    GBWT merged = buildWithBuilder<GBWT>(this->all_paths, bidirectional);
    addFullMetadata(merged, all_names);

    size_t subgraphs = 2;
    std::vector<GBWT> parts = merged.split(subgraphs, [&](node_type node) -> size_type
    {
      size_type id = Node::id(node);
      if(this->first_ids.find(id) != this->first_ids.end()) { return 0; }
      if(this->second_ids.find(id) != this->second_ids.end()) { return 1; }
      return subgraphs;
    });
    ASSERT_EQ(parts.size(), subgraphs) << "Wrong number of subgraph indexes in " << test_case;

    GBWT first_truth = buildWithBuilder<GBWT>(this->first_paths, bidirectional);
    addFullMetadata(first_truth, first_names);
    GBWT second_truth = buildWithBuilder<GBWT>(this->second_paths, bidirectional);
    addFullMetadata(second_truth, second_names);

    compareGBWTs(parts[0], first_truth, test_case + " (first)");
    compareGBWTs(parts[1], second_truth, test_case + " (second)");
  }
}

TEST_F(ConstructionTest, SplitSingle)
{
  for(bool bidirectional : { false, true })
  {
    std::string test_case = (bidirectional ? "bidirectional" : "unidirectional");

    std::vector<FullPathName> first_names = createPathNames(true, false);
    std::vector<FullPathName> second_names = createPathNames(false, true);
    std::vector<FullPathName> all_names = first_names;
    all_names.insert(all_names.end(), second_names.begin(), second_names.end());

    size_t subgraphs = 1;
    auto node_to_subgraph = [&](node_type node) -> size_type
    {
      size_type id = Node::id(node);
      if(this->first_ids.find(id) != this->first_ids.end()) { return 0; }
      if(this->second_ids.find(id) != this->second_ids.end()) { return 1; }
      return 2;
    };

    GBWT merged = buildWithBuilder<GBWT>(this->all_paths, bidirectional);
    addFullMetadata(merged, all_names);

    std::vector<GBWT> truths;
    truths.push_back(buildWithBuilder<GBWT>(this->first_paths, bidirectional));
    addFullMetadata(truths.back(), first_names);
    truths.push_back(buildWithBuilder<GBWT>(this->second_paths, bidirectional));
    addFullMetadata(truths.back(), second_names);

    for(size_type part : { 0, 1 })
    {
      std::string name = test_case + " (part " + std::to_string(part) + ")";
      std::vector<GBWT> parts = merged.split(subgraphs, [&](node_type node) -> size_type
      {
        return (node_to_subgraph(node) == part ? 0 : 1);
      });
      ASSERT_EQ(parts.size(), subgraphs) << "Wrong number of subgraph indexes in " << name;
      compareGBWTs(parts[0], truths[part], name);
    }
  }
}

//------------------------------------------------------------------------------

} // namespace
