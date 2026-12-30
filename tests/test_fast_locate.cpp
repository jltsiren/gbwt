#include <gtest/gtest.h>

#include <gbwt/fast_locate.h>

#include "test_common.h"

using namespace gbwt;

namespace
{

//------------------------------------------------------------------------------

TEST(RIndexTest, WithEmptyPaths)
{
  std::vector<vector_type> paths { short_path, alt_path, empty_path, short_path };
  GBWT index = buildWithBuilder<GBWT>(paths, true);
  FastLocate r_index(index);
  std::vector<size_type> endmarker_result;
  for(size_type i = 0; i < index.sequences(); i++) { endmarker_result.push_back(i); }
  node_type node = 19;
  std::vector<size_type> locate_result { 1, 3, 7 };

  ASSERT_EQ(r_index.locate(ENDMARKER, range_type(0, index.sequences() - 1)), endmarker_result) << "Invalid locate results at the endmarker";
  ASSERT_EQ(r_index.locate(node, range_type(0, index.nodeSize(node) - 1)), locate_result) << "Invalid locate results at node " << node;
}

TEST(RIndexTest, OnlyEmptyPaths)
{
  std::vector<vector_type> paths { empty_path, empty_path, empty_path };
  GBWT index = buildWithBuilder<GBWT>(paths, true);
  FastLocate r_index(index);
  std::vector<size_type> endmarker_result;
  for(size_type i = 0; i < index.sequences(); i++) { endmarker_result.push_back(i); }
  node_type node = 19;
  std::vector<size_type> locate_result { };

  ASSERT_EQ(r_index.locate(ENDMARKER, range_type(0, index.sequences() - 1)), endmarker_result) << "Invalid locate results at the endmarker";
  ASSERT_EQ(r_index.locate(node, range_type(0, index.nodeSize(node) - 1)), locate_result) << "Invalid locate results at node " << node;
}

TEST(RIndexTest, LocateAll)
{
  std::vector<vector_type> paths { short_path, alt_path, empty_path, short_path };
  GBWT index = buildWithBuilder<GBWT>(paths, true);
  FastLocate r_index(index);

  for(node_type node = index.firstNode(); node < index.sigma(); node++)
  {
    SearchState state = index.find(node);
    std::vector<size_type> correct_result = index.locate(state);
    std::vector<size_type> r_index_result = r_index.decompressDA(node);
    ASSERT_EQ(r_index_result.size(), state.size()) << "Invalid DA size for node " << node;
    removeDuplicates(r_index_result, false);
    ASSERT_EQ(r_index_result, correct_result) << "Invalid decompressDA() result for node " << node;
  }
}

//------------------------------------------------------------------------------

} // namespace
