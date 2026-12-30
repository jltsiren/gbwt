#include <algorithm>
#include <map>
#include <set>

#include <gtest/gtest.h>

#include <gbwt/cached_gbwt.h>
#include <gbwt/dynamic_gbwt.h>

#include "test_common.h"

using namespace gbwt;

namespace
{

//------------------------------------------------------------------------------

using IndexTypes = ::testing::Types<GBWT, DynamicGBWT, CachedGBWT>;

// Select the index of the given type. The compressed GBWT must outlive the
// returned CachedGBWT.
template<typename T> struct IndexSelector;
template<> struct IndexSelector<GBWT>
{
  static GBWT select(const GBWT& compressed, const DynamicGBWT&) { return compressed; }
};
template<> struct IndexSelector<DynamicGBWT>
{
  static DynamicGBWT select(const GBWT&, const DynamicGBWT& dynamic) { return dynamic; }
};
template<> struct IndexSelector<CachedGBWT>
{
  static CachedGBWT select(const GBWT& compressed, const DynamicGBWT&) { return CachedGBWT(compressed); }
};

//------------------------------------------------------------------------------

// Materialize the sequences of an index built from the given paths. In a
// bidirectional index, path i corresponds to sequences 2*i (forward
// orientation) and 2*i+1 (reverse complement).
std::vector<vector_type>
allSequences(const std::vector<vector_type>& paths, bool bidirectional)
{
  std::vector<vector_type> result;
  for(const vector_type& path : paths)
  {
    result.push_back(path);
    if(bidirectional)
    {
      vector_type reverse;
      reversePath(path, reverse);
      result.push_back(reverse);
    }
  }
  return result;
}

// Expected header statistics, mirroring the construction algorithm.
struct ExpectedStatistics
{
  size_type sequences = 0, size = 0, offset = 0, sigma = 0;
};

ExpectedStatistics
expectedStatistics(const std::vector<vector_type>& paths, bool bidirectional)
{
  ExpectedStatistics result;
  if(paths.empty()) { return result; }

  size_type min_node = std::numeric_limits<size_type>::max(), max_node = 0;
  for(const vector_type& path : paths)
  {
    size_type orientations = (bidirectional ? 2 : 1);
    result.sequences += orientations;
    result.size += orientations * (path.size() + 1);
    for(node_type node : path)
    {
      min_node = std::min(min_node, node);
      max_node = std::max(max_node, node);
      if(bidirectional)
      {
        node_type reverse = Node::reverse(node);
        min_node = std::min(min_node, reverse);
        max_node = std::max(max_node, reverse);
      }
    }
  }
  if(max_node == 0) { min_node = 1; } // Only endmarkers.
  result.offset = min_node - 1;
  result.sigma = max_node + 1;
  return result;
}

size_type
countNode(const vector_type& sequence, node_type node)
{
  return std::count(sequence.begin(), sequence.end(), static_cast<vector_type::value_type>(node));
}

// Number of occurrences of the pattern in the sequences, with multiplicity.
size_type
countOccurrences(const std::vector<vector_type>& sequences, const vector_type& pattern)
{
  if(pattern.empty()) { return 0; }
  size_type result = 0;
  for(const vector_type& sequence : sequences)
  {
    if(pattern.size() > sequence.size()) { continue; }
    for(size_type i = 0; i + pattern.size() <= sequence.size(); i++)
    {
      if(std::equal(pattern.begin(), pattern.end(), sequence.begin() + i)) { result++; }
    }
  }
  return result;
}

// Sorted ids of the sequences containing the pattern.
std::vector<size_type>
sequencesWithPattern(const std::vector<vector_type>& sequences, const vector_type& pattern)
{
  std::vector<size_type> result;
  if(pattern.empty()) { return result; }
  for(size_type i = 0; i < sequences.size(); i++)
  {
    const vector_type& sequence = sequences[i];
    if(pattern.size() > sequence.size()) { continue; }
    for(size_type j = 0; j + pattern.size() <= sequence.size(); j++)
    {
      if(std::equal(pattern.begin(), pattern.end(), sequence.begin() + j))
      {
        result.push_back(i);
        break;
      }
    }
  }
  return result;
}

// Sorted ids of the sequences starting with the pattern.
std::vector<size_type>
sequencesStartingWith(const std::vector<vector_type>& sequences, const vector_type& pattern)
{
  std::vector<size_type> result;
  if(pattern.empty()) { return result; }
  for(size_type i = 0; i < sequences.size(); i++)
  {
    const vector_type& sequence = sequences[i];
    if(pattern.size() > sequence.size()) { continue; }
    if(std::equal(pattern.begin(), pattern.end(), sequence.begin())) { result.push_back(i); }
  }
  return result;
}

std::set<node_type>
occurringNodes(const std::vector<vector_type>& sequences)
{
  std::set<node_type> result;
  for(const vector_type& sequence : sequences)
  {
    for(node_type node : sequence) { result.insert(node); }
  }
  return result;
}

// Expected outgoing edges, including the transitions to and from the endmarker.
std::map<node_type, std::set<node_type>>
expectedEdges(const std::vector<vector_type>& sequences)
{
  std::map<node_type, std::set<node_type>> result;
  for(const vector_type& sequence : sequences)
  {
    node_type from = ENDMARKER;
    for(node_type node : sequence)
    {
      result[from].insert(node);
      from = node;
    }
    result[from].insert(ENDMARKER);
  }
  return result;
}

// Occurrence counts of the edges, including the transitions to and from the
// endmarker. Each occurrence of a node in a sequence corresponds to one
// position in the record of the node.
std::map<std::pair<node_type, node_type>, size_type>
countEdges(const std::vector<vector_type>& sequences)
{
  std::map<std::pair<node_type, node_type>, size_type> result;
  for(const vector_type& sequence : sequences)
  {
    node_type from = ENDMARKER;
    for(node_type node : sequence)
    {
      result[std::make_pair(from, node)]++;
      from = node;
    }
    result[std::make_pair(from, ENDMARKER)]++;
  }
  return result;
}

// Subpatterns of the test paths, plus patterns that do not occur.
std::vector<vector_type>
queryPatterns()
{
  std::vector<vector_type> result;
  result.emplace_back(alt_path.begin(), alt_path.begin() + 2);
  result.emplace_back(short_path.begin(), short_path.begin() + 2);
  result.emplace_back(alt_path.begin() + 2, alt_path.begin() + 5); // Shared.
  result.emplace_back(alt_path.begin() + 2, alt_path.begin() + 6);
  result.emplace_back(short_path.begin() + 2, short_path.begin() + 5);
  result.emplace_back(alt_path.begin(), alt_path.end());
  result.emplace_back(short_path.begin(), short_path.end());
  // Absent patterns: node 3 does not occur in the paths, and the paths
  // diverge after the shared prefix.
  result.push_back(createPath({ { 1, false }, { 3, false } }));
  result.push_back(createPath({ { 1, false }, { 2, false }, { 4, false }, { 5, false }, { 6, false }, { 7, false } }));
  return result;
}

//------------------------------------------------------------------------------

template <typename T>
class QueryTest : public ::testing::Test
{
public:
  std::vector<vector_type> paths;
  std::vector<vector_type> sequences;
  DynamicGBWT dynamic;
  GBWT compressed;

  void SetUp() override
  {
    Verbosity::set(Verbosity::SILENT);
    this->paths = { short_path, alt_path, short_path };
    this->sequences = allSequences(this->paths, true);
    this->dynamic = buildWithBuilder<DynamicGBWT>(this->paths, true);
    this->compressed = GBWT(this->dynamic);
  }

  T getIndex() const
  {
    return IndexSelector<T>::select(this->compressed, this->dynamic);
  }
};

TYPED_TEST_SUITE(QueryTest, IndexTypes);

//------------------------------------------------------------------------------

TYPED_TEST(QueryTest, Statistics)
{
  TypeParam index = this->getIndex();
  ExpectedStatistics expected = expectedStatistics(this->paths, true);

  EXPECT_EQ(index.sequences(), expected.sequences) << "Wrong number of sequences";
  EXPECT_EQ(index.size(), expected.size) << "Wrong index size";
  EXPECT_EQ(index.sigma(), expected.sigma) << "Wrong alphabet size";
  EXPECT_EQ(index.effective(), expected.sigma - expected.offset) << "Wrong effective alphabet size";
  EXPECT_EQ(index.firstNode(), expected.offset + 1) << "Wrong first node";
  EXPECT_TRUE(index.bidirectional()) << "The index is not bidirectional";
  EXPECT_FALSE(index.empty()) << "The index is empty";
  EXPECT_GT(index.samples(), 0) << "The index has no samples";
}

TYPED_TEST(QueryTest, ContainsAndNodes)
{
  TypeParam index = this->getIndex();
  ExpectedStatistics expected = expectedStatistics(this->paths, true);
  std::set<node_type> nodes = occurringNodes(this->sequences);
  std::map<node_type, std::set<node_type>> edges = expectedEdges(this->sequences);

  // contains(node) is determined by the header, not by occurrence.
  for(node_type node = 0; node < index.sigma() + 2; node++)
  {
    bool expected_contains = (node == ENDMARKER || (node > expected.offset && node < expected.sigma));
    EXPECT_EQ(index.contains(node), expected_contains) << "Wrong contains() result for node " << node;
  }

  // nodeSize(node) / empty(node) reflect the occurrences.
  for(node_type node = index.firstNode(); node < index.sigma(); node++)
  {
    size_type expected_size = (nodes.find(node) != nodes.end() ? countOccurrences(this->sequences, { static_cast<vector_type::value_type>(node) }) : 0);
    EXPECT_EQ(index.nodeSize(node), expected_size) << "Wrong node size for node " << node;
    EXPECT_EQ(index.empty(node), expected_size == 0) << "Wrong empty() result for node " << node;
  }

  // hasEdge(from, to) and edges(from).
  for(node_type from = 0; from < index.sigma(); from++)
  {
    if(!(index.contains(from))) { continue; }
    std::set<node_type> expected_successors;
    auto iter = edges.find(from);
    if(iter != edges.end()) { expected_successors = iter->second; }

    std::set<node_type> actual_successors;
    for(edge_type edge : index.edges(from)) { actual_successors.insert(edge.first); }
    EXPECT_EQ(actual_successors, expected_successors) << "Wrong edges() result for node " << from;

    for(node_type to = 0; to < index.sigma(); to++)
    {
      bool expected_edge = (expected_successors.find(to) != expected_successors.end());
      EXPECT_EQ(index.hasEdge(from, to), expected_edge) << "Wrong hasEdge() result for edge " << from << " -> " << to;
    }
  }

  // toComp() / toNode().
  EXPECT_EQ(index.toComp(ENDMARKER), 0) << "Wrong comp value for the endmarker";
  for(node_type node = index.firstNode(); node < index.sigma(); node++)
  {
    EXPECT_EQ(index.toComp(node), node - expected.offset) << "Wrong comp value for node " << node;
  }
  for(comp_type comp = 0; comp < index.effective(); comp++)
  {
    node_type expected_node = (comp == 0 ? 0 : comp + expected.offset);
    EXPECT_EQ(index.toNode(comp), expected_node) << "Wrong node for comp value " << comp;
  }
}

//------------------------------------------------------------------------------

TYPED_TEST(QueryTest, FindNode)
{
  TypeParam index = this->getIndex();
  std::set<node_type> nodes = occurringNodes(this->sequences);

  for(node_type node = index.firstNode(); node < index.sigma(); node++)
  {
    size_type expected_count = (nodes.find(node) != nodes.end() ? countOccurrences(this->sequences, { static_cast<vector_type::value_type>(node) }) : 0);
    SearchState state = index.find(node);
    if(expected_count == 0)
    {
      EXPECT_TRUE(state.empty()) << "Non-empty state for absent node " << node;
      EXPECT_EQ(state.size(), 0) << "Wrong state size for absent node " << node;
    }
    else
    {
      ASSERT_FALSE(state.empty()) << "Empty state for node " << node;
      EXPECT_EQ(state.node, node) << "Wrong state node for node " << node;
      EXPECT_EQ(state.size(), expected_count) << "Wrong state size for node " << node;
      EXPECT_EQ(state.range, range_type(0, expected_count - 1)) << "Wrong state range for node " << node;
    }
  }

  // The endmarker record contains one position per sequence.
  SearchState endmarker_state = index.find(ENDMARKER);
  ASSERT_FALSE(endmarker_state.empty()) << "Empty state for the endmarker";
  EXPECT_EQ(endmarker_state.node, ENDMARKER);
  EXPECT_EQ(endmarker_state.size(), index.sequences()) << "Wrong endmarker state size";
}

TYPED_TEST(QueryTest, FindPattern)
{
  TypeParam index = this->getIndex();

  for(const vector_type& pattern : queryPatterns())
  {
    size_type expected_count = countOccurrences(this->sequences, pattern);
    SearchState state = index.find(pattern.begin(), pattern.end());
    if(expected_count == 0)
    {
      EXPECT_TRUE(state.empty()) << "Non-empty state for an absent pattern";
    }
    else
    {
      ASSERT_FALSE(state.empty()) << "Empty state for a pattern that occurs";
      EXPECT_EQ(state.size(), expected_count) << "Wrong state size for a pattern";
      EXPECT_EQ(index.locate(state), sequencesWithPattern(this->sequences, pattern)) << "Wrong locate() result for a pattern";
    }
  }

  // Empty pattern.
  vector_type empty_pattern;
  EXPECT_TRUE(index.find(empty_pattern.begin(), empty_pattern.end()).empty()) << "Non-empty state for an empty pattern";
}

TYPED_TEST(QueryTest, Prefix)
{
  TypeParam index = this->getIndex();

  for(const vector_type& pattern : queryPatterns())
  {
    std::vector<size_type> expected = sequencesStartingWith(this->sequences, pattern);
    SearchState state = index.prefix(pattern.begin(), pattern.end());
    if(expected.empty())
    {
      EXPECT_TRUE(state.empty()) << "Non-empty prefix state for an absent pattern";
    }
    else
    {
      ASSERT_FALSE(state.empty()) << "Empty prefix state for a pattern that occurs";
      EXPECT_EQ(state.size(), expected.size()) << "Wrong prefix state size for a pattern";
      EXPECT_EQ(index.locate(state), expected) << "Wrong locate() result for a prefix state";
    }

    // The single-node version must agree with the iterator version.
    if(pattern.size() == 1)
    {
      EXPECT_EQ(index.prefix(pattern[0]), state) << "prefix(node) and prefix(begin, end) disagree";
    }
  }

  // An empty pattern matches all sequences at the endmarker.
  vector_type empty_pattern;
  SearchState state = index.prefix(empty_pattern.begin(), empty_pattern.end());
  ASSERT_FALSE(state.empty()) << "Empty prefix state for an empty pattern";
  EXPECT_EQ(state.node, ENDMARKER) << "Wrong node for an empty prefix state";
  EXPECT_EQ(state.size(), index.sequences()) << "Wrong size for an empty prefix state";
  std::vector<size_type> all_sequences(index.sequences());
  for(size_type i = 0; i < index.sequences(); i++) { all_sequences[i] = i; }
  EXPECT_EQ(index.locate(state), all_sequences) << "Wrong locate() result for an empty prefix state";
}

TYPED_TEST(QueryTest, Extend)
{
  TypeParam index = this->getIndex();
  std::set<node_type> nodes = occurringNodes(this->sequences);

  for(const vector_type& pattern : queryPatterns())
  {
    if(pattern.empty()) { continue; }
    SearchState base = index.find(pattern.begin(), pattern.end());
    for(node_type node : nodes)
    {
      vector_type extended = pattern;
      extended.push_back(static_cast<vector_type::value_type>(node));

      SearchState extended_state = index.extend(base, node);
      SearchState expected_state = index.find(extended.begin(), extended.end());
      // Empty states may carry different node identifiers depending on where
      // the search failed, so only compare them by emptiness.
      EXPECT_EQ(extended_state.empty(), expected_state.empty()) << "extend() and find() disagree on emptiness for an extended pattern";
      if(!(expected_state.empty()))
      {
        EXPECT_EQ(extended_state, expected_state) << "extend() and find() disagree for an extended pattern";
      }

      size_type expected_count = countOccurrences(this->sequences, extended);
      if(expected_count == 0)
      {
        EXPECT_TRUE(extended_state.empty()) << "Non-empty state for an absent extended pattern";
      }
      else
      {
        ASSERT_FALSE(extended_state.empty()) << "Empty state for an extended pattern that occurs";
        EXPECT_EQ(index.locate(extended_state), sequencesWithPattern(this->sequences, extended)) << "Wrong locate() result for an extended pattern";
      }

      // The iterator version must agree with repeated single-node extension.
      SearchState iterated = index.extend(base, extended.begin() + pattern.size(), extended.end());
      EXPECT_EQ(iterated.empty(), extended_state.empty()) << "Iterator extend() and single-node extend() disagree on emptiness";
      if(!(extended_state.empty()))
      {
        EXPECT_EQ(iterated, extended_state) << "Iterator extend() and single-node extend() disagree";
      }
    }
  }
}

//------------------------------------------------------------------------------

TYPED_TEST(QueryTest, LocatePositions)
{
  TypeParam index = this->getIndex();
  std::set<node_type> nodes = occurringNodes(this->sequences);

  // locate(ENDMARKER, i) must return the sequence identifier i.
  for(size_type i = 0; i < index.sequences(); i++)
  {
    EXPECT_EQ(index.locate(ENDMARKER, i), i) << "Wrong locate() result at the endmarker for offset " << i;
  }

  for(node_type node : nodes)
  {
    size_type node_size = index.nodeSize(node);

    // The number of offsets with locate(node, i) == s must equal the number
    // of occurrences of the node in sequence s.
    std::map<size_type, size_type> expected, actual;
    for(size_type s = 0; s < this->sequences.size(); s++)
    {
      size_type count = countNode(this->sequences[s], node);
      if(count > 0) { expected[s] = count; }
    }
    for(size_type i = 0; i < node_size; i++)
    {
      size_type sequence = index.locate(node, i);
      ASSERT_NE(sequence, invalid_sequence()) << "No locate() result for node " << node << ", offset " << i;
      actual[sequence]++;
    }
    EXPECT_EQ(actual, expected) << "Wrong locate() results for node " << node;

    // Range queries must agree with the state query.
    SearchState state(node, range_type(0, node_size - 1));
    std::vector<size_type> expected_sequences = sequencesWithPattern(this->sequences, { static_cast<vector_type::value_type>(node) });
    EXPECT_EQ(index.locate(node, range_type(0, node_size - 1)), expected_sequences) << "Wrong locate(node, range) result for node " << node;
    EXPECT_EQ(index.locate(state), expected_sequences) << "Wrong locate(state) result for node " << node;
    EXPECT_EQ(index.locate(state), index.locate(node, range_type(0, node_size - 1))) << "locate(state) and locate(node, range) disagree for node " << node;
  }
}

TYPED_TEST(QueryTest, Extract)
{
  TypeParam index = this->getIndex();

  // extract(sequence) for all sequences.
  checkSequences(index, this->paths, true, "extract(sequence)");

  // extract(position) from every position must give the suffix of the
  // sequence starting at that position, and extract(position, max_length)
  // must truncate it.
  for(size_type s = 0; s < this->sequences.size(); s++)
  {
    const vector_type& sequence = this->sequences[s];
    edge_type position = index.start(s);
    for(size_type k = 0; k < sequence.size(); k++)
    {
      vector_type expected_suffix(sequence.begin() + k, sequence.end());
      EXPECT_EQ(index.extract(position), expected_suffix) << "Wrong extract() suffix for sequence " << s << ", offset " << k;

      size_type max_length = 3;
      size_type prefix_length = std::min(max_length, static_cast<size_type>(expected_suffix.size()));
      vector_type expected_prefix(expected_suffix.begin(), expected_suffix.begin() + prefix_length);
      EXPECT_EQ(index.extract(position, max_length), expected_prefix) << "Wrong extract(position, max_length) result for sequence " << s << ", offset " << k;

      position = index.LF(position);
      ASSERT_NE(position, invalid_edge()) << "LF() failed for sequence " << s << ", offset " << k;
    }
    // After the last node, LF() must lead to the endmarker.
    EXPECT_EQ(position.first, ENDMARKER) << "LF() walk did not reach the endmarker for sequence " << s;
  }
}

//------------------------------------------------------------------------------

TYPED_TEST(QueryTest, BidirectionalSearch)
{
  TypeParam index = this->getIndex();

  for(const vector_type& pattern : queryPatterns())
  {
    if(pattern.empty() || countOccurrences(this->sequences, pattern) == 0) { continue; }
    size_type midpoint = pattern.size() / 2;

    BidirectionalState state = index.bdFind(pattern[midpoint]);
    ASSERT_FALSE(state.empty()) << "Empty bdFind() state for a node that occurs";
    EXPECT_EQ(state.forward, index.find(pattern[midpoint])) << "Wrong forward state after bdFind()";
    EXPECT_EQ(state.backward.node, Node::reverse(pattern[midpoint])) << "Wrong backward node after bdFind()";
    EXPECT_EQ(state.backward.range, state.forward.range) << "Wrong backward range after bdFind()";

    for(size_type j = midpoint + 1; j < pattern.size(); j++) { state = index.bdExtendForward(state, pattern[j]); }
    for(size_type j = midpoint; j > 0; j--) { state = index.bdExtendBackward(state, pattern[j - 1]); }

    ASSERT_FALSE(state.empty()) << "Empty bidirectional state for a pattern that occurs";
    EXPECT_EQ(state.forward, index.find(pattern.begin(), pattern.end())) << "Wrong forward state for a pattern";
    vector_type reverse_pattern;
    reversePath(pattern, reverse_pattern);
    EXPECT_EQ(state.backward, index.find(reverse_pattern.begin(), reverse_pattern.end())) << "Wrong backward state for a pattern";
    EXPECT_EQ(state.size(), countOccurrences(this->sequences, pattern)) << "Wrong bidirectional state size for a pattern";
  }
}

TYPED_TEST(QueryTest, BidirectionalErrors)
{
  TypeParam index = this->getIndex();
  node_type absent = index.sigma() + 10;

  EXPECT_TRUE(index.bdFind(absent).empty()) << "Non-empty bdFind() state for an absent node";

  BidirectionalState state = index.bdFind(short_path[0]);
  ASSERT_FALSE(state.empty()) << "Empty bdFind() state for a node that occurs";
  EXPECT_TRUE(index.bdExtendForward(state, absent).empty()) << "Non-empty state after bdExtendForward() with an absent node";
  EXPECT_TRUE(index.bdExtendBackward(state, absent).empty()) << "Non-empty state after bdExtendBackward() with an absent node";

  BidirectionalState empty_state;
  EXPECT_TRUE(index.bdExtendForward(empty_state, short_path[0]).empty()) << "Non-empty state after bdExtendForward() from an empty state";
  EXPECT_TRUE(index.bdExtendBackward(empty_state, short_path[0]).empty()) << "Non-empty state after bdExtendBackward() from an empty state";
}

//------------------------------------------------------------------------------

TYPED_TEST(QueryTest, Navigation)
{
  TypeParam index = this->getIndex();
  std::set<node_type> nodes = occurringNodes(this->sequences);
  std::map<std::pair<node_type, node_type>, size_type> edge_counts = countEdges(this->sequences);

  auto edge_count = [&](node_type from, node_type to) -> size_type
  {
    auto iter = edge_counts.find(std::make_pair(from, to));
    return (iter == edge_counts.end() ? 0 : iter->second);
  };

  std::vector<node_type> from_nodes { ENDMARKER };
  from_nodes.insert(from_nodes.end(), nodes.begin(), nodes.end());

  for(node_type from : from_nodes)
  {
    size_type node_size = index.nodeSize(from);
    ASSERT_GT(node_size, 0) << "Empty record for node " << from;

    for(size_type i = 0; i < node_size; i++)
    {
      edge_type next = index.LF(from, i);
      ASSERT_NE(next, invalid_edge()) << "LF() failed for node " << from << ", offset " << i;
      EXPECT_EQ(index.LF(edge_type(from, i)), next) << "LF(node, i) and LF(position) disagree";

      for(node_type to = 0; to < index.sigma(); to++)
      {
        size_type count = edge_count(from, to);

        // LF(from, i, to) is the rank of position i among the positions with
        // successor to. It fails only if there is no edge from -> to at all.
        size_type offset = index.LF(from, i, to);
        if(count == 0)
        {
          EXPECT_EQ(offset, invalid_offset()) << "LF(from, i, to) did not report a missing edge from " << from << " to " << to;
        }
        else if(next.first == to)
        {
          EXPECT_EQ(offset, next.second) << "Wrong LF(from, i, to) result from " << from << " to " << to;
        }
        else
        {
          EXPECT_NE(offset, invalid_offset()) << "LF(from, i, to) failed for an existing edge from " << from << " to " << to;
          EXPECT_LE(offset, index.nodeSize(to)) << "LF(from, i, to) result out of range";
        }

        // The single-position range version is non-empty only if position i
        // itself has successor to.
        range_type single = index.LF(from, range_type(i, i), to);
        if(count == 0 || next.first != to)
        {
          EXPECT_TRUE(Range::empty(single)) << "Non-empty LF(range, to) result from " << from << " to " << to;
        }
        else
        {
          EXPECT_EQ(single, range_type(next.second, next.second)) << "Wrong LF(range, to) result from " << from << " to " << to;
        }
      }

      // LF(state, to) must agree with LF(from, range, to).
      SearchState state(from, range_type(i, i));
      for(node_type to : nodes)
      {
        EXPECT_EQ(index.LF(state, to), index.LF(from, range_type(i, i), to)) << "LF(state, to) and LF(from, range, to) disagree";
      }
    }

    // The full-range version must cover all positions with successor to,
    // starting at the base offset of the edge in the destination record.
    std::vector<edge_type> outgoing = index.edges(from);
    for(node_type to = 0; to < index.sigma(); to++)
    {
      size_type count = edge_count(from, to);
      range_type range = index.LF(from, range_type(0, node_size - 1), to);
      if(count == 0)
      {
        EXPECT_TRUE(Range::empty(range)) << "Non-empty full-range LF() result from " << from << " to " << to;
      }
      else
      {
        size_type base = invalid_offset();
        for(edge_type edge : outgoing)
        {
          if(edge.first == to) { base = edge.second; break; }
        }
        ASSERT_NE(base, invalid_offset()) << "No outgoing edge from " << from << " to " << to;
        EXPECT_EQ(range, range_type(base, base + count - 1)) << "Wrong full-range LF() result from " << from << " to " << to;
      }
    }
  }
}

TYPED_TEST(QueryTest, StartAndTryLocate)
{
  TypeParam index = this->getIndex();
  std::set<node_type> nodes = occurringNodes(this->sequences);

  for(size_type s = 0; s < index.sequences(); s++)
  {
    edge_type start = index.start(s);
    ASSERT_NE(start, invalid_edge()) << "Invalid start() result for sequence " << s;
    EXPECT_EQ(index.extract(start), this->sequences[s]) << "extract(start(s)) and extract(s) disagree for sequence " << s;
  }

  // tryLocate() must return either invalid_sequence() or the same sequence
  // identifier as locate().
  for(node_type node : nodes)
  {
    size_type node_size = index.nodeSize(node);
    for(size_type i = 0; i < node_size; i++)
    {
      size_type sampled = index.tryLocate(node, i);
      if(sampled != invalid_sequence())
      {
        EXPECT_EQ(sampled, index.locate(node, i)) << "tryLocate() and locate() disagree for node " << node << ", offset " << i;
      }
    }
  }
}

TYPED_TEST(QueryTest, InverseLF)
{
  TypeParam index = this->getIndex();

  for(size_type sequence = 0; sequence < index.sequences(); sequence++)
  {
    edge_type prev(ENDMARKER, sequence);
    edge_type curr = index.start(sequence);
    while(curr.first != ENDMARKER)
    {
      ASSERT_NE(curr, invalid_edge()) << "Invalid position for sequence " << sequence;
      edge_type pred = index.inverseLF(curr);
      ASSERT_EQ(pred, prev) << "Invalid predecessor for position (" << curr.first << ", " << curr.second << ") in sequence " << sequence;
      prev = curr;
      curr = index.LF(curr);
    }
  }

  // inverseLF() at the endmarker is an error.
  EXPECT_EQ(index.inverseLF(ENDMARKER, 0), invalid_edge()) << "inverseLF() at the endmarker did not fail";
}

//------------------------------------------------------------------------------

TYPED_TEST(QueryTest, Errors)
{
  TypeParam index = this->getIndex();
  node_type absent = index.sigma() + 10;
  vector_type absent_pattern { static_cast<vector_type::value_type>(absent) };
  vector_type empty_pattern;

  // find().
  EXPECT_TRUE(index.find(absent).empty()) << "Non-empty find() state for an absent node";
  EXPECT_TRUE(index.find(absent_pattern.begin(), absent_pattern.end()).empty()) << "Non-empty find() state for an absent pattern";
  EXPECT_TRUE(index.find(empty_pattern.begin(), empty_pattern.end()).empty()) << "Non-empty find() state for an empty pattern";

  // prefix().
  EXPECT_TRUE(index.prefix(absent).empty()) << "Non-empty prefix() state for an absent node";
  EXPECT_TRUE(index.prefix(absent_pattern.begin(), absent_pattern.end()).empty()) << "Non-empty prefix() state for an absent pattern";

  // extend().
  SearchState state = index.find(short_path[0]);
  ASSERT_FALSE(state.empty()) << "Empty find() state for a node that occurs";
  EXPECT_TRUE(index.extend(SearchState(), short_path[0]).empty()) << "Non-empty extend() state from an empty state";
  EXPECT_TRUE(index.extend(state, absent).empty()) << "Non-empty extend() state for an absent node";

  // locate().
  EXPECT_EQ(index.locate(absent, 0), invalid_sequence()) << "locate() did not fail for an absent node";
  EXPECT_EQ(index.locate(edge_type(absent, 0)), invalid_sequence()) << "locate() did not fail for an invalid position";
  EXPECT_TRUE(index.locate(SearchState(absent, range_type(0, 0))).empty()) << "locate(state) did not fail for an absent node";

  // extract().
  EXPECT_TRUE(index.extract(invalid_edge()).empty()) << "extract() did not fail for an invalid position";
  EXPECT_TRUE(index.extract(index.sequences()).empty()) << "extract() did not fail for an invalid sequence identifier";

  // contains() / hasEdge().
  EXPECT_FALSE(index.contains(absent)) << "contains() succeeded for an absent node";
  EXPECT_FALSE(index.contains(edge_type(absent, 0))) << "contains() succeeded for an invalid position";
  EXPECT_FALSE(index.hasEdge(absent, short_path[0])) << "hasEdge() succeeded from an absent node";
  EXPECT_FALSE(index.hasEdge(short_path[0], absent)) << "hasEdge() succeeded to an absent node";

  // start().
  EXPECT_EQ(index.start(index.sequences()), invalid_edge()) << "start() did not fail for an invalid sequence identifier";
}

TYPED_TEST(QueryTest, UnidirectionalIndex)
{
  DynamicGBWT dynamic_uni = buildWithBuilder<DynamicGBWT>(this->paths, false);
  GBWT compressed_uni(dynamic_uni);
  TypeParam index = IndexSelector<TypeParam>::select(compressed_uni, dynamic_uni);

  EXPECT_FALSE(index.bidirectional()) << "The index is bidirectional";
  ExpectedStatistics expected = expectedStatistics(this->paths, false);
  EXPECT_EQ(index.sequences(), expected.sequences) << "Wrong number of sequences";
  EXPECT_EQ(index.size(), expected.size) << "Wrong index size";
  EXPECT_EQ(index.sigma(), expected.sigma) << "Wrong alphabet size";
  checkSequences(index, this->paths, false, "unidirectional index");

  // inverseLF() requires a bidirectional index.
  edge_type position = index.start(0);
  ASSERT_NE(position, invalid_edge()) << "Invalid start() result";
  EXPECT_EQ(index.inverseLF(position), invalid_edge()) << "inverseLF() succeeded in a unidirectional index";
}

//------------------------------------------------------------------------------

// Shared assertions for the empty path tests.
template<class GBWTType>
void
testWithEmptyPaths(const GBWTType& index, const std::vector<vector_type>& paths, node_type node, const std::vector<size_type>& locate_result)
{
  ASSERT_EQ(index.sequences(), 2 * paths.size()) << "Invalid number of sequences";

  // locate() at the endmarker.
  std::vector<size_type> endmarker_result;
  for(size_type i = 0; i < index.sequences(); i++)
  {
    ASSERT_EQ(index.locate(ENDMARKER, i), i) << "Invalid locate(" << i << ") result at the endmarker";
    endmarker_result.push_back(i);
  }
  ASSERT_EQ(index.locate(ENDMARKER, range_type(0, index.sequences() - 1)), endmarker_result) << "Invalid locate results at the endmarker";

  // locate() at the specific node.
  if(index.contains(node))
  {
    size_type node_size = index.nodeSize(node);
    for(size_type i = 0; i < node_size; i++)
    {
      ASSERT_EQ(index.locate(node, i), locate_result[i]) << "Invalid locate(" << node << ", " << i << ") result";
    }
    ASSERT_EQ(index.locate(node, range_type(0, node_size - 1)), locate_result) << "Invalid locate results at node " << node;
  }

  // extract() for all paths.
  for(size_type i = 0; i < index.sequences(); i += 2)
  {
    ASSERT_EQ(index.extract(i), paths[i / 2]) << "Invalid extract(" << i << ") result (forward path)";
    vector_type reverse;
    reversePath(paths[i / 2], reverse);
    ASSERT_EQ(index.extract(i + 1), reverse) << "Invalid extract(" << (i + 1) << ") result (reverse path)";
  }
}

TYPED_TEST(QueryTest, EmptyPaths)
{
  std::vector<vector_type> paths { short_path, alt_path, empty_path, short_path };
  DynamicGBWT dynamic = buildWithBuilder<DynamicGBWT>(paths, true);
  GBWT compressed(dynamic);
  TypeParam index = IndexSelector<TypeParam>::select(compressed, dynamic);

  node_type node = 19;
  std::vector<size_type> result { 1, 3, 7 };
  testWithEmptyPaths(index, paths, node, result);
}

TYPED_TEST(QueryTest, OnlyEmptyPaths)
{
  std::vector<vector_type> paths { empty_path, empty_path, empty_path };
  DynamicGBWT dynamic = buildWithBuilder<DynamicGBWT>(paths, true);
  GBWT compressed(dynamic);
  TypeParam index = IndexSelector<TypeParam>::select(compressed, dynamic);

  node_type node = 19;
  std::vector<size_type> result { };
  testWithEmptyPaths(index, paths, node, result);
}

//------------------------------------------------------------------------------

// CachedGBWT must produce the same results as the underlying GBWT.

GBWT
getGBWT()
{
  return buildWithBuilder<GBWT>({ short_path, alt_path, short_path }, true);
}

TEST(CachedGBWTTest, Statistics)
{
  GBWT index = getGBWT();
  CachedGBWT cached(index);

  EXPECT_EQ(cached.size(), index.size()) << "Wrong index size";
  EXPECT_EQ(cached.empty(), index.empty()) << "Wrong empty flag";
  EXPECT_EQ(cached.sequences(), index.sequences()) << "Wrong number of sequences";
  EXPECT_EQ(cached.sigma(), index.sigma()) << "Wrong alphabet size";
  EXPECT_EQ(cached.effective(), index.effective()) << "Wrong effective alphabet size";

  EXPECT_EQ(cached.runs(), index.runs()) << "Wrong number of runs";
  EXPECT_EQ(cached.samples(), index.samples()) << "Wrong number of samples";

  EXPECT_EQ(cached.bidirectional(), index.bidirectional()) << "Wrong bidirectional flag";
}

TEST(CachedGBWTTest, HighLevel)
{
  GBWT index = getGBWT();
  CachedGBWT cached(index);
  std::vector<vector_type> patterns = queryPatterns();

  // find(node)
  for(node_type node = index.firstNode(); node < index.sigma(); node++)
  {
    EXPECT_EQ(cached.find(node), index.find(node)) << "Wrong find() result for node " << node;
  }

  // find(pattern)
  std::vector<SearchState> query_states;
  for(size_type i = 0; i < patterns.size(); i++)
  {
    const vector_type& pattern = patterns[i];
    SearchState cached_state = cached.find(pattern.begin(), pattern.end());
    SearchState index_state = index.find(pattern.begin(), pattern.end());
    query_states.push_back(index_state);
    EXPECT_EQ(cached_state, index_state) << "Wrong find() result for pattern " << i;
  }

  // locate(position), locate(state)
  for(SearchState state : query_states)
  {
    if(state.empty()) { continue; }
    for(size_type offset = state.range.first; offset <= state.range.second; offset++)
    {
      EXPECT_EQ(cached.locate(state.node, offset), index.locate(state.node, offset)) << "Wrong locate() result for node " << state.node << ", offset " << offset;
    }
    EXPECT_EQ(cached.locate(state), index.locate(state)) << "Wrong locate() result for state " << state;
  }

  // extract(sequence)
  for(size_type i = 0; i < index.sequences(); i++)
  {
    EXPECT_EQ(cached.extract(i), index.extract(i)) << "Wrong extract() result for sequence " << i;
  }
}

TEST(CachedGBWTTest, Bidirectional)
{
  GBWT index = getGBWT();
  CachedGBWT cached(index);
  std::vector<vector_type> patterns = queryPatterns();

  for(size_type i = 0; i < patterns.size(); i++)
  {
    const vector_type& pattern = patterns[i];
    if(pattern.empty()) { continue; }
    size_type midpoint = pattern.size() / 2;
    BidirectionalState cached_state = cached.bdFind(pattern[midpoint]);
    BidirectionalState index_state = index.bdFind(pattern[midpoint]);
    for(size_type j = midpoint + 1; j < pattern.size(); j++)
    {
      cached_state = cached.bdExtendForward(cached_state, pattern[j]);
      index_state = index.bdExtendForward(index_state, pattern[j]);
    }
    for(size_type j = midpoint; j > 0; j--)
    {
      cached_state = cached.bdExtendBackward(cached_state, pattern[j - 1]);
      index_state = index.bdExtendBackward(index_state, pattern[j - 1]);
    }
    EXPECT_EQ(cached_state, index_state) << "Wrong bidirectional search result for pattern " << i;
  }
}

TEST(CachedGBWTTest, Nodes)
{
  GBWT index = getGBWT();
  CachedGBWT cached(index);

  // contains(node)
  for(node_type node = 0; node < index.sigma() + 2; node++)
  {
    ASSERT_EQ(cached.contains(node), index.contains(node)) << "Wrong existence flag for node " << node;
  }

  // hasEdge(from, to)
  for(node_type from = 0; from < index.sigma(); from++)
  {
    for(node_type to = 0; to < index.sigma(); to++)
    {
      EXPECT_EQ(cached.hasEdge(from, to), index.hasEdge(from, to)) << "Wrong existence flag for the edge from " << from << " to " << to;
    }
  }

  // edges(from), nodeSize(node), empty(node)
  for(node_type node = 0; node < index.sigma(); node++)
  {
    if(!(index.contains(node))) { continue; }
    EXPECT_EQ(cached.edges(node), index.edges(node)) << "Wrong edges from node " << node;
    EXPECT_EQ(cached.nodeSize(node), index.nodeSize(node)) << "Wrong size for node " << node;
    EXPECT_EQ(cached.empty(node), index.empty(node)) << "Wrong empty flag for node " << node;
  }

  // firstNode(), toComp(node), toNode(comp)
  ASSERT_EQ(cached.firstNode(), index.firstNode()) << "Wrong identifier for the first real node";
  EXPECT_EQ(cached.toComp(ENDMARKER), index.toComp(ENDMARKER)) << "Wrong comp value for the endmarker";
  for(node_type node = index.firstNode(); node < index.sigma(); node++)
  {
    EXPECT_EQ(cached.toComp(node), index.toComp(node)) << "Wrong comp value for node " << node;
  }
  for(comp_type comp = 0; comp < index.effective(); comp++)
  {
    EXPECT_EQ(cached.toNode(comp), index.toNode(comp)) << "Wrong node for comp value " << comp;
  }
}

TEST(CachedGBWTTest, Navigation)
{
  GBWT index = getGBWT();
  CachedGBWT cached(index);

  // LF(node, i), LF(node, i, to)
  for(node_type node = 0; node < index.sigma(); node++)
  {
    if(!(index.contains(node))) { continue; }
    size_type node_size = index.nodeSize(node);
    for(size_type i = 0; i < node_size; i++)
    {
      EXPECT_EQ(cached.LF(node, i), index.LF(node, i)) << "Wrong LF() result from node " << node << ", offset " << i;
      for(node_type to = 0; to < index.sigma(); to++)
      {
        if(!(index.contains(to))) { continue; }
        EXPECT_EQ(cached.LF(node, i, to), index.LF(node, i, to)) << "Wrong LF() result from node " << node << ", offset " << i << " to node " << to;
      }
    }
  }

  // LF(state, to), bdLF(state, to, reverse_offset)
  for(node_type node = 0; node < index.sigma(); node++)
  {
    if(!(index.contains(node))) { continue; }
    size_type node_size = index.nodeSize(node);
    for(size_type i = 0; i < node_size; i++)
    {
      range_type range(i, std::min(i + 1, node_size - 1));
      SearchState state(node, range);
      for(node_type to = 0; to < index.sigma(); to++)
      {
        if(!(index.contains(to))) { continue; }
        EXPECT_EQ(cached.LF(state, to), index.LF(state, to)) << "Wrong LF() result from state " << state << " to node " << to;
        size_type index_offset = 0, cached_offset = 0;
        EXPECT_EQ(cached.bdLF(state, to, cached_offset), index.bdLF(state, to, index_offset)) << "Wrong bdLF() result from state " << state << " to node " << to;
        EXPECT_EQ(cached_offset, index_offset) << "Wrong reverse offset after bdLF() from state " << state << " to node " << to;
      }
    }
  }
}

TEST(CachedGBWTTest, Sequences)
{
  GBWT index = getGBWT();
  CachedGBWT cached(index);

  // start(sequence)
  for(size_type i = 0; i < index.sequences(); i++)
  {
    EXPECT_EQ(cached.start(i), index.start(i)) << "Wrong starting position for sequence " << i;
  }

  // tryLocate(node, i)
  for(node_type node = 0; node < index.sigma(); node++)
  {
    if(!(index.contains(node))) { continue; }
    size_type node_size = index.nodeSize(node);
    for(size_type i = 0; i < node_size; i++)
    {
      EXPECT_EQ(cached.tryLocate(node, i), index.tryLocate(node, i)) << "Wrong tryLocate() result for node " << node << ", offset " << i;
    }
  }
}

TEST(CachedGBWTTest, InverseLF)
{
  GBWT index = getGBWT();
  CachedGBWT cached(index);

  for(size_type sequence = 0; sequence < cached.sequences(); sequence++)
  {
    edge_type prev(ENDMARKER, sequence);
    edge_type curr = cached.start(sequence);
    while(curr.first != ENDMARKER)
    {
      ASSERT_NE(curr, invalid_edge()) << "Invalid position for sequence " << sequence;
      edge_type pred = cached.inverseLF(curr);
      ASSERT_EQ(pred, prev) << "Invalid predecessor for position (" << curr.first << ", " << curr.second << ") in sequence " << sequence;
      prev = curr;
      curr = cached.LF(curr);
    }
  }
}

TEST(CachedGBWTTest, EmptyPaths)
{
  std::vector<vector_type> paths { short_path, alt_path, empty_path, short_path };
  GBWT index = buildWithBuilder<GBWT>(paths, true);
  CachedGBWT cached(index);
  node_type node = 19;
  std::vector<size_type> result { 1, 3, 7 };
  testWithEmptyPaths(cached, paths, node, result);
}

TEST(CachedGBWTTest, OnlyEmptyPaths)
{
  std::vector<vector_type> paths { empty_path, empty_path, empty_path };
  GBWT index = buildWithBuilder<GBWT>(paths, true);
  CachedGBWT cached(index);
  node_type node = 19;
  std::vector<size_type> result { };
  testWithEmptyPaths(cached, paths, node, result);
}

TEST(CachedGBWTTest, Cache)
{
  GBWT index = getGBWT();
  CachedGBWT cached(index);

  // Empty cache.
  ASSERT_EQ(cached.cacheSize(), static_cast<size_type>(0)) << "The cache does not start empty";
  ASSERT_GT(cached.cacheCapacity(), static_cast<size_type>(0)) << "The cache has no capacity";

  // Small cache.
  {
    CachedGBWT small(index, true);
    ASSERT_EQ(small.cacheSize(), static_cast<size_type>(0)) << "Small cache does not start empty";
    ASSERT_GT(small.cacheCapacity(), static_cast<size_type>(0)) << "Small cache has no capacity";
  }

  // Insert all records twice and then clear the cache.
  for(node_type node = cached.firstNode(); node < cached.sigma(); node++)
  {
    cached.findRecord(node);
    cached.findRecord(node);
  }
  ASSERT_EQ(cached.cacheSize(), cached.effective() - 1) << "Wrong number of records in the cache";
  cached.clearCache();
  ASSERT_EQ(cached.cacheSize(), static_cast<size_type>(0)) << "Cleared cache is not empty";
  ASSERT_GT(cached.cacheCapacity(), static_cast<size_type>(0)) << "Cleared cache has no capacity";

  // outdegree(), successor()
  for(node_type node = cached.firstNode(); node < cached.sigma(); node++)
  {
    size_type offset = cached.findRecord(node);
    ASSERT_EQ(cached.outdegree(offset), index.record(node).outdegree()) << "Wrong outdegree for node " << node;
    std::vector<edge_type> edges = cached.edges(node);
    for(size_type i = 0; i < cached.outdegree(offset); i++)
    {
      EXPECT_EQ(cached.successor(offset, i), edges[i].first) << "Wrong successor " << i << " for node " << node;
    }
  }

  // cachedExtend(), cachedExtendForward(), cachedExtendBackward()
  for(node_type node = cached.firstNode(); node < cached.sigma(); node++)
  {
    BidirectionalState state = cached.bdFind(node);
    {
      size_type offset = cached.findRecord(state.forward.node);
      std::vector<edge_type> edges = cached.edges(state.forward.node);
      for(size_type i = 0; i < cached.outdegree(offset); i++)
      {
        if(cached.successor(offset, i) == ENDMARKER) { continue; }
        BidirectionalState correct = cached.bdExtendForward(state, edges[i].first);
        EXPECT_EQ(cached.cachedExtend(state.forward, offset, i), correct.forward) << "Wrong cachedExtend() result from state " << state.forward << " to successor " << i << " that is " << cached.successor(offset, i);
        EXPECT_EQ(cached.cachedExtendForward(state, offset, i), correct) << "Wrong cachedExtendForward() result from state " << state << " to successor " << i << " that is " << cached.successor(offset, i);
      }
    }
    {
      size_type offset = cached.findRecord(state.backward.node);
      std::vector<edge_type> edges = cached.edges(state.backward.node);
      for(size_type i = 0; i < cached.outdegree(offset); i++)
      {
        if(cached.successor(offset, i) == ENDMARKER) { continue; }
        // bdExtendBackward reverses the node, so we need to reverse it here as well, because the orientation
        // is already correct.
        BidirectionalState correct = cached.bdExtendBackward(state, Node::reverse(edges[i].first));
        EXPECT_EQ(cached.cachedExtendBackward(state, offset, i), correct) << "Wrong cachedExtendBackward() result from state " << state << " to successor " << i << " that is " << cached.successor(offset, i);
      }
    }
  }
}

//------------------------------------------------------------------------------

} // namespace
