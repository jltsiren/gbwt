#include <gtest/gtest.h>

#include <gbwt/dynamic_gbwt.h>

#include "test_common.h"

using namespace gbwt;

namespace
{

//------------------------------------------------------------------------------

using IndexTypes = ::testing::Types<GBWT, DynamicGBWT>;

// The other index type in a conversion.
template<typename T> struct OtherIndex { using type = DynamicGBWT; };
template<> struct OtherIndex<DynamicGBWT> { using type = GBWT; };
template<typename T> using OtherIndexType = typename OtherIndex<T>::type;

//------------------------------------------------------------------------------

template <typename T>
class GBWTTest : public ::testing::Test
{
public:
  std::vector<vector_type> paths;
  std::vector<FullPathName> path_names;

  void SetUp() override
  {
    this->paths = createPaths(true, true);
    this->path_names = createPathNames(true, true);
  }

  T buildIndex(bool bidirectional, bool metadata) const
  {
    T index = buildWithBuilder<T>(this->paths, bidirectional);
    if(metadata) { addFullMetadata(index, this->path_names); }
    return index;
  }

  std::string testCaseName(bool bidirectional, bool metadata) const
  {
    std::string result = (bidirectional ? "bidirectional" : "unidirectional");
    result += (metadata ? " with metadata" : " without metadata");
    return result;
  }
};

TYPED_TEST_SUITE(GBWTTest, IndexTypes);

//------------------------------------------------------------------------------

// Check that the index contains the expected sequences and metadata.
template<class IndexType>
void
checkIndex(const IndexType& index, const std::vector<vector_type>& paths,
           const std::vector<FullPathName>& path_names, bool bidirectional, bool metadata,
           const std::string& test_case)
{
  EXPECT_EQ(index.bidirectional(), bidirectional) << "Wrong bidirectional flag in " << test_case;
  checkSequences(index, paths, bidirectional, test_case);
  if(metadata) { checkPathNames(index, path_names, test_case); }
  else { EXPECT_FALSE(index.hasMetadata()) << "Unexpected metadata in " << test_case; }
}

// Check that two indexes (possibly of different types) have the same statistics and tags.
template<class FirstType, class SecondType>
void
checkSameStatistics(const FirstType& first, const SecondType& second, const std::string& test_case)
{
  EXPECT_EQ(second.sequences(), first.sequences()) << "Wrong number of sequences in " << test_case;
  EXPECT_EQ(second.size(), first.size()) << "Wrong index size in " << test_case;
  EXPECT_EQ(second.sigma(), first.sigma()) << "Wrong alphabet size in " << test_case;
  EXPECT_EQ(second.effective(), first.effective()) << "Wrong effective alphabet size in " << test_case;
  EXPECT_EQ(second.bidirectional(), first.bidirectional()) << "Wrong bidirectional flag in " << test_case;
  EXPECT_EQ(second.tags, first.tags) << "Wrong tags in " << test_case;
}

//------------------------------------------------------------------------------

TYPED_TEST(GBWTTest, SerializeSDSL)
{
  using index_type = TypeParam;

  for(bool bidirectional : { false, true })
  {
    for(bool metadata : { false, true })
    {
      std::string test_case = "SDSL: " + this->testCaseName(bidirectional, metadata);
      index_type index = this->buildIndex(bidirectional, metadata);

      std::string filename = TempFile::getName("gbwt");
      sdsl::store_to_file(index, filename);
      index_type loaded;
      sdsl::load_from_file(loaded, filename);
      TempFile::remove(filename);

      compareGBWTs(GBWT(loaded), GBWT(index), test_case);
      checkIndex(loaded, this->paths, this->path_names, bidirectional, metadata, test_case);
    }
  }
}

TYPED_TEST(GBWTTest, SerializeSimpleSDS)
{
  using index_type = TypeParam;

  for(bool bidirectional : { false, true })
  {
    for(bool metadata : { false, true })
    {
      std::string test_case = "Simple-SDS: " + this->testCaseName(bidirectional, metadata);
      index_type index = this->buildIndex(bidirectional, metadata);

      std::string filename = TempFile::getName("gbwt");
      sdsl::simple_sds::serialize_to(index, filename);
      index_type loaded;
      sdsl::simple_sds::load_from(loaded, filename);
      TempFile::remove(filename);

      compareGBWTs(GBWT(loaded), GBWT(index), test_case);
      checkIndex(loaded, this->paths, this->path_names, bidirectional, metadata, test_case);
    }
  }
}

TYPED_TEST(GBWTTest, SerializeSimpleSDSVersion)
{
  using index_type = TypeParam;

  for(std::uint32_t version = GBWTHeader::MIN_SERIALIZE_VERSION; version <= GBWTHeader::VERSION; version++)
  {
    for(bool bidirectional : { false, true })
    {
      for(bool metadata : { false, true })
      {
        std::string test_case = "Simple-SDS version " + std::to_string(version) + ": " + this->testCaseName(bidirectional, metadata);
        index_type index = this->buildIndex(bidirectional, metadata);

        std::string filename = TempFile::getName("gbwt");
        sdsl::simple_sds::serialize_to(index, filename, version);
        index_type loaded;
        sdsl::simple_sds::load_from(loaded, filename);
        TempFile::remove(filename);

        compareGBWTs(GBWT(loaded), GBWT(index), test_case);
        checkIndex(loaded, this->paths, this->path_names, bidirectional, metadata, test_case);
      }
    }
  }
}

TYPED_TEST(GBWTTest, SerializeEmpty)
{
  using index_type = TypeParam;

  index_type index;
  ASSERT_TRUE(index.empty()) << "The index is not empty";

  // SDSL serialization.
  {
    std::string filename = TempFile::getName("gbwt");
    sdsl::store_to_file(index, filename);
    index_type loaded;
    sdsl::load_from_file(loaded, filename);
    TempFile::remove(filename);

    compareGBWTs(GBWT(loaded), GBWT(index), "SDSL: empty index");
    EXPECT_TRUE(loaded.empty()) << "Loaded index is not empty (SDSL)";
  }

  // Simple-SDS serialization.
  {
    std::string filename = TempFile::getName("gbwt");
    sdsl::simple_sds::serialize_to(index, filename);
    index_type loaded;
    sdsl::simple_sds::load_from(loaded, filename);
    TempFile::remove(filename);

    compareGBWTs(GBWT(loaded), GBWT(index), "Simple-SDS: empty index");
    EXPECT_TRUE(loaded.empty()) << "Loaded index is not empty (Simple-SDS)";
  }
}

TYPED_TEST(GBWTTest, SerializeTags)
{
  using index_type = TypeParam;

  index_type index = this->buildIndex(true, true);
  index.tags.set("comment", "serialization test");

  // SDSL serialization.
  {
    std::string filename = TempFile::getName("gbwt");
    sdsl::store_to_file(index, filename);
    index_type loaded;
    sdsl::load_from_file(loaded, filename);
    TempFile::remove(filename);

    compareGBWTs(GBWT(loaded), GBWT(index), "SDSL: tags");
    EXPECT_EQ(loaded.tags.get("comment"), "serialization test") << "Wrong tag value after SDSL round trip";
  }

  // Simple-SDS serialization.
  {
    std::string filename = TempFile::getName("gbwt");
    sdsl::simple_sds::serialize_to(index, filename);
    index_type loaded;
    sdsl::simple_sds::load_from(loaded, filename);
    TempFile::remove(filename);

    compareGBWTs(GBWT(loaded), GBWT(index), "Simple-SDS: tags");
    EXPECT_EQ(loaded.tags.get("comment"), "serialization test") << "Wrong tag value after Simple-SDS round trip";
  }
}

//------------------------------------------------------------------------------

TYPED_TEST(GBWTTest, ConvertInMemory)
{
  using index_type = TypeParam;
  using other_type = OtherIndexType<index_type>;

  for(bool bidirectional : { false, true })
  {
    for(bool metadata : { false, true })
    {
      std::string test_case = this->testCaseName(bidirectional, metadata);
      index_type source = this->buildIndex(bidirectional, metadata);
      source.tags.set("comment", "conversion test");

      // Copy constructor and copy assignment.
      other_type converted(source);
      other_type assigned;
      assigned = source;

      checkSameStatistics(source, converted, "conversion: " + test_case);
      checkIndex(converted, this->paths, this->path_names, bidirectional, metadata, "conversion: " + test_case);
      compareGBWTs(GBWT(assigned), GBWT(converted), "assignment: " + test_case);

      // Converting back must reproduce the source index.
      index_type roundtrip(converted);
      index_type roundtrip_assigned;
      roundtrip_assigned = converted;
      compareGBWTs(GBWT(roundtrip), GBWT(source), "round trip: " + test_case);
      compareGBWTs(GBWT(roundtrip_assigned), GBWT(source), "round trip assignment: " + test_case);
    }
  }
}

TYPED_TEST(GBWTTest, ConvertThroughFiles)
{
  using index_type = TypeParam;
  using other_type = OtherIndexType<index_type>;

  for(bool bidirectional : { false, true })
  {
    for(bool metadata : { false, true })
    {
      std::string test_case = this->testCaseName(bidirectional, metadata);
      index_type source = this->buildIndex(bidirectional, metadata);
      source.tags.set("comment", "file conversion test");

      for(bool simple_sds : { false, true })
      {
        std::string format = (simple_sds ? "Simple-SDS" : "SDSL");
        std::string name = format + ": " + test_case;

        // Serialize the source index and load it back.
        std::string filename = TempFile::getName("gbwt");
        if(simple_sds) { sdsl::simple_sds::serialize_to(source, filename); }
        else { sdsl::store_to_file(source, filename); }
        index_type loaded;
        if(simple_sds) { sdsl::simple_sds::load_from(loaded, filename); }
        else { sdsl::load_from_file(loaded, filename); }
        TempFile::remove(filename);

        // Converting the loaded index must give the same result as converting
        // the original index directly.
        other_type converted(loaded);
        other_type direct(source);
        compareGBWTs(GBWT(converted), GBWT(direct), name);
        checkSameStatistics(source, converted, name);
        checkIndex(converted, this->paths, this->path_names, bidirectional, metadata, name);

        // Serialize the converted index, load it back, and convert back to the
        // source type. The result must reproduce the source index.
        std::string filename2 = TempFile::getName("gbwt");
        if(simple_sds) { sdsl::simple_sds::serialize_to(converted, filename2); }
        else { sdsl::store_to_file(converted, filename2); }
        other_type loaded2;
        if(simple_sds) { sdsl::simple_sds::load_from(loaded2, filename2); }
        else { sdsl::load_from_file(loaded2, filename2); }
        TempFile::remove(filename2);

        index_type roundtrip(loaded2);
        compareGBWTs(GBWT(roundtrip), GBWT(source), "round trip, " + name);
      }
    }
  }
}

//------------------------------------------------------------------------------

} // namespace
