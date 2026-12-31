// The renaming of options and values between the formats of configuration files
// (src/config_format.hh).
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include <doctest.h>

#include "config_format.hh"

using namespace ms::configformat;

namespace {
constexpr OptionRename kOptions[] = {
    {2, "settings", "oldName", "newName"},
    {2, "settings", "gone", ""},
    {2, "inspect.levels", "blendLines", "blend"},
    {3, "settings", "newName", "newestName"},  // renamed once more
    {3, "", "colours", "look"},                // a section
    {3, "look", "bg", "background"},           // ... and an option of it, by its new name
    {4, "settings", "a", "b"},
};
constexpr ValueRename kValues[] = {
    {2, "settings", "newName", "one", "uno"},  // by the option's name in format 2
    {3, "settings", "newestName", "uno", "eins"},
    {3, "inspect", "h", "chosen", "selected"},  // in a list
    {4, "settings", "b", "x", "y"},
};
}  // namespace

TEST_CASE("migrate: a file of the format of the tables is left as it is") {
  const Json before = {{"settings", {{"oldName", "one"}, {"a", "x"}}}, {"colours", {{"bg", 1}}}};
  Json config = before;
  CHECK(migrate(config, 4, kOptions, kValues).empty());
  CHECK(config == before);
  // ... and so is any file by the tables of this version, while nothing has been renamed.
  if (kOptionRenames.empty() && kValueRenames.empty()) {
    config = before;
    CHECK(migrate(config, 0).empty());
    CHECK(config == before);
  }
}

TEST_CASE("migrate: options and values are renamed through every step after the file's") {
  Json config = {{"settings", {{"oldName", "one"}, {"gone", 5}, {"a", "x"}, {"kept", "one"}}},
                 {"inspect", {{"h", {"chosen", "next"}}, {"levels", {{"blendLines", 7}, {"h", 3}}}}},
                 {"colours", {{"bg", {0, 0, 0}}}}};
  const std::vector<Removed> removed = migrate(config, 1, kOptions, kValues);
  const Json expected = {{"settings", {{"newestName", "eins"}, {"b", "y"}, {"kept", "one"}}},
                         {"inspect", {{"h", {"selected", "next"}}, {"levels", {{"blend", 7}, {"h", 3}}}}},
                         {"look", {{"background", {0, 0, 0}}}}};
  CHECK(config == expected);
  REQUIRE(removed.size() == 1);
  CHECK(removed[0].in == "settings");
  CHECK(removed[0].option == "gone");
}

TEST_CASE("migrate: only the steps after the format of the file") {
  // A file of format 2 has newName already; "one" is a value of its own there.
  Json config = {{"settings", {{"newName", "one"}, {"oldName", 1}, {"a", "x"}}}};
  CHECK(migrate(config, 2, kOptions, kValues).empty());
  CHECK(config == Json{{"settings", {{"newestName", "one"}, {"oldName", 1}, {"b", "y"}}}});
  // Of format 3: step 4 alone.
  config = {{"settings", {{"newName", "uno"}, {"a", "x"}}}};
  migrate(config, 3, kOptions, kValues);
  CHECK(config == Json{{"settings", {{"newName", "uno"}, {"b", "y"}}}});
}

TEST_CASE("migrate: the new name wins where a file has both, and odd files are left alone") {
  Json config = {{"settings", {{"oldName", "one"}, {"newName", "two"}}}};
  migrate(config, 1, kOptions, kValues);
  CHECK(config == Json{{"settings", {{"newestName", "two"}}}});
  // A section that is no object, a value that is no name, a configuration that is no object.
  Json odd = {{"settings", 3}, {"inspect", {{"h", true}, {"levels", "many"}}}};
  const Json same = odd;
  CHECK(migrate(odd, 1, kOptions, kValues).empty());
  CHECK(odd == same);
  Json list = Json::array({1, 2});
  CHECK(migrate(list, 1, kOptions, kValues).empty());
  CHECK(list == Json::array({1, 2}));
}

TEST_CASE("the tables of this version are in order") {
  CHECK(kVersion >= 1);
  for (const OptionRename& entry : kOptionRenames) {
    CHECK(entry.since >= 2);
    CHECK(entry.since <= kVersion);
    CHECK(!entry.from.empty());
    CHECK(entry.from != entry.to);
  }
  for (const ValueRename& entry : kValueRenames) {
    CHECK(entry.since >= 2);
    CHECK(entry.since <= kVersion);
    CHECK(!entry.option.empty());
    CHECK(entry.from != entry.to);
  }
}
