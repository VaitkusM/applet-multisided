// The format of configuration files (config.cc) across versions of the applet: its number,
// and what has been renamed since a file of an older number was written.  Plain JSON, no
// graphics, so that it is tested by itself (tests/test_config_format.cc).
//
// When an option of a script command that a configuration holds, or one of the names such
// an option takes as its value, is RENAMED or TAKEN AWAY:
//   1. raise kVersion by one;
//   2. add a line to kOptionRenames or kValueRenames with `since` = the new kVersion.
// A file written before is then read as before.  What is merely ADDED needs neither: a file
// without an option leaves it as it is.
#pragma once

#include <nlohmann/json.hpp>

#include <algorithm>
#include <array>
#include <set>
#include <span>
#include <string>
#include <string_view>
#include <vector>

namespace ms::configformat {

using Json = nlohmann::json;

/// The number of the format that this version writes ("config" in the file) and the highest
/// that it reads.
inline constexpr int kVersion = 1;

/// An option with another name from format `since` on.  `in`: the object it is in, by the
/// names on the way to it with dots between ("settings", "inspect.levels",
/// "perPatch.settings"; "": the configuration itself, so that `from` is a section).  `to`
/// empty: the option was taken away.
struct OptionRename {
  int since;
  std::string_view in, from, to;
};

/// A name that an option takes as its value, another from format `since` on.  `option` is
/// the option's name in that format (its new one, if it was renamed in the same step).
/// Where the value is a list, the names in the list are meant.
struct ValueRename {
  int since;
  std::string_view in, option, from, to;
};

inline constexpr std::array<OptionRename, 0> kOptionRenames{};
inline constexpr std::array<ValueRename, 0> kValueRenames{};

/// What migrate() took away: an option that no longer exists.
struct Removed {
  std::string in, option;  ///< as in OptionRename
};

namespace detail {
inline Json* objectAt(Json& root, std::string_view path) {
  Json* at = &root;
  while (!path.empty()) {
    const std::size_t dot = path.find('.');
    const std::string key(path.substr(0, dot));
    path = dot == std::string_view::npos ? std::string_view() : path.substr(dot + 1);
    if (!at->is_object()) return nullptr;
    const auto it = at->find(key);
    if (it == at->end()) return nullptr;
    at = &*it;
  }
  return at->is_object() ? at : nullptr;
}
}  // namespace detail

/// Bring `config`, a configuration of format `from`, to the format of the tables: the
/// steps after `from` in ascending order, in each the options renamed first (in the order
/// of the table), then the values.  An option whose new name is in the file as well gives
/// way to that one.  Returns the options that were taken away.  What is not where the
/// tables expect it (a section that is no object, a value that is no name) is left alone.
inline std::vector<Removed> migrate(Json& config, int from, std::span<const OptionRename> options = kOptionRenames,
                                    std::span<const ValueRename> values = kValueRenames) {
  std::vector<Removed> removed;
  std::set<int> steps;
  for (const OptionRename& entry : options)
    if (entry.since > from) steps.insert(entry.since);
  for (const ValueRename& entry : values)
    if (entry.since > from) steps.insert(entry.since);
  for (const int step : steps) {
    for (const OptionRename& entry : options) {
      if (entry.since != step) continue;
      Json* object = detail::objectAt(config, entry.in);
      if (!object) continue;
      const auto it = object->find(std::string(entry.from));
      if (it == object->end()) continue;
      Json value = std::move(*it);
      object->erase(it);
      if (entry.to.empty()) removed.push_back({std::string(entry.in), std::string(entry.from)});
      else if (!object->contains(std::string(entry.to))) (*object)[std::string(entry.to)] = std::move(value);
    }
    for (const ValueRename& entry : values) {
      if (entry.since != step) continue;
      Json* object = detail::objectAt(config, entry.in);
      if (!object) continue;
      const auto it = object->find(std::string(entry.option));
      if (it == object->end()) continue;
      const auto rename = [&entry](Json& value) {
        if (value.is_string() && value.get_ref<const std::string&>() == entry.from) value = std::string(entry.to);
      };
      if (it->is_array())
        for (Json& element : *it) rename(element);
      else
        rename(*it);
    }
  }
  return removed;
}

}  // namespace ms::configformat
