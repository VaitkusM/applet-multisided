// RecentFiles — the files opened lately, for File > Recent.
//
// A page in a browser is given the contents of a file, never a path to open
// it by again, so the list keeps the contents — in memory for the session,
// and through af::platform::remember() beyond it (the browser's storage for
// this page, a configuration folder on the desktop).  That storage is small:
// a file above kMaxStoredFile bytes, or one that no longer fits into
// kMaxStoredTotal with the files opened after it, stays in the list for the
// session only.  A bundled sample is remembered by its name alone.
#pragma once

#include <af/af.hh>

#include <algorithm>
#include <cstdlib>
#include <string>
#include <vector>

namespace ms {

class RecentFiles {
public:
  struct Entry {
    std::string name;
    bool sample = false;  // a bundled sample: `data` is empty, the applet has it
    std::string data;     // the bytes of the file
  };

  static constexpr std::size_t kMaxEntries = 8;
  static constexpr std::size_t kMaxStoredFile = 512 * 1024, kMaxStoredTotal = 1536 * 1024;

  // Most recent first.
  const std::vector<Entry>& entries() const { return entries_; }

  // Read the list kept from earlier sessions.  Once, at start-up.
  void restore() {
    entries_.clear();
    const std::optional<std::string> index = af::platform::recall(kIndexKey);
    if (!index) return;
    // One line per entry: "S <name>" for a sample, "F <slot> <name>" for a
    // file whose bytes are under key recent.<slot>.
    std::size_t from = 0;
    while (from < index->size() && entries_.size() < kMaxEntries) {
      const std::size_t end = std::min(index->find('\n', from), index->size());
      const std::string line = index->substr(from, end - from);
      from = end + 1;
      if (line.size() > 2 && line[0] == 'S' && line[1] == ' ') {
        entries_.push_back({line.substr(2), true, {}});
      } else if (line.size() > 4 && line[0] == 'F' && line[1] == ' ' && line[3] == ' ') {
        const int slot = line[2] - '0';
        if (slot < 0 || slot >= int(kMaxEntries)) continue;
        if (auto data = af::platform::recall(dataKey(std::size_t(slot))))
          entries_.push_back({line.substr(4), false, std::move(*data)});
      }
    }
  }

  // `file` was opened (`sample`: it is the bundled sample of that name): it
  // is the most recent one now.
  void add(const af::File& file, bool sample) {
    std::erase_if(entries_, [&](const Entry& e) { return e.name == file.name && e.sample == sample; });
    entries_.insert(entries_.begin(), Entry{file.name, sample, sample ? std::string() : file.data});
    if (entries_.size() > kMaxEntries) entries_.resize(kMaxEntries);
    store();
  }

  void clear() {
    entries_.clear();
    store();
  }

private:
  static constexpr const char* kIndexKey = "recent";
  static std::string dataKey(std::size_t slot) { return "recent." + std::to_string(slot); }

  // Write the list to the storage as far as it fits (see the top of the
  // file); what was there before is replaced.
  void store() const {
    std::string index;
    std::size_t slot = 0, total = 0;
    for (const Entry& entry : entries_) {
      // A name is one line of the index.
      std::string name = entry.name;
      std::replace(name.begin(), name.end(), '\n', ' ');
      if (entry.sample) {
        index += "S " + name + "\n";
      } else if (entry.data.size() <= kMaxStoredFile && total + entry.data.size() <= kMaxStoredTotal &&
                 af::platform::remember(dataKey(slot), entry.data)) {
        index += "F " + std::to_string(slot) + " " + name + "\n";
        total += entry.data.size();
        ++slot;
      }
    }
    for (; slot < kMaxEntries; ++slot) af::platform::forget(dataKey(slot));
    af::platform::remember(kIndexKey, index);
  }

  std::vector<Entry> entries_;
};

}  // namespace ms
