// MessageLog — the list behind the "Messages" window: what the libraries and
// the applet had to say.  Notes on the patch (a tolerance that is not met,
// constraints left out, ...), errors, and what was loaded are kept with the
// time they came at; the window shows them under the notes of the patch as
// it is now.
#pragma once

#include <af/af.hh>

#include <algorithm>
#include <string>
#include <utility>
#include <vector>

namespace ms {

// The colour of notes on the patch, wherever they are shown.
inline constexpr ImVec4 kNoteColor{1.0f, 0.78f, 0.3f, 1.0f};

class MessageLog {
public:
  struct Message {
    double time;  // seconds since the applet started
    std::string text;
    int count;    // how often in a row
  };

  bool shown = false;  // the window is open

  const std::vector<Message>& messages() const { return messages_; }
  void clear() { messages_.clear(); }

  // Add a message to the list, line by line.  A line that repeats the last
  // one is counted instead of listed again.
  void add(const std::string& text) {
    std::size_t from = 0;
    while (from <= text.size()) {
      const std::size_t end = std::min(text.find('\n', from), text.size());
      const std::string line = text.substr(from, end - from);
      from = end + 1;
      if (line.empty()) continue;
      if (!messages_.empty() && messages_.back().text == line) {
        ++messages_.back().count;
        messages_.back().time = ImGui::GetTime();
      } else {
        messages_.push_back({ImGui::GetTime(), line, 1});
      }
    }
    if (messages_.size() > kAtMost)
      messages_.erase(messages_.begin(), messages_.end() - std::ptrdiff_t(kAtMost));
    scroll_ = true;
  }

  // `notes` are the notes on the patch on screen: they go to the list when
  // they change (not with every step of a drag that leaves them as they are).
  void notes(const std::string& notes) {
    if (notes == notes_) return;
    if (!notes.empty()) add(notes);
    else add("The patch has no notes any more.");
    notes_ = notes;
  }
  // The patch on screen is another one: whatever notes it has are news.
  void forgetNotes() { notes_.clear(); }

  // The window, if it is open: `current`, the notes on the patch as it is
  // now (null: no patch), above the list.  It first appears at the bottom of
  // the main view, whose left edge is at `left` (in pixels).
  void window(float left, const std::string* current) {
    if (!shown) return;
    const ImGuiViewport* viewport = ImGui::GetMainViewport();
    const float width = std::clamp(0.45f * viewport->WorkSize.x, 320.0f, 640.0f), height = 300.0f;
    ImGui::SetNextWindowSize({width, height}, ImGuiCond_FirstUseEver);
    ImGui::SetNextWindowPos({left + 12.0f, viewport->WorkPos.y + viewport->WorkSize.y - height - 40.0f},
                            ImGuiCond_FirstUseEver);
    if (ImGui::Begin("Messages", &shown)) {
      if (ImGui::Button("Clear")) clear();
      ImGui::SameLine();
      const bool notes = current && !current->empty();
      ImGui::TextDisabled(notes ? "Notes on the patch as it is now:" : "No notes on the patch as it is now.");
      if (notes) {
        ImGui::PushStyleColor(ImGuiCol_Text, kNoteColor);
        ImGui::TextWrapped("%s", current->c_str());
        ImGui::PopStyleColor();
      }
      ImGui::Separator();
      if (ImGui::BeginChild("list")) {
        for (const Message& message : messages_) {
          const int seconds = int(message.time);
          ImGui::TextDisabled("%02d:%02d", seconds / 60, seconds % 60);
          ImGui::SameLine();
          if (message.count > 1) ImGui::TextWrapped("%s  (x%d)", message.text.c_str(), message.count);
          else ImGui::TextWrapped("%s", message.text.c_str());
        }
        if (std::exchange(scroll_, false)) ImGui::SetScrollHereY(1.0f);
      }
      ImGui::EndChild();
    }
    ImGui::End();
  }

private:
  static constexpr std::size_t kAtMost = 300;
  std::vector<Message> messages_;
  bool scroll_ = false;  // a message was added: show the end of the list
  std::string notes_;    // the notes of the patch as last written to the list
};

}  // namespace ms
