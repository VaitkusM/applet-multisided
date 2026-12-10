// ControlsObject — the control points of a patch model as a scene object.
//
// It shows the control structure of the model (control polygons or nets) in
// the colours of its display groups (see look.hh) and offers every
// patch::Handle as a draggable handle of the framework's HandleEditor.
// Moving a handle edits the model; the applet asks with takeChange() what has
// to be re-evaluated.
#pragma once

#include "look.hh"

#include <algorithm>
#include <optional>
#include <utility>

class ControlsObject : public af::Object {
public:
  // `model` and `look` must outlive the object.
  ControlsObject(patch::PatchModel& model, const Look& look)
      : af::Object("control points"), model_(model), look_(look) {}

  // Whether the inner rows of the ribbons (rows 1 and beyond, and a central
  // point) are shown and can be dragged, or only the boundary control
  // polygons.  Takes effect with the next refresh().
  bool innerRows = true;

  // Re-read handles and control net from the model, as shown for `type`.
  // Call after anything but moveHandle() changed the model, the type or
  // `innerRows`.
  void refresh(patch::PatchType type) {
    type_ = type;
    handles_ = patch::handles(model_, type);
    if (!innerRows)
      std::erase_if(handles_, [](const patch::Handle& h) {
        return h.kind == patch::Handle::Center || (h.kind == patch::Handle::Control && h.row > 0);
      });
    readModel();
  }

  const std::vector<patch::Handle>& patchHandles() const { return handles_; }

  // What the moves since the last call invalidated (the most severe of them),
  // or nothing if no handle was moved.
  std::optional<patch::Change> takeChange() { return std::exchange(change_, std::nullopt); }

  af::Box3 bounds() const override {
    af::Box3 box;
    for (const af::Vec3& p : positions_) box.extend(p);
    return box;
  }

  std::span<const af::Vec3> handles(const af::Style& style) const override {
    if (style.handles) return positions_;
    return {};
  }

  void moveHandle(std::size_t index, const af::Vec3& position) override {
    if (index >= handles_.size()) return;
    const patch::Change change = patch::move(model_, handles_[index], position);
    // The enumerators are ordered from most to least severe.
    change_ = change_ ? std::min(*change_, change) : change;
    readModel();
  }

  void draw(const af::DrawContext& context) override {
    const af::Style& style = context.style;
    if (!style.handles) return;
    const patch::Grouping grouping = patch::grouping(type_);
    markers_.draw(context, style.netWidth, style.pointSize,
                  [&](int group) { return look_.color(grouping, group, style.pointColor); });
  }

private:
  // Sort the control points and the edges of the control net into their
  // display groups.
  void readModel() {
    positions_.resize(handles_.size());
    markers_.clear();
    for (std::size_t i = 0; i < handles_.size(); ++i) {
      positions_[i] = patch::position(model_, handles_[i]);
      markers_.addPoint(patch::group(model_, type_, handles_[i]), positions_[i]);
    }
    const std::vector<af::Vec3> net = patch::controlNet(model_, type_);
    const std::vector<int> groups = patch::controlNetGroups(model_, type_);
    const std::vector<int> rows = patch::controlNetRows(model_, type_);
    for (std::size_t i = 0; i < groups.size(); ++i)
      if (innerRows || rows[i] == 0) markers_.addSegment(groups[i], net[2 * i], net[2 * i + 1]);
    touch();
  }

  patch::PatchModel& model_;
  const Look& look_;
  patch::PatchType type_{};
  std::vector<patch::Handle> handles_;
  std::vector<af::Vec3> positions_;  // of handles_, same order
  std::optional<patch::Change> change_;
  MarkerGroups markers_;
};
