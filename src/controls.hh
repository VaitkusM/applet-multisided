// ControlsObject — the control points of a patch model as a scene object.
//
// It shows the control structure of the model (control polygons or nets) and
// offers every patch::Handle as a draggable handle of the framework's
// HandleEditor.  Moving a handle edits the model; the applet asks with
// takeChange() what has to be re-evaluated.
#pragma once

#include <af/scene.hh>

#include <patch/model.hh>

#include <algorithm>
#include <optional>
#include <utility>

class ControlsObject : public af::Object {
public:
  // `model` must outlive the object.
  explicit ControlsObject(patch::PatchModel& model) : af::Object("control points"), model_(model) {}

  // Re-read handles and control net from the model, as shown for `type`.
  // Call after anything but moveHandle() changed the model or the type.
  void refresh(patch::PatchType type) {
    type_ = type;
    handles_ = patch::handles(model_, type);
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
    if (!context.style.handles) return;
    if (dirty_) {
      net_.setSegments(patch::controlNet(model_, type_));
      // Points of the boundary curves and inner points, in two colours.
      std::vector<af::Vec3> boundary, inner;
      for (std::size_t i = 0; i < handles_.size(); ++i) {
        const patch::Handle& h = handles_[i];
        (h.kind == patch::Handle::Control && h.row == 0 ? boundary : inner).push_back(positions_[i]);
      }
      boundaryPoints_.set(boundary);
      innerPoints_.set(inner);
      dirty_ = false;
    }
    using namespace af::look;
    context.renderer.drawLines(net_, kNetColor, 2.0f, kLineDepthBias);
    context.renderer.drawPoints(boundaryPoints_, kControlPointColor, kControlPointSize, kPointDepthBias);
    context.renderer.drawPoints(innerPoints_, kInnerPointColor, kControlPointSize, kPointDepthBias);
  }

private:
  static inline const af::Vec3 kInnerPointColor{1.0, 0.75, 0.1};

  void readModel() {
    positions_.resize(handles_.size());
    for (std::size_t i = 0; i < handles_.size(); ++i) positions_[i] = patch::position(model_, handles_[i]);
    dirty_ = true;
    touch();
  }

  patch::PatchModel& model_;
  patch::PatchType type_{};
  std::vector<patch::Handle> handles_;
  std::vector<af::Vec3> positions_;  // of handles_, same order
  std::optional<patch::Change> change_;

  af::LineBuffers net_;
  af::PointBuffers boundaryPoints_, innerPoints_;
  bool dirty_ = true;
};
