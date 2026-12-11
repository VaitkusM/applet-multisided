// ControlsObject — the control points of a patch model as a scene object.
//
// It shows the control structure of the model (control polygons or nets) in
// the colours of its display groups (see look.hh) and offers every
// patch::Handle as a draggable handle of the framework's HandleEditor.
// Moving a handle edits the model; the applet asks with takeChange() what has
// to be re-evaluated.
//
// A patch with a template (Template GBS, Hybrid GBS) has a second control
// structure, which comes from its evaluation rather than from the model: the
// control net of the template, in the colours of its classes.  Its interior
// control points are handles as well, after those of the model; moving one
// places it by hand (patch::moveTemplatePoint).
#pragma once

#include "look.hh"

#include <patch/evaluator.hh>

#include <algorithm>
#include <array>
#include <memory>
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

  // The control net of the template of `evaluation`, an evaluation of the
  // model, if it has one (none: pass anything else, or null).  To be called
  // after every evaluation.  `whole`: draw all of the net; else only its
  // interior, where the rest is not what controls the patch (Hybrid GBS: the
  // ribbons do).  Returns whether the handles of the net are other ones than
  // before (a selection among them is void then).
  bool setTemplateNet(std::shared_ptr<const patch::Evaluation> evaluation, bool whole) {
    const std::vector<std::array<int, 3>> before = templatePlaces();
    evaluation_ = evaluation && evaluation->templateNet ? std::move(evaluation) : nullptr;
    templateVertices_.clear();
    templateMarkers_.clear();
    if (evaluation_) {
      const patch::Evaluation::TemplateNet& net = *evaluation_->templateNet;
      for (std::size_t v = 0; v < net.points.size(); ++v) {
        if (net.interior[v]) templateVertices_.push_back(v);
        if (net.interior[v] || whole)
          templateMarkers_.addPoint(net.placed[v] ? kPlacedGroup : int(net.classes[v]), net.points[v]);
      }
      for (const auto& edge : net.edges)
        if (whole || (net.interior[edge[0]] && net.interior[edge[1]]))
          templateMarkers_.addSegment(int(patch::edgeClass(net.classes[edge[0]], net.classes[edge[1]])),
                                      net.points[edge[0]], net.points[edge[1]]);
    }
    readPositions();
    return templatePlaces() != before;
  }

  // The vertex of the template net that handle `index` is, if it is one of
  // the net's (the handles of the model come first).
  std::optional<std::size_t> templateVertex(std::size_t index) const {
    if (index < handles_.size() || index - handles_.size() >= templateVertices_.size()) return std::nullopt;
    return templateVertices_[index - handles_.size()];
  }
  // The index of the first handle of the template net.
  std::size_t firstTemplateHandle() const { return handles_.size(); }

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
    patch::Change change;
    if (const std::optional<std::size_t> vertex = templateVertex(index)) {
      try {
        change = patch::moveTemplatePoint(model_, *evaluation_, *vertex, position);
      } catch (const af::Error&) {
        return;  // not a position (non-finite): the point stays
      }
      // The net itself follows with the next evaluation (setTemplateNet).
      positions_[index] = position;
      touch();
    } else if (index < handles_.size()) {
      change = patch::move(model_, handles_[index], position);
      readModel();
    } else {
      return;
    }
    // The enumerators are ordered from most to least severe.
    change_ = change_ ? std::min(*change_, change) : change;
  }

  void draw(const af::DrawContext& context) override {
    const af::Style& style = context.style;
    if (!style.handles) return;
    const patch::Grouping grouping = patch::grouping(type_);
    markers_.draw(context, style.netWidth, style.pointSize,
                  [&](int group) { return look_.color(grouping, group, style.pointColor); });
    // The template net: by class; a point placed by hand stands out in white.
    templateMarkers_.draw(context, style.netWidth, style.pointSize, [&](int group) {
      return group == kPlacedGroup ? af::Vec3(1.0, 1.0, 1.0) : look_.color(patch::Grouping::Class, group, style.pointColor);
    });
  }

private:
  // Sort the control points and the edges of the control net into their
  // display groups.
  void readModel() {
    markers_.clear();
    for (const patch::Handle& handle : handles_)
      markers_.addPoint(patch::group(model_, type_, handle), patch::position(model_, handle));
    const std::vector<af::Vec3> net = patch::controlNet(model_, type_);
    const std::vector<int> groups = patch::controlNetGroups(model_, type_);
    const std::vector<int> rows = patch::controlNetRows(model_, type_);
    for (std::size_t i = 0; i < groups.size(); ++i)
      if (innerRows || rows[i] == 0) markers_.addSegment(groups[i], net[2 * i], net[2 * i + 1]);
    readPositions();
  }

  // Where the handles are: those of the model, then the interior control
  // points of the template net.
  void readPositions() {
    positions_.clear();
    for (const patch::Handle& handle : handles_) positions_.push_back(patch::position(model_, handle));
    for (std::size_t vertex : templateVertices_) positions_.push_back(evaluation_->templateNet->points[vertex]);
    touch();
  }

  // What names the handles of the template net: the places of its interior
  // control points (the same in another mesh of the same domain).
  std::vector<std::array<int, 3>> templatePlaces() const {
    std::vector<std::array<int, 3>> places;
    for (std::size_t vertex : templateVertices_) places.push_back(evaluation_->templateNet->places[vertex]);
    return places;
  }

  static constexpr int kPlacedGroup = 100;  // display group of the points placed by hand

  patch::PatchModel& model_;
  const Look& look_;
  patch::PatchType type_{};
  std::vector<patch::Handle> handles_;
  std::vector<af::Vec3> positions_;  // of handles_, then of templateVertices_
  // The evaluation whose template net is shown (null: none), and the
  // vertices of that net that are handles.
  std::shared_ptr<const patch::Evaluation> evaluation_;
  std::vector<std::size_t> templateVertices_;
  MarkerGroups templateMarkers_;
  std::optional<patch::Change> change_;
  MarkerGroups markers_;
};
