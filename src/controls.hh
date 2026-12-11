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
//
// A patch over the curved domain also has the control vectors of its
// constrained ribbons (patch::Evaluation::constraints), each drawn from the
// boundary to the second control row in its side's colour.  Their tips are
// the last group of handles; moving one changes the scalar functions of the
// side (patch::moveControlVector), which keeps it in the tangent plane.
#pragma once

#include "look.hh"

#include <patch/evaluator.hh>

#include <af/view.hh>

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

  // The control vectors of `evaluation`, an evaluation of the model (none:
  // null, or `show` false).  To be called after every evaluation.  The
  // vectors at the corners of the sides are handles only with `freeCorners`.
  // Returns whether the handles among the vectors are other ones than before.
  bool setControlVectors(std::shared_ptr<const patch::Evaluation> evaluation, bool show, bool freeCorners) {
    const std::vector<std::pair<int, std::size_t>> before = std::move(vectors_);
    vectors_.clear();
    vectorMarkers_.clear();
    vectorEvaluation_ = show ? std::move(evaluation) : nullptr;
    freeCorners_ = freeCorners;
    if (vectorEvaluation_) {
      const auto& sides = vectorEvaluation_->constraints;
      for (std::size_t side = 0; side < sides.size(); ++side)
        for (std::size_t i = 0; i < sides[side].vectors.size(); ++i) {
          const patch::Evaluation::ControlVector& vector = sides[side].vectors[i];
          vectorMarkers_.addSegment(sides[side].ribbon, vector.base, vector.tip);
          vectorMarkers_.addPoint(sides[side].ribbon, vector.tip);
          if (freeCorners || !vector.corner) vectors_.emplace_back(int(side), i);
        }
    }
    readPositions();
    return vectors_ != before;
  }

  // While set: a control vector moved to a position goes where that position
  // is SEEN in this view, in the tangent plane it is confined to — so that
  // its tip stays under the pointer that drags it — instead of to the nearest
  // point of the plane.  For the time of a drag with the mouse.
  const af::View* dragView = nullptr;

  // The control vector {side of the evaluated patch, index in the side} that
  // handle `index` is the tip of, if it is one (they come last).
  std::optional<std::pair<int, std::size_t>> controlVector(std::size_t index) const {
    const std::size_t first = firstVectorHandle();
    if (index < first || index - first >= vectors_.size()) return std::nullopt;
    return vectors_[index - first];
  }
  // The index of the first handle that is a control vector.
  std::size_t firstVectorHandle() const { return handles_.size() + templateVertices_.size(); }
  std::size_t vectorHandles() const { return vectors_.size(); }

  // The vertex of the template net that handle `index` is, if it is one of
  // the net's (the handles of the model come first).
  std::optional<std::size_t> templateVertex(std::size_t index) const {
    if (index < handles_.size() || index - handles_.size() >= templateVertices_.size()) return std::nullopt;
    return templateVertices_[index - handles_.size()];
  }
  // The index of the first handle of the template net.
  std::size_t firstTemplateHandle() const { return handles_.size(); }

  // What the moves since the last call invalidated (the most severe of them),
  // or nothing if no handle was moved.  `constraintsOnly`: only control
  // vectors were moved — an interior change after which the patch need not be
  // evaluated in full once more (see patch::moveControlVector).
  struct Moved {
    patch::Change change;
    bool constraintsOnly;
  };
  std::optional<Moved> takeChange() {
    if (!change_) return std::nullopt;
    return Moved{*std::exchange(change_, std::nullopt), !std::exchange(otherMoves_, false)};
  }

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
    if (const auto vector = controlVector(index)) {
      const patch::Evaluation::ControlVector& at =
          vectorEvaluation_->constraints[std::size_t(vector->first)].vectors[vector->second];
      try {
        change = patch::moveControlVector(model_, *vectorEvaluation_, vector->first, vector->second,
                                          seenInPlane(at, position), !freeCorners_);
      } catch (const af::Error&) {
        return;  // not a place for the vector (the far side of the boundary, ...): it stays
      }
      // Where the vector really ends — `position` brought into the tangent
      // plane — follows with the next evaluation (setControlVectors).
      positions_[index] = position;
      touch();
      change_ = change_ ? std::min(*change_, change) : change;
      return;
    }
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
    otherMoves_ = true;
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
    // The control vectors, in the colours of their sides: lighter and
    // stronger than the control nets they lie among.
    vectorMarkers_.draw(context, 1.75f * style.netWidth, 1.15f * style.pointSize, [&](int group) {
      return Look::light(look_.color(patch::Grouping::Ribbon, group, style.pointColor));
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
  // points of the template net, then the tips of the control vectors.
  void readPositions() {
    positions_.clear();
    for (const patch::Handle& handle : handles_) positions_.push_back(patch::position(model_, handle));
    for (std::size_t vertex : templateVertices_) positions_.push_back(evaluation_->templateNet->points[vertex]);
    for (const auto& [side, index] : vectors_)
      positions_.push_back(vectorEvaluation_->constraints[std::size_t(side)].vectors[index].tip);
    touch();
  }

  // Where the tangent plane of control vector `vector` is seen at the place
  // where `position` is seen in dragView; `position` itself without such a
  // view, or if the plane is seen nearly edge-on (moveControlVector() then
  // takes the nearest point of the plane).
  af::Vec3 seenInPlane(const patch::Evaluation::ControlVector& vector, const af::Vec3& position) const {
    if (!dragView || !position.allFinite()) return position;
    const af::Vec3 pixel = dragView->project(position);
    const af::Ray ray = dragView->ray({pixel.x(), pixel.y()});
    const double across = ray.direction.dot(vector.normal);
    constexpr double kEdgeOn = 0.1;  // sine of the angle between the view and the plane
    if (!(std::abs(across) > kEdgeOn)) return position;
    return ray.origin + (vector.base - ray.origin).dot(vector.normal) / across * ray.direction;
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
  std::vector<af::Vec3> positions_;  // of handles_, then of templateVertices_, then of vectors_
  // The evaluation whose template net is shown (null: none), and the
  // vertices of that net that are handles.
  std::shared_ptr<const patch::Evaluation> evaluation_;
  std::vector<std::size_t> templateVertices_;
  MarkerGroups templateMarkers_;
  // The evaluation whose control vectors are shown (null: none), and those
  // of them that are handles: {side, index in the side}.
  std::shared_ptr<const patch::Evaluation> vectorEvaluation_;
  std::vector<std::pair<int, std::size_t>> vectors_;
  bool freeCorners_ = false;
  MarkerGroups vectorMarkers_;
  std::optional<patch::Change> change_;
  bool otherMoves_ = false;  // something other than a control vector was moved since takeChange()
  MarkerGroups markers_;
};
