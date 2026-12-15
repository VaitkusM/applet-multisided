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
// constrained ribbons (patch::Evaluation::constraints), each drawn as an
// arrow from the boundary to the second control row in its side's colour.
// Their tips are the last group of handles; moving one changes the scalar
// functions of the side (patch::moveControlVector), which keeps it in the
// tangent plane.  TangentPlanesObject, below, shows those planes.
//
// The three are shown independently of each other and of the control
// structure of the model (`modelNets`); with all of them off the object
// draws nothing and has no handles.
//
// A side with a constrained ribbon is blended from that ribbon, not from the
// one in the model, and it is that ribbon's net the applet draws for it (the
// object "constrained ribbon nets").  The model's ribbon of such a side —
// the input — is drawn here only on request, fainter, and only then are its
// control points handles (setReplaced).
#pragma once

#include "look.hh"

#include <patch/evaluator.hh>

#include <af/view.hh>

#include <algorithm>
#include <array>
#include <cmath>
#include <map>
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
  // Whether the control structure of the model is shown at all (and can be
  // dragged).  The input ribbons (setReplaced) do not go by this or by
  // `innerRows`: they are shown whole or not at all.  Takes effect with the
  // next refresh().
  bool modelNets = true;

  // Re-read handles and control net from the model, as shown for `type`.
  // Call after anything but moveHandle() changed the model, the type,
  // `innerRows` or `modelNets`.
  void refresh(patch::PatchType type) {
    type_ = type;
    handles_ = patch::handles(model_, type);
    std::erase_if(handles_, [this](const patch::Handle& h) {
      if (replaced(h)) return !inputShown_;
      if (!modelNets) return true;
      // (Not the midpoint of a Midpoint patch, which is no point of a net.)
      return !innerRows && h.kind != patch::Handle::Midpoint && patch::layer(model_, h) > 0;
    });
    readModel();
  }

  // The sides (display groups of patch::Grouping::Ribbon) whose ribbon in
  // the model is not the one the patch is blended from, and whether these
  // input ribbons are shown: fainter, with their control points as handles.
  // Otherwise they are neither drawn nor handles.  Takes effect with the
  // next refresh(); returns whether that refresh is due.
  bool setReplaced(std::vector<int> ribbons, bool shown) {
    std::sort(ribbons.begin(), ribbons.end());
    if (ribbons == replaced_ && shown == inputShown_) return false;
    // (With no side replaced, showing or not is the same thing.)
    const bool due = ribbons != replaced_ || !ribbons.empty();
    replaced_ = std::move(ribbons);
    inputShown_ = shown;
    return due;
  }

  const std::vector<patch::Handle>& patchHandles() const { return handles_; }

  // The control net that `evaluation` (or null) was made from where that is
  // not the model's (patch::Evaluation::derivedNet), if it is to be `shown`:
  // drawn fainter than the control points it follows from, and no handles.
  // To be called after every evaluation.
  void setDerivedNet(const patch::Evaluation* evaluation, bool shown) {
    derivedMarkers_.clear();
    if (evaluation && evaluation->derivedNet && shown) {
      const patch::Evaluation::DerivedNet& net = *evaluation->derivedNet;
      for (std::size_t k = 0; k < net.points.size(); ++k) derivedMarkers_.addPoint(int(net.classes[k]), net.points[k]);
      for (const auto& edge : net.edges)
        derivedMarkers_.addSegment(int(patch::edgeClass(net.classes[std::size_t(edge[0])], net.classes[std::size_t(edge[1])])),
                                   net.points[std::size_t(edge[0])], net.points[std::size_t(edge[1])]);
    }
    touch();
  }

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
  // null, or `show` false).  To be called after every evaluation.
  // `pinnedEnds` (0, 1 or 2; see patch::moveControlVector) is how many
  // vectors at each end of an open side stay where they are: those are drawn,
  // but are no handles.
  // Returns whether the handles among the vectors are other ones than before.
  bool setControlVectors(std::shared_ptr<const patch::Evaluation> evaluation, bool show, int pinnedEnds) {
    const std::vector<std::pair<int, std::size_t>> before = std::move(vectors_);
    vectors_.clear();
    vectorMarkers_.clear();
    arrows_.clear();
    vectorEvaluation_ = show ? std::move(evaluation) : nullptr;
    pinnedEnds_ = pinnedEnds;
    if (vectorEvaluation_) {
      const auto& sides = vectorEvaluation_->constraints;
      for (std::size_t side = 0; side < sides.size(); ++side)
        for (std::size_t i = 0; i < sides[side].vectors.size(); ++i) {
          const patch::Evaluation::ControlVector& vector = sides[side].vectors[i];
          vectorMarkers_.addSegment(sides[side].ribbon, vector.base, vector.tip);
          arrows_.push_back({sides[side].ribbon, vector.base, vector.tip});
          if (vector.fromEnd < 0 || vector.fromEnd >= pinnedEnds) vectors_.emplace_back(int(side), i);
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
  // The number of handles of all three kinds, whether they are shown or not.
  std::size_t handleCount() const { return positions_.size(); }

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

  // A control vector is dragged within its tangent plane: along the
  // cross-derivative of the ribbon as given (which scales it: alpha) and
  // along the boundary (which shears it: beta).  Everything else along the
  // coordinate axes.
  std::vector<af::Vec3> handleAxes(std::size_t index) const override {
    if (const auto vector = controlVector(index)) {
      const patch::Evaluation::ControlVector& at =
          vectorEvaluation_->constraints[std::size_t(vector->first)].vectors[vector->second];
      std::vector<af::Vec3> axes;
      for (const af::Vec3& axis : {at.direction, at.tangent})
        if (axis.norm() > 0) axes.push_back(axis);
      return axes;
    }
    return af::Object::handleAxes(index);
  }

  void moveHandle(std::size_t index, const af::Vec3& position) override {
    patch::Change change;
    if (const auto vector = controlVector(index)) {
      const patch::Evaluation::ControlVector& at =
          vectorEvaluation_->constraints[std::size_t(vector->first)].vectors[vector->second];
      try {
        change = patch::moveControlVector(model_, *vectorEvaluation_, vector->first, vector->second,
                                          seenInPlane(at, position), pinnedEnds_);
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
      try {
        change = patch::move(model_, handles_[index], position);
      } catch (const af::Error&) {
        return;  // not a position (non-finite): the point stays
      }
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
    // The input ribbons of the sides that are blended from other ones.
    inputMarkers_.draw(context, 0.8f * style.netWidth, style.pointSize,
                       [&](int group) { return Look::faint(look_.color(grouping, group, style.pointColor)); });
    // A net made from the control points: by class, thinner and fainter than they.
    derivedMarkers_.draw(context, 0.6f * style.netWidth, 0.7f * style.pointSize, [&](int group) {
      return Look::faint(look_.color(patch::Grouping::Class, group, style.pointColor));
    });
    // The template net: by class; a point placed by hand stands out in white.
    templateMarkers_.draw(context, style.netWidth, style.pointSize, [&](int group) {
      return group == kPlacedGroup ? af::Vec3(1.0, 1.0, 1.0) : look_.color(patch::Grouping::Class, group, style.pointColor);
    });
    // The control vectors, in the colours of their sides: arrows, lighter
    // and stronger than the control nets they lie among.
    const auto vectorColor = [&](int group) {
      return Look::light(look_.color(patch::Grouping::Ribbon, group, style.pointColor));
    };
    vectorMarkers_.draw(context, 1.25f * style.netWidth, 0.0f, vectorColor);
    drawArrowheads(context, vectorColor);
  }

private:
  // Sort the control points and the edges of the control net into their
  // display groups.
  void readModel() {
    markers_.clear();
    inputMarkers_.clear();
    for (const patch::Handle& handle : handles_)
      (replaced(handle) ? inputMarkers_ : markers_)
          .addPoint(patch::group(model_, type_, handle), patch::position(model_, handle));
    const std::vector<af::Vec3> net = patch::controlNet(model_, type_);
    const std::vector<int> groups = patch::controlNetGroups(model_, type_);
    const std::vector<int> rows = patch::controlNetRows(model_, type_);
    const bool bySide = patch::grouping(type_) == patch::Grouping::Ribbon;
    for (std::size_t i = 0; i < groups.size(); ++i) {
      const bool input = bySide && std::binary_search(replaced_.begin(), replaced_.end(), groups[i]);
      if (input ? !inputShown_ : !modelNets || (!innerRows && rows[i] != 0)) continue;
      (input ? inputMarkers_ : markers_).addSegment(groups[i], net[2 * i], net[2 * i + 1]);
    }
    readPositions();
  }

  // Whether `handle` is a control point of sides whose ribbons are replaced
  // only: a point shared with another side — a corner — belongs to the net
  // of that one as well, which is on screen.
  bool replaced(const patch::Handle& handle) const {
    if (replaced_.empty() || patch::grouping(type_) != patch::Grouping::Ribbon) return false;
    const std::vector<int> sides = patch::sidesOf(model_, handle);
    return !sides.empty() && std::all_of(sides.begin(), sides.end(), [this](int side) {
      return std::binary_search(replaced_.begin(), replaced_.end(), side);
    });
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

  // The heads of the control vectors: slim cones with their apex at the tips,
  // of a size in pixels that goes with the control points (so they are built
  // for the view at hand), but never more than a quarter of their vector —
  // short vectors, which come in crowds, get small heads.
  template <class ColorOf>
  void drawArrowheads(const af::DrawContext& context, ColorOf&& colorOf) {
    constexpr int kSegments = 14;
    constexpr double kLength = 2.4, kRadius = 0.65;  // in control-point sizes
    constexpr double kPi = 3.14159265358979323846;
    std::map<int, af::TriMesh> heads;  // by colour group
    for (const Arrow& arrow : arrows_) {
      const af::Vec3 along = arrow.tip - arrow.base;
      const double extent = along.norm();
      if (!(extent > 0)) continue;
      const af::Vec3 axis = along / extent;
      const double pixel = context.view.worldPerPixel(arrow.tip) * context.style.pointSize;
      const double length = std::min(kLength * pixel, 0.25 * extent), radius = length * kRadius / kLength;
      // Any two directions across the axis.
      const af::Vec3 u = axis.unitOrthogonal(), v = axis.cross(u);
      af::TriMesh& mesh = heads[arrow.group];
      const af::Vec3 centre = arrow.tip - length * axis;
      // The mantle and the base have vertices of their own (and the mantle
      // an apex per face), so that neither is shaded with the other's normals.
      const auto first = af::Index(mesh.points.size());
      const af::Index n = kSegments;
      for (int part = 0; part < 2; ++part)
        for (int i = 0; i < kSegments; ++i) {
          const double angle = 2 * kPi * i / kSegments;
          mesh.points.push_back(centre + radius * (std::cos(angle) * u + std::sin(angle) * v));
        }
      for (int i = 0; i < kSegments; ++i) mesh.points.push_back(arrow.tip);
      mesh.points.push_back(centre);
      for (af::Index i = 0; i < n; ++i) {
        const af::Index next = (i + 1) % n;
        mesh.triangles.push_back({first + 2 * n + i, first + i, first + next});      // the mantle
        mesh.triangles.push_back({first + 3 * n, first + n + next, first + n + i});  // the base
      }
    }
    af::Style plain;  // solid, in the colour of the side
    plain.surfaceOpacity = context.style.markerOpacity;
    headBuffers_.resize(heads.size());
    std::size_t next = 0;
    for (const auto& [group, mesh] : heads) {
      af::MeshBuffers& buffers = headBuffers_[next++];
      buffers.set(mesh, af::vertexNormals(mesh));
      plain.color = colorOf(group);
      context.renderer.drawMesh(buffers, plain);
    }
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
  std::vector<int> replaced_;  // sorted; see setReplaced()
  bool inputShown_ = false;
  MarkerGroups inputMarkers_;  // the nets and points of the replaced sides, if shown
  MarkerGroups derivedMarkers_;  // see setDerivedNet()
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
  int pinnedEnds_ = 1;
  MarkerGroups vectorMarkers_;  // the shafts
  struct Arrow {
    int group;  // the side's colour
    af::Vec3 base, tip;
  };
  std::vector<Arrow> arrows_;  // all vectors, handles or not
  std::vector<af::MeshBuffers> headBuffers_;
  std::optional<patch::Change> change_;
  bool otherMoves_ = false;  // something other than a control vector was moved since takeChange()
  MarkerGroups markers_;
};

// The tangent planes that the control vectors of constrained ribbons are
// confined to: around every vector a narrow translucent piece of the plane of
// its direction blend there, in the side's colour; a large, denser one for
// the selected vector, which keeps its size and place while the vector stays
// selected — the vector moves over it, and beyond its edges if it gets long.  Translucent, so it belongs at the end of its scene.
class TangentPlanesObject : public af::Object {
public:
  // `look` must outlive the object.
  explicit TangentPlanesObject(const Look& look) : af::Object("tangent planes"), look_(look) {}

  double opacity = 0.22;  // of the pieces; the selected one has twice that

  // The planes of the control vectors of `evaluation` (null: none);
  // `selected`: the vector {side, index in the side} to emphasize, if any.
  void set(const patch::Evaluation* evaluation, const std::optional<std::pair<int, std::size_t>>& selected) {
    pieces_.clear();
    emphasized_ = {};
    hasEmphasized_ = false;
    if (!evaluation || !selected) frozen_.reset();
    if (evaluation) {
      const auto& sides = evaluation->constraints;
      for (std::size_t side = 0; side < sides.size(); ++side)
        for (std::size_t i = 0; i < sides[side].vectors.size(); ++i) {
          const patch::Evaluation::ControlVector& vector = sides[side].vectors[i];
          const af::Vec3 along = vector.tip - vector.base;
          const double extent = along.norm();
          // (No plane where the ribbon has none, or for a vector without direction.)
          if (!(extent > 0) || !(vector.normal.norm() > 0)) continue;
          const bool emphasize = selected && selected->first == int(side) && selected->second == i;
          af::Vec3 from, to, half;
          if (emphasize) {
            // A parallelogram with room to move in, its edges along the two
            // directions the vector is dragged in (handleAxes(): the given
            // cross-derivative and the boundary), which do not change with
            // the vector; sized by the vector as it was when it got selected.
            if (!frozen_ || frozen_->first != *selected) frozen_ = {*selected, extent};
            const double size = frozen_->second;
            // (Where the ribbon lacks one of the directions: any in the plane.)
            af::Vec3 across = vector.tangent, inward = vector.direction;
            if (!(across.norm() > 0)) across = vector.normal.unitOrthogonal();
            if (!(inward.norm() > 0)) inward = vector.normal.cross(across);
            from = vector.base - 0.3 * size * inward;
            to = vector.base + 1.6 * size * inward;
            half = 0.9 * size * across;
          } else {
            // A narrow strip from the boundary to a little beyond the tip.
            const af::Vec3 u = along / extent;
            from = vector.base;
            to = vector.tip + 0.12 * extent * u;
            half = 0.16 * extent * vector.normal.cross(u);
          }
          af::TriMesh& mesh = emphasize ? emphasized_ : pieces_[sides[side].ribbon];
          if (emphasize) {
            hasEmphasized_ = true;
            emphasizedGroup_ = sides[side].ribbon;
          }
          const auto first = af::Index(mesh.points.size());
          mesh.points.insert(mesh.points.end(), {from - half, to - half, to + half, from + half});
          mesh.triangles.push_back({first, first + 1, first + 2});
          mesh.triangles.push_back({first, first + 2, first + 3});
        }
    }
    dirty_ = true;
    touch();
  }

  af::Box3 bounds() const override {
    af::Box3 box = emphasized_.bounds();
    for (const auto& [group, mesh] : pieces_) box.extend(mesh.bounds());
    return box;
  }

  void draw(const af::DrawContext& context) override {
    if (dirty_) {
      buffers_.clear();
      buffers_.resize(pieces_.size() + 1);
      std::size_t next = 0;
      for (const auto& [group, mesh] : pieces_) buffers_[next++].set(mesh, af::vertexNormals(mesh));
      if (hasEmphasized_) buffers_.back().set(emphasized_, af::vertexNormals(emphasized_));
      dirty_ = false;
    }
    af::Style style;  // plain, in the side's colour
    std::size_t next = 0;
    for (const auto& [group, mesh] : pieces_) {
      style.color = Look::light(look_.color(patch::Grouping::Ribbon, group, style.color));
      style.surfaceOpacity = opacity * context.style.surfaceOpacity;
      context.renderer.drawMesh(buffers_[next++], style);
    }
    if (hasEmphasized_) {
      style.color = Look::light(look_.color(patch::Grouping::Ribbon, emphasizedGroup_, style.color));
      style.surfaceOpacity = std::min(2.0 * opacity, 1.0) * context.style.surfaceOpacity;
      context.renderer.drawMesh(buffers_.back(), style);
    }
  }

private:
  const Look& look_;
  std::map<int, af::TriMesh> pieces_;  // by colour group (the side)
  af::TriMesh emphasized_;             // the piece of the selected vector
  // That vector {side, index} and its length when it was selected.
  std::optional<std::pair<std::pair<int, std::size_t>, double>> frozen_;
  bool hasEmphasized_ = false;
  int emphasizedGroup_ = 0;
  std::vector<af::MeshBuffers> buffers_;  // of pieces_, then of emphasized_
  bool dirty_ = true;
};
