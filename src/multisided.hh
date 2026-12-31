// Multisided — the applet: one ribbon-based multi-sided surface patch, viewed,
// edited and inspected.
//
// The patch itself (file formats, control-point editing, evaluation through
// the transfinite and libcdgbs libraries) lives in patchcore/; rendering,
// picking and the standard display modes come from applet-framework.  This
// class is the glue: it keeps a patch::PatchModel, re-evaluates it when the
// user changes something, and shows the result twice — the surface in the
// main view and its parametric domain in a second view — with the iso-lines
// of its local parameters and blend functions drawn on both.
//
// Its member functions are defined here as far as they are that glue: the
// state, loading, evaluating and editing.  The rest is in
//   display.cc    from an evaluation to the two scenes; picking a point
//   interface.cc  the menu bar, the sidebar with its tabs, the windows
//   commands.cc   the script commands
#pragma once

#include <af/af.hh>

#include <patch/evaluator.hh>

#include "controls.hh"
#include "examine.hh"
#include "inspect.hh"
#include "messages.hh"
#include "names.hh"

#include <algorithm>
#include <array>
#include <cfloat>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <optional>
#include <string>
#include <tuple>
#include <utility>

namespace ms {

class Multisided : public af::App {
public:
  Multisided() : af::App({.title = "Multi-sided patches"}) {}

private:
  // --- The patch -----------------------------------------------------------------------

  std::string fileName_;
  // How files of ribbons are read (patch::mergeSmoothCorners), the file of
  // the patch as it was read — to read it again the other way — and how
  // many sides the merging took away.
  bool mergeSmoothCorners_ = true;
  // The angle, in degrees, below which a corner is smooth, and its slider's
  // value while that is being dragged (the file is read again on release).
  double mergeAngle_ = patch::kMergeAngleDefault;
  std::optional<double> mergeAngleEdit_;
  // How smooth the joints of merged sides are made: 0, 1 or 2 for C0, C1 or C2.
  int mergeContinuity_ = 1;
  std::optional<af::File> lastFile_;
  bool lastSample_ = false;
  int mergedCorners_ = 0;
  // How the ribbons of the file are changed at the corners when it is read
  // (patch::compatibleCorners), and what that found.
  bool compatibleTwists_ = false, compatibleDerivatives_ = false;
  patch::CornerReport corners_;
  bool hasPatch_ = false;  // false: nothing, or a plain mesh / Bezier surface is shown
  patch::PatchModel model_;
  patch::Settings settings_;
  patch::Evaluator evaluator_;
  std::shared_ptr<const patch::Evaluation> evaluation_;
  patch::Settings shown_;  // the settings evaluation_ was made with
  std::string error_;      // why the last evaluation failed

  // A drag showed a quick approximation; evaluate properly when it ends.
  bool refineAfterDrag_ = false;
  // The model as it was last evaluated outside a drag: a drag that ends where the patch
  // cannot be evaluated goes back to it.
  std::optional<patch::PatchModel> goodModel_;
  // An edit outside a drag could not be evaluated: update() undoes it (see edited()).
  bool undoPending_ = false;
  // An interior evaluation failed and the model has not been evaluated since (see afterFailedInterior()).
  bool staleBackend_ = false;
  // The inner rows of the sides were generated from the boundary curves
  // (see setSettings); they are generated anew whenever the curved-domain
  // type is chosen again, so that they follow edits of the curves.
  bool generatedRibbons_ = false;

  // --- What is shown -------------------------------------------------------------------

  Look look_;  // colours and sizes

  // On the surface, in the main view.
  std::shared_ptr<af::MeshObject> surface_;
  std::shared_ptr<GroupedLinesObject> curves_;  // the boundary curve of every side
  std::shared_ptr<GroupedLinesObject> surfaceTemplate_, surfaceIso_;
  // What is drawn with the template (see overlays3d_, overlays2d_): the base
  // template, the template of the previous depth, the medial axis.
  std::array<std::shared_ptr<GroupedLinesObject>, 3> surfaceOverlays_, domainOverlays_;
  // The template with its vertices at the blend maxima: drawn like the template.
  std::shared_ptr<GroupedLinesObject> surfaceMaxima_, domainMaxima_;
  // ... and with its vertices where the control net of the domain has them.
  std::shared_ptr<GroupedLinesObject> surfaceFitted_, domainFitted_;
  std::shared_ptr<GroupedLinesObject> surfaceNodes_, domainNodes_;  // ... and at the nodes of their basis functions
  std::shared_ptr<ControlsObject> controls_;
  std::shared_ptr<RibbonsObject> ribbons_;
  std::shared_ptr<TangentPlanesObject> planes_;  // of the control vectors
  std::shared_ptr<GroupedLinesObject> constrainedNets_;  // control nets of the constrained ribbons

  // The parametric domain, in its own scene and view.
  bool showDomain_ = true;
  bool fitDomain_ = true;
  af::Scene domainScene_;
  af::View domainView_;
  af::Style domainStyle_;
  std::shared_ptr<af::MeshObject> domainMesh_;
  std::shared_ptr<GroupedLinesObject> outline_, domainTemplate_, domainIso_;
  // Beyond the domain (implicit parameters): the sectors of the selected side's distance
  // with the lines between them, and the iso-lines of the distances carried on.
  std::shared_ptr<RegionsObject> sectors_;
  std::shared_ptr<GroupedLinesObject> separators_, innerSeparators_, outsideIso_;
  std::shared_ptr<af::LinesObject> sideMark_;

  // What the "Show" section switches.
  bool showRibbonNets_ = true;       // the inner rows of the control nets
  // The control points and nets of the patch are shown (those of the model
  // and of its constrained ribbons); the other nets have switches of their own.
  bool showModelNets_ = true;
  bool showRibbonSurfaces_ = false;
  double ribbonLength_ = 1.0;        // of the ribbon surfaces; see Evaluation::ribbonSurfaces()
  bool showCurves_ = true;           // boundary curves
  // The surface is transparent (T), with the opacity it has while it is.
  // What counts is style.surfaceOpacity, which scripts set as well:
  // applyTransparency() keeps the three in step.
  bool transparent_ = false;
  double opacity_ = 0.5;
  double appliedOpacity_ = 1.0;  // style.surfaceOpacity as set from the two
  void applyTransparency() {
    if (style.surfaceOpacity != appliedOpacity_) {  // set from outside (style.set)
      transparent_ = style.surfaceOpacity < 1.0;
      if (transparent_) opacity_ = style.surfaceOpacity;
    }
    style.surfaceOpacity = appliedOpacity_ = transparent_ ? opacity_ : 1.0;
  }
  bool showSurfaceTemplate_ = false, showDomainTemplate_ = false;
  int templateDepth_ = 4;
  // A patch with a template shows the one it is built on, not templateDepth_.
  bool templateOfPatch_ = true;
  // What is drawn under the template, fainter, to compare it with.
  patch::Settings::TemplateOverlays overlays3d_, overlays2d_;  // on the surface, in the domain
  bool showDomainMesh_ = false;      // the triangles of the domain, as wireframe
  // The simplified domain edited by hand ("Edit" in the Domain window): its lines, parabolas,
  // circles and ellipses have handles there, which Shift-drag moves (Settings::simpleDomainShape).
  bool editDomain_ = false;
  struct DomainHandle {
    // (Radius, OtherRadius: the ends of the two axes of a hole.)
    enum class Kind { Corner, Middle, Center, Radius, OtherRadius } kind = Kind::Corner;
    std::size_t index = 0;           // the side that begins at the corner; the side; the hole
    af::Vec2 at = af::Vec2::Zero();  // in the domain
    bool straight = false;           // Middle: of a side that is a straight line
  };
  std::optional<std::pair<DomainHandle::Kind, std::size_t>> draggedDomainHandle_;
  // A drag of one of them moved it (the patch on screen is a coarse one), and the curves as
  // they were set before the drag: where it goes back to if its end cannot be evaluated in full.
  bool domainDragMoved_ = false;
  std::optional<patch::Settings::SimpleDomainShape> domainShapeBeforeDrag_;
  bool showDomainIso_ = true;        // the iso-lines in the domain
  bool showSurfaceIso_ = true;       // the iso-lines on the surface
  bool showSectors_ = false;         // the sectors of the selected side's distance, in the Domain window
  bool showOutsideIso_ = false;      // the iso-lines of the distances out of the domain too
  double outsideMargin_ = 0.5;       // how far around the domain both reach, in its larger extent
  static constexpr double kMinOutsideMargin = 0.05, kMaxOutsideMargin = 4.0;
  std::array<bool, patch::Evaluation::kDistanceZones> zonesShown_{};  // the sectors there are in that region
  int separatorsShown_ = 0;          // lines between them (and within them) that cross the region
  int outsideSegments_ = 0;          // segments of iso-lines drawn out of the domain

  // The inspector: which fields are drawn as iso-lines.
  Inspector inspector_;
  bool lifted_ = false;                          // the domain is a height field right now
  std::array<int, kFieldTypes> isoSegments_{};   // segments drawn per field type
  std::optional<std::pair<double, double>> deficiencyRange_;  // min and max of the shown weight deficiency
  std::string inspectNote_;                      // what could not be shown, and why
  // The map of distortion that the surface and the domain have as a scalar
  // field (names.hh: kDistortionNames): what it was made of, so that it is
  // made anew only when that has changed.
  struct DistortionField {
    const patch::Evaluation* evaluation;
    std::string field;
    int side;  // of the selected side: its running number; -1 for a map of the patch
    bool operator==(const DistortionField&) const = default;
  };
  std::optional<DistortionField> distortionField_;
  std::string distortionProblem_;                // why there is none, if it was asked for
  // Text of the level lists as edited (Inspector::Levels::list holds the same).
  std::array<std::array<char, 128>, 6> levelText_{};
  // The control point whose blend is shown, to notice when the selection changes.
  std::optional<patch::Handle> lastControlPoint_;

  // "Pick & Examine": the values at a point of the patch picked with a click.
  bool examine_ = false;                // the mode: clicks pick, the window is shown
  bool snapPick_ = false;               // examine the nearest mesh vertex instead of the point itself
  std::optional<af::MeshPoint> pick_;   // the picked point, as picked
  af::Vec2 pickDomain_ = af::Vec2::Zero();  // where it is in the domain, to find it again in another mesh
  std::pair<bool, int> pickKind_{};     // domainKind() of the patch it was picked in
  std::optional<Examined> examined_;    // what is shown for it
  std::shared_ptr<af::PointsObject> surfaceMark_, domainMark_;  // the point in the two views
  enum class PickTarget { None, Surface, Domain };
  PickTarget pressed_ = PickTarget::None;  // where the left button went down, for a click to pick
  bool domainHovered_ = false;             // the pointer is over the domain view, this frame

  // Constrained ribbons (see patch::PatchModel::constraints).
  bool showVectors_ = false;      // the control vectors are drawn and can be dragged
  // How many of them stay put at each end of an open side (0, 1 or 2; see
  // patch::moveControlVector), for the edits and for the initial placement.
  int pinnedEnds_ = 1, placePinnedEnds_ = 0;
  bool showPlanes_ = true;        // with them, the tangent planes they are confined to
  // The ribbons of the model whose side is blended from another one — a
  // constrained ribbon, which is what is drawn for such a side — are shown
  // too, fainter, and can be edited.
  bool showInputRibbons_ = false;
  bool showDerivedNet_ = true;  // the S-patch net of a biharmonic S-patch
  bool showTemplateNet_ = true;  // the control net of a patch with a template
  // The control vector whose plane is emphasized, to notice when the selection changes.
  std::optional<std::pair<int, std::size_t>> lastControlVector_;
  bool placeAlphaOnly_ = false;   // the initial placement sets alpha only
  double constantAlpha_ = 1.0, constantBeta_ = 0.0;  // of the two sliders that set all sides
  std::string placementNote_;     // what the last initial placement did
  bool placementNoteDone_ = false;  // that note is out of date: see ribbonsTab()
  // The constraints of the last successful evaluation, to go back to if an
  // edit of them cannot be evaluated.
  std::vector<patch::Scalars> goodConstraints_;
  std::uint64_t goodStructure_ = 0;

  bool showHelp_ = false;
  bool showAbout_ = false;

  MessageLog messages_;  // behind the "Messages" window
  af::RecentFiles recent_;   // behind File > Recent

  // Tell the user something: for a few seconds in the main view, and for
  // good in the list of messages.
  void say(const std::string& message) {
    status(message);
    messages_.add(message);
  }

  // Over libcdgbs's curved domain: the curved-domain GBS patch and the two
  // patches with a template.
  bool isCurvedDomain() const { return patch::overCurvedDomain(settings_.type); }
  bool hasTemplateNet() const { return patch::hasTemplateNet(settings_.type); }

  // --- The simplified domain edited by hand ------------------------------------------------

  // Whether the patch on screen has a simplified domain whose curves can be set by hand.
  void domainEditing();  // (interface.cc: the handles in the Domain window)
  bool domainEditable() const {
    return hasPatch_ && evaluation_ && isCurvedDomain() && evaluation_->simpleDomain && evaluation_->simpleDomain->applied;
  }
  // The curves of the simplified domain on screen as a setting: fitted or set by hand, as
  // they are in use -- a parabola that bulges out may have been pulled towards its chord
  // (Evaluation::SimpleDomain::repairs).  What an edit starts from.  (domainEditable().)
  patch::Settings::SimpleDomainShape domainShape() const {
    patch::Settings::SimpleDomainShape shape;
    for (const auto& side : evaluation_->simpleDomain->sides) shape.sides.push_back({side.parabola, side.points});
    shape.holes = domainHoles();
    return shape;
  }
  // The holes of that: as they were set by hand, if they were -- an ellipse then keeps the
  // axis that `radius` is of, which need not be its major one, so that a handle that is
  // dragged past the length of the other axis stays the handle of its own --, else the
  // fitted ones.
  std::vector<patch::Settings::SimpleDomainShape::Hole> domainHoles() const {
    const auto& fitted = evaluation_->simpleDomain->holes;
    if (shown_.simpleDomainShape && shown_.simpleDomainShape->holes.size() == fitted.size()) return shown_.simpleDomainShape->holes;
    std::vector<patch::Settings::SimpleDomainShape::Hole> holes;
    for (const auto& hole : fitted)
      holes.push_back({hole.center, hole.ellipse ? hole.major : hole.radius, hole.ellipse ? hole.minor : 0.0, hole.ellipse ? hole.axisAngle : 0.0});
    return holes;
  }
  // (Axes of a hole that the hand left this near each other, as a fraction of the longer: a circle.)
  static constexpr double kRoundHole = 0.02;
  // (A hole set as a circle: no other radius, or the same one.)
  static bool isCircle(const patch::Settings::SimpleDomainShape::Hole& hole) { return !(hole.otherRadius > 0) || hole.otherRadius == hole.radius; }
  // The handles of those curves: per side of the perimeter the corner it begins at and its
  // middle control point (of a straight side: the middle of the side), per hole the centre
  // and the ends of its two axes (of a circle: the points to its right and above it).
  std::vector<DomainHandle> domainHandles() const {
    std::vector<DomainHandle> handles;
    if (!domainEditable()) return handles;
    const patch::Settings::SimpleDomainShape shape = domainShape();
    for (std::size_t i = 0; i < shape.sides.size(); ++i) {
      const auto& side = shape.sides[i];
      handles.push_back({DomainHandle::Kind::Corner, i, side.points[0], false});
      handles.push_back({DomainHandle::Kind::Middle, i, side.parabola ? side.points[1] : af::Vec2((side.points[0] + side.points[2]) / 2),
                         !side.parabola});
    }
    for (std::size_t k = 0; k < shape.holes.size(); ++k) {
      handles.push_back({DomainHandle::Kind::Center, k, shape.holes[k].center, false});
      const auto& hole = shape.holes[k];
      const bool circle = isCircle(hole);
      const double angle = circle ? 0.0 : hole.axisAngle, other = circle ? hole.radius : hole.otherRadius;
      const af::Vec2 axis(std::cos(angle), std::sin(angle));
      handles.push_back({DomainHandle::Kind::Radius, k, af::Vec2(hole.center + hole.radius * axis), false});
      handles.push_back({DomainHandle::Kind::OtherRadius, k, af::Vec2(hole.center + other * af::Vec2(-axis.y(), axis.x())), false});
    }
    return handles;
  }
  // Move one of them to `to` and evaluate the patch (`quick`: coarsely, as a step of a drag).
  // A corner takes the ends of its two sides along.  The middle point of a side makes it a
  // parabola -- on the far side of the chord from the domain a reversed one -- and the
  // straight line where it is on the chord.  The first handle of the radius of a circle sets
  // its radius; the second one makes the hole an ellipse, with that semi-axis towards the
  // handle.  The two of an ellipse each set the length of their axis, and turn the ellipse;
  // axes left nearly equal when the drag ends make the circle again (finishDomainDrag()).
  // False, with the domain as it was and the reason in error_, if the curves would not bound
  // a domain.
  bool moveDomainHandle(DomainHandle::Kind kind, std::size_t index, const af::Vec2& to, bool quick) {
    if (!domainEditable() || !to.allFinite()) return false;
    patch::Settings::SimpleDomainShape shape = domainShape();
    const std::size_t n = shape.sides.size();
    const auto straighten = [&](std::size_t side) {
      auto& s = shape.sides[side];
      if (!s.parabola) s.points[1] = (s.points[0] + s.points[2]) / 2;
    };
    switch (kind) {
      case DomainHandle::Kind::Corner: {
        if (index >= n) return false;
        const std::size_t before = (index + n - 1) % n;
        shape.sides[index].points[0] = to;
        shape.sides[before].points[2] = to;
        straighten(index);
        straighten(before);
        break;
      }
      case DomainHandle::Kind::Middle: {
        if (index >= n) return false;
        auto& side = shape.sides[index];
        const af::Vec2 chord = side.points[2] - side.points[0];
        const double length = chord.norm();
        if (!(length > 0)) return false;
        const af::Vec2 normal(-chord.y() / length, chord.x() / length);
        // (Within a hundredth of the chord of it, either way: the line -- what the hand can
        // do to put the point back on the chord, and the threshold below which a fitted side
        // that curves out is a line too.)
        side.parabola = std::abs((to - side.points[0]).dot(normal)) > 1e-2 * length;
        side.points[1] = to;
        straighten(index);
        break;
      }
      case DomainHandle::Kind::Center:
        if (index >= shape.holes.size()) return false;
        shape.holes[index].center = to;
        break;
      case DomainHandle::Kind::Radius: {
        if (index >= shape.holes.size()) return false;
        auto& hole = shape.holes[index];
        const af::Vec2 arm = to - hole.center;
        const double radius = arm.norm();
        if (!(radius > 0)) return false;
        if (isCircle(hole)) {
          // (A circle stays one, whatever it was given as.)
          hole.otherRadius = 0.0;
          hole.axisAngle = 0.0;
        } else {
          hole.axisAngle = std::atan2(arm.y(), arm.x());
        }
        hole.radius = radius;
        break;
      }
      case DomainHandle::Kind::OtherRadius: {
        if (index >= shape.holes.size()) return false;
        auto& hole = shape.holes[index];
        const af::Vec2 arm = to - hole.center;
        const double radius = arm.norm();
        if (!(radius > 0)) return false;
        // (The axis of `radius` is a quarter turn before this one.)
        hole.axisAngle = std::atan2(-arm.x(), arm.y());
        hole.otherRadius = radius;
        break;
      }
    }
    settings_.simpleDomainShape = std::move(shape);
    return evaluate(patch::Change::Everything, quick);
  }
  // A drag of a handle has ended (or cannot go on): the patch, shown coarsely while it lasted,
  // is evaluated in full.  Should that fail where the coarse steps did not -- the curves are
  // checked on the samples of the boundary, of which there are more now --, the curves go back
  // to what they were before the drag.
  void finishDomainDrag() {
    draggedDomainHandle_.reset();
    if (!std::exchange(domainDragMoved_, false)) return;
    // A hole whose two axes were left within a fiftieth of each other -- or within a pixel
    // of the Domain window, where that is more -- is the circle (of their mean): how the
    // hand makes a circle of an ellipse again, as it puts the middle point of a side back on
    // its chord. (When the drag ends, not during it: an axis can be drawn past the length of
    // the other.)
    if (settings_.simpleDomainShape) {
      const double pixels = (domainView_.project({1.0, 0.0, 0.0}) - domainView_.project({0.0, 0.0, 0.0})).head<2>().norm();
      const double reach = pixels > 0 && std::isfinite(pixels) ? 1.0 / pixels : 0.0;
      for (auto& hole : settings_.simpleDomainShape->holes)
        if (!isCircle(hole) &&
            std::abs(hole.radius - hole.otherRadius) <= std::max(kRoundHole * std::max(hole.radius, hole.otherRadius), reach)) {
          hole.radius = (hole.radius + hole.otherRadius) / 2;
          hole.otherRadius = 0.0;
          hole.axisAngle = 0.0;
        }
    }
    if (evaluate(patch::Change::Everything)) return;
    const std::string why = error_;
    settings_.simpleDomainShape = domainShapeBeforeDrag_;
    if (evaluate(patch::Change::Everything)) say("The edit of the domain was undone: " + why);
  }
  // Back to the fitted curves.
  bool resetDomainShape() {
    if (!settings_.simpleDomainShape) return true;
    patch::Settings next = settings_;
    next.simpleDomainShape.reset();
    return setSettings(next);
  }

  // The colour that marks the selected side in the domain: its own colour, a
  // little deeper, so that the wide mark reads as that side on the white
  // domain; the common colour where the sides have none of their own.
  af::Vec3 selectedSideColor() const {
    if (patch::grouping(shown_.type) != patch::Grouping::Ribbon) return kSideColor;
    return 0.85 * look_.color(patch::Grouping::Ribbon, inspector_.side, kSideColor);
  }

  // The control vector selected for editing, if one is: {side, index in the side}.
  std::optional<std::pair<int, std::size_t>> selectedControlVector() const {
    if (!controls_ || editor.selectedObject() != controls_) return std::nullopt;
    return controls_->controlVector(editor.selectedHandle());
  }

  // The control point selected for editing, if one is.
  std::optional<patch::Handle> selectedControlPoint() const {
    if (!controls_ || editor.selectedObject() != controls_) return std::nullopt;
    const auto& handles = controls_->patchHandles();
    if (editor.selectedHandle() >= handles.size()) return std::nullopt;
    return handles[editor.selectedHandle()];
  }

  // --- Loading ---------------------------------------------------------------------------

  // Show a file.  Throws af::Error, changing nothing, if it cannot be shown.
  // `sample`: it is the bundled sample of that name; `remember`: it goes to
  // the top of the recent files.
  void load(const af::File& file, bool sample = false, bool remember = true) {
    const std::string format = af::formatOf(file.name);
    try {
      if (format == "json") {
        // A configuration (File > Save configuration): applied to what is shown, in place of nothing.
        applyConfigFile(file);
        return;
      }
      if (patch::isPatchFormat(format)) {
        patch::PatchModel model = patch::load(file.data, format);
        // Smooth corners are merged here, once: all that follows has the
        // merged sides and knows nothing of the ones in the file.
        std::string note;
        const int merged = mergeSmoothCorners_ ? patch::mergeSmoothCorners(model, &note, mergeAngle_, mergeContinuity_) : 0;
        // ... and the ribbons made to agree at the corners, if that is asked for.
        const patch::CornerReport corners = patch::compatibleCorners(model, compatibleTwists_, compatibleDerivatives_);
        showPatch(std::move(model), file.name);
        mergedCorners_ = merged;
        corners_ = corners;
        lastFile_ = file;
        lastSample_ = sample;
        if (!note.empty()) say(note);
      } else if (format == "bzr") {
        showObject(std::make_shared<af::SurfaceObject>(file.name, af::readBZR(file.data)), file.name);
      } else if (af::isMeshFormat(format)) {
        showObject(std::make_shared<af::MeshObject>(file.name, af::readMesh(file.data, format)), file.name);
      } else {
        throw af::Error("unsupported file type");
      }
    } catch (const std::exception& e) {
      throw af::Error("Could not open " + file.name + ": " + e.what());
    }
    if (remember) recent_.add(file, sample);
  }

  // Read the file of the patch again with smooth corners merged or not, those
  // being the corners that turn by less than `angle` degrees and the merged
  // sides C1 or C0 there, and show it with the settings it had as far as they still apply (those per
  // side start afresh: the sides are others).  What was edited since the file
  // was opened is lost.  False, with the patch and the choice as they were,
  // if the file cannot be shown that way (error_ says why; `tell`: also said).
  // (Nothing is read if nothing would change: the angle and the continuity
  // alone, without merging, are only kept.)
  bool setMergeSmoothCorners(bool merge, double angle, int continuity, bool tell) {
    continuity = std::clamp(continuity, 0, 2);
    if (!lastFile_ || !hasPatch_) return false;
    angle = std::clamp(angle, 0.0, patch::kMaxMergeAngle);
    if (merge == mergeSmoothCorners_ && ((angle == mergeAngle_ && continuity == mergeContinuity_) || !merge)) {
      mergeAngle_ = angle;
      mergeContinuity_ = continuity;
      return true;
    }
    const bool mergeBefore = mergeSmoothCorners_;
    const int continuityBefore = mergeContinuity_;
    const double angleBefore = mergeAngle_;
    const af::File file = *lastFile_;
    const bool sample = lastSample_;
    patch::Settings wanted = settings_;
    wanted.deformPerSide = false;
    wanted.deformValues.clear();
    if (wanted.hWidths == patch::HWidths::Manual) wanted.hWidths = patch::HWidths::Automatic;
    wanted.hWidthValues.clear();
    wanted.simpleDomainShape.reset();  // (curves set by hand for the sides there were)
    mergeSmoothCorners_ = merge;
    mergeAngle_ = angle;
    mergeContinuity_ = continuity;
    try {
      load(file, sample, false);
    } catch (const af::Error& e) {
      mergeSmoothCorners_ = mergeBefore;
      mergeAngle_ = angleBefore;
      mergeContinuity_ = continuityBefore;
      error_ = e.what();
      if (tell) say(error_);
      return false;
    }
    // (The type may not be there for the sides as read now: then the patch
    // stays as a fresh file is shown.)
    // (A curve loop shown with generated ribbons is among them: its ribbons are generated again.)
    const auto offered = offeredTypes();
    if (std::find(offered.begin(), offered.end(), wanted.type) != offered.end()) setSettings(wanted);
    return true;
  }

  // Read the file of the patch again with the ribbons made to agree at the
  // corners in their cross-derivatives and in their twists,
  // or not; as setMergeSmoothCorners().
  bool setCompatibleCorners(bool twists, bool derivatives, bool tell) {
    if (!lastFile_ || !hasPatch_) return false;
    if (twists == compatibleTwists_ && derivatives == compatibleDerivatives_) return true;
    const bool twistsBefore = compatibleTwists_, derivativesBefore = compatibleDerivatives_;
    const af::File file = *lastFile_;
    const bool sample = lastSample_;
    const patch::Settings wanted = settings_;  // (the sides are the same sides: the settings per side apply)
    compatibleTwists_ = twists;
    compatibleDerivatives_ = derivatives;
    try {
      load(file, sample, false);
    } catch (const af::Error& e) {
      compatibleTwists_ = twistsBefore;
      compatibleDerivatives_ = derivativesBefore;
      error_ = e.what();
      if (tell) say(error_);
      return false;
    }
    // (A curve loop shown with generated ribbons is among them: its ribbons are generated again.)
    const auto offered = offeredTypes();
    if (std::find(offered.begin(), offered.end(), wanted.type) != offered.end()) setSettings(wanted);
    return true;
  }

  // load() for the interface: a failure is shown instead of thrown.
  void open(const af::File& file) {
    try {
      load(file);
    } catch (const af::Error& e) {
      say(e.what());
    }
  }

  // The bundled sample of that name.  Throws af::Error if there is none.
  static af::File sample(const std::string& name) {
    auto file = af::platform::readData(AF_DATA_DIR, name);
    if (!file) throw af::Error("no such sample: " + name);
    return std::move(*file);
  }

  // A bundled sample, for the interface: a failure (also to find it) is shown.
  void openSample(const std::string& name, bool remember = true) {
    try {
      load(sample(name), true, remember);
    } catch (const af::Error& e) {
      say(e.what());
    }
  }

  // One of the recent files, again.
  void openRecent(const af::RecentFiles::Entry& entry) {
    if (entry.sample) openSample(entry.name);
    else open(af::File{entry.name, entry.data});
  }

  // Show something that is not a patch, with the standard display options only.
  void showObject(std::shared_ptr<af::Object> object, const std::string& name);

  // The settings a freshly loaded model starts with: the library's defaults,
  // and the template if the user has it switched on.
  patch::Settings initialSettings(const patch::PatchModel& model) const {
    patch::Settings settings = patch::defaults(model);
    setTemplateSettings(settings);
    return settings;
  }

  void showPatch(patch::PatchModel model, const std::string& name);

  // --- Writing files -----------------------------------------------------------------------

  // The patch on screen as a file: "mgbs" or "gbs", the ribbons it is blended with (a
  // constrained side as the ribbon that was built for it: patch::blendedModel); "ngbs", the
  // ribbons as given with the scalar functions of the constraints and their h-widths; "dom", the curves of its
  // simplified or polygonal domain.  The name is that of the file that was read, with
  // "_out" before the new extension (so that a file is not written over the one it came
  // from), the domain "<name>.dom".  Throws af::Error if there is no patch or the format
  // cannot hold it.
  struct Exported {
    std::string name, text;
  };
  Exported exported(const std::string& format) const {
    if (!hasPatch_ || !evaluation_) throw af::Error("there is no patch to write");
    std::string stem = fileName_.substr(fileName_.find_last_of("/\\") + 1);
    if (const std::size_t dot = stem.rfind('.'); dot != std::string::npos && dot > 0) stem.resize(dot);
    if (stem.empty()) stem = "patch";
    if (format == "dom") return {stem + ".dom", patch::domainFile(*evaluation_)};
    if (!patch::isSaveFormat(format)) throw af::Error("unknown format '" + format + "' (expected mgbs, gbs, ngbs or dom)");
    if (format == "ngbs") {
      // With the h-widths in use as the h-splits of the sides, and how they are made.
      patch::SaveOptions options;
      options.hWidths = evaluation_->hWidths;
      options.automaticHWidths = shown_.hWidths == patch::HWidths::Automatic || shown_.hWidths == patch::HWidths::Manual;
      options.hWidthAngle = std::clamp(shown_.hWidthAngle, 1.0, 180.0);  // (as they are used)
      options.hWidthRatio = std::clamp(shown_.hWidthRatio, 0.1, 100.0);
      return {stem + "_out.ngbs", patch::save(model_, format, options)};
    }
    return {stem + "_out." + format, patch::save(patch::blendedModel(model_, *evaluation_), format)};
  }

  // --- The configuration as a file; camera views (config.cc) -------------------------------
  //
  // The configuration is how the applet is set, as against the patch it shows: a JSON object
  // whose sections are the arguments of the script commands that set those things (see
  // patch.config), so that a file of it is applied by running them.

  // A camera of the main view kept under a name (View tab, "Camera views"); the list outlives
  // the session (af::platform::remember) and goes with the configuration.
  struct SavedView {
    std::string name;
    af::Json camera;  // as cameraJson() writes it
  };
  std::vector<SavedView> views_;
  static constexpr std::size_t kMaxViews = 50;
  std::array<char, 64> viewName_{};  // the name being typed for the next one
  // A camera that was set while the framework may still have a fit of the view to do (a file
  // was just opened): it is set again for a few frames, so that it is what stays.
  std::optional<af::Json> heldCamera_;
  int heldFrames_ = 0;
  int fitAge_ = 100;  // frames since the applet last asked for such a fit (fitMainView())
  void fitMainView() {
    fitView();
    fitAge_ = 0;
    heldCamera_.reset();  // (the fit is what was asked for last)
    heldFrames_ = 0;
  }

  // A camera as camera.get gives one, and such an object put on a camera (what it lacks stays;
  // throws af::Error, with the camera untouched, if it is not one).
  static af::Json cameraJson(const af::Camera& camera);
  static void setCamera(af::Camera& camera, const af::Json& from);
  void holdCamera(const af::Json& camera);

  // Keep the camera of the main view under `name` (an empty one: "View N"; a name there is: in
  // its place) and return where in the list it is.  Throws af::Error if the list is full.
  std::size_t saveView(std::string name);
  void restoreView(std::size_t index);
  void removeView(std::size_t index);
  // The view of that name, or with that number: for the script commands.
  std::size_t viewIndex(const af::Json& which) const;
  void storeViews() const;
  void recallViews();
  af::Json viewsJson() const;
  void viewsSection();  // in the View tab

  // The configuration as it is, and as a file ("<name of the patch file>_config.json").
  af::Json configJson() const;
  Exported exportedConfig() const;
  // Apply one: every section by itself, all of it or nothing (`sections`: only these, if any
  // are named).  Returns {applied: [section...], skipped: [{section, reason}...]}.  Throws
  // af::Error, with nothing changed, if `config` is not a configuration of this applet.
  af::Json applyConfig(const af::Json& config, const std::vector<std::string>& sections = {});
  // ... from the text of a file, telling the user what came of it.
  void applyConfigFile(const af::File& file);

  // --- Evaluation --------------------------------------------------------------------------

  // Re-evaluate the model.  On failure the last good patch stays on screen,
  // the settings go back to the ones it was made with, the reason is shown
  // (and kept in error_), and false is returned.
  bool evaluate(patch::Change change, bool quick = false) {
    patch::Settings settings = settings_;
    if (quick) settings.resolution = std::min(settings.resolution, kDragResolution);
    try {
      evaluation_ = evaluator_.evaluate(model_, settings, change);
    } catch (const af::Error& e) {
      error_ = e.what();
      say(error_);
      settings_ = shown_;
      // (An interior evaluation changes the patch of the backend in place, and the evaluation
      // on screen reads its fields from that patch: see afterFailedInterior().)
      if (change == patch::Change::Interior) staleBackend_ = true;
      return false;
    }
    staleBackend_ = false;
    // Curves set by hand of which a parabola had to be pulled towards its chord: the setting
    // is what they have become (the note on it is among the notes of this evaluation).
    if (settings_.simpleDomainShape && evaluation_->simpleDomain && evaluation_->simpleDomain->applied &&
        !evaluation_->simpleDomain->repairs.empty()) {
      patch::Settings::SimpleDomainShape repaired;
      for (const auto& side : evaluation_->simpleDomain->sides) repaired.sides.push_back({side.parabola, side.points});
      // (The holes are never repaired: as they were set.)
      repaired.holes = settings_.simpleDomainShape->holes;
      settings_.simpleDomainShape = std::move(repaired);
    }
    shown_ = settings_;
    rememberConstraints();
    // (Where a drag goes back to if it ends where the patch cannot be evaluated, see
    // update(): the model as it was evaluated before the drag began.)
    if (!refineAfterDrag_) goodModel_ = model_;
    showEvaluation();
    messages_.notes(evaluation_->warning);
    return true;
  }

  // To be called once the model is back as the patch on screen has it, after an evaluation
  // that failed: if it was an interior one, the backend's patch may be left half-changed,
  // and what the evaluation on screen is asked for later (fields, values at a point, ribbon
  // surfaces) would be read from that.  The model is evaluated again in full.
  void afterFailedInterior() {
    if (!staleBackend_) return;
    staleBackend_ = false;
    evaluate(patch::Change::Everything);
  }

  void rememberConstraints() {
    goodConstraints_ = model_.constraints;
    goodStructure_ = model_.constraintStructure;
  }

  // The constraints of the ribbons were edited: show the patch with them.
  // An interior change, and all there is to do — the domain does not depend
  // on the constraints.  If they cannot be evaluated, the model goes back to
  // the ones of the patch on screen; returns whether they could.
  bool constraintsEdited() {
    if (evaluate(patch::Change::Interior)) return true;
    model_.constraints = goodConstraints_;
    model_.constraintStructure = goodStructure_;
    afterFailedInterior();
    // (A tip that was dragged goes back to where its vector still ends.)
    showControlVectors(selectedControlVector());
    return false;
  }

  // Edit the constraints with `edit` (one of the functions of
  // patch/evaluator.hh, which throw af::Error) and show the result.  On
  // failure nothing has changed, error_ says why, and false is returned.
  template <class Edit>
  bool constrain(Edit&& edit) {
    try {
      edit();
    } catch (const af::Error& e) {
      error_ = e.what();
      say(error_);
      return false;
    }
    return constraintsEdited();
  }

  // The initial placement of the ribbons (patch::Evaluator::placeRibbons):
  // what it found for every side, or nothing if it failed (error_ says why).
  std::optional<std::vector<patch::Placement>> placeRibbons(bool alphaOnly, int pinnedEnds) {
    std::vector<patch::Placement> report;
    if (!constrain([&] { report = evaluator_.placeRibbons(model_, settings_, alphaOnly, pinnedEnds); }))
      return std::nullopt;
    std::size_t placed = 0;
    std::string notes;
    for (std::size_t side = 0; side < report.size(); ++side) {
      placed += report[side].placed;
      char line[200];
      if (report[side].placed)
        std::snprintf(line, sizeof line, "\nSide %zu: alpha %.3f (%.3f .. %.3f), fit error %.2g", side,
                      report[side].meanAlpha, report[side].minAlpha, report[side].maxAlpha, report[side].fitError);
      else std::snprintf(line, sizeof line, "\nSide %zu: not placed - %s", side, report[side].note.c_str());
      notes += line;
    }
    // In short beside the button, in full among the messages.
    placementNoteDone_ = false;
    placementNote_ = "Placed " + std::to_string(placed) + " of " + std::to_string(report.size()) + " sides.";
    messages_.add("Initial placement: " + placementNote_ + notes);
    return report;
  }

  // Back to the ribbons as given: alpha = 1, beta = 0 on every side.
  // Returns false, changing nothing, if that cannot be evaluated.
  bool resetConstraints() {
    model_.constraints.clear();
    model_.constraintStructure = 0;
    if (!constraintsEdited()) return false;
    constantAlpha_ = 1.0;
    constantBeta_ = 0.0;
    placementNote_.clear();
    return true;
  }

  // The model was changed other than by dragging a handle, or what counts as
  // a handle changed.
  bool modelChanged(patch::Change change) {
    // The handles first: showing the evaluation reads their positions, and
    // those of the model as it was may be gone (the central point of a
    // Midpoint patch that is automatic again).
    editor.clear();  // they may be different ones now
    controls_->innerRows = showRibbonNets_;
    controls_->modelNets = showModelNets_;
    controls_->refresh(settings_.type);
    const bool ok = evaluate(change);
    if (!ok) controls_->refresh(settings_.type);  // the settings are back to those of the patch on screen
    return ok;
  }

  // The model was edited (a handle, a ribbon length).  While the mouse is
  // down the patch follows as cheaply as possible: an interior change is
  // quick to evaluate, a boundary change rebuilds everything and is therefore
  // shown coarsely.  The final state is always evaluated in full, because a
  // quick interior update of a curved-domain patch keeps the previous domain.
  void edited(patch::Change change, bool constraintsOnly = false) {
    if (constraintsOnly) {
      constraintsEdited();
      return;
    }
    if (ImGui::IsMouseDown(ImGuiMouseButton_Left)) {
      refineAfterDrag_ = true;  // (first: the steps of a drag are not what it goes back to)
      evaluate(change, change != patch::Change::Interior);
    } else if (!evaluate(patch::Change::Everything)) {
      // (A value typed in, say: there is no drag whose end would undo it.  Not here, where
      // the caller may be in the middle of the model: update() does it.)
      undoPending_ = true;
    }
  }

  // Show the patch with other settings.  Returns false, changing nothing, if
  // the model cannot be evaluated with them (error_ says why).
  bool setSettings(const patch::Settings& next) {
    patch::PatchModel previous;
    bool generated = false;
    if (patch::overCurvedDomain(next.type) && !patch::overCurvedDomain(settings_.type)) {
      // A curve loop gets the ribbons that the transfinite types use for it,
      // from the curves as they are now.
      const auto available = patch::availableTypes(model_);
      const bool hasRibbons = std::find(available.begin(), available.end(), next.type) != available.end();
      if (!hasRibbons || generatedRibbons_) {
        previous = model_;
        try {
          patch::generateRibbons(model_);
        } catch (const af::Error& e) {
          error_ = e.what();
          say(error_);
          return false;
        }
        generated = true;
      }
    }
    const bool hadGenerated = generatedRibbons_;
    generatedRibbons_ = generatedRibbons_ || generated;
    settings_ = next;
    if (modelChanged(patch::Change::Everything)) return true;
    if (generated) {
      model_ = std::move(previous);
      generatedRibbons_ = hadGenerated;
      controls_->refresh(settings_.type);
    }
    return false;
  }

  // Every type the model can be shown as; a curve loop can also become a
  // patch over the curved domain, with ribbons generated from its curves
  // (see setSettings()).
  std::vector<patch::PatchType> offeredTypes() const {
    std::vector<patch::PatchType> types = patch::availableTypes(model_);
    const bool curveLoop = model_.loops.size() == 1 && !model_.net;
    if (curveLoop && std::find(types.begin(), types.end(), patch::PatchType::CurvedDomainGBS) == types.end())
      types.insert(types.end(), {patch::PatchType::CurvedDomainGBS, patch::PatchType::TemplateGBS,
                                 patch::PatchType::HybridGBS, patch::PatchType::CurvedDomainBiharmonic});
    return types;
  }

  // `settings_` with another patch type and the library's default domain and
  // parameterization for it.
  patch::Settings withType(patch::PatchType type) const {
    patch::Settings next = settings_;
    next.type = type;
    if (!patch::overCurvedDomain(type)) {
      next.domain = patch::domains(type).front();
      next.parameterization = patch::parameterizations(type).front();
    }
    // A Hybrid GBS patch starts at a depth that has room for the rows of the
    // ribbons (a curve loop gets ribbons of two rows, which any depth has).
    if (type == patch::PatchType::HybridGBS && settings_.type != type)
      next.patchDepth = std::clamp(std::max(next.patchDepth, patch::hybridDepth(model_)), kMinPatchDepth, kMaxPatchDepth);
    return next;
  }

  // The template depth to evaluate with: the chosen one while a template is
  // shown somewhere, none otherwise (building it takes time).
  int wantedTemplateDepth() const {
    const auto any = [](const patch::Settings::TemplateOverlays& o) {
      return o.medialAxis || o.previousDepth || o.base || o.atMaxima || o.atDomainFit || o.atNodes;
    };
    return showSurfaceTemplate_ || showDomainTemplate_ || any(overlays3d_) || any(overlays2d_) ? templateDepth_ : 0;
  }
  // The template, and what goes with it, as the interface has them.
  void setTemplateSettings(patch::Settings& settings) const {
    settings.templateDepth = wantedTemplateDepth();
    settings.templateOfPatch = templateOfPatch_;
    settings.templateShown = showSurfaceTemplate_ || showDomainTemplate_;
    settings.templateOverlays = {overlays3d_.medialAxis || overlays2d_.medialAxis,
                                 overlays3d_.previousDepth || overlays2d_.previousDepth,
                                 overlays3d_.base || overlays2d_.base,
                                 overlays3d_.atMaxima || overlays2d_.atMaxima,
                                 overlays3d_.atDomainFit || overlays2d_.atDomainFit,
                                 overlays3d_.atNodes || overlays2d_.atNodes};
  }

  // --- From the evaluation to the scenes ---------------------------------------------------------

  // Domain points as 3D points in the plane z = 0.
  static std::vector<af::Vec3> flat(const std::vector<af::Vec2>& points) {
    std::vector<af::Vec3> out;
    out.reserve(points.size());
    for (const af::Vec2& p : points) out.emplace_back(p.x(), p.y(), 0.0);
    return out;
  }

  // Bring the scenes up to date with evaluation_.
  void showEvaluation();

  // The control nets of the constrained ribbons: of every side that is
  // blended with another ribbon than the one the model gives.
  void showConstrainedNets();
  // Which control points of the model are shown and can be dragged: not
  // those of a side that is blended from a constrained ribbon, unless the
  // input ribbons are asked for.  A selection stays with its handle.
  void showInputRibbons();
  // The control net of a patch with a template, if it is to be shown
  // (showTemplateNet_): drawn, with its interior points as handles.
  void showTemplateNet();
  // What the "Control nets" choice of the View tab says: 0 hidden, 1 the
  // boundary control polygons, 2 the full nets (as far as the type has inner
  // rows) — and the setting of it, which leaves the other nets alone.
  int controlNetLevel() const;
  // Before something of the control structure is switched on: should all of
  // it be off by the style (style.set {handles: false}, which only a script
  // does), that ends, with the control nets of the patch hidden — as the
  // interface showed them.
  void wakeControlStructure();
  void setControlNetLevel(int level);

  // The control vectors of the constrained ribbons, if they are switched on.
  // `selected`: the one that was selected before the handles changed, if any.
  void showControlVectors(const std::optional<std::pair<int, std::size_t>>& selected);

  // The tangent planes of the control vectors, if both are switched on; that
  // of the selected vector stands out.
  void showTangentPlanes();

  // The ribbon surfaces, if they are switched on and the patch has ribbons.
  void showRibbons();

  // Draw what the inspector asks for: the iso-lines of every ticked field, on
  // the surface and in the domain, and the domain itself — flat, or lifted to
  // the height of one of the fields.
  void showFields();
  void refreshDistortionField();

  // --- Pick & Examine -------------------------------------------------------------------------------

  // What tells whether positions in the domain still mean the same after a
  // re-evaluation: all curved domains are one kind, the polygonal ones differ
  // by their type.
  static std::pair<bool, int> domainKind(const patch::Settings& settings) {
    const bool curved = patch::overCurvedDomain(settings.type);
    return {curved, curved ? 0 : int(settings.domain)};
  }

  // Examine `at`, a point of the mesh of evaluation_.
  void setPick(const af::MeshPoint& at);

  // Bring the examined values and the marks of the picked point up to date
  // with pick_, the evaluation, the selection and the domain as it is drawn.
  void refreshExamination();

  // A plain click — the left button released where it went down, no modifier
  // held — on the surface or in the domain view picks the point there.  Drags
  // are left to the views, clicks with Shift or Ctrl to the editing.
  void examineInput();

  // The window of the mode: the values at the picked point.
  void examineWindow();

  void examinedValues(const Examined& x);

  // The examination as a script sees it.
  af::Json examinationJson() const;

  // The constrained ribbons as a script sees them.
  af::Json constraintsJson() const;

  // After the inspector changed: redraw the fields; refit the domain view if
  // it went flat or became a height field (its view is kept otherwise).
  void inspectorChanged();

  // --- Hooks -----------------------------------------------------------------------------------

  void setup() override {
    domainView_.camera.orthographic = true;
    domainView_.camera.lookAlong({0, 0, -1}, {0, 1, 0});
    addCommands();
    addConfigCommands();
    recent_.restore();
    recallViews();
    // (The sample everybody starts with is not news for the recent files.)
    if (af::platform::startupFiles().empty()) openSample(kSamples[0], false);
  }

  // Throws if the file cannot be shown; the framework reports the message.
  void onFile(af::File file) override { load(file); }

  // The keys of the other applets of the framework (see kHelp), and
  // Shift+Left / Shift+Right: the selected side of the Inspect tab, around the patch.
  void onKey(ImGuiKey key) override;
  void openDialog();
  // H: a white background, and back to the colour it had.
  std::optional<af::Vec3> backgroundBefore_;

  void onEdit(af::Object& object, std::size_t) override {
    if (&object != controls_.get()) return;
    if (const auto moved = controls_->takeChange()) edited(moved->change, moved->constraintsOnly);
  }

  void gui() override {
    update();
    menuBar();
    if (showHelp_) {
      ImGui::SetNextWindowSize({480, 0}, ImGuiCond_FirstUseEver);
      if (ImGui::Begin("Help", &showHelp_)) ImGui::TextWrapped("%s", kHelp);
      ImGui::End();
    }
    if (showAbout_) {
      ImGui::SetNextWindowSize({460, 0}, ImGuiCond_FirstUseEver);
      if (ImGui::Begin("About", &showAbout_)) ImGui::TextWrapped("%s", kAbout);
      ImGui::End();
    }
    if (beginSidebar("Patch")) {
      sidebar();
      endSidebar();
    }
    messages_.window(view.rect.x, hasPatch_ && evaluation_ ? &evaluation_->warning : nullptr);
    domainHovered_ = false;
    if (hasPatch_ && showDomain_) domainWindow();
    else if (hasPatch_) finishDomainDrag();  // (the window went while a handle of the domain was held)
    examineInput();  // after the windows: it needs to know what the pointer is over
    if (hasPatch_ && examine_) examineWindow();
  }

  // Once per frame, before the interface is built.
  void update();

  // --- Interface ---------------------------------------------------------------------------------

  void menuBar();

  // A combo box over the entries of `choices`, labelled from `names`.
  template <class E, std::size_t N>
  static bool combo(const char* label, E& value, const std::vector<E>& choices, const std::array<Name, N>& names) {
    bool changed = false;
    if (ImGui::BeginCombo(label, names[std::size_t(value)].label)) {
      for (E choice : choices)
        if (ImGui::Selectable(names[std::size_t(choice)].label, choice == value) && choice != value) {
          value = choice;
          changed = true;
        }
      ImGui::EndCombo();
    }
    return changed;
  }

  static bool slider(const char* label, double& value, double min, double max, const char* format = "%.2f") {
    return ImGui::SliderScalar(label, ImGuiDataType_Double, &value, &min, &max, format, ImGuiSliderFlags_AlwaysClamp);
  }

  // The template of a Template GBS or Hybrid GBS patch.
  void templateControls();

  // The ribbon multipliers of the sides (patch::multiplier()), in the Ribbons tab.
  void multiplierControls();

  // The sidebar, from top to bottom:
  //  - what is shown, and whether the libraries have notes on it;
  //  - the controls, sorted into tabs by what one is doing — choosing the
  //    patch, generating its domain, choosing the local parameters of its
  //    sides, constraining its ribbons, inspecting its construction, setting
  //    up the view — and within a tab into groups under headers that fold;
  //  - the selected control point or vector, which stays in sight whatever
  //    tab is open.
  enum class Tab { Patch, Domain, Parameters, Ribbons, Inspect, View };
  static constexpr std::array kTabNames{
      Name{"Patch", "patch"},
      Name{"Domain", "domain"},
      Name{"Parameters", "parameters"},
      Name{"Ribbons", "ribbons"},
      Name{"Inspect", "inspect"},
      Name{"View", "view"},
  };
  std::optional<Tab> wantedTab_;  // to be opened with the next frame (a script asked for it)
  std::optional<Tab> openTab_;    // the one that is open
  int settleFrames_ = 0;          // frames still to be drawn although nothing happens

  void tabStrip(const std::vector<Tab>& offered);
  void sidebar();

  // What is shown: the file, the size of the patch, and whether there are
  // notes on it (which are among the messages).
  void patchHeader();

  void patchTab();

  // Constrained ribbons: the scalar functions alpha and beta of the sides,
  // which scale and shear the cross-derivatives within the tangent planes
  // that the ribbons give.
  void ribbonsTab();

  // The windows that limit a side's distance parameter h on its neighbours:
  // off, computed by the library, or set per side by hand.
  void hWidthControls();
  void domainTab();
  void parametersTab();
  void inputControls();
  void cornerControls();

  // The View tab: the control points and nets, and what else is drawn besides the surface.
  void controlStructureSection();
  void showSection();
  void medialTemplateControls();

  // One row of the scope table: a per-side field for the selected side, its
  // neighbours, or all sides.
  static bool scopeRow(const char* label, SideScope& scope, const char* tooltip = nullptr) {
    bool changed = false;
    ImGui::PushID(label);
    ImGui::TableNextRow();
    ImGui::TableNextColumn();
    ImGui::AlignTextToFramePadding();
    ImGui::TextUnformatted(label);
    if (tooltip) ImGui::SetItemTooltip("%s", tooltip);
    for (bool* flag : {&scope.selected, &scope.previous, &scope.next, &scope.all}) {
      ImGui::TableNextColumn();
      ImGui::PushID(flag);
      changed |= ImGui::Checkbox("##on", flag);
      ImGui::PopID();
    }
    ImGui::PopID();
    return changed;
  }

  // Count and explicit list of the iso-line levels of one field type.
  bool levelControls(const char* label, Levels& levels, std::array<char, 128>& text);

  void inspectTab();

  void displaySection();

  // Sizes and colours of everything that is not the surface's shading.
  void appearanceSection();

  // The selection, under the tabs.
  void selectionPanel();

  // The parametric domain in a window of its own.
  void domainWindow();

  // Look straight down at the flat domain, or from an angle at a level surface.
  void setDomainCamera();
  // Draw (or clear) the sectors and the iso-lines out of the domain; `shown`: the distance
  // fields that are drawn in the domain, with their values at its vertices.
  void showBeyondDomain(const std::vector<std::pair<Inspector::Request, const std::vector<double>*>>& shown);

  // --- Script commands ---------------------------------------------------------------------------

  void requirePatch() const;

  // A side scope from a script: true / false for the selected side only, or a
  // list of "selected", "previous", "next", "all".
  static SideScope parseScope(const af::Json& value);

  // Levels from a script: a number of evenly spaced lines, or a list of values.
  static Levels parseLevelSpec(const af::Json& value);

  // Show the list of a level setting in its text box.
  void syncLevelText();

  // The applet's own script commands, on top of the framework's.
  void addCommands();
  void addConfigCommands();  // patch.config, patch.views (config.cc)
};

}  // namespace ms
