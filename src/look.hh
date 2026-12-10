// Look — the colours and sizes of the patch's control structure, and the
// drawing of points and lines in colour groups.
//
// Control structures are coloured the way the multi-sided patch community is
// used to:
//  - patch types whose sides have independent ribbons (side-based,
//    generalized Coons, midpoint, curved-domain GBS): everything belonging to
//    side i — control points, control net, boundary curve — in ribbon colour
//    i of a palette of 16;
//  - nets whose control points are shared between the sides (Generalized
//    Bezier nets, medial templates): by patch::NetClass — corner blocks red,
//    the outer two rows green, the interior yellow, the middle row blue; an
//    edge takes the colour of its higher-ranking end.
#pragma once

#include <af/scene.hh>

#include <patch/model.hh>

#include <array>
#include <map>
#include <span>
#include <vector>

struct Look {
  // One colour per side, by patch::ribbonIndex(); it repeats after 16 sides.
  static constexpr std::array<std::array<double, 3>, 16> kRibbonColors{{
      {0.0, 1.0, 1.0}, {1.0, 1.0, 0.0}, {1.0, 0.0, 1.0}, {0.5, 1.0, 0.5},
      {1.0, 0.5, 0.5}, {0.5, 0.5, 1.0}, {0.7, 0.3, 0.0}, {0.0, 0.3, 0.7},
      {0.0, 0.7, 0.3}, {0.7, 0.0, 0.3}, {0.3, 0.0, 0.7}, {0.3, 0.7, 0.0},
      {0.7, 0.0, 0.0}, {0.0, 0.7, 0.0}, {0.0, 0.0, 0.7}, {0.7, 0.7, 0.7},
  }};
  // Indexed by patch::NetClass: Corner, Outer, Interior, Middle.
  static constexpr std::array<std::array<double, 3>, 4> kClassColors{{
      {0.88, 0.30, 0.30}, {0.32, 0.78, 0.42}, {0.90, 0.85, 0.30}, {0.35, 0.55, 0.95},
  }};

  std::array<af::Vec3, 16> ribbonColors;
  std::array<af::Vec3, 4> classColors;
  bool boundaryCurves = true;  // draw the boundary curve of every side
  float curveWidth = 4.0f;     // of the boundary curves, in pixels (times Style::curveScale)
  float templateWidth = 2.5f;  // of the medial template's edges

  Look() { reset(); }

  // Back to the customary colours.
  void reset() {
    for (std::size_t i = 0; i < ribbonColors.size(); ++i)
      ribbonColors[i] = af::Vec3(kRibbonColors[i][0], kRibbonColors[i][1], kRibbonColors[i][2]);
    for (std::size_t i = 0; i < classColors.size(); ++i)
      classColors[i] = af::Vec3(kClassColors[i][0], kClassColors[i][1], kClassColors[i][2]);
  }

  // The colour of display group `group` (see patch::group()); `other` for
  // elements that belong to no group (group < 0).
  af::Vec3 color(patch::Grouping grouping, int group, const af::Vec3& other) const {
    if (group < 0) return other;
    if (grouping == patch::Grouping::Ribbon) return ribbonColors[std::size_t(group) % ribbonColors.size()];
    return classColors[std::size_t(group) % classColors.size()];
  }
};

// Points and line segments sorted into display groups, each group drawn in
// one colour.  A scene object for decoration (curves, templates); the control
// points proper are a ControlsObject (controls.hh), which uses the same
// drawing through MarkerGroups.
class MarkerGroups {
public:
  void clear() {
    groups_.clear();
    dirty_ = true;
  }
  void addPoint(int group, const af::Vec3& point) {
    groups_[group].points.push_back(point);
    dirty_ = true;
  }
  // Two points per segment.
  void addSegment(int group, const af::Vec3& a, const af::Vec3& b) {
    auto& segments = groups_[group].segments;
    segments.push_back(a);
    segments.push_back(b);
    dirty_ = true;
  }
  void addPolyline(int group, std::span<const af::Vec3> points) {
    for (std::size_t i = 0; i + 1 < points.size(); ++i) addSegment(group, points[i], points[i + 1]);
  }

  af::Box3 bounds() const {
    af::Box3 box;
    for (const auto& [index, group] : groups_) {
      for (const af::Vec3& p : group.points) box.extend(p);
      for (const af::Vec3& p : group.segments) box.extend(p);
    }
    return box;
  }

  // Draw every group in the colour `colorOf(group index)`: lines `lineWidth`
  // and points `pointSize` pixels, as the style says (flat or solid).
  template <class ColorOf>
  void draw(const af::DrawContext& context, float lineWidth, float pointSize, ColorOf&& colorOf) {
    if (dirty_) {
      for (auto& [index, group] : groups_) {
        group.lineBuffers.setSegments(group.segments);
        group.pointBuffers.set(group.points);
      }
      dirty_ = false;
    }
    af::Renderer& renderer = context.renderer;
    for (auto& [index, group] : groups_) {
      const af::Vec3 color = colorOf(index);
      renderer.drawLines(group.lineBuffers, color, lineWidth, af::look::kLineDepthBias, context.style);
      renderer.drawPoints(group.pointBuffers, color, pointSize, af::look::kPointDepthBias, context.style);
    }
  }

private:
  struct Group {
    std::vector<af::Vec3> points, segments;
    af::LineBuffers lineBuffers;
    af::PointBuffers pointBuffers;
  };
  std::map<int, Group> groups_;
  bool dirty_ = true;
};

// MarkerGroups as a scene object of its own: lines and optional points
// coloured by group from a Look.
class GroupedLinesObject : public af::Object {
public:
  // `look` must outlive the object.
  GroupedLinesObject(std::string name, const Look& look) : af::Object(std::move(name)), look_(look) {}

  MarkerGroups markers;
  patch::Grouping grouping = patch::Grouping::Ribbon;
  af::Vec3 otherColor{0.85, 0.85, 0.85};  // of group -1
  float width = 3.0f;                      // in pixels, times Style::curveScale
  float pointSize = 0.0f;                  // of the points, if any were added

  af::Box3 bounds() const override { return markers.bounds(); }
  void draw(const af::DrawContext& context) override {
    markers.draw(context, width * context.style.curveScale, pointSize,
                 [&](int group) { return look_.color(grouping, group, otherColor); });
  }

private:
  const Look& look_;
};
