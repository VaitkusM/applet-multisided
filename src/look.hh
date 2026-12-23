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
#include <functional>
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

  // Indexed by FieldType (inspect.hh): the iso-lines of h, s, the blends of
  // sides, the blend of a control point, the deficiency; of the implicit
  // parameters the distances of the sides, and the distances and weights
  // that the h of a side is formed from.
  static constexpr std::array<std::array<double, 3>, 8> kFieldColors{{
      {0.10, 0.25, 1.00},  // h: blue
      {0.90, 0.10, 0.10},  // s: red
      {0.55, 0.00, 0.55},  // blend of a side: dark magenta
      {0.55, 0.00, 0.55},  // blend of a control point: dark magenta
      {0.00, 0.50, 0.50},  // deficiency: dark turquoise
      {0.85, 0.45, 0.00},  // distance: orange
      {0.50, 0.30, 0.10},  // distance in the view of a side: brown
      {0.00, 0.55, 0.15},  // weight in the view of a side: green
  }};

  std::array<af::Vec3, 16> ribbonColors;
  std::array<af::Vec3, 4> classColors;
  std::array<af::Vec3, 8> fieldColors;
  float curveWidth = 4.0f;       // of the boundary curves, in pixels (times Style::curveScale)
  float templateWidth = 2.5f;    // of the medial template's edges
  float isoWidth = 1.5f;         // of iso-lines
  double ribbonOpacity = 0.45;   // of the ribbon surfaces

  Look() { reset(); }

  // Back to the customary colours.
  void reset() {
    for (std::size_t i = 0; i < ribbonColors.size(); ++i)
      ribbonColors[i] = af::Vec3(kRibbonColors[i][0], kRibbonColors[i][1], kRibbonColors[i][2]);
    for (std::size_t i = 0; i < classColors.size(); ++i)
      classColors[i] = af::Vec3(kClassColors[i][0], kClassColors[i][1], kClassColors[i][2]);
    for (std::size_t i = 0; i < fieldColors.size(); ++i)
      fieldColors[i] = af::Vec3(kFieldColors[i][0], kFieldColors[i][1], kFieldColors[i][2]);
  }

  // The colour of the iso-lines of field type `type` (a FieldType as int):
  // in full for the selected side, a little lighter for the other sides —
  // still clearly lines of that colour, also on a white domain.
  af::Vec3 fieldColor(int type, bool emphasized) const {
    const af::Vec3& color = fieldColors[std::size_t(type) % fieldColors.size()];
    return emphasized ? color : af::Vec3(0.72 * color + af::Vec3::Constant(0.28));
  }

  // A colour for something drawn under its like for comparison: duller.
  static af::Vec3 faint(const af::Vec3& color) { return 0.45 * color + af::Vec3::Constant(0.55 * 0.5); }

  // A colour for something that is to stand out among its like: lighter.
  static af::Vec3 light(const af::Vec3& color) { return 0.5 * color + af::Vec3::Constant(0.5); }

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

// MarkerGroups as a scene object of its own: lines and optional points, each
// group in the colour `colorOf` gives for its index.
class GroupedLinesObject : public af::Object {
public:
  GroupedLinesObject(std::string name, std::function<af::Vec3(int group)> colorOf)
      : af::Object(std::move(name)), colorOf_(std::move(colorOf)) {}

  MarkerGroups markers;
  float width = 3.0f;      // in pixels, times Style::curveScale
  float pointSize = 0.0f;  // of the points, if any were added

  af::Box3 bounds() const override { return markers.bounds(); }
  void draw(const af::DrawContext& context) override {
    markers.draw(context, width * context.style.curveScale, pointSize, colorOf_);
  }

private:
  std::function<af::Vec3(int)> colorOf_;
};

// Flat regions of the plane of the domain, each in a colour of its own, laid
// translucently over what has been drawn before them (the domain; the lines
// are drawn after them, and stay as they are).
class RegionsObject : public af::Object {
public:
  explicit RegionsObject(std::string name) : af::Object(std::move(name)) {}

  float opacity = 0.5f;

  void set(std::vector<af::TriMesh> regions, std::vector<af::Vec3> colors) {
    regions_ = std::move(regions);
    colors_ = std::move(colors);
    colors_.resize(regions_.size(), af::Vec3(0.5, 0.5, 0.5));
    dirty_ = true;
    touch();
  }
  void clear() { set({}, {}); }

  af::Box3 bounds() const override {
    af::Box3 box;
    for (const af::TriMesh& region : regions_) box.extend(region.bounds());
    return box;
  }

  void draw(const af::DrawContext& context) override {
    if (dirty_) {
      buffers_.clear();
      buffers_.resize(regions_.size());
      for (std::size_t i = 0; i < regions_.size(); ++i) buffers_[i].set(regions_[i], af::vertexNormals(regions_[i]));
      dirty_ = false;
    }
    af::Style style;  // plain, solid, in the region's colour
    style.surfaceOpacity = opacity;
    for (std::size_t i = 0; i < buffers_.size(); ++i) {
      style.color = colors_[i];
      context.renderer.drawMesh(buffers_[i], style);
    }
  }

private:
  std::vector<af::TriMesh> regions_;
  std::vector<af::Vec3> colors_;
  std::vector<af::MeshBuffers> buffers_;
  bool dirty_ = true;
};

// The ribbons of the sides as translucent surfaces, each in its side's
// colour.  It must be the last object of its scene: being translucent, it is
// blended over what has been drawn before it.
class RibbonsObject : public af::Object {
public:
  // `look` must outlive the object.
  explicit RibbonsObject(const Look& look) : af::Object("ribbons"), look_(look) {}

  // One mesh per side, in patch::ribbonIndex() order.
  void set(std::vector<af::TriMesh> ribbons) {
    ribbons_ = std::move(ribbons);
    dirty_ = true;
    touch();
  }

  af::Box3 bounds() const override {
    af::Box3 box;
    for (const af::TriMesh& ribbon : ribbons_) box.extend(ribbon.bounds());
    return box;
  }

  void draw(const af::DrawContext& context) override {
    if (dirty_) {
      buffers_.clear();
      buffers_.resize(ribbons_.size());
      for (std::size_t i = 0; i < ribbons_.size(); ++i) buffers_[i].set(ribbons_[i], af::vertexNormals(ribbons_[i]));
      dirty_ = false;
    }
    af::Style style;  // plain, solid, in the side's colour
    style.surfaceOpacity = look_.ribbonOpacity * context.style.surfaceOpacity;
    for (std::size_t i = 0; i < buffers_.size(); ++i) {
      style.color = look_.color(patch::Grouping::Ribbon, int(i), style.color);
      context.renderer.drawMesh(buffers_[i], style);
    }
  }

private:
  const Look& look_;
  std::vector<af::TriMesh> ribbons_;
  std::vector<af::MeshBuffers> buffers_;
  bool dirty_ = true;
};
