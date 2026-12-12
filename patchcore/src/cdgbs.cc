// libcdgbs: the Generalized B-spline patch over a curved, possibly
// multiply connected domain, and the template and Hybrid GBS patches over
// the same domain.
//
// Its pipeline is  ribbons -> domain boundary (the loops developed into the
// plane) -> domain mesh (Triangle) -> local parameters s, h of every side
// (harmonic, by sparse solves) -> blend function of every control point ->
// surface points.  Everything before the last step depends on the ribbons
// through the boundary curves and, more weakly, their normals; an interior
// change repeats only the last step.
//
// Constrained ribbons (PatchModel::constraints) come in between: the domain
// and the local parameters are those of the ribbons as given — the direction
// blends — and the scalar functions are applied afterwards
// (SurfGBS::apply_constraints), which replaces the ribbons the blend functions
// and the surface points are computed from.  A change of the constraints is
// therefore an interior change that gives exactly what a full evaluation does.
#include "backend.hh"
#include "bridge.hh"
#include "scalars.hh"

#include <libcdgbs/MedialTemplate.hpp>
#include <libcdgbs/SurfGBS.hpp>
#include <libcdgbs/TemplatePatch.hpp>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <sstream>

namespace patch {
namespace {

using libcdgbs::SurfGBS;

// libcdgbs reports on std::cout and std::cerr.  While one of these exists,
// the former is discarded and the latter collected.
class Quiet {
public:
  Quiet() : cout_(std::cout.rdbuf(&discarded_)), cerr_(std::cerr.rdbuf(&messages_)) {}
  ~Quiet() {
    std::cout.rdbuf(cout_);
    std::cerr.rdbuf(cerr_);
  }
  Quiet(const Quiet&) = delete;
  Quiet& operator=(const Quiet&) = delete;

  /// What the library wrote to std::cerr, without the final line break.
  std::string messages() const {
    std::string text = messages_.str();
    while (!text.empty() && (text.back() == '\n' || text.back() == '\r')) text.pop_back();
    return text;
  }

private:
  std::stringbuf discarded_, messages_;
  std::streambuf *cout_, *cerr_;
};

// A side as libcdgbs wants it: a B-spline surface, u along the side, with the
// rows as the control points of a single Bezier span in v.
SurfGBS::Ribbon toRibbon(const Side& side) {
  const std::size_t rows = side.rows.size(), columns = side.rows[0].size();
  Geometry::PointVector points;  // column by column
  points.reserve(rows * columns);
  for (std::size_t c = 0; c < columns; ++c)
    for (std::size_t r = 0; r < rows; ++r) points.push_back(toGeom(side.rows[r][c]));
  if (side.closed) return SurfGBS::makePeriodicRibbon(std::size_t(side.degree), side.knots, points, rows);
  Geometry::DoubleVector knotsV(rows, 0.0);
  knotsV.insert(knotsV.end(), rows, 1.0);
  return {std::size_t(side.degree), rows - 1, side.knots, knotsV, points};
}

// Arc length of the boundary curve of a ribbon (clamped or closed: both are
// ordinary B-splines over [0, 1]).
double sideLength(const SurfGBS::Ribbon& ribbon) {
  Geometry::PointVector points;
  for (std::size_t c = 0; c < ribbon.numControlPoints()[0]; ++c) points.push_back(ribbon.controlPoint(c, 0));
  return Geometry::BSCurve(ribbon.basisU().degree(), ribbon.basisU().knots(), points).arcLength(0.0, 1.0);
}

}  // namespace

std::vector<std::vector<af::Vec3>> boundaryCurves(const PatchModel& model, int samples) {
  if (const std::string problem = defect(model); !problem.empty()) throw af::Error(problem);
  samples = std::max(samples, 2);
  std::vector<std::vector<af::Vec3>> curves;
  for (const auto& loop : model.loops)
    for (const Side& side : loop) {
      // Clamped or closed, the boundary is row 0 of the ribbon: an ordinary
      // B-spline curve over [0, 1].
      const SurfGBS::Ribbon ribbon = toRibbon(side);
      Geometry::PointVector points;
      for (std::size_t c = 0; c < ribbon.numControlPoints()[0]; ++c) points.push_back(ribbon.controlPoint(c, 0));
      const Geometry::BSCurve curve(ribbon.basisU().degree(), ribbon.basisU().knots(), points);
      auto& polyline = curves.emplace_back();
      polyline.reserve(std::size_t(samples));
      for (int i = 0; i < samples; ++i) polyline.push_back(fromGeom(curve.eval(double(i) / (samples - 1))));
    }
  return curves;
}

namespace {

using Ribbons = std::vector<std::vector<SurfGBS::Ribbon>>;  // [loop][side]

// The model and the settings as the arguments of SurfGBS::load_ribbons().
struct Input {
  Ribbons ribbons;
  std::vector<std::vector<std::size_t>> crossDegrees;
  std::vector<bool> closedLoops;
  SurfGBS::InputParams params;

  Input(const PatchModel& model, const Settings& settings) {
    double length = 0;
    std::size_t count = 0;
    for (const auto& loop : model.loops) {
      auto& ribbons_ = ribbons.emplace_back();
      auto& degrees = crossDegrees.emplace_back();
      for (const Side& side : loop) {
        ribbons_.push_back(toRibbon(side));
        degrees.push_back(std::size_t(side.crossDegree));
        length += sideLength(ribbons_.back());
        ++count;
      }
      closedLoops.push_back(loop[0].closed);
    }
    if (!(length > 0)) throw af::Error("the boundary of the patch has no length");
    // libcdgbs takes the edge length of the domain mesh in model units.
    params.target_length = length / double(count) / settings.resolution;
    params.use_h_widths = settings.hWidths != HWidths::Off;
    params.base_refined_mu = settings.baseRefinedMu;
    params.displacement = settings.displacement;
    // The exterior of a Hybrid GBS patch is the GBS patch whose cross-degree
    // is the depth of the template; the library rescales the ribbons to it.
    if (settings.type == PatchType::HybridGBS) params.cross_degree = std::size_t(settings.patchDepth);
    params.constraint_form = settings.constraintForm == Settings::ConstraintForm::ExactG1
                                 ? libcdgbs::ConstrainedRibbonOptions::Form::ExactG1
                                 : libcdgbs::ConstrainedRibbonOptions::Form::ApproxNG1;
    params.ng1_tolerance = settings.ng1Tolerance;
    params.ng1_max_refinements = std::size_t(settings.ng1Refinements);
    // SurfGBS::merge_smooth_corners() assumes what it merges to be Bezier
    // ribbons of one degree and one number of rows, without checking it all.
    const std::vector<Side>& outer = model.loops[0];
    params.merge_smooth_corners =
        settings.mergeSmoothCorners && std::all_of(outer.begin(), outer.end(), [&](const Side& side) {
          return side.degree == outer[0].degree && side.columns() == side.degree + 1 &&
                 side.rows.size() == outer[0].rows.size();
        });
  }

  bool load(SurfGBS& surf) const { return surf.load_ribbons(ribbons, params, crossDegrees, nullptr, closedLoops); }
};

bool sameShape(const Ribbons& a, const Ribbons& b) {
  return std::equal(a.begin(), a.end(), b.begin(), b.end(), [](const auto& la, const auto& lb) {
    return std::equal(la.begin(), la.end(), lb.begin(), lb.end(), [](const auto& ra, const auto& rb) {
      return ra.numControlPoints() == rb.numControlPoints();
    });
  });
}

// Triangle fails badly on input that is not a set of simple polygons, so the
// developed boundary is checked first: finite, and no loop crossing itself.
void checkDomainBoundary(const SurfGBS& surf) {
  for (const auto& loop : surf.domain_boundary_curves) {
    std::vector<af::Vec2> polygon;  // the joint of two sides once
    for (const auto& side : loop)
      for (std::size_t i = 0; i + 1 < side.size(); ++i) {
        if (!side[i].allFinite()) throw af::Error("the domain of the patch could not be constructed");
        polygon.emplace_back(side[i].x(), side[i].y());
      }
    const std::size_t n = polygon.size();
    if (n < 3) throw af::Error("the domain of the patch is degenerate");
    const auto orientation = [](const af::Vec2& a, const af::Vec2& b, const af::Vec2& c) {
      return (b.x() - a.x()) * (c.y() - a.y()) - (b.y() - a.y()) * (c.x() - a.x());
    };
    // Proper crossings of non-adjacent edges; O(n^2) on a few hundred edges.
    for (std::size_t i = 0; i < n; ++i)
      for (std::size_t j = i + 2; j < n; ++j) {
        if (i == 0 && j == n - 1) continue;  // adjacent around the end
        const af::Vec2 &a = polygon[i], &b = polygon[i + 1], &c = polygon[j], &d = polygon[(j + 1) % n];
        if (orientation(a, b, c) * orientation(a, b, d) < 0 && orientation(c, d, a) * orientation(c, d, b) < 0)
          throw af::Error("the domain of the patch intersects itself: the boundary loop cannot be "
                          "developed into the plane without overlap");
      }
  }
}

// What stays the same over interior changes: the domain with its mesh and the
// local parameters, and how the model's sides map to those of the library.
struct Frame {
  libcdgbs::TemplateDomain domain;  // `world` unused; sides numbered through all loops
  std::vector<libcdgbs::TemplateDomain::Loop> loops;
  /// Per side of loop 0 of the MODEL: the side of the evaluated patch it
  /// belongs to and the column there of its column 0 (identity unless smooth
  /// corners were merged).
  std::vector<std::pair<std::size_t, std::size_t>> outerSides;
  /// Evaluation::hWidths.
  std::vector<std::array<double, 2>> hWidths;
};

Frame makeFrame(const SurfGBS& surf, const PatchModel& model) {
  Frame frame;
  if (!surf.template_domain(frame.domain)) throw af::Error("the domain of the patch could not be constructed");
  frame.loops = frame.domain.loops;
  // (TemplateDomain leaves `loops` empty for a single loop with corners.)
  if (frame.loops.empty()) frame.loops.push_back({0, surf.num_sides[0], false});

  // merge_smooth_corners() joins runs of consecutive sides of loop 0 into one
  // side each (num_segments of them, sharing the end columns), where the run
  // of side 0 may begin with the last sides of the loop.  Its first control
  // point tells where.
  const std::vector<Side>& outer = model.loops[0];
  const std::size_t n = outer.size();
  const auto& runs = surf.num_segments[0];
  std::size_t first = 0;
  const Geometry::Point3D start = surf.ribbons[0][0].controlPoint(0, 0);
  while (first + 1 < runs[0] && (fromGeom(start) - outer[(n - first) % n].rows[0][0]).norm() > 0) ++first;
  frame.outerSides.resize(n);
  std::size_t side = (n - first) % n;
  for (std::size_t run = 0; run < runs.size(); ++run)
    for (std::size_t segment = 0; segment < runs[run]; ++segment, side = (side + 1) % n)
      frame.outerSides[side] = {run, segment * std::size_t(outer[side].degree)};

  // (A closed loop is one side for the library as for the frame.)
  for (const auto& loop : surf.h_widths)
    for (const auto& widths : loop) frame.hWidths.push_back(surf.use_h_widths ? widths : std::array{1.0, 1.0});
  return frame;
}

// The constrained ribbons of an evaluation, as far as its source shows them.
struct ConstrainedSides {
  /// Per side of the evaluated patch, in running order: it is blended with
  /// another ribbon than the one the model gives.
  std::vector<char> constrained;
  /// Per side of the MODEL, in ribbonIndex() order: the constrained ribbon
  /// of the evaluated side it belongs to, the part [from, to] of that
  /// ribbon's parameter range that is the model's side, and what turns a
  /// first cross difference of the ribbon into one of the model's side
  /// (SurfGBS::input_ribbon_scale).  Nothing for an unconstrained side.
  struct Part {
    SurfGBS::Ribbon ribbon;
    double from = 0, to = 1, scale = 1;
  };
  std::vector<std::optional<Part>> parts;
};

class CdgbsSource final : public Source {
public:
  CdgbsSource(std::shared_ptr<const SurfGBS> surf, std::shared_ptr<const Frame> frame, Ribbons ribbons,
              ConstrainedSides constrained)
      : surf_(std::move(surf)), frame_(std::move(frame)), ribbons_(std::move(ribbons)),
        constrained_(std::move(constrained)) {}

  int loops() const override { return int(frame_->loops.size()); }
  int sides(int loop) const override { return int(frame_->loops[std::size_t(loop)].count); }
  // The Displacement GBS patch is not a combination of the model's control
  // points with the blend functions alone.
  bool has(FieldId::Kind kind) const override { return kind != FieldId::ControlBlend || !surf_->displacement; }

  std::vector<double> field(const FieldId& id) const override {
    const auto loop = std::size_t(id.loop);
    const auto& domain = frame_->domain;
    if (id.kind == FieldId::S) return domain.s[frame_->loops[loop].first + std::size_t(id.side)];
    if (id.kind == FieldId::H) return domain.h[frame_->loops[loop].first + std::size_t(id.side)];

    // Sums of blend_functions[vertex][loop][side][row][column].
    const auto& blends = surf_->blend_functions;
    std::vector<double> values(blends.size(), 0.0);
    const auto sum = [](const auto& nested, auto&& self) -> double {
      if constexpr (std::is_arithmetic_v<std::decay_t<decltype(nested)>>) return nested;
      else {
        double total = 0;
        for (const auto& inner : nested) total += self(inner, self);
        return total;
      }
    };
    if (id.kind == FieldId::SideBlend) {
      for (std::size_t v = 0; v < values.size(); ++v) values[v] = sum(blends[v][loop][std::size_t(id.side)], sum);
    } else if (id.kind == FieldId::Deficiency) {
      for (std::size_t v = 0; v < values.size(); ++v) values[v] = 1.0 - sum(blends[v], sum);
    } else {
      // ControlBlend: the model's control point in the library's ribbons.
      auto side = std::size_t(id.side);  // huge if negative
      std::vector<std::size_t> columns{std::size_t(id.column)};
      const bool closed = loop < surf_->periodic_ribbon.size() && surf_->periodic_ribbon[loop];
      if (loop == 0 && side < frame_->outerSides.size()) {
        columns[0] += frame_->outerSides[side].second;
        side = frame_->outerSides[side].first;
      } else if (loop == 0) {
        side = surf_->ribbons[0].size();  // no such side
      }
      const SurfGBS::Ribbon* ribbon = side < surf_->ribbons[loop].size() ? &surf_->ribbons[loop][side] : nullptr;
      if (ribbon && closed) {
        // SurfGBS::makePeriodicRibbon: library column i is the model's column
        // (i - degree / 2) mod m, with `degree` of the m columns appearing twice.
        const std::size_t p = ribbon->basisU().degree(), m = ribbon->numControlPoints()[0] - p;
        columns.clear();
        for (std::size_t i = 0; i < m + p; ++i)
          if ((i + m - p / 2 % m) % m == std::size_t(id.column)) columns.push_back(i);
      }
      if (const std::size_t running = frame_->loops[loop].first + side;
          ribbon && running < constrained_.constrained.size() && constrained_.constrained[running])
        throw af::Error("the side has a constrained ribbon: the control points of the model are not blended as "
                        "they are");
      if (!ribbon || id.row < 0 || std::size_t(id.row) >= ribbon->numControlPoints()[1] || id.column < 0 ||
          columns.empty() || columns.back() >= ribbon->numControlPoints()[0])
        throw af::Error("the patch has no such control point");
      for (std::size_t v = 0; v < values.size(); ++v)
        for (std::size_t column : columns) values[v] += blends[v][loop][side][std::size_t(id.row)][column];
    }
    return values;
  }

  std::vector<SideValues> sideValues(std::size_t vertex) const override {
    const SurfGBS& surf = *surf_;
    const auto& domain = frame_->domain;
    std::vector<SideValues> values;
    for (std::size_t loop = 0; loop < frame_->loops.size(); ++loop)
      for (std::size_t side = 0; side < frame_->loops[loop].count; ++side) {
        SideValues& v = values.emplace_back();
        const std::size_t index = frame_->loops[loop].first + side;
        v.s = domain.s[index][vertex];
        v.h = domain.h[index][vertex];
        for (const auto& row : surf.blend_functions[vertex][loop][side])
          for (double blend : row) v.blend += blend;

        // The same sum as SurfGBS::compute_blend_functions() forms it, at the
        // s and h it takes, with every weight mu left out.
        const bool closed = loop < surf.periodic_ribbon.size() && surf.periodic_ribbon[loop];
        const bool c1Loop = surf.periodic[loop] && !closed;  // the C1 Bezier loops of merge_inner_c1
        const std::size_t degree = surf.deg_h[loop][side], rows = surf.num_rows[loop][side];
        const auto& hs = surf.side_deformed[loop][side] ? surf.h_coords_deformed : surf.h_coords;
        const double s = std::clamp(surf.blend_s(vertex, loop, side), 0.0, 1.0);
        const double h = surf.blend_h(loop, side, hs[vertex][loop][side]);
        Geometry::DoubleVector knots(degree + 1, 0.0);
        knots.insert(knots.end(), degree + 1, 1.0);
        const Geometry::BSBasis bernstein(degree, knots);
        Geometry::DoubleVector inH, inS;
        bernstein.basisFunctions(bernstein.findSpan(h), h, inH);
        inH.resize(std::max(inH.size(), rows), 0.0);  // layers beyond the cross-degree have no polynomial
        const double across = std::accumulate(inH.begin(), inH.begin() + std::ptrdiff_t(rows), 0.0);
        double along = 0;
        if (c1Loop) {
          const auto all = SurfGBS::periodicC1CubicBSplineBasis(s, surf.num_sides[loop]);
          along = all[2 * side] + all[2 * side + 1];
        } else {
          const Geometry::BSBasis& basis = surf.ribbons[loop][side].basisU();
          basis.basisFunctions(basis.findSpan(s), s, inS);
          along = std::accumulate(inS.begin(), inS.end(), 0.0);
        }
        v.plain = along * across;
      }
    return values;
  }

  std::vector<af::TriMesh> ribbonSurfaces(double length, int along, int across) const override {
    std::vector<af::TriMesh> strips;
    for (std::size_t l = 0; l < ribbons_.size(); ++l) {
      // The triangles of the patch are counter-clockwise in the domain, so
      // the patch is to the left of an outer loop that runs counter-clockwise
      // there, and of a hole that runs clockwise.  (libcdgbs takes holes
      // either way; those of the sample files run like the outer loop.)
      double area = 0;  // of the loop in the domain, signed, twice
      for (std::size_t side = 0; side < frame_->loops[l].count; ++side) {
        const auto& polyline = frame_->domain.boundary[frame_->loops[l].first + side];
        for (std::size_t i = 0; i + 1 < polyline.size(); ++i)
          area += polyline[i][0] * polyline[i + 1][1] - polyline[i][1] * polyline[i + 1][0];
      }
      const bool patchOnLeft = (l == 0) == (area > 0);
      for (const SurfGBS::Ribbon& ribbon : ribbons_[l]) {
        // Clamped or closed, the ribbon is an ordinary B-spline surface over
        // [0, 1] x [0, 1], u along the side.
        const std::size_t index = strips.size();
        af::TriMesh& strip = strips.emplace_back(ribbonStrip(along, across, patchOnLeft));
        const auto* part = index < constrained_.parts.size() && constrained_.parts[index] ? &*constrained_.parts[index]
                                                                                           : nullptr;
        for (int j = 0; j < across; ++j)
          for (int i = 0; i < along; ++i) {
            const double t = double(i) / (along - 1), v = length * j / (across - 1);
            Geometry::Point3D point;
            if (part) {
              // The constrained ribbon has two rows: boundary point plus the
              // first cross difference, to the scale of the model's side.
              const double u = part->from + t * (part->to - part->from);
              const Geometry::Point3D boundary = part->ribbon.eval(u, 0.0);
              point = boundary + (part->ribbon.eval(u, 1.0) - boundary) * (v * part->scale);
            } else {
              point = ribbon.eval(t, v);
            }
            strip.points[std::size_t(j * along + i)] = fromGeom(point);
          }
      }
    }
    return strips;
  }

  Scalars withControlVector(std::size_t side, const Scalars& scalars, double s, const af::Vec3& vector,
                            bool pinCorners) const override {
    const auto [loop, inLoop] = place(side);
    const SurfGBS::Ribbon& direction = surf_->direction_ribbon(loop, inLoop);
    const std::size_t degree = surf_->deg_h[loop][inLoop];
    // As libcdgbs::setControlVector(), with the check of alpha in between.
    libcdgbs::ScalarValue value;
    value.s = s;
    if (!libcdgbs::decomposeControlVector(direction, degree, s, toGeom(vector), value.alpha, value.beta))
      throw af::Error("the ribbon has no tangent plane there");
    if (!(value.alpha > 0)) throw af::Error("a control vector must stay on its side of the boundary (alpha > 0)");
    libcdgbs::RibbonScalars edited = toLib(scalars);
    std::string problem;
    if (!libcdgbs::setScalarValues(edited, value, pinCorners, &problem)) throw af::Error(problem);
    return fromLib(edited);
  }

  Scalars constantScalars(std::size_t side, double alpha, double beta) const override {
    const auto [loop, inLoop] = place(side);
    return fromLib(libcdgbs::RibbonScalars::constant(surf_->direction_ribbon(loop, inLoop), alpha, beta, 3,
                                                    surf_->closed_side(loop)));
  }

private:
  // Loop and side in it of a side given by its running number.
  std::pair<std::size_t, std::size_t> place(std::size_t side) const {
    for (std::size_t loop = 0; loop < frame_->loops.size(); ++loop)
      if (side >= frame_->loops[loop].first && side - frame_->loops[loop].first < frame_->loops[loop].count)
        return {loop, side - frame_->loops[loop].first};
    throw af::Error("the patch has no such side");
  }

  // The state of the backend, shared with it: the blend functions and the
  // ribbons are those of its LATEST evaluation (see Evaluation).
  std::shared_ptr<const SurfGBS> surf_;
  std::shared_ptr<const Frame> frame_;
  // The ribbons of the model's sides.  (Those of surf_ are what the library
  // made of them — merged, elevated, constrained — and change with every update.)
  Ribbons ribbons_;
  ConstrainedSides constrained_;
};

// The class of every vertex of a template from its distances to the sides,
// counted in template rows (-1: beyond the medial axis as seen from that
// side).
std::vector<NetClass> templateClasses(const libcdgbs::MedialTemplate& tpl) {
  std::vector<NetClass> classes;
  const auto distances = libcdgbs::templateSideDistances(tpl);
  for (std::size_t v = 0; v < tpl.vertices.size(); ++v) {
    int nearest = std::numeric_limits<int>::max(), near = 0;
    for (const auto& ofSide : distances) {
      if (ofSide[v] < 0) continue;
      nearest = std::min(nearest, ofSide[v]);
      near += ofSide[v] <= 1;
    }
    const bool middle = tpl.depth % 2 == 0 && nearest == tpl.depth / 2;
    classes.push_back(middle      ? NetClass::Middle
                      : near >= 2 ? NetClass::Corner
                      : near == 1 ? NetClass::Outer
                                  : NetClass::Interior);
  }
  return classes;
}

// The template a TemplateGBS or HybridGBS patch is built on, with everything
// about it that depends on the domain alone.  It is kept over interior
// changes and shared, unchanging, with the Evaluations made from it.
struct TemplateStage {
  int depth = 0;
  libcdgbs::MedialTemplateOptions::Type type = libcdgbs::MedialTemplateOptions::Type::Bezier;  // as resolved
  libcdgbs::MedialTemplate tpl;
  libcdgbs::TemplateLayers layers;
  libcdgbs::TemplateBlendFunctions blends;
  std::vector<NetClass> classes;  // templateClasses(tpl)
  std::vector<std::array<int, 3>> places;  // Evaluation::TemplateNet::places
  std::uint64_t structure = 0;    // Evaluation::TemplateNet::structure
};

// A number that tells templates of different structure apart (FNV-1a over
// the depth, the type and the rows and columns of every side).  The numbering
// of the vertices is not part of it: that depends on the mesh of the domain.
std::uint64_t structureOf(const TemplateStage& stage) {
  std::uint64_t hash = 14695981039346656037ull;
  const auto add = [&hash](std::uint64_t value) {
    for (int byte = 0; byte < 8; ++byte) {
      hash ^= (value >> (8 * byte)) & 0xff;
      hash *= 1099511628211ull;
    }
  };
  add(std::uint64_t(stage.depth));
  add(std::uint64_t(stage.type));
  add(stage.layers.rows.size());
  for (const auto& rows : stage.layers.rows) {
    add(rows.size());
    add(rows.empty() ? 0 : rows[0].size());
  }
  return hash;
}

// The fields of a patch with a template.  The local parameters are those of
// the curved domain.  HybridGBS: the sides are the ribbons with their GBS
// blends, as in CurvedDomainGBS — only that the patch does not divide by
// their sum but gives what is missing from 1 to the interior control points.
// TemplateGBS: the sides are the exterior control points of the template
// (rows 0 and 1) with the template's own blending functions.
class TemplateSource final : public Source {
public:
  TemplateSource(CdgbsSource gbs, std::shared_ptr<const Frame> frame, std::shared_ptr<const TemplateStage> stage,
                 bool hybrid)
      : gbs_(std::move(gbs)), frame_(std::move(frame)), stage_(std::move(stage)), hybrid_(hybrid) {}

  int loops() const override { return gbs_.loops(); }
  int sides(int loop) const override { return gbs_.sides(loop); }
  // The control points of the model are those of the ribbons, which only
  // the Hybrid patch blends as they are.
  bool has(FieldId::Kind kind) const override { return kind != FieldId::ControlBlend || (hybrid_ && gbs_.has(kind)); }

  std::vector<double> field(const FieldId& id) const override {
    if (hybrid_ || id.kind == FieldId::S || id.kind == FieldId::H) return gbs_.field(id);
    const libcdgbs::TemplateBlendFunctions& blends = stage_->blends;
    std::vector<double> values(blends.exterior_sum.size(), 0.0);
    if (id.kind == FieldId::Deficiency) {
      for (std::size_t v = 0; v < values.size(); ++v) values[v] = 1.0 - blends.exterior_sum[v];
    } else {  // SideBlend (there is no ControlBlend, see has())
      const std::size_t side = frame_->loops[std::size_t(id.loop)].first + std::size_t(id.side);
      for (const auto& row : blends.exterior[side])
        for (const auto& column : row)
          for (std::size_t v = 0; v < values.size(); ++v) values[v] += column[v];
    }
    return values;
  }

  std::vector<SideValues> sideValues(std::size_t vertex) const override {
    std::vector<SideValues> values = gbs_.sideValues(vertex);  // s and h; for the Hybrid patch all of it
    if (hybrid_) return values;
    const libcdgbs::TemplateBlendFunctions& blends = stage_->blends;
    const double depth = double(blends.depth);
    for (std::size_t side = 0; side < values.size() && side < blends.exterior.size(); ++side) {
      SideValues& v = values[side];
      v.blend = 0;
      for (const auto& row : blends.exterior[side])
        for (const auto& column : row) v.blend += column[vertex];
      // As libcdgbs::templateBlendFunctions() forms the exterior functions,
      // mu * N_j(s) * B_k(h) for the rows k = 0 and 1 at the cross-degree
      // `depth`, with mu left out.
      const double h = std::clamp(frame_->domain.h[side][vertex], 0.0, 1.0);
      const std::vector<double> basis = libcdgbs::templateSideBasis(blends, side, frame_->domain.s[side][vertex]);
      const double along = std::accumulate(basis.begin(), basis.end(), 0.0);
      const double across = std::pow(1.0 - h, depth) + depth * h * std::pow(1.0 - h, depth - 1.0);
      v.plain = along * across;
    }
    return values;
  }

  std::vector<af::TriMesh> ribbonSurfaces(double length, int along, int across) const override {
    return gbs_.ribbonSurfaces(length, along, across);
  }
  Scalars withControlVector(std::size_t side, const Scalars& scalars, double s, const af::Vec3& vector,
                            bool pinCorners) const override {
    return gbs_.withControlVector(side, scalars, s, vector, pinCorners);
  }
  Scalars constantScalars(std::size_t side, double alpha, double beta) const override {
    return gbs_.constantScalars(side, alpha, beta);
  }

private:
  CdgbsSource gbs_;
  std::shared_ptr<const Frame> frame_;
  std::shared_ptr<const TemplateStage> stage_;
  bool hybrid_;
};

class CdgbsBackend final : public Backend {
public:
  Evaluation evaluate(const PatchModel& model, const Settings& settings, Change change) override {
    Quiet quiet;
    Input input(model, settings);
    if (change != Change::Interior || !surf_ || !updateRibbons(input)) rebuild(input, model, settings);
    std::ostringstream notes;
    constrain(model, notes);

    Evaluation result;
    const auto& domain = frame_->domain;
    const bool withTemplate = hasTemplateNet(settings.type);
    if (withTemplate) {
      result.surface.points = templatePatch(model, settings, result, notes);
      if (settings.type == PatchType::HybridGBS && settings.patchDepth < hybridDepth(model))
        notes << "The ribbons have more rows than a template of depth " << settings.patchDepth
              << " leaves room for: the interior control points get a negative weight in places. Depth "
              << hybridDepth(model) << " or more avoids that.\n";
    } else {
      // The patch is the blend-weighted mean of the control points
      // (SurfGBS::evaluate_mesh_gbs, without the copy of the mesh).
      libcdgbs::TemplateExteriorPart sums;
      surf_->gbs_exterior_part(sums);
      std::size_t undefined = 0;
      for (std::size_t v = 0; v < domain.points.size(); ++v) {
        if (sums.sum[v] > 0) {
          result.surface.points.push_back(fromGeom(sums.points[v] / sums.sum[v]));
        } else {  // as the library does: the vertex stays where it is in the domain
          result.surface.points.emplace_back(domain.points[v][0], domain.points[v][1], 0.0);
          ++undefined;
        }
      }
      if (undefined > 0) notes << "The blend sum is zero at " << undefined << " vertices.\n";
    }
    for (const Geometry::Point2D& p : domain.points) result.domain.push_back(fromGeom(p));
    for (const auto& t : domain.tris)
      result.surface.triangles.push_back({af::Index(t[0]), af::Index(t[1]), af::Index(t[2])});
    orientTriangles(result);
    for (const auto& side : domain.boundary) {
      auto& polyline = result.outline.emplace_back();
      for (const Geometry::Point2D& p : side) polyline.push_back(fromGeom(p));
    }

    if (settings.templateDepth > 0) {
      // For display: the template of the patch if it has one, else the one asked for.
      const auto type = withTemplate ? stage_->type : libcdgbs::templateTypeFor(*surf_);
      const int depth = withTemplate ? stage_->depth : settings.templateDepth;
      result.medialTemplate = withTemplate ? liftedTemplate(stage_->tpl, stage_->classes, result)
                                           : medialTemplate(result, depth, type, notes);
      result.templateOverlay = templateOverlay(result, settings.templateOverlay, depth, type, notes);
    }
    result.hWidths = frame_->hWidths;
    ConstrainedSides constrained = describeConstraints(model, settings, result, notes);
    result.warning = notes.str() + quiet.messages();
    while (!result.warning.empty() && result.warning.back() == '\n') result.warning.pop_back();
    CdgbsSource gbs(surf_, frame_, std::move(input.ribbons), std::move(constrained));
    if (withTemplate)
      result.source = std::make_shared<TemplateSource>(std::move(gbs), frame_, stage_,
                                                       settings.type == PatchType::HybridGBS);
    else result.source = std::make_shared<CdgbsSource>(std::move(gbs));
    return result;
  }

  std::vector<Placement> place(PatchModel& model, bool alphaOnly) override {
    if (!surf_) throw af::Error("the patch has not been evaluated");
    Quiet quiet;
    SurfGBS& surf = *surf_;
    // The library sets the scalars it finds as the constraints of the sides;
    // they go to the model instead, and its state stays that of the evaluation.
    const auto before = surf.constraints;
    SurfGBS::InitialPlacementOptions options;
    options.alpha_only = alphaOnly;
    std::string problem;
    const bool all = surf.compute_initial_placement(options, &problem);
    std::vector<Placement> report;
    std::vector<Scalars> constraints;
    bool any = false;
    for (std::size_t loop = 0; loop < surf.ribbons.size(); ++loop)
      for (std::size_t side = 0; side < surf.ribbons[loop].size(); ++side) {
        Placement& placement = report.emplace_back();
        if (loop < surf.init_placement_report.size() && side < surf.init_placement_report[loop].size()) {
          const SurfGBS::InitialPlacementSide& found = surf.init_placement_report[loop][side];
          placement.placed = found.placed;
          placement.samples = int(found.samples);
          placement.extended = int(found.extended);
          placement.fitError = found.fit_error;
          placement.meanAlpha = found.mean_alpha;
          placement.minAlpha = found.min_alpha;
          placement.maxAlpha = found.max_alpha;
          placement.note = found.note;
        }
        any = any || placement.placed || !placement.note.empty();
        const auto& table = placement.placed ? surf.constraints : before;
        constraints.push_back(loop < table.size() && side < table[loop].size() ? fromLib(table[loop][side])
                                                                               : Scalars{});
      }
    surf.constraints = before;
    // (Nothing was looked at: the library says why for the patch as a whole.)
    if (!all && !any)
      for (Placement& placement : report) placement.note = problem;
    // (Nothing placed: the model keeps what it has, whatever sides that is for.)
    if (std::any_of(report.begin(), report.end(), [](const Placement& p) { return p.placed; })) {
      model.constraints = std::move(constraints);
      model.constraintStructure = sideStructure(surf.side_inputs);
    }
    return report;
  }

private:
  // The whole pipeline up to the local parameters.
  void rebuild(const Input& input, const PatchModel& model, const Settings& settings) {
    auto surf = std::make_shared<SurfGBS>();
    if (!input.load(*surf)) throw af::Error("a closed side of the patch is not a valid periodic ribbon");
    surf->compute_domain_boundary();
    setHWidths(*surf, settings);
    checkDomainBoundary(*surf);
    // Triangle's refinement is discontinuous in its input: the last-bit
    // differences between the math libraries of two platforms are enough for
    // meshes with different vertices.  libcdgbs keeps the mesh vertices in
    // single precision anyway, so the boundary is rounded to that before
    // meshing, which makes the input, and with it the mesh, reproducible.
    for (auto& loop : surf->domain_boundary_curves)
      for (auto& side : loop)
        for (Eigen::Vector3d& p : side) p = p.cast<float>().cast<double>();
    surf->compute_domain_mesh();  // Triangle; throws std::runtime_error when it gives up
    if (surf->meshDomain.n_faces() == 0) throw af::Error("the domain of the patch could not be meshed");
    if (!surf->compute_local_parameters())
      throw af::Error("the local parameters of the patch could not be computed");
    // (The blend functions follow in constrain(), once the ribbons are final.)
    frame_ = std::make_shared<Frame>(makeFrame(*surf, model));
    surf_ = std::move(surf);
    templates_.clear();
    axis_.reset();
    stage_.reset();
    base_.reset();
  }

  // The h-widths, which compute_local_parameters() reads (and nothing else
  // does: they stay as they are over interior changes).  The library has just
  // computed the automatic ones with its default thresholds, at the end of
  // compute_domain_boundary(); ours are computed at the same point, from the
  // same boundary — as developed, before it is rounded for the mesh — so that
  // the default settings give the library's own widths to the last bit.
  static void setHWidths(SurfGBS& surf, const Settings& settings) {
    if (settings.hWidths == HWidths::Off) return;  // the library ignores them (InputParams::use_h_widths)
    surf.compute_auto_h_widths(std::clamp(settings.hWidthAngle, 1.0, 180.0),
                               std::clamp(settings.hWidthRatio, 0.1, 100.0));
    if (settings.hWidths != HWidths::Manual) return;
    auto value = settings.hWidthValues.begin();
    for (auto& loop : surf.h_widths)
      for (auto& widths : loop) {
        if (value == settings.hWidthValues.end()) return;
        // The library divides by the width: it must stay well away from 0.
        for (std::size_t k = 0; k < 2; ++k) widths[k] = std::clamp((*value)[k], 0.01, 1.0);
        ++value;
      }
  }

  // Interior change: new control points into the existing ribbons.  Returns
  // false if they do not fit, i.e. the structure of the model has changed.
  bool updateRibbons(const Input& input) {
    // load_ribbons() is also where the library rescales, merges and elevates
    // the ribbons it is given; a scratch object does that for the new ones.
    SurfGBS scratch;
    // With constrained ribbons the ribbons of the model are the direction
    // blends, which constrain() makes the ribbons of the sides from.
    const bool constrained = !surf_->direction_ribbons.empty();
    if (!input.load(scratch) || !sameShape(scratch.ribbons, constrained ? surf_->direction_ribbons : surf_->ribbons))
      return false;
    (constrained ? surf_->direction_ribbons : surf_->ribbons) = std::move(scratch.ribbons);
    // The cross-derivatives sampled along the boundary, which the biharmonic
    // surface reads (a guide of the template patches), follow the ribbons:
    // SurfGBS::apply_constraints() brings them up to date in constrain(), but
    // only for a patch with constraints.  The same for one without.
    if (!constrained) {
      SurfGBS& surf = *surf_;
      for (std::size_t loop = 0; loop < surf.ribbons.size() && loop < surf.boundary_crossderivatives.size() &&
                                 loop < surf.domain_boundary_params.size(); ++loop)
        for (std::size_t side = 0; side < surf.ribbons[loop].size() && side < surf.boundary_crossderivatives[loop].size() &&
                                   side < surf.domain_boundary_params[loop].size(); ++side) {
          const auto& params = surf.domain_boundary_params[loop][side];
          auto& cross = surf.boundary_crossderivatives[loop][side];
          if (cross.size() != params.size()) continue;
          for (std::size_t i = 0; i < params.size(); ++i) {
            Geometry::VectorMatrix derivatives;
            surf.ribbons[loop][side].eval(params[i], 0.0, 1, derivatives);
            cross[i] = Eigen::Vector3d(derivatives[0][1][0], derivatives[0][1][1], derivatives[0][1][2]);
          }
        }
    }
    // The Displacement GBS correction is computed along with the blends:
    // constrain() computes them anew.
    if (surf_->displacement) surf_->blend_functions.clear();
    return true;
  }

  // The scalar functions that `model` has for the sides of the patch as
  // loaded, [loop][side]; empty ones where it has none.
  std::vector<std::vector<libcdgbs::RibbonScalars>> wantedScalars(const PatchModel& model, std::ostream& notes) const {
    const SurfGBS& surf = *surf_;
    std::vector<std::vector<libcdgbs::RibbonScalars>> wanted;
    for (const auto& loop : surf.ribbons) wanted.emplace_back(loop.size());
    const auto given = [&](std::size_t index) {
      return index < model.constraints.size() ? model.constraints[index] : Scalars{};
    };
    if (std::all_of(model.constraints.begin(), model.constraints.end(), [](const Scalars& c) { return c.empty(); }))
      return wanted;

    if (model.constraintStructure == sideStructure(surf.side_inputs)) {
      std::size_t index = 0;
      for (auto& loop : wanted)
        for (auto& scalars : loop) scalars = toLib(given(index++));
    } else if (model.constraintStructure == sideStructure(model)) {
      // The model's own sides, some of which were merged: their functions
      // are joined, as libcdgbs's reader of .ngbs files does it.
      std::size_t first = 0, running = 0;  // of the model's sides of the loop; of the patch's side
      for (std::size_t loop = 0; loop < wanted.size(); first += model.loops[loop].size(), ++loop)
        for (std::size_t side = 0; side < wanted[loop].size(); ++side, ++running) {
          std::vector<libcdgbs::RibbonScalars> pieces;
          std::size_t degree = 0;
          bool identity = true;
          for (std::size_t input : surf.side_inputs[loop][side]) {
            pieces.push_back(toLib(given(first + input)));
            if (identity && !pieces.back().empty()) degree = pieces.back().degree;
            identity = identity && pieces.back().isIdentity();
          }
          if (identity) continue;
          // A side without functions among them: alpha = 1, beta = 0 as
          // Bezier functions of the degree of the others.
          for (libcdgbs::RibbonScalars& piece : pieces) {
            if (!piece.empty()) continue;
            piece.degree = degree;
            piece.knots.assign(degree + 1, 0.0);
            piece.knots.insert(piece.knots.end(), degree + 1, 1.0);
            piece.alpha.assign(degree + 1, 1.0);
            piece.beta.assign(degree + 1, 0.0);
          }
          if (pieces.size() == 1) wanted[loop][side] = pieces.front();
          else if (!libcdgbs::joinScalars(pieces, wanted[loop][side]))
            notes << "Side " << running << ": the alpha/beta functions of the sides merged into it cannot be "
                  << "joined (Bezier functions of one degree are needed); it keeps its ribbons.\n";
        }
    } else {
      notes << "The constraints of the ribbons belong to other sides and are not used.\n";
    }
    return wanted;
  }

  // Brings the ribbons of the sides in line with the constraints of `model`
  // and computes the blend functions if they are not up to date.  A patch
  // that has no constraints, and had none since it was loaded, is not touched.
  void constrain(const PatchModel& model, std::ostream& notes) {
    SurfGBS& surf = *surf_;
    const auto wanted = wantedScalars(model, notes);
    bool any = false;
    for (const auto& loop : wanted)
      for (const auto& scalars : loop) any = any || !scalars.empty();
    if (any || !surf.direction_ribbons.empty()) {
      for (std::size_t loop = 0; loop < wanted.size(); ++loop)
        for (std::size_t side = 0; side < wanted[loop].size(); ++side) {
          std::string problem;
          if (surf.set_constraint(loop, side, wanted[loop][side], &problem)) continue;
          surf.set_constraint(loop, side, libcdgbs::RibbonScalars());
          notes << "Constrained ribbons: " << problem << "; the side keeps its ribbon.\n";
        }
      std::string problem;
      if (!surf.apply_constraints(&problem))
        notes << "Constrained ribbons: " << problem << "; such a side keeps its ribbon.\n";
    }
    if (surf.blend_functions.empty() || surf.blend_functions.size() != surf.meshDomain.n_vertices())
      surf.compute_blend_functions();
  }

  // Evaluation::constraints and constraintStructure, and what the source
  // needs to know of them.
  ConstrainedSides describeConstraints(const PatchModel& model, const Settings& settings, Evaluation& result,
                                       std::ostream& notes) const {
    const SurfGBS& surf = *surf_;
    ConstrainedSides sides;
    std::size_t modelSides = 0;
    for (const auto& loop : model.loops) modelSides += loop.size();
    sides.parts.resize(modelSides);
    result.constraintStructure = sideStructure(surf.side_inputs);
    for (std::size_t loop = 0; loop < surf.ribbons.size(); ++loop)
      for (std::size_t side = 0; side < surf.ribbons[loop].size(); ++side) {
        const std::size_t running = result.constraints.size();
        Evaluation::Constraint& c = result.constraints.emplace_back();
        sides.constrained.push_back(0);
        const std::vector<std::size_t>& inputs = surf.side_inputs[loop][side];
        const SurfGBS::Ribbon& direction = surf.direction_ribbon(loop, side);
        const SurfGBS::Ribbon& ribbon = surf.ribbons[loop][side];
        const bool closed = surf.closed_side(loop);
        c.loop = int(loop);
        c.side = int(side);
        c.ribbon = ribbonIndex(model, int(loop), int(inputs.empty() ? side : inputs.front()));
        c.degree = int(ribbon.basisU().degree());
        c.columns = int(ribbon.numControlPoints()[0]);
        c.crossDegree = int(surf.input_cross_degree(loop, side));
        if (direction.numControlPoints()[1] != 2)
          c.unavailable = "its ribbon has " + std::to_string(direction.numControlPoints()[1]) +
                          " rows; a constrained ribbon has exactly two";
        else if (surf.periodic[loop] && !closed)
          c.unavailable = "a C1 loop of Bezier ribbons cannot be constrained";
        if (!c.unavailable.empty()) continue;

        const libcdgbs::RibbonScalars scalars = surf.side_scalars(loop, side);
        c.scalars = fromLib(scalars);
        c.given = loop < surf.constraints.size() && side < surf.constraints[loop].size() &&
                  !surf.constraints[loop][side].empty();
        c.constrained = !scalars.isIdentity();
        // (Left at exactly 1 and 0 for an unconstrained side.)
        if (c.constrained) {
          c.alphaRange = {std::numeric_limits<double>::max(), std::numeric_limits<double>::lowest()};
          c.betaRange = c.alphaRange;
        }
        constexpr int kProbes = 128;
        for (int i = 0; c.constrained && i <= kProbes; ++i) {
          const double s = double(i) / kProbes, alpha = scalars.alphaAt(s), beta = scalars.betaAt(s);
          c.alphaRange = {std::min(c.alphaRange[0], alpha), std::max(c.alphaRange[1], alpha)};
          c.betaRange = {std::min(c.betaRange[0], beta), std::max(c.betaRange[1], beta)};
        }

        // One control vector per independent coefficient, at its Greville
        // abscissa (those of a closed side wrapped into one period).
        const std::vector<double> greville = scalars.greville();
        const std::size_t count = std::min(scalars.freedom(), greville.size());
        for (std::size_t i = 0; i < count; ++i) {
          Evaluation::ControlVector& vector = c.vectors.emplace_back();
          vector.s = closed ? greville[i] - std::floor(greville[i]) : std::clamp(greville[i], 0.0, 1.0);
          Geometry::Point3D base(0.0, 0.0, 0.0);
          const Geometry::Vector3D derivative = surf.control_vector(loop, side, vector.s, &base);
          vector.base = fromGeom(base);
          vector.tip = fromGeom(base + derivative / double(c.crossDegree));
          Geometry::Vector3D d(0.0, 0.0, 0.0), rs(0.0, 0.0, 0.0);
          if (libcdgbs::directionFrame(direction, surf.deg_h[loop][side], vector.s, d, rs)) {
            const af::Vec3 normal = fromGeom(d).cross(fromGeom(rs));
            if (normal.norm() > 0) vector.normal = normal.normalized();
            if (d.norm() > 0) vector.direction = fromGeom(d).normalized();
            if (rs.norm() > 0) vector.tangent = fromGeom(rs).normalized();
          }
          vector.alpha = scalars.alphaAt(vector.s);
          vector.beta = scalars.betaAt(vector.s);
          vector.corner = !closed && (i == 0 || i + 1 == count);
        }

        if (loop < surf.constraint_reports.size() && side < surf.constraint_reports[loop].size()) {
          const libcdgbs::ConstrainedRibbonReport& report = surf.constraint_reports[loop][side];
          c.built = report.built;
          c.exact = report.exact;
          c.maxAngle = report.max_angle;
          c.meanAngle = report.mean_angle;
          c.refinements = int(report.refinements);
          c.withinTolerance = report.within_tolerance;
        }
        if (!c.withinTolerance)
          notes << "Side " << running << ": the tangent plane of the approximate ribbon is off by up to "
                << c.maxAngle << " degrees (the tolerance is " << settings.ng1Tolerance << ").\n";
        if (c.constrained && !(c.alphaRange[0] > 0))
          notes << "Side " << running << ": alpha is not positive everywhere, the ribbon turns over.\n";

        if (!c.constrained || !c.built) continue;
        sides.constrained.back() = 1;
        const double scale = surf.input_ribbon_scale(loop, side);
        for (std::size_t column = 0; column < ribbon.numControlPoints()[0]; ++column) {
          const Geometry::Point3D boundary = ribbon.controlPoint(column, 0);
          c.net[0].push_back(fromGeom(boundary));
          c.net[1].push_back(fromGeom(boundary + (ribbon.controlPoint(column, 1) - boundary) * scale));
        }
        for (std::size_t k = 0; k < inputs.size(); ++k) {
          const auto index = std::size_t(ribbonIndex(model, int(loop), int(inputs[k])));
          if (index >= sides.parts.size()) continue;
          const double n = double(inputs.size());
          sides.parts[index] = ConstrainedSides::Part{ribbon, double(k) / n, double(k + 1) / n,
                                                      surf.input_ribbon_scale(loop, side)};
        }
      }
    return sides;
  }

  // The domain of frame_ as the template functions of libcdgbs take it, with
  // the vertices of `patch` as its lift to 3D.
  libcdgbs::TemplateDomain templateInput(const Evaluation& patch) const {
    libcdgbs::TemplateDomain input = frame_->domain;
    for (const af::Vec3& p : patch.surface.points) input.world.push_back(toGeom(p));
    return input;
  }

  // libcdgbs's medial-axis template of the domain at `depth`, of the given
  // type.  It lives in the domain, so it is built once per frame, depth and
  // type; this takes several times longer than an interior update of the
  // patch.
  using TemplateKind = libcdgbs::MedialTemplateOptions::Type;
  struct BuiltTemplate {
    std::optional<libcdgbs::MedialTemplate> tpl;
    std::string error;  // why there is none
    std::vector<NetClass> classes;
  };
  const BuiltTemplate& builtTemplate(const Evaluation& patch, int depth, TemplateKind type) {
    const std::pair<int, int> key{depth, int(type)};
    const auto found = templates_.find(key);
    if (found != templates_.end()) return found->second;
    BuiltTemplate built;
    libcdgbs::MedialTemplateOptions options;
    options.depth = depth;
    // As libcdgbs's own template pipeline (evaluateTemplatePatchMesh).
    options.refinement = libcdgbs::MedialTemplateOptions::Refinement::Lattice;
    options.type = type;
    built.tpl = libcdgbs::buildMedialTemplate(templateInput(patch), options, &built.error);
    if (built.tpl) built.classes = templateClasses(*built.tpl);
    return templates_.emplace(key, std::move(built)).first->second;
  }

  // The medial-axis template of the domain, lifted to the patch as it is
  // now.  A failure is a note, not an error: the patch itself is fine.
  std::optional<Evaluation::Template> medialTemplate(const Evaluation& patch, int depth, TemplateKind type,
                                                     std::ostream& notes) {
    const BuiltTemplate& built = builtTemplate(patch, depth, type);
    if (!built.tpl) {
      notes << "No medial template of depth " << depth << ": " << built.error << "\n";
      return std::nullopt;
    }
    return liftedTemplate(*built.tpl, built.classes, patch);
  }

  // A template of the domain with the classes of its vertices, as it lies
  // on the patch.
  Evaluation::Template liftedTemplate(const libcdgbs::MedialTemplate& tpl, const std::vector<NetClass>& classes,
                                      const Evaluation& patch) const {
    const libcdgbs::TemplateDomain& domain = frame_->domain;
    Geometry::PointVector world;
    for (const af::Vec3& p : patch.surface.points) world.push_back(toGeom(p));
    Evaluation::Template result;
    const libcdgbs::DomainLocator locator(domain.points, domain.tris);
    result.vertexClasses = classes;
    for (const auto& vertex : tpl.vertices) {
      result.domainVertices.push_back(fromGeom(vertex.uv));
      result.surfaceVertices.push_back(fromGeom(locator.lift(world, vertex.uv)));
    }
    for (const auto& edge : tpl.edges)
      addPolyline(result, edge.polyline, edgeClass(classes[edge.a], classes[edge.b]), locator, world);
    return result;
  }

  // The TemplateGBS or HybridGBS patch at the vertices of the domain mesh,
  // and its control net (result.templateNet).  The steps and their order are
  // those of libcdgbs::evaluateTemplatePatchMesh(), with the library's
  // defaults for what the settings do not have; what depends on the domain
  // alone (template, rows, blending functions) is kept in stage_, so that an
  // interior change only repeats the control points and the evaluation.
  std::vector<af::Vec3> templatePatch(const PatchModel& model, const Settings& settings, Evaluation& result,
                                      std::ostream& notes) {
    using Interior = Settings::TemplateInterior;
    const bool hybrid = settings.type == PatchType::HybridGBS;
    const libcdgbs::TemplateDomain& domain = frame_->domain;
    const std::size_t vertices = domain.points.size();
    const libcdgbs::TemplatePatchOptions defaults;
    const TemplateKind type = settings.templateType == Settings::TemplateType::Auto     ? libcdgbs::templateTypeFor(*surf_)
                              : settings.templateType == Settings::TemplateType::Bezier ? TemplateKind::Bezier
                                                                                         : TemplateKind::BSpline;
    if (settings.templateInterior == Interior::Elevation && type != TemplateKind::Bezier)
      throw af::Error("the depth elevation of control points is for the Bezier type of template");
    if (surf_->blend_functions.size() != vertices) throw af::Error("the blend functions of the patch are missing");
    if (hybrid)
      for (const auto& loop : surf_->deg_h)
        for (std::size_t degree : loop)
          if (degree != std::size_t(settings.patchDepth))
            throw af::Error("the ribbons could not be given the depth of the template as their cross-degree");

    libcdgbs::MedialTemplateOptions medial;
    medial.depth = settings.patchDepth;
    medial.refinement = libcdgbs::MedialTemplateOptions::Refinement::Lattice;
    medial.type = type;
    std::string why;
    if (!stage_ || stage_->depth != settings.patchDepth || stage_->type != type) {
      auto stage = std::make_shared<TemplateStage>();
      stage->depth = settings.patchDepth;
      stage->type = type;
      auto tpl = libcdgbs::buildMedialTemplate(domain, medial, &why);
      if (!tpl) throw af::Error("no template of depth " + std::to_string(medial.depth) + ": " + why);
      stage->tpl = std::move(*tpl);
      auto layers = libcdgbs::templateLayers(stage->tpl, domain, &why);
      if (!layers) throw af::Error("the rows of the template: " + why);
      stage->layers = std::move(*layers);
      libcdgbs::TemplateBlendOptions blendOptions;
      blendOptions.type = type;
      blendOptions.mu = defaults.mu;
      blendOptions.interior_mu = defaults.interior_mu;
      auto blends = libcdgbs::templateBlendFunctions(stage->tpl, stage->layers, domain, blendOptions, &why);
      if (!blends) throw af::Error("the blending functions of the template: " + why);
      stage->blends = std::move(*blends);
      stage->classes = templateClasses(stage->tpl);
      for (const auto& entries : stage->layers.entries) {
        std::array<int, 3> place{std::numeric_limits<int>::max(), 0, 0};  // {row, side, column} while comparing
        for (const auto& entry : entries)
          place = std::min(place, std::array<int, 3>{entry.row, int(entry.side), entry.col});
        stage->places.push_back({place[1], place[0], place[2]});
      }
      stage->structure = structureOf(*stage);
      stage_ = std::move(stage);
      base_.reset();
    }
    const TemplateStage& stage = *stage_;
    const std::size_t count = stage.tpl.vertices.size();

    // The interior control points placed by hand, if they are of this template.
    std::vector<std::pair<std::size_t, Geometry::Point3D>> placed;
    if (model.templateStructure == stage.structure) {
      const auto& rows = stage.layers.rows;
      for (const auto& [place, point] : model.templatePoints) {
        const auto side = std::size_t(place[0]), row = std::size_t(place[1]), column = std::size_t(place[2]);
        if (place[0] < 0 || place[1] < 0 || place[2] < 0 || side >= rows.size() || row >= rows[side].size() ||
            column >= rows[side][row].size())
          continue;
        const std::size_t vertex = rows[side][row][column];
        if (vertex < count && stage.layers.layer[vertex] >= 2) placed.emplace_back(vertex, toGeom(point));
      }
    } else if (!model.templatePoints.empty()) {
      notes << "The interior control points placed by hand belong to another template and are not used.\n";
    }

    // Control points: the exterior from the ribbons, the interior as asked.
    const libcdgbs::TemplateBoundary boundary = surf_->template_boundary();
    libcdgbs::TemplateControlPoints cps;
    if (!libcdgbs::fitTemplateExterior(stage.layers, stage.blends, boundary, cps, nullptr, &why))
      throw af::Error("the exterior control points of the template: " + why);
    if (settings.templateInterior == Interior::Elevation) {
      if (!base_) {
        libcdgbs::MedialTemplateOptions baseOptions = medial;
        baseOptions.depth = 2;
        auto base = libcdgbs::buildMedialTemplate(domain, baseOptions, &why);
        if (!base) throw af::Error("depth elevation: " + why);
        base_ = std::move(*base);
      }
      if (!libcdgbs::elevateTemplateControlPoints(*base_, stage.tpl, stage.layers, domain, boundary, cps, &why))
        throw af::Error("depth elevation: " + why);
    } else {
      libcdgbs::TemplateInteriorOptions interior;
      interior.order = defaults.smoothing_order;
      interior.fixed = placed;
      if (!libcdgbs::placeTemplateInterior(stage.tpl, stage.layers, stage.blends, domain, interior, cps, &why))
        throw af::Error("the interior control points of the template: " + why);
    }
    // (Already in place after a smoothing; an elevation knows nothing of them.)
    std::vector<char> fixed(count, 0);
    for (const auto& [vertex, point] : placed) {
      fixed[vertex] = 1;
      cps.interior[vertex] = point;
    }

    // The exterior part, the guide fit, the patch.
    libcdgbs::TemplateExteriorPart exterior;
    if (hybrid) {
      if (!surf_->gbs_exterior_part(exterior)) throw af::Error("the blend functions of the patch are missing");
    } else {
      exterior = libcdgbs::templateExteriorPart(stage.layers, stage.blends, cps);
    }
    if (settings.templateInterior == Interior::GuideGBS || settings.templateInterior == Interior::GuideBiharmonic) {
      libcdgbs::Mesh guideMesh;
      const bool biharmonic = settings.templateInterior == Interior::GuideBiharmonic;
      if (!surf_->evaluate_mesh(guideMesh, true, biharmonic ? SurfGBS::BIHARMONIC : SurfGBS::GBS) ||
          guideMesh.n_vertices() != vertices)
        throw af::Error("the guide surface could not be evaluated");
      Geometry::PointVector guide;
      guide.reserve(vertices);
      for (std::size_t v = 0; v < vertices; ++v) {
        const auto& q = guideMesh.point(guideMesh.vertex_handle(static_cast<unsigned int>(v)));
        guide.emplace_back(q[0], q[1], q[2]);
      }
      if (!libcdgbs::fitHybridInteriorToGuide(stage.blends, exterior, guide, defaults.guide_regularization,
                                              cps.interior, &why, &fixed))
        throw af::Error("the fit to the guide surface: " + why);
    }
    const Geometry::PointVector points = libcdgbs::evaluateHybridPatch(stage.blends, cps.interior, exterior);
    if (points.size() != vertices) throw af::Error("the patch could not be evaluated");

    // The control net: an interior vertex at its control point, an exterior
    // one at the mean of its control points of the smallest row (as
    // libcdgbs::writeTemplateOBJ draws it).
    Evaluation::TemplateNet& net = result.templateNet.emplace();
    net.classes = stage.classes;
    net.places = stage.places;
    net.structure = stage.structure;
    net.placed.assign(fixed.begin(), fixed.end());
    for (std::size_t v = 0; v < count; ++v) {
      const int layer = stage.layers.layer[v];
      net.interior.push_back(layer >= 2);
      Geometry::Point3D point = cps.interior[v];
      if (layer < 2) {
        point = Geometry::Point3D(0.0, 0.0, 0.0);
        std::size_t copies = 0;
        for (const auto& entry : stage.layers.entries[v])
          if (entry.row == layer) {
            point += cps.exterior[entry.side][std::size_t(entry.row)][std::size_t(entry.col)];
            ++copies;
          }
        point = point / double(std::max<std::size_t>(copies, 1));
      }
      net.points.push_back(fromGeom(point));
    }
    for (const auto& edge : stage.tpl.edges) net.edges.push_back({af::Index(edge.a), af::Index(edge.b)});

    std::vector<af::Vec3> patch;
    patch.reserve(vertices);
    for (const Geometry::Point3D& p : points) patch.push_back(fromGeom(p));
    return patch;
  }

  // Adds a polyline in the domain to the segments of `result`, lifted to the patch.
  static void addPolyline(Evaluation::Template& result, const std::vector<Geometry::Point2D>& polyline, NetClass is,
                          const libcdgbs::DomainLocator& locator, const Geometry::PointVector& world) {
    std::vector<af::Vec3> lifted;
    for (const Geometry::Point2D& p : polyline) lifted.push_back(fromGeom(locator.lift(world, p)));
    for (std::size_t i = 0; i + 1 < lifted.size(); ++i) {
      result.domainSegments.insert(result.domainSegments.end(), {fromGeom(polyline[i]), fromGeom(polyline[i + 1])});
      result.surfaceSegments.insert(result.surfaceSegments.end(), {lifted[i], lifted[i + 1]});
      result.segmentClasses.push_back(is);
    }
  }

  // What Settings::templateOverlay asks for, under a template of the given
  // depth and type (see Evaluation::templateOverlay).
  std::optional<Evaluation::Template> templateOverlay(const Evaluation& patch, Settings::TemplateOverlay overlay,
                                                      int depth, TemplateKind type, std::ostream& notes) {
    using Overlay = Settings::TemplateOverlay;
    switch (overlay) {
      case Overlay::None: break;
      case Overlay::PreviousDepth:
        if (depth > 2) return medialTemplate(patch, depth - 1, type, notes);
        break;
      case Overlay::Base:
        if (depth > 2) return medialTemplate(patch, 2, type, notes);
        break;
      case Overlay::MedialAxis: {
        if (!axis_) {  // of the domain, like the templates: traced once per frame
          axisError_.clear();
          axis_ = libcdgbs::buildMedialAxisDisplay(templateInput(patch), false, &axisError_);
        }
        if (!*axis_) {
          notes << "No medial axis: " << axisError_ << "\n";
          break;
        }
        const libcdgbs::TemplateDomain& domain = frame_->domain;
        Geometry::PointVector world;
        for (const af::Vec3& p : patch.surface.points) world.push_back(toGeom(p));
        const libcdgbs::DomainLocator locator(domain.points, domain.tris);
        Evaluation::Template result;
        for (const auto& edge : (*axis_)->edges) addPolyline(result, edge.polyline, NetClass::Middle, locator, world);
        return result;
      }
    }
    return std::nullopt;
  }

  std::shared_ptr<SurfGBS> surf_;       // shared with the Evaluations made from it
  std::shared_ptr<const Frame> frame_;  // of surf_
  // What has been asked for of frame_ so far: its medial templates by depth,
  // and its medial axis (outer optional: traced; inner: unless that failed
  // with axisError_).
  std::map<std::pair<int, int>, BuiltTemplate> templates_;  // by depth and type
  std::optional<std::optional<libcdgbs::MedialAxisDisplay>> axis_;
  std::string axisError_;
  // TemplateGBS, HybridGBS: the template of the patch (see TemplateStage), and
  // its depth-2 base once a depth elevation has asked for it.
  std::shared_ptr<const TemplateStage> stage_;
  std::optional<libcdgbs::MedialTemplate> base_;
};

}  // namespace

std::unique_ptr<Backend> makeCdgbsBackend() { return std::make_unique<CdgbsBackend>(); }

}  // namespace patch
