// libcdgbs: the Generalized B-spline patch over a curved, possibly
// multiply connected domain.
//
// Its pipeline is  ribbons -> domain boundary (the loops developed into the
// plane) -> domain mesh (Triangle) -> local parameters s, h of every side
// (harmonic, by sparse solves) -> blend function of every control point ->
// surface points.  Everything before the last step depends on the ribbons
// through the boundary curves and, more weakly, their normals; an interior
// change repeats only the last step.
#include "backend.hh"
#include "bridge.hh"

#include <libcdgbs/MedialTemplate.hpp>
#include <libcdgbs/SurfGBS.hpp>
#include <libcdgbs/TemplatePatch.hpp>

#include <algorithm>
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

class CdgbsSource final : public Source {
public:
  CdgbsSource(std::shared_ptr<const SurfGBS> surf, std::shared_ptr<const Frame> frame, Ribbons ribbons)
      : surf_(std::move(surf)), frame_(std::move(frame)), ribbons_(std::move(ribbons)) {}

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
        af::TriMesh& strip = strips.emplace_back(ribbonStrip(along, across, patchOnLeft));
        for (int j = 0; j < across; ++j)
          for (int i = 0; i < along; ++i)
            strip.points[std::size_t(j * along + i)] =
                fromGeom(ribbon.eval(double(i) / (along - 1), length * j / (across - 1)));
      }
    }
    return strips;
  }

private:
  std::shared_ptr<const SurfGBS> surf_;  // for its blend functions, which interior changes leave alone
  std::shared_ptr<const Frame> frame_;
  // The ribbons of the model's sides.  (Those of surf_ are what the library
  // made of them — merged, elevated — and change with every update.)
  Ribbons ribbons_;
};

class CdgbsBackend final : public Backend {
public:
  Evaluation evaluate(const PatchModel& model, const Settings& settings, Change change) override {
    Quiet quiet;
    Input input(model, settings);
    if (change != Change::Interior || !surf_ || !updateRibbons(input)) rebuild(input, model, settings);

    // The patch is the blend-weighted mean of the control points
    // (SurfGBS::evaluate_mesh_gbs, without the copy of the mesh).
    libcdgbs::TemplateExteriorPart sums;
    surf_->gbs_exterior_part(sums);
    Evaluation result;
    const auto& domain = frame_->domain;
    std::size_t undefined = 0;
    for (std::size_t v = 0; v < domain.points.size(); ++v) {
      result.domain.push_back(fromGeom(domain.points[v]));
      if (sums.sum[v] > 0) {
        result.surface.points.push_back(fromGeom(sums.points[v] / sums.sum[v]));
      } else {  // as the library does: the vertex stays where it is in the domain
        result.surface.points.emplace_back(domain.points[v][0], domain.points[v][1], 0.0);
        ++undefined;
      }
    }
    for (const auto& t : domain.tris)
      result.surface.triangles.push_back({af::Index(t[0]), af::Index(t[1]), af::Index(t[2])});
    orientTriangles(result);
    for (const auto& side : domain.boundary) {
      auto& polyline = result.outline.emplace_back();
      for (const Geometry::Point2D& p : side) polyline.push_back(fromGeom(p));
    }

    std::ostringstream notes;
    if (undefined > 0) notes << "The blend sum is zero at " << undefined << " vertices.\n";
    if (settings.templateDepth > 0) {
      result.medialTemplate = medialTemplate(result, settings.templateDepth, notes);
      result.templateOverlay = templateOverlay(result, settings, notes);
    }
    result.warning = notes.str() + quiet.messages();
    while (!result.warning.empty() && result.warning.back() == '\n') result.warning.pop_back();
    result.hWidths = frame_->hWidths;
    result.source = std::make_shared<CdgbsSource>(surf_, frame_, std::move(input.ribbons));
    return result;
  }

private:
  // The whole pipeline up to the blend functions.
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
    surf->compute_blend_functions();
    frame_ = std::make_shared<Frame>(makeFrame(*surf, model));
    surf_ = std::move(surf);
    templates_.clear();
    axis_.reset();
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
    if (!input.load(scratch) || !sameShape(scratch.ribbons, surf_->ribbons)) return false;
    surf_->ribbons = std::move(scratch.ribbons);
    // The Displacement GBS correction is computed along with the blends.
    if (surf_->displacement) surf_->compute_blend_functions();
    return true;
  }

  // The domain of frame_ as the template functions of libcdgbs take it, with
  // the vertices of `patch` as its lift to 3D.
  libcdgbs::TemplateDomain templateInput(const Evaluation& patch) const {
    libcdgbs::TemplateDomain input = frame_->domain;
    for (const af::Vec3& p : patch.surface.points) input.world.push_back(toGeom(p));
    return input;
  }

  // libcdgbs's medial-axis template of the domain at `depth`.  It lives in
  // the domain, so it is built once per frame and depth; this takes several
  // times longer than an interior update of the patch.
  struct BuiltTemplate {
    std::optional<libcdgbs::MedialTemplate> tpl;
    std::string error;  // why there is none
  };
  const BuiltTemplate& builtTemplate(const Evaluation& patch, int depth) {
    const auto found = templates_.find(depth);
    if (found != templates_.end()) return found->second;
    BuiltTemplate built;
    libcdgbs::MedialTemplateOptions options;
    options.depth = depth;
    // As libcdgbs's own template pipeline (evaluateTemplatePatchMesh).
    options.refinement = libcdgbs::MedialTemplateOptions::Refinement::Lattice;
    options.type = libcdgbs::templateTypeFor(*surf_);
    built.tpl = libcdgbs::buildMedialTemplate(templateInput(patch), options, &built.error);
    return templates_.emplace(depth, std::move(built)).first->second;
  }

  // The medial-axis template of the domain, lifted to the patch as it is
  // now.  A failure is a note, not an error: the patch itself is fine.
  std::optional<Evaluation::Template> medialTemplate(const Evaluation& patch, int depth, std::ostream& notes) {
    const BuiltTemplate& built = builtTemplate(patch, depth);
    if (!built.tpl) {
      notes << "No medial template of depth " << depth << ": " << built.error << "\n";
      return std::nullopt;
    }
    const libcdgbs::MedialTemplate& tpl = *built.tpl;
    const libcdgbs::TemplateDomain& domain = frame_->domain;
    Geometry::PointVector world;
    for (const af::Vec3& p : patch.surface.points) world.push_back(toGeom(p));
    Evaluation::Template result;
    const libcdgbs::DomainLocator locator(domain.points, domain.tris);

    // The class of every vertex from its distances to the sides, counted in
    // template rows (-1: beyond the medial axis as seen from that side).
    const auto distances = libcdgbs::templateSideDistances(tpl);
    for (std::size_t v = 0; v < tpl.vertices.size(); ++v) {
      int nearest = std::numeric_limits<int>::max(), near = 0;
      for (const auto& ofSide : distances) {
        if (ofSide[v] < 0) continue;
        nearest = std::min(nearest, ofSide[v]);
        near += ofSide[v] <= 1;
      }
      const bool middle = tpl.depth % 2 == 0 && nearest == tpl.depth / 2;
      result.vertexClasses.push_back(middle      ? NetClass::Middle
                                     : near >= 2 ? NetClass::Corner
                                     : near == 1 ? NetClass::Outer
                                                 : NetClass::Interior);
      result.domainVertices.push_back(fromGeom(tpl.vertices[v].uv));
      result.surfaceVertices.push_back(fromGeom(locator.lift(world, tpl.vertices[v].uv)));
    }

    for (const auto& edge : tpl.edges)
      addPolyline(result, edge.polyline, edgeClass(result.vertexClasses[edge.a], result.vertexClasses[edge.b]),
                  locator, world);
    return result;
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

  // What Settings::templateOverlay asks for (see Evaluation::templateOverlay).
  std::optional<Evaluation::Template> templateOverlay(const Evaluation& patch, const Settings& settings,
                                                      std::ostream& notes) {
    using Overlay = Settings::TemplateOverlay;
    switch (settings.templateOverlay) {
      case Overlay::None: break;
      case Overlay::PreviousDepth:
        if (settings.templateDepth > 2) return medialTemplate(patch, settings.templateDepth - 1, notes);
        break;
      case Overlay::Base:
        if (settings.templateDepth > 2) return medialTemplate(patch, 2, notes);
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
  std::map<int, BuiltTemplate> templates_;
  std::optional<std::optional<libcdgbs::MedialAxisDisplay>> axis_;
  std::string axisError_;
};

}  // namespace

std::unique_ptr<Backend> makeCdgbsBackend() { return std::make_unique<CdgbsBackend>(); }

}  // namespace patch
