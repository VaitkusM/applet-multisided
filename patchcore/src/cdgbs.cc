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
#include "cdgbs_sources.hh"
#include "template_layout.hh"
#include "scalars.hh"

#include <libcdgbs/CornerCompatibility.hpp>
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
using namespace cdgbs;
namespace {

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
  std::string messages() const { return trimmed(messages_.str()); }
  /// The same as it was written, and a text without its final line breaks.
  std::string written() const { return messages_.str(); }
  static std::string trimmed(std::string text) {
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

CornerReport compatibleCorners(PatchModel& model, bool twists, bool derivatives) {
  CornerReport report;
  libcdgbs::CornerCompatibilityOptions options;
  options.twists = twists;
  options.derivatives = derivatives;
  bool any = false;
  for (auto& loop : model.loops) {
    if (loop.size() < 2 || loop[0].closed) continue;
    const bool ribbons = std::all_of(loop.begin(), loop.end(), [](const Side& side) { return side.rows.size() >= 2 && side.columns() >= 2; });
    if (!ribbons) continue;
    std::vector<SurfGBS::Ribbon> surfaces;
    std::vector<std::size_t> degrees;
    for (const Side& side : loop) {
      surfaces.push_back(toRibbon(side));
      degrees.push_back(side.crossDegree > 0 ? std::size_t(side.crossDegree) : SurfGBS::default_cross_degree(side.rows.size()));
    }
    const libcdgbs::CornerCompatibilityReport found = libcdgbs::makeCornersCompatible(surfaces, degrees, options);
    for (const auto& corner : found.corners) {
      if (corner.skipped) continue;
      ++report.corners;
      report.changed += corner.changed ? 1 : 0;
      report.derivativeGap = std::max(report.derivativeGap, corner.derivative_gap);
      report.twistGap = std::max(report.twistGap, corner.twist_gap);
      report.moved = std::max({report.moved, corner.derivative_move, corner.twist_move});
      const double least = std::min(corner.rate_a, corner.rate_b), most = std::max(corner.rate_a, corner.rate_b);
      report.rateMin = any ? std::min(report.rateMin, least) : least;
      report.rateMax = any ? std::max(report.rateMax, most) : most;
      any = true;
    }
    if (found.changed() == 0) continue;
    // (Only the second rows are changed.)
    for (std::size_t s = 0; s < loop.size(); ++s)
      for (std::size_t c = 0; c < loop[s].rows[1].size(); ++c) loop[s].rows[1][c] = fromGeom(surfaces[s].controlPoint(c, 1));
  }
  return report;
}

int mergeSmoothCorners(PatchModel& model, std::string* note, double angleTolerance, int continuity) {
  if (note) note->clear();
  if (model.net || model.spatch || model.loops.empty()) return 0;
  std::size_t before = 0;
  Ribbons ribbons;
  std::vector<std::vector<std::size_t>> crossDegrees;
  std::vector<bool> closedLoops;
  for (const auto& loop : model.loops) {
    if (loop.empty()) return 0;
    auto& ribbons_ = ribbons.emplace_back();
    auto& degrees = crossDegrees.emplace_back();
    for (const Side& side : loop) {
      if (side.rows.size() < 2 || side.columns() == 0) return 0;
      ribbons_.push_back(toRibbon(side));
      degrees.push_back(std::size_t(side.crossDegree));
      ++before;
    }
    closedLoops.push_back(loop[0].closed);
  }
  // The library merges as it loads; nothing else of it is used here.
  SurfGBS surf;
  SurfGBS::InputParams params;
  params.merge_smooth_corners = true;
  params.merge_angle_tolerance = angleTolerance;
  params.merge_continuity = std::clamp(continuity, 0, 2);
  {
    Quiet quiet;
    if (!surf.load_ribbons(ribbons, params, crossDegrees, nullptr, closedLoops)) return 0;
  }
  std::size_t after = 0;
  bool closedNow = false;
  for (std::size_t loop = 0; loop < surf.ribbons.size(); ++loop) {
    after += surf.ribbons[loop].size();
    closedNow = closedNow || (surf.periodic_ribbon[loop] && !closedLoops[loop]);
  }
  if (surf.ribbons.size() != model.loops.size() || (after == before && !closedNow)) return 0;

  std::ostringstream notes;
  const bool constrained =
      std::any_of(model.constraints.begin(), model.constraints.end(), [](const Scalars& c) { return !c.empty(); }) &&
      model.constraintStructure == sideStructure(model);
  const auto given = [&](std::size_t index) {
    return constrained && index < model.constraints.size() ? model.constraints[index] : Scalars{};
  };
  std::vector<std::vector<Side>> loops;
  std::vector<Scalars> constraints;
  std::size_t first = 0, running = 0;  // of the model's sides of the loop; of the merged side
  for (std::size_t loop = 0; loop < surf.ribbons.size(); first += model.loops[loop].size(), ++loop) {
    auto& sides = loops.emplace_back();
    const bool closed = surf.periodic_ribbon[loop];
    for (std::size_t s = 0; s < surf.ribbons[loop].size(); ++s, ++running) {
      const SurfGBS::Ribbon& ribbon = surf.ribbons[loop][s];
      const std::vector<std::size_t>& inputs = surf.side_inputs[loop][s];
      const Side& head = model.loops[loop][inputs.front()];
      Side side;
      side.degree = int(ribbon.basisU().degree());
      side.closed = closed;
      side.crossDegree = loop < surf.input_deg_h.size() && s < surf.input_deg_h[loop].size()
                             ? int(surf.input_deg_h[loop][s])
                             : head.crossDegree;
      side.multiplier = head.multiplier;
      if (inputs.size() == 1) side.handler = head.handler;
      side.segments = int(surf.num_segments[loop][s]);
      const std::size_t rows = ribbon.numControlPoints()[1];
      side.rows.resize(rows);
      if (closed) {
        Geometry::DoubleVector knots;
        Geometry::PointVector points;  // the distinct columns, one after the other
        SurfGBS::periodicRibbonData(ribbon, knots, points);
        side.knots.assign(knots.begin(), knots.end());
        for (std::size_t c = 0; c * rows < points.size(); ++c)
          for (std::size_t r = 0; r < rows; ++r) side.rows[r].push_back(fromGeom(points[c * rows + r]));
      } else {
        const auto& knots = ribbon.basisU().knots();
        side.knots.assign(knots.begin(), knots.end());
        for (std::size_t c = 0; c < ribbon.numControlPoints()[0]; ++c)
          for (std::size_t r = 0; r < rows; ++r) side.rows[r].push_back(fromGeom(ribbon.controlPoint(c, r)));
      }
      sides.push_back(std::move(side));

      // The scalar functions: those of the one side, or of the sides joined.
      std::vector<libcdgbs::RibbonScalars> pieces;
      std::size_t degree = 0;
      bool any = false;
      for (std::size_t input : inputs) {
        pieces.push_back(toLib(given(first + input)));
        if (!any && !pieces.back().empty()) degree = pieces.back().degree;
        any = any || !pieces.back().empty();
      }
      Scalars scalars;
      if (any && pieces.size() == 1) {
        scalars = given(first + inputs.front());
      } else if (any) {
        for (libcdgbs::RibbonScalars& piece : pieces)
          if (piece.empty()) piece = identityPiece(degree);
        libcdgbs::RibbonScalars joined;
        if (closed)
          notes << "Side " << running << ": the alpha/beta functions of the sides merged into this closed side are "
                << "not joined; it has its ribbons as they are.\n";
        else if (libcdgbs::joinScalars(pieces, joined))
          scalars = fromLib(joined);
        else
          notes << "Side " << running << ": the alpha/beta functions of the sides merged into it cannot be "
                << "joined (they need one degree); it has its ribbons as they are.\n";
      }
      constraints.push_back(std::move(scalars));
    }
  }
  model.loops = std::move(loops);
  if (std::any_of(constraints.begin(), constraints.end(), [](const Scalars& c) { return !c.empty(); })) {
    model.constraints = std::move(constraints);
    model.constraintStructure = sideStructure(model);
  } else {
    model.constraints.clear();
    model.constraintStructure = 0;
  }
  model.templatePoints.clear();
  model.templateStructure = 0;
  if (note) {
    *note = notes.str();
    while (!note->empty() && note->back() == '\n') note->pop_back();
  }
  return closedNow && after == before ? 1 : int(before - after);
}

namespace {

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
      auto& parts = segments.emplace_back();
      for (const Side& side : loop) {
        ribbons_.push_back(toRibbon(side));
        degrees.push_back(std::size_t(side.crossDegree));
        parts.push_back(std::size_t(std::max(side.segments, 1)));
        length += sideLength(ribbons_.back());
        count += parts.back();  // (the mean length is that of the ribbons of the file)
      }
      closedLoops.push_back(loop[0].closed);
    }
    if (!(length > 0)) throw af::Error("the boundary of the patch has no length");
    // libcdgbs takes the edge length of the domain mesh in model units.
    params.target_length = length / double(count) / settings.resolution;
    params.use_h_widths = settings.hWidths != HWidths::Off;
    params.restrict_params = settings.hWidths == HWidths::KnotSpans;  // (they replace the others)
    // (1/2 is the identity; the library's own default, 0, deforms.)
    params.deform_value = settings.deformParameters ? std::clamp(settings.deformValue, Settings::kMinDeformValue, Settings::kMaxDeformValue) : 0.5;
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
    params.ng1_keep_end_derivatives = settings.ng1KeepEndDerivatives;
    // The sides are those of the model: smooth corners are merged when a
    // file is read, if at all (patch::mergeSmoothCorners).
    params.merge_smooth_corners = false;
    // The domain.  (Everything clamped into its range: see Settings.)
    params.arclength_sampling = settings.arcLengthSampling;
    params.uniform_hole_sampling = settings.uniformHoleSampling;
    switch (settings.holePlacement) {
      case Settings::HolePlacement::Projected: params.global_inner_loop_scale = 1.0; break;
      case Settings::HolePlacement::Scaled:
        params.global_inner_loop_scale = std::clamp(settings.holeScale, Settings::kMinHoleScale, 1.0);
        break;
      case Settings::HolePlacement::Fitted: params.global_inner_loop_scale = 0.0; break;
    }
    const Settings::HoleFit& fit = settings.holeFit;
    params.hole_fit.max_iterations = std::clamp(fit.iterations, 0, Settings::HoleFit::kMaxIterations);
    params.hole_fit.damping = std::clamp(fit.damping, Settings::HoleFit::kMinDamping, Settings::HoleFit::kMaxDamping);
    params.hole_fit.step_tolerance = std::clamp(fit.stepTolerance, 0.0, 1.0);
    params.hole_fit.cost_tolerance = std::clamp(fit.costTolerance, 0.0, 1.0);
    params.hole_fit.relative = fit.relative;
    params.hole_fit.rotate = fit.rotate;
    params.hole_fit.diameter_stride = std::size_t(std::clamp(fit.diameterStride, 0, Settings::HoleFit::kMaxStride));
    params.mesh_min_angle = std::clamp(settings.meshMinAngle, 0.0, Settings::kMaxMeshAngle);
    params.mesh_area_factor = std::clamp(settings.meshAreaFactor, Settings::kMinMeshArea, Settings::kMaxMeshArea);
    params.domain_type = settings.domainShape == Settings::DomainShape::Polygonal ? SurfGBS::POLYGONAL
                         : settings.domainShape == Settings::DomainShape::Regular ? SurfGBS::REGULAR
                                                                                  : SurfGBS::CURVED;
    params.simple_domain_min_bulge = std::clamp(settings.simpleDomainMinBulge, 0.0, Settings::kMaxMinBulge);
    params.simple_domain_min_reverse_bulge = std::clamp(settings.simpleDomainMinReverseBulge, 0.0, Settings::kMaxMinBulge);
    params.simple_domain_min_ellipse = std::clamp(settings.simpleDomainMinEllipse, 0.0, Settings::kMaxMinEllipse);
    params.simple_domain_fit = settings.simpleDomainFit == Settings::ParabolaFit::Distance
                                   ? libcdgbs::SimpleDomain::Options::Fit::Distance
                                   : libcdgbs::SimpleDomain::Options::Fit::Parameter;
    params.simple_domain_arc_samples = settings.simpleDomainArcSamples;
  }

  // (The parts of the sides that were merged when the file was read: the
  // library keeps them for the sides it merges itself, and is told here.)
  bool load(SurfGBS& surf) const {
    if (!surf.load_ribbons(ribbons, params, crossDegrees, nullptr, closedLoops)) return false;
    if (std::any_of(segments.begin(), segments.end(), [](const auto& loop) {
          return std::any_of(loop.begin(), loop.end(), [](std::size_t n) { return n > 1; });
        })) {
      surf.num_segments = segments;
      surf.init_data();
    }
    return true;
  }
  std::vector<std::vector<std::size_t>> segments;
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
        // Edges whose bounding boxes are apart do not cross.  (This is not
        // only for speed: for two edges of one straight side — a simplified
        // domain is made of such — the four orientations below are rounding
        // errors of either sign.)
        if (std::max(a.x(), b.x()) < std::min(c.x(), d.x()) || std::max(c.x(), d.x()) < std::min(a.x(), b.x()) ||
            std::max(a.y(), b.y()) < std::min(c.y(), d.y()) || std::max(c.y(), d.y()) < std::min(a.y(), b.y()))
          continue;
        if (orientation(a, b, c) * orientation(a, b, d) < 0 && orientation(c, d, a) * orientation(c, d, b) < 0)
          throw af::Error("the domain of the patch intersects itself: the boundary loop cannot be "
                          "developed into the plane without overlap");
      }
  }
}

Frame makeFrame(const SurfGBS& surf, const PatchModel& model) {
  Frame frame;
  if (!surf.template_domain(frame.domain)) throw af::Error("the domain of the patch could not be constructed");
  frame.loops = frame.domain.loops;
  // (TemplateDomain leaves `loops` empty for a single loop with corners.)
  if (frame.loops.empty()) frame.loops.push_back({0, surf.num_sides[0], false});

  // The sides of the patch are those of the model, column for column:
  // smooth corners are merged in the model, if at all (mergeSmoothCorners()),
  // and never by the library here.
  frame.outerSides.resize(model.loops[0].size());
  for (std::size_t side = 0; side < frame.outerSides.size(); ++side) frame.outerSides[side] = {side, 0};

  // (A closed loop is one side for the library as for the frame.)
  for (const auto& loop : surf.h_widths)
    for (const auto& widths : loop) frame.hWidths.push_back(surf.h_widths_in_effect() ? widths : std::array{1.0, 1.0});
  // The deformation of each side's parameters: the h of the centre of its
  // deformation spline (libcdgbs puts it into control point (1, 1), h first);
  // 1/2 is the identity.
  for (std::size_t loop = 0; loop < surf.side_deformed.size(); ++loop)
    for (std::size_t side = 0; side < surf.side_deformed[loop].size(); ++side)
      frame.deformValues.push_back(surf.side_deformed[loop][side] ? surf.deform_splines[loop][side].controlPoint(1, 1)[0]
                                                                  : 0.5);
  return frame;
}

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

// A number that tells templates of different structure apart (FNV-1a over
// the depth, the type and the rows and columns of every side).  The numbering
// of the vertices is not part of it: that depends on the mesh of the domain.
std::uint64_t structureOf(const TemplateStage& stage) {
  Fingerprint print;
  print.add(std::uint64_t(stage.depth));
  print.add(std::uint64_t(stage.type));
  print.add(stage.layers.rows.size());
  for (const auto& rows : stage.layers.rows) {
    print.add(rows.size());
    print.add(rows.empty() ? 0 : rows[0].size());
  }
  return print.value();
}

class CdgbsBackend final : public Backend {
public:
  Evaluation evaluate(const PatchModel& model, const Settings& settings, Change change, bool deformationOnly) override {
    Quiet quiet;
    Input input(model, settings);
    // What the library said while the domain was built: said again by an evaluation that
    // keeps the domain for another deformation, which is to give what one in full gives.
    std::string saidBefore;
    if (deformationOnly && surf_ && frame_) {
      redeform(input, model, settings);
      saidBefore = saidOfDomain_;
    } else if (change != Change::Interior || !surf_ || !updateRibbons(input)) {
      rebuild(input, model, settings);
      saidOfDomain_ = quiet.written();
    }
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
    } else if (settings.type == PatchType::CurvedDomainBiharmonic) {
      // The library solves for the surface on the mesh of the domain.  (It
      // reports a failed factorization on its message stream and goes on:
      // what comes out is looked at.)
      libcdgbs::Mesh mesh;
      if (!surf_->evaluate_mesh_biharmonic(mesh, true) || mesh.n_vertices() != domain.points.size())
        throw af::Error("the biharmonic surface could not be evaluated");
      result.surface.points.reserve(domain.points.size());
      for (std::size_t v = 0; v < domain.points.size(); ++v) {
        const auto& q = mesh.point(mesh.vertex_handle(static_cast<unsigned int>(v)));
        result.surface.points.emplace_back(q[0], q[1], q[2]);
        if (!result.surface.points.back().allFinite())
          throw af::Error("the biharmonic surface could not be evaluated: its linear system has no solution");
      }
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
      // For display: the template of the patch if it has one and that is
      // wanted, else the one of the depth asked for (of the patch's type).
      const bool ofPatch = withTemplate && settings.templateOfPatch;
      const auto type = withTemplate ? ofDomain_.stage->type : libcdgbs::templateTypeFor(*surf_);
      const int depth = ofPatch ? ofDomain_.stage->depth : settings.templateDepth;
      if (settings.templateShown)
        result.medialTemplate = ofPatch ? liftedTemplate(ofDomain_.stage->tpl, ofDomain_.stage->classes, result)
                                        : medialTemplate(result, depth, type, notes);
      const auto& under = settings.templateOverlays;
      if (under.previousDepth && depth > 2)
        result.templateOverlays.previousDepth = medialTemplate(result, depth - 1, type, notes);
      if (under.base) result.templateOverlays.base = medialTemplate(result, 2, type, notes);
      if (under.medialAxis) result.templateOverlays.medialAxis = medialAxis(result, notes);
      if (under.atMaxima) {
        if (ofPatch) {
          const TemplateStage& stage = *ofDomain_.stage;
          if (!ofDomain_.stageMaxima) ofDomain_.stageMaxima = cdgbs::blendMaxima(stage.tpl, stage.blends, frame_->domain);
          result.templateOverlays.atMaxima = liftedTemplate(stage.tpl, stage.classes, result, &*ofDomain_.stageMaxima);
        } else {
          result.templateOverlays.atMaxima = templateAtLayout(result, depth, type, 0, notes);
        }
      }
      if (under.atDomainFit) {
        if (ofPatch) {
          const TemplateStage& stage = *ofDomain_.stage;
          if (const cdgbs::Layout* fitted = stageDomainFit())
            result.templateOverlays.atDomainFit = liftedTemplate(stage.tpl, stage.classes, result, fitted);
          else notes << "No template fitted to the domain: " << ofDomain_.stageFitError << "\n";
        } else {
          result.templateOverlays.atDomainFit = templateAtLayout(result, depth, type, 1, notes);
        }
      }
      if (under.atNodes) {
        if (ofPatch) {
          const TemplateStage& stage = *ofDomain_.stage;
          result.templateOverlays.atNodes = liftedTemplate(stage.tpl, stage.classes, result, &stageNodes());
        } else {
          result.templateOverlays.atNodes = templateAtLayout(result, depth, type, 2, notes);
        }
      }
    }
    result.hWidths = frame_->hWidths;
    result.deformValues = frame_->deformValues;
    result.domainShape = frame_->domainShape;
    result.domainShapeProblem = frame_->domainShapeProblem;
    result.domainPolygon = frame_->domainPolygon;
    if (!result.domainShapeProblem.empty())
      notes << "The domain is not a polygon (" << result.domainShapeProblem << "): the curved domain is used.\n";
    result.simpleDomain = frame_->simpleDomain;
    if (result.simpleDomain && !result.simpleDomain->applied)
      notes << "The domain was not simplified (" << result.simpleDomain->problem << "): the curved domain is used.\n";
    if (result.simpleDomain) {
      for (const auto& repair : result.simpleDomain->repairs) {
        notes << "Side " << repair.side << " of the simplified domain, a parabola that bulges out of the domain, was ";
        if (repair.lambda > 0) notes << "pulled towards its chord (lambda = " << repair.lambda << ")";
        else notes << "made its chord";
        notes << (repair.behindNormal ? ": it passed behind the normal at one of its ends.\n" : ": a zone node of its distance was in the domain.\n");
      }
    }
    result.implicitParameters = frame_->implicitParameters;
    if (result.implicitParameters && !result.implicitParameters->applied)
      notes << "No implicit parameters (" << result.implicitParameters->problem << "): the harmonic ones are used.\n";
    ConstrainedSides constrained = describeConstraints(model, settings, result, notes);
    result.warning = notes.str() + Quiet::trimmed(saidBefore + quiet.written());
    while (!result.warning.empty() && result.warning.back() == '\n') result.warning.pop_back();
    CdgbsSource gbs(surf_, frame_, std::move(input.ribbons), std::move(constrained));
    if (withTemplate)
      result.source = std::make_shared<TemplateSource>(std::move(gbs), frame_, ofDomain_.stage,
                                                       settings.type == PatchType::HybridGBS);
    else if (settings.type == PatchType::CurvedDomainBiharmonic)
      result.source = std::make_shared<BiharmonicSource>(std::move(gbs));
    else result.source = std::make_shared<CdgbsSource>(std::move(gbs));
    return result;
  }

  std::vector<Placement> place(PatchModel& model, bool alphaOnly, int pinnedEnds) override {
    if (!surf_) throw af::Error("the patch has not been evaluated");
    Quiet quiet;
    SurfGBS& surf = *surf_;
    // The library sets the scalars it finds as the constraints of the sides;
    // they go to the model instead, and its state stays that of the evaluation.
    const auto before = surf.constraints;
    SurfGBS::InitialPlacementOptions options;
    options.alpha_only = alphaOnly;
    options.pinned_ends = std::size_t(pinnedEnds);
    std::string problem;
    const bool all = surf.compute_initial_placement(options, &problem);
    std::vector<Placement> report;
    // The constraints of the model's sides: what it has, with the scalars of
    // the placed sides written over it (split, where sides were merged).
    std::size_t modelSides = 0;
    for (const auto& loop : model.loops) modelSides += loop.size();
    std::vector<Scalars> constraints(modelSides);
    if (model.constraintStructure == sideStructure(model))
      for (std::size_t i = 0; i < modelSides && i < model.constraints.size(); ++i) constraints[i] = model.constraints[i];
    bool any = false, placed = false;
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
        if (placement.placed) {
          const std::vector<std::size_t>& inputs = surf.side_inputs[loop][side];
          std::vector<libcdgbs::RibbonScalars> pieces{surf.constraints[loop][side]};
          if (inputs.size() > 1 && !libcdgbs::splitScalars(surf.constraints[loop][side], inputs.size(), pieces)) {
            placement.placed = false;
            placement.note = "its scalar functions could not be split over the sides merged into it";
          } else {
            for (std::size_t k = 0; k < inputs.size() && k < pieces.size(); ++k)
              constraints[std::size_t(ribbonIndex(model, int(loop), int(inputs[k])))] = fromLib(pieces[k]);
          }
        }
        any = any || placement.placed || !placement.note.empty();
        placed = placed || placement.placed;
      }
    surf.constraints = before;
    // (Nothing was looked at: the library says why for the patch as a whole.)
    if (!all && !any)
      for (Placement& placement : report) placement.note = problem;
    // (Nothing placed: the model keeps what it has, whatever sides that is for.)
    if (placed) {
      model.constraints = std::move(constraints);
      model.constraintStructure = sideStructure(model);
    }
    return report;
  }

private:
  // The whole pipeline up to the local parameters.
  void rebuild(const Input& input, const PatchModel& model, const Settings& settings) {
    auto surf = std::make_shared<SurfGBS>();
    if (!input.load(*surf)) throw af::Error("a closed side of the patch is not a valid periodic ribbon");
    surf->compute_domain_boundary();
    // The simplified domain takes the place of the developed one before
    // anything is measured on it.  (Asked for here and not through
    // InputParams, which does the same: a refusal is then told once, by
    // Evaluation::simpleDomain, in the words of this applet.)
    std::optional<Evaluation::SimpleDomain> simple;
    const bool implicit = settings.localParameters == Settings::LocalParameters::Implicit;
    if (settings.simpleDomain || implicit) {
      simple.emplace();
      if (settings.simpleDomainShape) {
        // Curves set by hand in place of the fitted ones.
        libcdgbs::SimpleDomainGiven given;
        for (const auto& side : settings.simpleDomainShape->sides) {
          auto& copy = given.sides.emplace_back();
          copy.parabola = side.parabola;
          for (std::size_t k = 0; k < 3; ++k) copy.points[k] = Eigen::Vector3d(side.points[k].x(), side.points[k].y(), 0.0);
        }
        for (const auto& hole : settings.simpleDomainShape->holes)
          given.holes.push_back({Eigen::Vector3d(hole.center.x(), hole.center.y(), 0.0), hole.radius, hole.otherRadius, hole.axisAngle});
        surf->simple_domain_given = std::move(given);
      }
      // (Before the domain is simplified: with the overlap of the note, zone nodes are repaired
      // -- for the capped distance, which is the one that has them.)
      surf->implicit_reversed_distance = settings.implicitReversedDistance == Settings::ImplicitReversedDistance::Straightened
                                             ? libcdgbs::SimpleDomain::ReversedDistance::Straightened
                                             : libcdgbs::SimpleDomain::ReversedDistance::Capped;
      surf->implicit_reversed_overlap = settings.implicitReversedOverlap == Settings::ImplicitReversedOverlap::Quarters
                                            ? libcdgbs::SimpleDomain::ReversedOverlap::Quarters
                                            : libcdgbs::SimpleDomain::ReversedOverlap::Normals;
      simple->applied = surf->simplify_domain(&simple->problem);
      // (Curves that were given and cannot be used are an error, not a reason to go on with
      // the curved domain: who set them wants to know, and keep what there was.)
      if (settings.simpleDomainShape && !simple->applied) throw af::Error(simple->problem);
      if (simple->applied) {
        surf->compute_auto_h_widths(30.0, 2.0);  // as compute_domain_boundary() does, on the new curves
        for (const auto& side : surf->simple_domain_shape.sides) {
          auto& copy = simple->sides.emplace_back();
          copy.parabola = side.parabola;
          for (std::size_t k = 0; k < 3; ++k) copy.points[k] = af::Vec2(side.points[k].x(), side.points[k].y());
          copy.reversed = side.reversed(surf->simple_domain_shape.perimeter_inward);
        }
        for (const auto& hole : surf->simple_domain_shape.holes)
          simple->holes.push_back({af::Vec2(hole.center.x(), hole.center.y()), hole.radius, hole.turn < 0, hole.ellipse, hole.semiMajor(),
                                   hole.semiMinor(), hole.axisAngle()});
        for (const auto& repair : surf->simple_domain_shape.repairs)
          simple->repairs.push_back({repair.side, repair.lambda, repair.behind_normal, repair.zone_node});
      }
    }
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
    setDeformation(*surf, settings);
    std::optional<Evaluation::ImplicitParameters> implicitParameters;
    bool computed = false;
    if (implicit) {
      surf->implicit_parameters = true;
      surf->implicit_distance = settings.implicitDistance == Settings::ImplicitDistance::Euclidean
                                    ? libcdgbs::SimpleDomain::Distance::Euclidean
                                : settings.implicitDistance == Settings::ImplicitDistance::Radial
                                    ? libcdgbs::SimpleDomain::Distance::Radial
                                    : libcdgbs::SimpleDomain::Distance::Algebraic;
      surf->implicit_line_distance = settings.implicitSmoothLines ? libcdgbs::SimpleDomain::LineDistance::Smooth
                                                                  : libcdgbs::SimpleDomain::LineDistance::Segment;
      surf->implicit_reversed_cap = settings.implicitReversedCap == Settings::ImplicitReversedCap::Sinus
                                        ? libcdgbs::SimpleDomain::ReversedCap::Sinus
                                        : libcdgbs::SimpleDomain::ReversedCap::Blend;
      surf->implicit_reversed_seam = settings.implicitReversedSeam == Settings::ImplicitReversedSeam::Power
                                         ? libcdgbs::SimpleDomain::ReversedSeam::Power
                                         : libcdgbs::SimpleDomain::ReversedSeam::Band;
      surf->implicit_reversed_reach = std::clamp(settings.implicitReversedReach, Settings::kMinReversedReach, Settings::kMaxReversedReach);
      surf->implicit_reversed_continuation = settings.implicitReversedContinuation == Settings::ImplicitReversedContinuation::Faded
                                                 ? libcdgbs::SimpleDomain::ReversedContinuation::Faded
                                                 : libcdgbs::SimpleDomain::ReversedContinuation::Tangent;
      surf->implicit_reversed_band = std::clamp(settings.implicitSeamBand, Settings::kMinSeamBand, Settings::kMaxSeamBand);
      surf->implicit_reversed_delta_power = std::clamp(settings.implicitDeltaPower, Settings::kMinDeltaPower, Settings::kMaxDeltaPower);
      surf->implicit_pullback = std::clamp(settings.implicitPullback, 0.0, 10.0);
      surf->implicit_far_sides = settings.implicitFarSides == Settings::ImplicitFarSides::M8 ? libcdgbs::SimpleDomain::FarSides::M8
                                                                                           : libcdgbs::SimpleDomain::FarSides::Pullback;
      surf->implicit_hole_distance = settings.implicitHoleDistance == Settings::ImplicitHoleDistance::Euclidean
                                         ? libcdgbs::SimpleDomain::HoleDistance::Euclidean
                                     : settings.implicitHoleDistance == Settings::ImplicitHoleDistance::Algebraic
                                         ? libcdgbs::SimpleDomain::HoleDistance::Algebraic
                                     : settings.implicitHoleDistance == Settings::ImplicitHoleDistance::AlgebraicGradient
                                         ? libcdgbs::SimpleDomain::HoleDistance::AlgebraicGradient
                                         : libcdgbs::SimpleDomain::HoleDistance::Radial;
      surf->implicit_hole_weight = settings.implicitHoleWeight == Settings::ImplicitHoleWeight::Square
                                       ? libcdgbs::SimpleDomain::HoleWeight::Square
                                       : libcdgbs::SimpleDomain::HoleWeight::Partner;
      surf->implicit_hole_partner = std::clamp(settings.implicitHolePartner, 0.0, Settings::kMaxHolePartner);
      surf->implicit_cut_fade = std::clamp(settings.implicitCutFade, 0.0, 1.0);
      surf->implicit_angle_weighted_corners = settings.implicitCornerAngles;
      surf->implicit_line_blend_order = std::clamp(settings.implicitLineOrder, 1, Settings::kMaxBlendOrder);
      surf->implicit_parabola_blend_order = std::clamp(settings.implicitParabolaOrder, 1, Settings::kMaxBlendOrder);
      surf->implicit_cut_fade_order = std::clamp(settings.implicitCutFadeOrder, 1, Settings::kMaxBlendOrder);
      surf->implicit_calibration_order = std::clamp(settings.implicitCalibrationOrder, 2, Settings::kMaxCalibrationOrder);
      surf->implicit_side_parameter = settings.implicitS == Settings::ImplicitS::Foot
                                          ? libcdgbs::SimpleDomain::SideParameter::Foot
                                      : settings.implicitS == Settings::ImplicitS::Confocal
                                          ? libcdgbs::SimpleDomain::SideParameter::Confocal
                                      : settings.implicitS == Settings::ImplicitS::ConfocalBezier
                                          ? libcdgbs::SimpleDomain::SideParameter::ConfocalBezier
                                      : settings.implicitS == Settings::ImplicitS::ConfocalShepard
                                          ? libcdgbs::SimpleDomain::SideParameter::ConfocalShepard
                                      : settings.implicitS == Settings::ImplicitS::Calibrated
                                          ? libcdgbs::SimpleDomain::SideParameter::Calibrated
                                          : libcdgbs::SimpleDomain::SideParameter::Blended;
      surf->implicit_reparameterization =
          settings.implicitReparameterization == Settings::ImplicitReparameterization::Parabola
              ? libcdgbs::SimpleDomain::Reparameterization::Parabola
          : settings.implicitReparameterization == Settings::ImplicitReparameterization::ArcLength
              ? libcdgbs::SimpleDomain::Reparameterization::ArcLength
          : settings.implicitReparameterization == Settings::ImplicitReparameterization::Ribbon
              ? libcdgbs::SimpleDomain::Reparameterization::Ribbon
              : libcdgbs::SimpleDomain::Reparameterization::None;
      surf->implicit_shepard_power =
          std::clamp(settings.implicitShepardPower, Settings::kMinShepardPower, Settings::kMaxShepardPower);
      surf->implicit_deviation_threshold = std::clamp(settings.implicitDeviationThreshold, 0.0, 1.0);
      surf->implicit_arc_length = settings.implicitArcLength;
      surf->implicit_blend_power =
          std::clamp(settings.implicitBlendPower, Settings::kMinBlendPower, Settings::kMaxBlendPower);
      surf->implicit_foot_softness = std::clamp(settings.implicitFootSoftness, 0.0, Settings::kMaxFootSoftness);
      // The library says on std::cerr when it falls back to the harmonic
      // parameters; Evaluation::implicitParameters tells that, for every
      // evaluation on this domain, so that line is left out of the messages.
      std::string said;
      {
        Quiet inner;
        computed = surf->compute_local_parameters();
        said = inner.messages();
      }
      std::istringstream lines(said);
      for (std::string line; std::getline(lines, line);)
        if (line.rfind("Warning: no implicit parameters", 0) != 0) std::cerr << line << "\n";
      implicitParameters.emplace();
      implicitParameters->applied = surf->implicit_parameters_applied;
      implicitParameters->problem = surf->implicit_parameters_problem;
      // (The deviations of the sides, which say where the confocal parameter is mixed in; and the
      // functions that re-parameterize s: which sides have one, and how close the fits are.
      // The library works both out anew when asked: once here.)
      const bool confocalForm = settings.implicitS == Settings::ImplicitS::ConfocalBezier ||
                                settings.implicitS == Settings::ImplicitS::ConfocalShepard;
      const bool splines = settings.implicitReparameterization != Settings::ImplicitReparameterization::None;
      const bool calibrated = settings.implicitS == Settings::ImplicitS::Calibrated;
      if (implicitParameters->applied && (confocalForm || splines || calibrated)) {
        const auto options = surf->implicit_parameter_options();
        if (calibrated)
          for (const auto& c : options.side_calibration) implicitParameters->sideCalibrations.push_back({c.applied, c.residual});
        if (confocalForm) implicitParameters->sideDeviations = options.side_deviation;
        if (splines)
          for (const auto& spline : options.side_spline) implicitParameters->sideSplines.push_back({spline.applied, spline.residual});
      }
    } else {
      computed = surf->compute_local_parameters();
    }
    if (!computed) throw af::Error("the local parameters of the patch could not be computed");
    // (The blend functions follow in constrain(), once the ribbons are final.)
    Frame frame = makeFrame(*surf, model);
    // (A polygon was made by compute_domain_boundary(), if one was asked for and there is one.)
    frame.domainShape = surf->domain_type_applied == SurfGBS::POLYGONAL ? Settings::DomainShape::Polygonal
                        : surf->domain_type_applied == SurfGBS::REGULAR ? Settings::DomainShape::Regular
                                                                        : Settings::DomainShape::Curved;
    frame.domainShapeProblem = surf->domain_type_problem;
    for (const auto& corner : surf->domain_polygon) frame.domainPolygon.emplace_back(corner.x(), corner.y());
    frame.simpleDomain = std::move(simple);
    frame.implicitParameters = std::move(implicitParameters);
    frame_ = std::make_shared<Frame>(std::move(frame));
    surf_ = std::move(surf);
    ofDomain_ = {};  // all that was built for the previous domain
  }

  // Another deformation of the local parameters on the domain as it is: the last step of
  // compute_local_parameters() again, and what follows it.  On a copy of the library's
  // state, as rebuild() makes a new one: an evaluation made before keeps what it refers to,
  // also if this one fails later.
  void redeform(const Input& input, const PatchModel& model, const Settings& settings) {
    auto surf = std::make_shared<SurfGBS>(*surf_);
    surf->deform_value = input.params.deform_value;
    surf->deform_centers.clear();
    setDeformation(*surf, settings);
    // (The centres as load_ribbons() leaves them, the identity: compute_deformed_parameters()
    // sets those of the sides it deforms.)
    for (std::size_t loop = 0; loop < surf->deform_splines.size(); ++loop)
      for (std::size_t side = 0; side < surf->deform_splines[loop].size(); ++side) {
        surf->deform_splines[loop][side].controlPoint(1, 1) = {0.5, 0.5, 0.0};
        surf->side_deformed[loop][side] = false;
      }
    if (!surf->compute_deformed_parameters()) throw af::Error("the local parameters of the patch could not be computed");
    // (The blend functions follow in constrain(), as after rebuild().)
    surf->blend_functions.clear();
    Frame frame = makeFrame(*surf, model);
    frame.domainShape = frame_->domainShape;
    frame.domainShapeProblem = frame_->domainShapeProblem;
    frame.domainPolygon = frame_->domainPolygon;
    frame.simpleDomain = frame_->simpleDomain;
    frame.implicitParameters = frame_->implicitParameters;
    frame_ = std::make_shared<Frame>(std::move(frame));
    surf_ = std::move(surf);
    ofDomain_ = {};  // all that was built with the parameters as they were
  }

  // The deformation of the parameters side by side, which
  // compute_local_parameters() applies: a centre (s, h) per side for the
  // library, (1/2, 1/2) being the identity.  Without values per side the
  // library's own rule stands (InputParams::deform_value, see rebuild()).
  static void setDeformation(SurfGBS& surf, const Settings& settings) {
    if (!settings.deformParameters || !settings.deformPerSide) return;
    const double common = std::clamp(settings.deformValue, Settings::kMinDeformValue, Settings::kMaxDeformValue);
    auto value = settings.deformValues.begin();
    surf.deform_centers.assign(surf.num_loops, {});
    for (std::size_t loop = 0; loop < surf.num_loops; ++loop)
      for (std::size_t side = 0; side < surf.num_sides[loop]; ++side) {
        // A side without a value of its own: as the library deforms it by
        // default — if its ribbon, as loaded, has more control points along
        // it than its degree plus one.
        const auto& loaded = surf.direction_ribbon(loop, side);
        double h = loaded.numControlPoints()[0] > loaded.basisU().degree() + 1 ? common : 0.5;
        if (value != settings.deformValues.end()) h = std::clamp(*value++, Settings::kMinDeformValue, Settings::kMaxDeformValue);
        surf.deform_centers[loop].push_back({0.5, h});
      }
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
    // So it does for a patch with base-refined weights that has a ribbon of low degree (below
    // twice its rows less one, with more columns than twice its rows): the base of such a
    // side is found by removing knots, and which ones depends on the control points -- the
    // weights can change with an inner row.  (With constraints the library looks itself.)
    if (!constrained && surf_->base_refined_mu && !surf_->blend_functions.empty()) {
      bool byKnotRemoval = false;
      for (const auto& loop : surf_->ribbons)
        for (const auto& ribbon : loop) {
          const std::size_t rows = ribbon.numControlPoints()[1];
          byKnotRemoval = byKnotRemoval || (rows > 0 && ribbon.basisU().degree() < 2 * rows - 1 && ribbon.numControlPoints()[0] > 2 * rows);
        }
      if (byKnotRemoval) surf_->blend_functions.clear();
    }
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
    if (model.constraintStructure != sideStructure(model)) {
      notes << "The constraints of the ribbons belong to other sides and are not used.\n";
      return wanted;
    }
    // The constraints are those of the model's sides.  Where sides were
    // merged, their functions are joined (libcdgbs::joinScalars, as its
    // reader of .ngbs files does it).
    std::size_t first = 0, running = 0;  // of the model's sides of the loop; of the patch's side
    for (std::size_t loop = 0; loop < wanted.size(); first += model.loops[loop].size(), ++loop)
      for (std::size_t side = 0; side < wanted[loop].size(); ++side, ++running) {
        std::vector<libcdgbs::RibbonScalars> pieces;
        std::size_t degree = 0;
        bool any = false;
        for (std::size_t input : surf.side_inputs[loop][side]) {
          pieces.push_back(toLib(given(first + input)));
          if (!any && !pieces.back().empty()) degree = pieces.back().degree;
          any = any || !pieces.back().empty();
        }
        if (!any) continue;
        // A side without functions among them: alpha = 1, beta = 0.
        for (libcdgbs::RibbonScalars& piece : pieces)
          if (piece.empty()) piece = identityPiece(degree);
        if (pieces.size() == 1) wanted[loop][side] = pieces.front();
        else if (!libcdgbs::joinScalars(pieces, wanted[loop][side]))
          notes << "Side " << running << ": the alpha/beta functions of the sides merged into it cannot be "
                << "joined (they need one degree); it keeps its ribbons.\n";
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
        for (std::size_t input : inputs) c.ribbons.push_back(ribbonIndex(model, int(loop), int(input)));
        if (c.ribbons.empty()) c.ribbons.push_back(c.ribbon);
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
          vector.fromEnd = closed ? -1 : int(std::min(i, count - 1 - i));
        }

        if (loop < surf.constraint_reports.size() && side < surf.constraint_reports[loop].size()) {
          const libcdgbs::ConstrainedRibbonReport& report = surf.constraint_reports[loop][side];
          c.built = report.built;
          c.exact = report.exact;
          c.maxAngle = report.max_angle;
          c.meanAngle = report.mean_angle;
          c.refinements = int(report.refinements);
          c.withinTolerance = report.within_tolerance;
          c.endDerivativesKept = report.end_derivatives_kept;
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
        if (ribbon.numControlPoints()[1] == 2) {
          // The same ribbon as a side of a model (blendedModel()).
          Side& copy = c.blended.emplace();
          copy.degree = c.degree;
          copy.closed = closed;
          copy.crossDegree = c.crossDegree;
          copy.rows.resize(2);
          if (closed) {
            Geometry::DoubleVector knots;
            Geometry::PointVector points;  // the distinct columns, one after the other, two rows each
            SurfGBS::periodicRibbonData(ribbon, knots, points);
            copy.knots.assign(knots.begin(), knots.end());
            for (std::size_t column = 0; 2 * column + 1 < points.size(); ++column) {
              copy.rows[0].push_back(fromGeom(points[2 * column]));
              copy.rows[1].push_back(fromGeom(points[2 * column] + (points[2 * column + 1] - points[2 * column]) * scale));
            }
          } else {
            const auto& knots = ribbon.basisU().knots();
            copy.knots.assign(knots.begin(), knots.end());
            copy.rows[0] = c.net[0];
            copy.rows[1] = c.net[1];
          }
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
    // (In place of what the domain was given when it was made: one point per vertex.)
    input.world.clear();
    input.world.reserve(patch.surface.points.size());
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
    // Its layouts once asked for (see templateAtLayout) — the vertices at
    // the maxima of their blending functions, and where the control net of
    // the domain has them —, or why there are none.
    std::optional<cdgbs::Layout> maxima, domainFit, nodes;
    std::string maximaError, domainFitError;
    bool layoutsTried = false;
  };
  BuiltTemplate& builtTemplate(const Evaluation& patch, int depth, TemplateKind type) {
    const std::pair<int, int> key{depth, int(type)};
    const auto found = ofDomain_.templates.find(key);
    if (found != ofDomain_.templates.end()) return found->second;
    BuiltTemplate built;
    libcdgbs::MedialTemplateOptions options;
    options.depth = depth;
    // As libcdgbs's own template pipeline (evaluateTemplatePatchMesh).
    options.refinement = libcdgbs::MedialTemplateOptions::Refinement::Lattice;
    options.type = type;
    built.tpl = libcdgbs::buildMedialTemplate(templateInput(patch), options, &built.error);
    if (built.tpl) built.classes = templateClasses(*built.tpl);
    return ofDomain_.templates.emplace(key, std::move(built)).first->second;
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

  // The template of the domain at `depth` in another layout
  // (Evaluation::TemplateOverlays: 0 atMaxima, 1 atDomainFit, 2 atNodes),
  // for a patch that is not built on it: with the blending functions a
  // template patch on it would have.  A failure is a note.
  std::optional<Evaluation::Template> templateAtLayout(const Evaluation& patch, int depth, TemplateKind type, int which,
                                                       std::ostream& notes) {
    BuiltTemplate& built = builtTemplate(patch, depth, type);
    if (!built.tpl) {
      notes << "No medial template of depth " << depth << ": " << built.error << "\n";
      return std::nullopt;
    }
    if (!built.layoutsTried) {
      built.layoutsTried = true;
      const libcdgbs::TemplateDomain& domain = frame_->domain;
      const libcdgbs::TemplatePatchOptions defaults;
      std::string why;
      if (depth < 4) {
        // No interior vertices, and no blending functions.
        built.maxima = cdgbs::templateLayout(*built.tpl);
        built.nodes = built.maxima;
        built.domainFitError = "it takes a template of depth 4 or more";
      } else if (const auto layers = libcdgbs::templateLayers(*built.tpl, domain, &why)) {
        // As for the template of a patch (templatePatch).
        libcdgbs::TemplateBlendOptions options;
        options.type = type;
        options.mu = defaults.mu;
        options.interior_mu = defaults.interior_mu;
        if (const auto blends = libcdgbs::templateBlendFunctions(*built.tpl, *layers, domain, options, &why)) {
          built.maxima = cdgbs::blendMaxima(*built.tpl, *blends, domain);
          built.nodes = cdgbs::basisNodes(*built.tpl, *layers, *blends, domain);
          built.domainFit = cdgbs::domainFit(*built.tpl, *layers, *blends, domain, defaults.guide_regularization,
                                             &built.domainFitError);
        }
      }
      if (!built.maxima) built.maximaError = why;
      if (!built.domainFit && built.domainFitError.empty()) built.domainFitError = why;
    }
    const std::optional<cdgbs::Layout>& layout = which == 1 ? built.domainFit : which == 2 ? built.nodes : built.maxima;
    if (!layout) {
      notes << "No template of depth " << depth
            << (which == 1 ? " fitted to the domain: " : which == 2 ? " at the basis nodes: " : " at the blend maxima: ")
            << (which == 1 ? built.domainFitError : built.maximaError) << "\n";
      return std::nullopt;
    }
    return liftedTemplate(*built.tpl, built.classes, patch, &*layout);
  }

  // The layout Settings::TemplateWeights::DomainFit of the template of the
  // patch (null with ofDomain_.stageFitError if it cannot be made); it goes
  // with the domain and the template, like the stage.
  // The layout Settings::TemplateWeights::Nodes of the template of the patch.
  const cdgbs::Layout& stageNodes() {
    const TemplateStage& stage = *ofDomain_.stage;
    if (!ofDomain_.stageNodes)
      ofDomain_.stageNodes = cdgbs::basisNodes(stage.tpl, stage.layers, stage.blends, frame_->domain);
    return *ofDomain_.stageNodes;
  }
  // The layout the settings ask for, of the template of the patch.
  const cdgbs::Layout& stageLayout(Settings::TemplateWeights weights) {
    const TemplateStage& stage = *ofDomain_.stage;
    switch (weights) {
      case Settings::TemplateWeights::Maxima:
        if (!ofDomain_.stageMaxima) ofDomain_.stageMaxima = cdgbs::blendMaxima(stage.tpl, stage.blends, frame_->domain);
        return *ofDomain_.stageMaxima;
      case Settings::TemplateWeights::Vertices:
        if (!ofDomain_.stageVertices) ofDomain_.stageVertices = cdgbs::templateLayout(stage.tpl);
        return *ofDomain_.stageVertices;
      case Settings::TemplateWeights::Nodes: return stageNodes();
      case Settings::TemplateWeights::DomainFit: break;
    }
    const cdgbs::Layout* layout = stageDomainFit();
    if (!layout) throw af::Error("the fit of the template to the domain: " + ofDomain_.stageFitError);
    return *layout;
  }
  static const char* layoutName(Settings::TemplateWeights weights) {
    switch (weights) {
      case Settings::TemplateWeights::Maxima: return "at the blend maxima";
      case Settings::TemplateWeights::Vertices: return "of the template";
      case Settings::TemplateWeights::DomainFit: return "fitted to the domain";
      case Settings::TemplateWeights::Nodes: return "at the basis nodes";
    }
    return "";
  }
  static void noteReport(const cdgbs::SmoothingReport& report, Settings::TemplateWeights weights, std::ostream& notes) {
    if (report.negative > 0)
      notes << "Smoothing in the layout " << layoutName(weights) << ": " << report.negative
            << " vertices lie outside the polygon of their neighbours there (negative weights).\n";
    if (report.fallbacks > 0)
      notes << "Smoothing in the layout " << layoutName(weights) << ": " << report.fallbacks
            << " vertices have no polygon of neighbours there and got equal weights.\n";
  }
  const cdgbs::Layout* stageDomainFit() {
    if (!ofDomain_.stageFitTried) {
      ofDomain_.stageFitTried = true;
      const TemplateStage& stage = *ofDomain_.stage;
      ofDomain_.stageFit = cdgbs::domainFit(stage.tpl, stage.layers, stage.blends, frame_->domain,
                                            libcdgbs::TemplatePatchOptions().guide_regularization,
                                            &ofDomain_.stageFitError);
    }
    return ofDomain_.stageFit ? &*ofDomain_.stageFit : nullptr;
  }

  // A template of the domain with the classes of its vertices, as it lies
  // on the patch.  `at`: other positions for its vertices in the domain (one
  // each); an edge keeps its shape and is moved along with its two ends.
  Evaluation::Template liftedTemplate(const libcdgbs::MedialTemplate& tpl, const std::vector<NetClass>& classes,
                                      const Evaluation& patch, const std::vector<Geometry::Point2D>* at = nullptr) const {
    const libcdgbs::TemplateDomain& domain = frame_->domain;
    Geometry::PointVector world;
    for (const af::Vec3& p : patch.surface.points) world.push_back(toGeom(p));
    Evaluation::Template result;
    result.depth = tpl.depth;
    const libcdgbs::DomainLocator locator(domain.points, domain.tris);
    result.vertexClasses = classes;
    for (std::size_t v = 0; v < tpl.vertices.size(); ++v) {
      const Geometry::Point2D& uv = at ? (*at)[v] : tpl.vertices[v].uv;
      result.domainVertices.push_back(fromGeom(uv));
      result.surfaceVertices.push_back(fromGeom(locator.lift(world, uv)));
    }
    for (const auto& edge : tpl.edges) {
      std::vector<Geometry::Point2D> polyline = edge.polyline;
      const Geometry::Point2D moveA = at ? (*at)[edge.a] - tpl.vertices[edge.a].uv : Geometry::Point2D(0, 0);
      const Geometry::Point2D moveB = at ? (*at)[edge.b] - tpl.vertices[edge.b].uv : Geometry::Point2D(0, 0);
      if (polyline.size() >= 2 && (moveA.norm() > 0 || moveB.norm() > 0)) {
        // Each point moves by the moves of the two ends, shared out by its
        // place along the edge (by length); an edge between vertices that
        // stay is left as it is.
        std::vector<double> along(polyline.size(), 0.0);
        for (std::size_t i = 1; i < polyline.size(); ++i) along[i] = along[i - 1] + (polyline[i] - polyline[i - 1]).norm();
        const double length = along.back();
        for (std::size_t i = 0; i < polyline.size(); ++i) {
          const double t = length > 0 ? along[i] / length : double(i) / double(polyline.size() - 1);
          polyline[i] = edge.polyline[i] + moveA * (1.0 - t) + moveB * t;
        }
      }
      addPolyline(result, polyline, edgeClass(classes[edge.a], classes[edge.b]), locator, world);
    }
    return result;
  }

  // The TemplateGBS or HybridGBS patch at the vertices of the domain mesh,
  // and its control net (result.templateNet).  The steps and their order are
  // those of libcdgbs::evaluateTemplatePatchMesh(), with the library's
  // defaults for what the settings do not have; what depends on the domain
  // alone (template, rows, blending functions) is kept in ofDomain_.stage, so that an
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
    if (!ofDomain_.stage || ofDomain_.stage->depth != settings.patchDepth || ofDomain_.stage->type != type) {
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
      ofDomain_.stage = std::move(stage);
      ofDomain_.base.reset();
      ofDomain_.stageMaxima.reset();
      ofDomain_.stageFit.reset();
      ofDomain_.stageNodes.reset();
      ofDomain_.stageVertices.reset();
      ofDomain_.stageFitTried = false;
    }
    const TemplateStage& stage = *ofDomain_.stage;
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
      if (!ofDomain_.base) {
        libcdgbs::MedialTemplateOptions baseOptions = medial;
        baseOptions.depth = 2;
        auto base = libcdgbs::buildMedialTemplate(domain, baseOptions, &why);
        if (!base) throw af::Error("depth elevation: " + why);
        ofDomain_.base = std::move(*base);
      }
      if (!libcdgbs::elevateTemplateControlPoints(*ofDomain_.base, stage.tpl, stage.layers, domain, boundary, cps, &why))
        throw af::Error("depth elevation: " + why);
    } else if (settings.templateOperator == Settings::TemplateOperator::ThinPlate) {
      if (!cdgbs::splineInterior(stage.tpl, stage.layers, stageLayout(settings.templateWeights), placed, cps, &why))
        throw af::Error("the interior control points of the template: " + why);
    } else if (settings.templateWeights == Settings::TemplateWeights::DomainFit ||
               settings.templateWeights == Settings::TemplateWeights::Nodes) {
      // The library's smoothing for a layout of ours (see template_layout.hh).
      cdgbs::SmoothingReport report;
      if (!cdgbs::smoothInterior(stage.tpl, stage.layers, stageLayout(settings.templateWeights),
                                 settings.templateSmoothingOrder, placed, cps, &why, &report))
        throw af::Error("the interior control points of the template: " + why);
      noteReport(report, settings.templateWeights, notes);
    } else {
      libcdgbs::TemplateInteriorOptions interior;
      interior.order = settings.templateSmoothingOrder;
      interior.at_maxima = settings.templateWeights == Settings::TemplateWeights::Maxima;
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
      if (settings.templateGuideSmoothNet) {
        // (The weights of a folded layout only make a poorer measure of smoothness here: no note.)
        if (!cdgbs::fitInteriorSmooth(stage.tpl, stage.layers, stage.blends, stageLayout(settings.templateWeights),
                                      exterior, guide, settings.templateGuideSmoothness, fixed, cps, &why))
          throw af::Error("the fit to the guide surface: " + why);
      } else if (!libcdgbs::fitHybridInteriorToGuide(stage.blends, exterior, guide, defaults.guide_regularization,
                                                     cps.interior, &why, &fixed)) {
        throw af::Error("the fit to the guide surface: " + why);
      }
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

  // The parametric medial axis of the domain on the patch as it is now
  // (see Evaluation::templateOverlays).
  std::optional<Evaluation::Template> medialAxis(const Evaluation& patch, std::ostream& notes) {
    if (!ofDomain_.axis) {  // of the domain, like the templates: traced once per frame
      ofDomain_.axisError.clear();
      ofDomain_.axis = libcdgbs::buildMedialAxisDisplay(templateInput(patch), false, &ofDomain_.axisError);
    }
    if (!*ofDomain_.axis) {
      notes << "No medial axis: " << ofDomain_.axisError << "\n";
      return std::nullopt;
    }
    const libcdgbs::TemplateDomain& domain = frame_->domain;
    Geometry::PointVector world;
    for (const af::Vec3& p : patch.surface.points) world.push_back(toGeom(p));
    const libcdgbs::DomainLocator locator(domain.points, domain.tris);
    Evaluation::Template result;
    for (const auto& edge : (*ofDomain_.axis)->edges) addPolyline(result, edge.polyline, NetClass::Middle, locator, world);
    return result;
  }

  std::shared_ptr<SurfGBS> surf_;       // shared with the Evaluations made from it
  std::string saidOfDomain_;            // what the library said in rebuild(), as it was written
  std::shared_ptr<const Frame> frame_;  // of surf_
  // What has been built for the domain of frame_ so far; it goes with the domain.
  struct OfDomain {
    // Its medial templates, by depth and type, and its medial axis (outer
    // optional: traced; inner: unless that failed with axisError).
    std::map<std::pair<int, int>, BuiltTemplate> templates;
    std::optional<std::optional<libcdgbs::MedialAxisDisplay>> axis;
    std::string axisError;
    // TemplateGBS, HybridGBS: the template of the patch (see TemplateStage),
    // and its depth-2 base once a depth elevation has asked for it.
    std::shared_ptr<const TemplateStage> stage;
    std::optional<libcdgbs::MedialTemplate> base;
    // ... and its vertices at the maxima of their blending functions, once asked for.
    std::optional<cdgbs::Layout> stageMaxima;
    // ... and where the control net of the domain has them (see stageDomainFit).
    std::optional<cdgbs::Layout> stageFit, stageNodes, stageVertices;
    std::string stageFitError;
    bool stageFitTried = false;
  } ofDomain_;
};

}  // namespace

std::unique_ptr<Backend> makeCdgbsBackend() { return std::make_unique<CdgbsBackend>(); }

std::string domainFile(const Evaluation& evaluation) {
  libcdgbs::SimpleDomain shape;
  if (evaluation.simpleDomain && evaluation.simpleDomain->applied) {
    for (const auto& side : evaluation.simpleDomain->sides) {
      auto& copy = shape.sides.emplace_back();
      copy.parabola = side.parabola;
      for (std::size_t k = 0; k < 3; ++k) copy.points[k] = Eigen::Vector3d(side.points[k].x(), side.points[k].y(), 0.0);
    }
    for (const auto& hole : evaluation.simpleDomain->holes) {
      auto& copy = shape.holes.emplace_back();
      copy.center = Eigen::Vector3d(hole.center.x(), hole.center.y(), 0.0);
      copy.radius = hole.radius;
      copy.ellipse = hole.ellipse;
      copy.major = hole.major;
      copy.minor = hole.minor;
      copy.axis_angle = hole.axisAngle;
    }
  } else if (evaluation.domainPolygon.size() >= 3) {
    const auto& corners = evaluation.domainPolygon;
    for (std::size_t i = 0; i < corners.size(); ++i) {
      const af::Vec2 &a = corners[i], &b = corners[(i + 1) % corners.size()];
      auto& side = shape.sides.emplace_back();
      side.points = {Eigen::Vector3d(a.x(), a.y(), 0.0), Eigen::Vector3d((a.x() + b.x()) / 2, (a.y() + b.y()) / 2, 0.0),
                     Eigen::Vector3d(b.x(), b.y(), 0.0)};
    }
  } else {
    throw af::Error("the domain cannot be written as .dom: it is not a simplified domain (lines, parabolas, circles and "
                    "ellipses; switch on the simplified domain or the implicit local parameters) and not a polygon");
  }
  std::ostringstream out;
  if (!libcdgbs::writeDomain(shape, out)) throw af::Error("the domain cannot be written as .dom: its curves are not finite");
  return out.str();
}

}  // namespace patch
