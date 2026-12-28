// The Evaluator: validation, timing and error translation around the backends.
#include "backend.hh"
#include "bridge.hh"

#include <algorithm>
#include <chrono>
#include <cmath>

namespace patch {

std::vector<DomainType> domains(PatchType type) {
  using enum DomainType;
  switch (type) {
    case PatchType::SideBased: return {Angular, Circular, Regular};
    case PatchType::GeneralizedCoons:
    case PatchType::Midpoint:
    case PatchType::CompositeRibbon:
    case PatchType::C0Coons:
    case PatchType::Elastic:
    case PatchType::Harmonic:
    case PatchType::GeneralizedBezier:
    case PatchType::HybridGB:
    case PatchType::SPatch: return {Regular, Circular, Angular};
    // The boundary panels are made for the regular polygon: only over it
    // has the patch the tangent planes of the net.
    case PatchType::BiharmonicSPatch: return {Regular};
    default: break;  // the curved domain is computed from the ribbons
  }
  return {};
}

// What a type asks of the local parameters (s, d) of the sides:
//  - all: d = 0 on the side itself;
//  - those that blend corner interpolants or shared control points (all but
//    SideBased): on a side, the d of its two neighbours is s resp. 1 - s.
//    Barycentric coordinates and the interconnected d have this property by
//    construction, the bilinear and the parallel d do not;
//  - Midpoint and GeneralizedBezier, whose blends are polynomials in d rather
//    than singular: d = 1 on all sides that are not adjacent, which only the
//    parameterizations from barycentric coordinates give.
// The tests check every combination offered here for boundary interpolation.
std::vector<ParamType> parameterizations(PatchType type) {
  using enum ParamType;
  switch (type) {
    case PatchType::SideBased:
      return {Parallel, Bilinear, Interconnected, Barycentric, MeanValue, ConstrainedBarycentric};
    case PatchType::GeneralizedCoons: return {Interconnected, Barycentric, MeanValue, ConstrainedBarycentric};
    // The composite ribbons need what the corner interpolants need; measured
    // (the angle between the patch and its ribbons along the boundary) the
    // bilinear d does as well as the others here, the parallel one does not.
    case PatchType::CompositeRibbon:
      return {Barycentric, ConstrainedBarycentric, MeanValue, Interconnected, Bilinear};
    // The weights (1 - d) / 2 of the Coons ribbons sum to 1 only for the d of
    // barycentric coordinates.
    case PatchType::C0Coons: return {Barycentric, MeanValue};
    // The elastic patch takes s alone from the parameterization (and its own
    // distance for d): one entry per s there is — the bilinear s (also that
    // of Interconnected and Parallel), the Wachspress s (also that of
    // ConstrainedBarycentric) and the mean value s.
    case PatchType::Elastic: return {Bilinear, Barycentric, MeanValue};
    // The harmonic surface uses the barycentric coordinates on the boundary
    // only, where all kinds agree: the parameterization makes no difference.
    case PatchType::Harmonic: return {Barycentric};
    case PatchType::Midpoint:
    case PatchType::GeneralizedBezier:
    case PatchType::HybridGB: return {Barycentric, MeanValue, ConstrainedBarycentric};
    // An S-patch is defined on barycentric coordinates themselves: one entry
    // per kind (those of ConstrainedBarycentric are the Wachspress ones).
    case PatchType::SPatch: return {Barycentric, MeanValue};
    // (The tangent planes along the sides are the same for both: a panel is
    // an affine image of the domain, which any barycentric coordinates reproduce.)
    case PatchType::BiharmonicSPatch: return {Barycentric, MeanValue};
    default: break;
  }
  return {};
}

int hybridDepth(const PatchModel& model) {
  std::size_t rows = 2;
  for (const auto& loop : model.loops)
    for (const Side& side : loop) rows = std::max(rows, side.rows.size());
  return std::max(4, int(2 * rows) - 1);
}

Settings defaults(const PatchModel& model) {
  const auto types = availableTypes(model);
  const auto offers = [&](PatchType type) { return std::find(types.begin(), types.end(), type) != types.end(); };
  Settings settings;
  settings.type = offers(PatchType::SPatch)              ? PatchType::SPatch
                  : offers(PatchType::GeneralizedBezier) ? PatchType::GeneralizedBezier
                  : offers(PatchType::CurvedDomainGBS) ? PatchType::CurvedDomainGBS
                                                       : PatchType::Midpoint;
  if (!overCurvedDomain(settings.type)) {
    settings.domain = domains(settings.type).front();
    settings.parameterization = parameterizations(settings.type).front();
  }
  return settings;
}

void orientTriangles(Evaluation& evaluation) {
  auto& triangles = evaluation.surface.triangles;
  if (triangles.empty()) return;
  const auto& uv = evaluation.domain;
  const auto& t = triangles.front();
  const af::Vec2 a = uv[t[1]] - uv[t[0]], b = uv[t[2]] - uv[t[0]];
  if (a.x() * b.y() - a.y() * b.x() < 0)
    for (auto& triangle : triangles) std::swap(triangle[1], triangle[2]);
}

af::TriMesh ribbonStrip(int along, int across, bool patchOnLeft) {
  af::TriMesh strip;
  strip.points.assign(std::size_t(along) * std::size_t(across), af::Vec3::Zero());
  strip.triangles.reserve(2 * std::size_t(along - 1) * std::size_t(across - 1));
  for (int j = 0; j + 1 < across; ++j)
    for (int i = 0; i + 1 < along; ++i) {
      const auto a = af::Index(j * along + i), b = a + 1, c = a + af::Index(along), d = c + 1;
      if (patchOnLeft) strip.triangles.insert(strip.triangles.end(), {{a, b, d}, {a, d, c}});
      else strip.triangles.insert(strip.triangles.end(), {{a, d, b}, {a, c, d}});
    }
  return strip;
}

int Evaluation::loops() const { return source ? source->loops() : 0; }

int Evaluation::sides(int loop) const { return loop >= 0 && loop < loops() ? source->sides(loop) : 0; }

bool Evaluation::has(FieldId::Kind kind) const { return source && source->has(kind); }

std::vector<double> Evaluation::field(const FieldId& id) const {
  if (!has(id.kind)) throw af::Error("this patch type has no such field");
  if (id.loop < 0 || id.loop >= loops()) throw af::Error("the patch has no such loop");
  // (ControlBlend names a side of the model; the source knows those.)
  if (id.kind != FieldId::ControlBlend && (id.side < 0 || id.side >= sides(id.loop)))
    throw af::Error("the patch has no such side");
  return source->field(id);
}

std::vector<Evaluation::ImplicitEntry> Evaluation::implicitView(int loop, int side) const {
  if (loop < 0 || loop >= loops() || side < 0 || side >= sides(loop)) throw af::Error("the patch has no such side");
  if (!has(FieldId::ViewDistance)) return {};
  return source->implicitView(loop, side);
}

std::vector<double> Evaluation::distanceAt(const FieldId& id, const std::vector<af::Vec2>& points) const {
  if (id.kind != FieldId::Distance && id.kind != FieldId::ViewDistance)
    throw af::Error("only the distances are given at points of the plane");
  if (!has(id.kind)) throw af::Error("this patch has no such field");
  if (id.loop < 0 || id.loop >= loops() || id.side < 0 || id.side >= sides(id.loop)) throw af::Error("the patch has no such side");
  return source->distanceAt(id, points);
}

std::vector<Evaluation::DistanceZone> Evaluation::distanceZones(int loop, int side, const std::vector<af::Vec2>& points) const {
  if (!has(FieldId::Distance)) throw af::Error("the implicit parameters are not in effect");
  if (loop < 0 || loop >= loops() || side < 0 || side >= sides(loop)) throw af::Error("the patch has no such side");
  return source->distanceZones(loop, side, points);
}

std::vector<Evaluation::ZoneSeparator> Evaluation::zoneSeparators(int loop, int side) const {
  if (!has(FieldId::Distance)) throw af::Error("the implicit parameters are not in effect");
  if (loop < 0 || loop >= loops() || side < 0 || side >= sides(loop)) throw af::Error("the patch has no such side");
  return source->zoneSeparators(loop, side);
}

std::vector<SideValues> Evaluation::sideValues(std::size_t vertex) const {
  if (!source || vertex >= surface.points.size()) throw af::Error("the patch has no such vertex");
  return source->sideValues(vertex);
}

Change moveTemplatePoint(PatchModel& model, const Evaluation& evaluation, std::size_t vertex, const af::Vec3& to) {
  const auto& net = evaluation.templateNet;
  if (!net || vertex >= net->points.size() || !net->interior[vertex])
    throw af::Error("the patch has no such interior control point");
  if (!to.allFinite()) throw af::Error("a control point must be at a finite position");
  // Points placed in a template of another structure mean nothing in this one.
  if (model.templateStructure != net->structure) model.templatePoints.clear();
  model.templateStructure = net->structure;
  model.templatePoints[net->places[vertex]] = to;
  return Change::Interior;
}

std::vector<af::TriMesh> Evaluation::ribbonSurfaces(double length, int along, int across) const {
  if (!(length > 0 && length <= 1)) throw af::Error("the length of the ribbon surfaces must be in (0, 1]");
  // (The upper bound keeps the vertex indices far from overflow.)
  if (along < 2 || across < 2 || along > 10000 || across > 10000)
    throw af::Error("a ribbon surface needs between 2 and 10000 vertices each way");
  return source ? source->ribbonSurfaces(length, along, across) : std::vector<af::TriMesh>();
}

Scalars Source::withControlVector(std::size_t, const Scalars&, double, const af::Vec3&, int) const {
  throw af::Error("this patch type has no constrained ribbons");
}
Scalars Source::constantScalars(std::size_t, double, double) const {
  throw af::Error("this patch type has no constrained ribbons");
}
std::vector<Placement> Backend::place(PatchModel&, bool, int) {
  throw af::Error("this patch type has no constrained ribbons");
}

struct Evaluator::State {
  std::unique_ptr<Backend> backend;
  Settings settings;   // of the last successful evaluation, if `valid`
  bool valid = false;
  // The model of that evaluation, and whether it was one in full: its domain is then the
  // domain of this model (after an interior change the domain is still that of the model
  // before the change).
  PatchModel model;
  bool full = false;
};

Evaluator::Evaluator() : state_(std::make_unique<State>()) {}
Evaluator::~Evaluator() = default;
Evaluator::Evaluator(Evaluator&&) noexcept = default;
Evaluator& Evaluator::operator=(Evaluator&&) noexcept = default;

std::shared_ptr<const Evaluation> Evaluator::evaluate(const PatchModel& model, const Settings& settings,
                                                      Change change) {
  const auto start = std::chrono::steady_clock::now();
  const auto contains = [](const auto& list, auto value) {
    return std::find(list.begin(), list.end(), value) != list.end();
  };
  if (const std::string problem = defect(model); !problem.empty()) throw af::Error(problem);
  if (!contains(availableTypes(model), settings.type))
    throw af::Error("the model cannot be shown as this patch type");
  const bool cdgbs = overCurvedDomain(settings.type);
  if (hasTemplateNet(settings.type) && (settings.patchDepth < 4 || settings.patchDepth > 10))
    throw af::Error("the depth of a template patch must be between 4 and 10");
  if (hasTemplateNet(settings.type) && (settings.templateSmoothingOrder < 1 || settings.templateSmoothingOrder > 3))
    throw af::Error("the order of the smoothing of a template patch is 1, 2 or 3");
  if (hasTemplateNet(settings.type) &&
      !(settings.templateGuideSmoothness > 0 && settings.templateGuideSmoothness <= 1e6))
    throw af::Error("the smoothness weight of the fit to a guide must be above 0 (and at most 1e6)");
  if (!cdgbs && !(contains(domains(settings.type), settings.domain) &&
                  contains(parameterizations(settings.type), settings.parameterization)))
    throw af::Error("this domain or parameterization is not valid for the patch type");
  if (settings.resolution < 1 || settings.resolution > 1000)
    throw af::Error("the resolution must be between 1 and 1000");
  // (Everything else about the h-widths is clamped into range, see Settings.)
  const auto isNaN = [](const std::array<double, 2>& pair) { return std::isnan(pair[0]) || std::isnan(pair[1]); };
  if (cdgbs && (isNaN({settings.hWidthAngle, settings.hWidthRatio}) ||
                std::any_of(settings.hWidthValues.begin(), settings.hWidthValues.end(), isNaN)))
    throw af::Error("an h-width setting is not a number");
  if (cdgbs && (std::isnan(settings.deformValue) ||
                std::any_of(settings.deformValues.begin(), settings.deformValues.end(),
                            [](double value) { return std::isnan(value); })))
    throw af::Error("the deformation of the parameters is not a number");
  if (cdgbs && settings.simpleDomainShape) {
    bool finite = true;
    for (const auto& side : settings.simpleDomainShape->sides)
      for (const af::Vec2& point : side.points) finite = finite && point.allFinite();
    for (const auto& hole : settings.simpleDomainShape->holes) finite = finite && hole.center.allFinite() && std::isfinite(hole.radius) && std::isfinite(hole.otherRadius) && std::isfinite(hole.axisAngle);
    if (!finite) throw af::Error("the simplified domain given is not finite");
  }
  if (cdgbs && (std::isnan(settings.simpleDomainMinBulge) || std::isnan(settings.simpleDomainMinReverseBulge) || std::isnan(settings.implicitSeamBand) || std::isnan(settings.implicitReversedReach) || std::isnan(settings.holeScale) ||
                std::isnan(settings.implicitBlendPower) || std::isnan(settings.implicitShepardPower) ||
                std::isnan(settings.implicitCutFade) ||
                std::isnan(settings.implicitDeviationThreshold) ||
                std::isnan(settings.implicitPullback) || std::isnan(settings.implicitFootSoftness) ||
                std::isnan(settings.simpleDomainMinEllipse) || std::isnan(settings.implicitHolePartner) ||
                std::isnan(settings.implicitRepulsion) ||
                std::isnan(settings.holeFit.damping) || std::isnan(settings.holeFit.stepTolerance) ||
                std::isnan(settings.holeFit.costTolerance) || std::isnan(settings.meshMinAngle) ||
                std::isnan(settings.meshAreaFactor)))
    throw af::Error("a setting of the domain is not a number");
  if (cdgbs && !(settings.ng1Tolerance > 0 && settings.ng1Tolerance <= 90))
    throw af::Error("the tolerance of the approximate constrained ribbons must be in (0, 90] degrees");
  if (cdgbs && (settings.ng1Refinements < 0 || settings.ng1Refinements > 6))
    throw af::Error("the knots of an approximate constrained ribbon can be refined 0 to 6 times");

  State& state = *state_;
  const bool sameBackend = state.valid && cdgbs == overCurvedDomain(state.settings.type);
  // The deformation of the local parameters is the last step before the blend functions:
  // if nothing else has changed since an evaluation in full, the domain and the parameters
  // before the deformation are those of that evaluation, and the backend keeps them.
  bool deformationOnly = false;
  if (state.valid && sameBackend && cdgbs && state.full && state.settings != settings && state.model == model) {
    Settings rest = state.settings;
    rest.deformParameters = settings.deformParameters;
    rest.deformValue = settings.deformValue;
    rest.deformPerSide = settings.deformPerSide;
    rest.deformValues = settings.deformValues;
    deformationOnly = rest == settings;
  }
  if (!state.valid || state.settings != settings) change = Change::Everything;
  // If this evaluation fails, the backend may be left half-updated: the next
  // one must start from scratch.
  state.valid = false;
  if (!sameBackend) state.backend = cdgbs ? makeCdgbsBackend() : makeTransfiniteBackend();
  try {
    auto evaluation = std::make_shared<Evaluation>(state.backend->evaluate(model, settings, change, deformationOnly));
    for (const af::Vec3& p : evaluation->surface.points)
      if (!p.allFinite()) throw af::Error("the patch is not defined everywhere (non-finite points)");
    state.settings = settings;
    state.model = model;
    state.full = change == Change::Everything;
    state.valid = true;
    evaluation->seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    return evaluation;
  } catch (const af::Error&) {
    throw;
  } catch (const std::exception& e) {  // e.g. Triangle's std::runtime_error
    throw af::Error(std::string("the patch could not be evaluated: ") + e.what());
  }
}

std::vector<Placement> Evaluator::placeRibbons(PatchModel& model, const Settings& settings, bool alphaOnly,
                                               int pinnedEnds) {
  if (pinnedEnds < 0 || pinnedEnds > 2) throw af::Error("the number of pinned ends must be 0, 1 or 2");
  if (!overCurvedDomain(settings.type)) throw af::Error("this patch type has no constrained ribbons");
  // In full: the placement reads the state of the library, which must be
  // that of this model whatever was evaluated before.
  evaluate(model, settings, Change::Everything);
  try {
    return state_->backend->place(model, alphaOnly, pinnedEnds);
  } catch (const af::Error&) {
    throw;
  } catch (const std::exception& e) {
    throw af::Error(std::string("the ribbons could not be placed: ") + e.what());
  }
}

}  // namespace patch
