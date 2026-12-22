// The transfinite library: the side-based, generalized Coons, midpoint and
// Generalized Bezier patches over a polygonal domain, and the ribbons it
// computes for a curve loop.
#include "backend.hh"
#include "bridge.hh"

#include <transfinite/domain-angular.hh>
#include <transfinite/domain-circular.hh>
#include <transfinite/domain-regular.hh>
#include <transfinite/parameterization-barycentric.hh>
#include <transfinite/parameterization-constrained-barycentric.hh>
#include <transfinite/parameterization-interconnected.hh>
#include <transfinite/parameterization-parallel.hh>
#include <transfinite/ribbon.hh>
#include <transfinite/surface-c0coons.hh>
#include <transfinite/surface-composite-ribbon.hh>
#include <transfinite/surface-elastic.hh>
#include <transfinite/surface-generalized-bezier.hh>
#include <transfinite/surface-generalized-coons.hh>
#include <transfinite/surface-harmonic.hh>
#include <transfinite/surface-hybrid.hh>
#include <transfinite/surface-midpoint.hh>
#include <transfinite/surface-side-based.hh>
#include <transfinite/surface-spatch.hh>
#include <transfinite/utilities.hh>

#include <Eigen/LU>

#include <algorithm>
#include <functional>
#include <numeric>
#include <optional>
#include <unordered_map>

namespace patch {
namespace {

using namespace Transfinite;

// --- Surfaces with a chosen domain and parameterization -------------------------
//
// The library's surface classes create their domain and parameterization in
// the constructor, of types fixed per class, and keep them and the blend
// functions protected.  The thin subclasses below swap the two objects and
// expose the blends.

// A domain whose update() can be switched off.  Surface::update() recomputes
// the domain (arc lengths of all sides) and then drops the parameterization's
// cache of local parameters; neither is needed when only ribbon data changed.
struct Freezable {
  bool frozen = false;
};
template <class D>
struct FreezableDomain final : D, Freezable {
  bool update() override { return !frozen && D::update(); }
};

// What the fields need from a surface, whatever its class.
struct Blends {
  virtual ~Blends() = default;
  /// Whether the patch is a blend of its sides at all (the elastic and the
  /// harmonic surface are not: they have no SideBlend).
  virtual bool blended() const { return true; }
  /// The weight of every side at a domain point; see FieldId::SideBlend.
  /// Empty if not blended().
  virtual DoubleVector sideBlends(const Point2D& uv) const = 0;
  /// The local parameters (s, d) of every side at a domain point, as the
  /// patch uses them; see FieldId::S and H.
  virtual Point2DVector sideParameters(const Point2D& uv) const = 0;
};

template <class S>
class Patch final : public S, public Blends {
public:
  Patch(std::shared_ptr<Domain> domain, std::shared_ptr<Parameterization> param) {
    param->setDomain(domain);
    this->domain_ = std::move(domain);
    this->param_ = std::move(param);
  }
  bool blended() const override { return true; }
  DoubleVector sideBlends(const Point2D& uv) const override;
  Point2DVector sideParameters(const Point2D& uv) const override { return this->param_->mapToRibbons(uv); }

  /// Gives the surface its boundary curves, and with them its domain — for
  /// the control-point based surfaces, whose own setupLoop() makes the
  /// curves from their net.  (SurfaceSPatch::setupLoop takes as the curve of
  /// side i the one from corner i to corner i + 1, which is that of side
  /// i + 1 of the domain; for the regular domain, the only one the library
  /// pairs with it, that makes no difference.)
  void setLoop(const CurveVector& curves) {
    this->setCurves(curves);
    this->Surface::setupLoop();
    if (this->domain_->update()) this->param_->update();
  }
};

template <>
DoubleVector Patch<SurfaceSideBased>::sideBlends(const Point2D& uv) const {
  return blendSideSingular(param_->mapToRibbons(uv));
}
template <>
DoubleVector Patch<SurfaceGeneralizedCoons>::sideBlends(const Point2D& uv) const {
  return blendCorner(param_->mapToRibbons(uv));
}
template <>
DoubleVector Patch<SurfaceMidpoint>::sideBlends(const Point2D& uv) const {
  return blendCornerDeficient(param_->mapToRibbons(uv));
}
// SurfaceCompositeRibbon::eval: the composite ribbon of side i has the
// weights of the corners at its two ends, halved.
template <>
DoubleVector Patch<SurfaceCompositeRibbon>::sideBlends(const Point2D& uv) const {
  const DoubleVector corners = blendCorner(param_->mapToRibbons(uv));
  DoubleVector blends(n_);
  for (std::size_t i = 0; i < n_; ++i) blends[i] = 0.5 * (corners[i] + corners[prev(i)]);
  return blends;
}
// SurfaceC0Coons::eval: (1 - d_i) / 2.
template <>
DoubleVector Patch<SurfaceC0Coons>::sideBlends(const Point2D& uv) const {
  const Point2DVector sds = param_->mapToRibbons(uv);
  DoubleVector blends(n_);
  for (std::size_t i = 0; i < n_; ++i) blends[i] = 0.5 * (1.0 - sds[i][1]);
  return blends;
}
// The elastic patch is no blend of its sides: at every point it solves for a
// plane.  What it takes of a side is the parameter s of the parameterization,
// kept within [0, 1], and the distance in the domain from the point of the
// side at s (SurfaceElastic::eval) — not the parameterization's d.
template <>
bool Patch<SurfaceElastic>::blended() const {
  return false;
}
template <>
DoubleVector Patch<SurfaceElastic>::sideBlends(const Point2D&) const {
  return {};
}
template <>
Point2DVector Patch<SurfaceElastic>::sideParameters(const Point2D& uv) const {
  Point2DVector sds = param_->mapToRibbons(uv);
  const Point2DVector& polygon = domain_->vertices();
  for (std::size_t i = 0; i < n_; ++i) {
    const double s = std::clamp(sds[i][0], 0.0, 1.0);
    const Point2D onSide = polygon[prev(i)] * (1.0 - s) + polygon[i] * s;
    sds[i] = Point2D(s, (uv - onSide).norm());
  }
  return sds;
}
// The harmonic surface is computed on the mesh, from the boundary curves.
template <>
bool Patch<SurfaceHarmonic>::blended() const {
  return false;
}
template <>
DoubleVector Patch<SurfaceHarmonic>::sideBlends(const Point2D&) const {
  return {};
}

template <>
DoubleVector Patch<SurfaceGeneralizedBezier>::sideBlends(const Point2D& uv) const {
  DoubleVector blends(n_, 0.0);
  for (std::size_t i = 0; i < n_; ++i)
    for (std::size_t k = 0; k < layers_; ++k)
      for (std::size_t j = 0; j <= degree_; ++j) blends[i] += weight(i, j, k, uv);
  return blends;
}

// An S-patch blends control points, not sides.
template <>
bool Patch<SurfaceSPatch>::blended() const {
  return false;
}
template <>
DoubleVector Patch<SurfaceSPatch>::sideBlends(const Point2D&) const {
  return {};
}

// SurfaceHybrid::eval: the weights of the net, as those of the GB patch (for
// the first two rows of a side they are what its side interpolant gets).
template <>
DoubleVector Patch<SurfaceHybrid>::sideBlends(const Point2D& uv) const {
  DoubleVector blends(n_, 0.0);
  for (std::size_t i = 0; i < n_; ++i)
    for (std::size_t k = 0; k < layers_; ++k)
      for (std::size_t j = 0; j <= degree_; ++j) blends[i] += weight(i, j, k, uv);
  return blends;
}

std::shared_ptr<Domain> makeDomain(DomainType type) {
  switch (type) {
    case DomainType::Regular: return std::make_shared<FreezableDomain<DomainRegular>>();
    case DomainType::Circular: return std::make_shared<FreezableDomain<DomainCircular>>();
    case DomainType::Angular: break;
  }
  return std::make_shared<FreezableDomain<DomainAngular>>();
}

std::shared_ptr<Parameterization> makeParameterization(ParamType type) {
  using Barycentric = ParameterizationBarycentric;
  switch (type) {
    case ParamType::Bilinear: return std::make_shared<ParameterizationBilinear>();
    case ParamType::Barycentric: return std::make_shared<Barycentric>();
    case ParamType::MeanValue: return std::make_shared<Barycentric>(Barycentric::BarycentricType::MEAN_VALUE);
    case ParamType::Interconnected: return std::make_shared<ParameterizationInterconnected>();
    case ParamType::Parallel: return std::make_shared<ParameterizationParallel>();
    case ParamType::ConstrainedBarycentric: break;
  }
  return std::make_shared<ParameterizationConstrainedBarycentric>();
}

std::shared_ptr<Surface> makeSurface(const Settings& settings, const std::shared_ptr<Domain>& domain) {
  auto param = makeParameterization(settings.parameterization);
  switch (settings.type) {
    case PatchType::SideBased: return std::make_shared<Patch<SurfaceSideBased>>(domain, param);
    case PatchType::GeneralizedCoons: return std::make_shared<Patch<SurfaceGeneralizedCoons>>(domain, param);
    case PatchType::Midpoint: return std::make_shared<Patch<SurfaceMidpoint>>(domain, param);
    case PatchType::CompositeRibbon: return std::make_shared<Patch<SurfaceCompositeRibbon>>(domain, param);
    case PatchType::C0Coons: return std::make_shared<Patch<SurfaceC0Coons>>(domain, param);
    case PatchType::Elastic: return std::make_shared<Patch<SurfaceElastic>>(domain, param);
    case PatchType::Harmonic: return std::make_shared<Patch<SurfaceHarmonic>>(domain, param);
    case PatchType::HybridGB: return std::make_shared<Patch<SurfaceHybrid>>(domain, param);
    case PatchType::SPatch:
    case PatchType::BiharmonicSPatch: return std::make_shared<Patch<SurfaceSPatch>>(domain, param);
    default: break;
  }
  return std::make_shared<Patch<SurfaceGeneralizedBezier>>(domain, param);
}

// The boundary curves of `sides`, as the library takes them.
CurveVector curvesOf(const std::vector<Side>& sides) {
  CurveVector curves;
  for (const Side& side : sides) curves.push_back(std::make_shared<BSplineCurve>(boundaryCurve(side)));
  return curves;
}

// The Bernstein polynomial of the index `index` in the barycentric
// coordinates `bc`: (d over i_0 ... i_{n-1}) * prod bc_k^i_k — the blend
// function of an S-patch control point (SurfaceSPatch::eval).
double simplexBernstein(const std::vector<int>& index, const DoubleVector& bc) {
  double value = 1;
  int placed = 0;
  for (std::size_t k = 0; k < index.size(); ++k)
    for (int i = 1; i <= index[k]; ++i) {
      // The multinomial coefficient as a product of binomial steps, each
      // with its power of the coordinate.
      ++placed;
      value *= double(placed) / i * bc[k];
    }
  return value;
}

// Gives `surface` the boundary curves of `sides` (unless `keepCurves`: they
// are the ones it has) and their ribbon settings, and updates its ribbons.
void setBoundary(Surface& surface, const std::vector<Side>& sides, bool keepCurves = false) {
  if (!keepCurves) {
    surface.setCurves(curvesOf(sides));
    surface.setupLoop();
  }
  for (std::size_t i = 0; i < sides.size(); ++i) {
    surface.resetRibbon(i);
    surface.setRibbonMultiplier(i, sides[i].multiplier);
    if (sides[i].handler) surface.setRibbonHandler(i, toGeom(*sides[i].handler));
  }
  surface.update();
}

// Makes the ribbons of `surface` remember their normals.
//
// Ribbon::normal(s) evaluates a rotation-minimizing frame along the boundary
// curve, which costs several curve evaluations and dominates the evaluation
// of these patches.  It depends on the boundary curves only, and the mesh
// vertices ask for the same parameters s in every evaluation, so until the
// curves change each normal needs to be computed once.  The library lets a
// "normal fence" function stand in for the frame; ours answers from its
// memory and otherwise asks the ribbon itself, with the fence taken away for
// the moment.  To be called after Surface::update(), and again whenever the
// curves have changed.
void rememberNormals(Surface& surface, std::size_t sides) {
  for (std::size_t i = 0; i < sides; ++i) {
    const auto fence = std::make_shared<NormalFence>();
    *fence = [&surface, i, self = std::weak_ptr<NormalFence>(fence),
              normals = std::unordered_map<double, Vector3D>()](double s) mutable {
      const auto [entry, isNew] = normals.try_emplace(s);
      if (isNew) {
        const auto keep = self.lock();  // this function, while the ribbon lets go of it
        surface.overrideNormalFence(i, nullptr);
        entry->second = surface.ribbon(i)->normal(s);
        surface.overrideNormalFence(i, keep);
      }
      return entry->second;
    };
    surface.overrideNormalFence(i, fence);
  }
}

// --- Fields -----------------------------------------------------------------------

// The surface is shared with the backend, which may go on to change its
// curves, ribbons and control points; the fields depend on the domain and the
// parameterization only, and those are never changed once an Evaluation
// refers to them (see TransfiniteBackend::evaluate).  The ribbon surfaces are
// those of the surface as it is when they are asked for.
class TransfiniteSource final : public Source {
public:
  /// `ribbons`: the surface has the library's ribbons with cross-tangents
  /// (hasCrossTangents()), which can be shown.  `indices`: of the control
  /// points of an S-patch (SPatchNet::indices), if the surface is one.
  /// `influence`: if the S-patch net is made from other control points (the
  /// biharmonic S-patch), what gives, for a control point named by a
  /// FieldId, the factor every point of the net moves with it by.
  using Influence = std::function<std::vector<double>(const FieldId&)>;
  TransfiniteSource(std::shared_ptr<const Surface> surface, Point2DVector uvs, bool ribbons,
                    std::vector<std::vector<int>> indices = {}, Influence influence = {})
      : surface_(std::move(surface)), uvs_(std::move(uvs)), ribbons_(ribbons), indices_(std::move(indices)),
        influence_(std::move(influence)),
        blends_(dynamic_cast<const Blends&>(*surface_)),
        bezier_(dynamic_cast<const SurfaceGeneralizedBezier*>(surface_.get())),
        hybrid_(dynamic_cast<const SurfaceHybrid*>(surface_.get()) != nullptr),
        deficient_(bezier_ || dynamic_cast<const SurfaceMidpoint*>(surface_.get())) {}

  int loops() const override { return 1; }
  int sides(int) const override { return int(surface_->domain()->size()); }

  bool has(FieldId::Kind kind) const override {
    switch (kind) {
      case FieldId::ControlBlend: return bezier_ != nullptr || !indices_.empty();
      case FieldId::Deficiency: return deficient_;
      case FieldId::SideBlend: return blends_.blended();
      // (Of the implicit parameters of the curved domain.)
      case FieldId::Distance:
      case FieldId::ViewDistance:
      case FieldId::ViewWeight: return false;
      default: return true;
    }
  }

  std::vector<double> field(const FieldId& id) const override {
    std::function<double(const Point2D&)> value;
    const auto side = std::size_t(id.side);
    switch (id.kind) {
      case FieldId::S:
      case FieldId::H:
        value = [&, c = id.kind == FieldId::S ? 0 : 1](const Point2D& uv) {
          return blends_.sideParameters(uv)[side][c];
        };
        break;
      case FieldId::SideBlend:
        value = [&](const Point2D& uv) { return blends_.sideBlends(uv)[side]; };
        break;
      case FieldId::Deficiency:
        value = [&](const Point2D& uv) {
          const DoubleVector blends = blends_.sideBlends(uv);
          return 1.0 - std::accumulate(blends.begin(), blends.end(), 0.0);
        };
        break;
      case FieldId::Distance:
      case FieldId::ViewDistance:
      case FieldId::ViewWeight:
        throw af::Error("this patch type has no such field");  // (see has())
      case FieldId::ControlBlend: {
        if (!indices_.empty()) {
          const auto& barycentric = dynamic_cast<const ParameterizationBarycentric&>(*surface_->parameterization());
          if (influence_) {
            // A control point the S-patch net is made from: the blends of
            // the net, each by what its point takes from that one.
            const std::vector<double> factors = influence_(id);
            std::vector<double> values;
            values.reserve(uvs_.size());
            for (const Point2D& uv : uvs_) {
              const DoubleVector bc = barycentric.barycentric(uv);
              double sum = 0;
              for (std::size_t k = 0; k < indices_.size(); ++k)
                if (factors[k] != 0) sum += factors[k] * simplexBernstein(indices_[k], bc);
              values.push_back(sum);
            }
            return values;
          }
          // An S-patch: the Bernstein polynomial of the point's index.
          if (id.column < 0 || std::size_t(id.column) >= indices_.size())
            throw af::Error("the control net has no such point");
          const std::vector<int>& index = indices_[std::size_t(id.column)];
          value = [&](const Point2D& uv) { return simplexBernstein(index, barycentric.barycentric(uv)); };
          break;
        }
        const std::size_t n = surface_->domain()->size(), d = bezier_->degree(), layers = bezier_->layers();
        const auto j = std::size_t(id.column), k = std::size_t(id.row);
        if (id.side < 0 || side >= n || id.column < 0 || j > d || id.row < 0 || k >= layers)
          throw af::Error("the control net has no such point");
        // The Hybrid patch gives a point a weight of its own only where it
        // stands in a row from the third on (SurfaceHybrid::eval); the first
        // two rows of a side are its ribbon.
        const auto own = [&](std::size_t row, std::size_t column) {
          return !hybrid_ || (row >= 2 && column >= row && column <= d - row);
        };
        const bool here = own(k, j), before = j < layers && own(j, d - k), after = j >= layers && d - j < layers && own(d - j, k);
        if (!here && !before && !after)
          throw af::Error("this control point has no weight of its own: the first two rows of a side are blended "
                          "as its ribbon");
        value = [=, this](const Point2D& uv) {
          // A point within `layers` columns of a corner is also a point of the
          // neighbouring side (SurfaceGeneralizedBezier::setControlPoint), and
          // has a weight there as well.
          double w = here ? bezier_->weight(side, j, k, uv) : 0.0;
          if (before) w += bezier_->weight((side + n - 1) % n, d - k, j, uv);
          else if (after) w += bezier_->weight((side + 1) % n, k, d - j, uv);
          return w;
        };
        break;
      }
    }
    std::vector<double> values;
    values.reserve(uvs_.size());
    for (const Point2D& uv : uvs_) values.push_back(value(uv));
    return values;
  }

  std::vector<SideValues> sideValues(std::size_t vertex) const override {
    const Point2D& uv = uvs_[vertex];
    const Point2DVector sds = blends_.sideParameters(uv);
    const DoubleVector blends = blends_.sideBlends(uv);  // empty if the patch is not blended
    std::vector<SideValues> values(sds.size());
    for (std::size_t i = 0; i < sds.size(); ++i) {
      values[i].s = sds[i][0];
      values[i].h = sds[i][1];
      values[i].blend = i < blends.size() ? blends[i] : 0.0;
      if (bezier_) {
        // SurfaceGeneralizedBezier::weight() without what it does at the
        // corners and on the diagonals: the Bernstein products of the side's
        // rows, all of them.
        const std::size_t d = bezier_->degree();
        double along = 0, across = 0;
        for (std::size_t j = 0; j <= d; ++j) along += bernstein(j, d, sds[i][0]);
        for (std::size_t k = 0; k < bezier_->layers(); ++k) across += bernstein(k, d, sds[i][1]);
        values[i].plain = along * across;
      }
    }
    return values;
  }

  std::vector<af::TriMesh> ribbonSurfaces(double length, int along, int across) const override {
    std::vector<af::TriMesh> strips;
    // (A GB patch is its control net, and the C0 Coons and the harmonic
    // surface take the curves alone: the library's ribbons are no part of them.)
    if (!ribbons_) return strips;
    for (std::size_t side = 0; side < surface_->domain()->size(); ++side) {
      const Ribbon& ribbon = *surface_->ribbon(side);
      af::TriMesh& strip = strips.emplace_back(ribbonStrip(along, across));
      for (int i = 0; i < along; ++i) {
        // As Ribbon::eval(), with the cross-derivative — a frame along the
        // curve — computed once per column.
        const double s = double(i) / (along - 1);
        const af::Vec3 point = fromGeom(ribbon.curve()->eval(s)), tangent = fromGeom(ribbon.crossDerivative(s));
        for (int j = 0; j < across; ++j)
          strip.points[std::size_t(j * along + i)] = point + (length / 3 * j / (across - 1)) * tangent;
      }
    }
    return strips;
  }

private:
  std::shared_ptr<const Surface> surface_;
  Point2DVector uvs_;  // domain position of every vertex
  bool ribbons_;       // the surface has ribbons with cross-tangents
  std::vector<std::vector<int>> indices_;  // an S-patch: the indices of its control points
  Influence influence_;                    // ... made from other control points: see the constructor
  const Blends& blends_;
  const SurfaceGeneralizedBezier* bezier_;  // the surface, if it is a GB patch (or the Hybrid one, which is one)
  bool hybrid_;                             // ... the Hybrid one
  bool deficient_;                          // its blends do not sum to 1
};

// --- Evaluation -------------------------------------------------------------------

class TransfiniteBackend final : public Backend {
public:
  Evaluation evaluate(const PatchModel& model, const Settings& settings, Change change, bool /*deformationOnly*/) override {
    const std::vector<Side>& sides = model.loops[0];
    // The surface object is kept as long as its domain and parameterization
    // stay what they are — the local parameters of the mesh vertices, which
    // the parameterization caches, are a good part of the work.  That is the
    // case for an interior change, and for any change of the control points
    // on a regular domain, which depends on the number of sides only.
    const bool keep = surface_ && surface_->domain()->size() == sides.size() &&
                      (change == Change::Interior ||
                       (change == Change::Boundary && settings.domain == DomainType::Regular));
    if (!keep) {
      domain_ = makeDomain(settings.domain);
      surface_ = makeSurface(settings, domain_);
    }
    const bool interior = keep && change == Change::Interior;
    dynamic_cast<Freezable&>(*domain_).frozen = interior;

    Evaluation result;
    std::optional<SPatchNet> made;  // the net of an S-patch that is not the model's
    if (settings.type == PatchType::BiharmonicSPatch) made = biharmonicSPatch(model);
    if (settings.type == PatchType::SPatch || made) {
      auto& spatch = dynamic_cast<Patch<SurfaceSPatch>&>(*surface_);
      const SPatchNet& net = made ? *made : *model.spatch;
      spatch.initNetwork(sides.size(), std::size_t(net.depth));
      for (std::size_t k = 0; k < net.points.size(); ++k)
        spatch.setControlPoint(SurfaceSPatch::Index(net.indices[k].begin(), net.indices[k].end()), toGeom(net.points[k]));
      if (!interior) spatch.setLoop(curvesOf(sides));  // boundary curves -> domain
    } else if (auto* bezier = dynamic_cast<SurfaceGeneralizedBezier*>(surface_.get())) {
      const auto degree = std::size_t(model.net->degree);
      bezier->initNetwork(sides.size(), degree);
      for (std::size_t i = 0; i < sides.size(); ++i)
        for (std::size_t k = 0; k < sides[i].rows.size(); ++k)
          for (std::size_t j = 0; j <= degree; ++j)
            bezier->setIndividualControlPoint(i, j, k, toGeom(sides[i].rows[k][j]));
      bezier->setCentralControlPoint(toGeom(model.net->center));
      if (!interior) bezier->setupLoop();  // boundary curves -> domain
      if (settings.type == PatchType::HybridGB) {
        // ... and the ribbons along those curves, which the patch blends.
        setBoundary(*surface_, sides, true);
        if (!interior) rememberNormals(*surface_, sides.size());
      }
    } else {
      setBoundary(*surface_, sides, interior);
      if (!interior && hasCrossTangents(settings.type)) rememberNormals(*surface_, sides.size());
      if (auto* midpoint = dynamic_cast<SurfaceMidpoint*>(surface_.get())) {
        if (model.midpoint) midpoint->setMidpoint(toGeom(*model.midpoint));
        else midpoint->unsetMidpoint();
        result.midpoint = fromGeom(midpoint->eval(surface_->domain()->center()));
      }
    }

    // As Surface::eval(resolution), into our mesh type.
    const Domain& domain = *surface_->domain();
    const auto resolution = std::size_t(settings.resolution);
    const Point2DVector& uvs = domain.parameters(resolution);
    result.domain.reserve(uvs.size());
    result.surface.points.reserve(uvs.size());
    for (const Point2D& uv : uvs) result.domain.push_back(fromGeom(uv));
    if (settings.type == PatchType::Harmonic) {
      // A discrete surface: the library solves for all vertices of this very
      // mesh at once (and has no value at a single point).
      const Geometry::TriMesh mesh = surface_->eval(resolution);
      if (mesh.points().size() != uvs.size()) throw af::Error("the harmonic surface could not be evaluated");
      for (const Point3D& p : mesh.points()) result.surface.points.push_back(fromGeom(p));
    } else {
      for (const Point2D& uv : uvs) result.surface.points.push_back(fromGeom(surface_->eval(uv)));
    }
    const Geometry::TriMesh topology = domain.meshTopology(resolution);
    for (const auto& t : topology.triangles())
      result.surface.triangles.push_back({af::Index(t[0]), af::Index(t[1]), af::Index(t[2])});
    orientTriangles(result);

    // Side i of the domain polygon runs from vertex i - 1 to vertex i.
    const Point2DVector& corners = domain.vertices();
    for (std::size_t i = 0; i < corners.size(); ++i)
      result.outline.push_back({fromGeom(corners[(i + corners.size() - 1) % corners.size()]), fromGeom(corners[i])});
    TransfiniteSource::Influence influence;
    if (made) {
      Evaluation::DerivedNet& shown = result.derivedNet.emplace();
      shown.depth = made->depth;
      shown.points = made->points;
      for (const auto& index : made->indices) shown.classes.push_back(spatchNetClass(index, made->depth));
      for (const auto& edge : spatchNetEdges(*made)) shown.edges.push_back({af::Index(edge[0]), af::Index(edge[1])});
      // The net is linear in the control points it is made from: what it
      // takes from one of them is how far it moves when that one moves by 1.
      influence = [model, net = *made](const FieldId& id) {
        PatchModel moved = model;
        const Handle handle{Handle::Control, id.loop, id.side, id.row, id.column};
        // (A step of the size of the model, for the sake of the difference.)
        double step = 1;
        for (const af::Vec3& p : net.points) step = std::max(step, p.cwiseAbs().maxCoeff());
        move(moved, handle, position(moved, handle) + af::Vec3(step, 0, 0));  // throws if there is no such point
        const SPatchNet other = biharmonicSPatch(moved);
        std::vector<double> factors;
        bool any = false;
        for (std::size_t k = 0; k < net.points.size(); ++k) {
          const double factor = (other.points[k].x() - net.points[k].x()) / step;
          // (Rounding of the solution: far below any factor that is one.)
          factors.push_back(std::abs(factor) > 1e-9 ? factor : 0.0);
          any = any || factors.back() != 0;
        }
        if (!any) throw af::Error("the patch does not use this control point: only the first two rows of every side");
        return factors;
      };
    }
    result.source = std::make_shared<TransfiniteSource>(
        surface_, uvs, hasCrossTangents(settings.type),
        made ? made->indices : settings.type == PatchType::SPatch ? model.spatch->indices : std::vector<std::vector<int>>(),
        std::move(influence));
    return result;
  }

private:
  std::shared_ptr<Surface> surface_;  // a Patch<S>, shared with the Evaluations made from it
  std::shared_ptr<Domain> domain_;    // its domain, a FreezableDomain<D>
};

}  // namespace

std::unique_ptr<Backend> makeTransfiniteBackend() { return std::make_unique<TransfiniteBackend>(); }

void generateRibbons(PatchModel& model) {
  if (!defect(model).empty() || !isSingleLoop(model))
    throw af::Error("ribbons can only be generated for a single loop of 3 or more sides");
  std::vector<Side>& sides = model.loops[0];
  // Any of the transfinite surfaces would do: they share the ribbon type
  // (RibbonCompatibleWithHandler).
  SurfaceSideBased surface;
  setBoundary(surface, sides);

  for (std::size_t i = 0; i < sides.size(); ++i) {
    Side& side = sides[i];
    const auto p = std::size_t(side.degree), n = std::size_t(side.columns());
    const Geometry::BSBasis basis(p, side.knots);
    // Collocation at the Greville abscissae, where the basis is well
    // conditioned (Schoenberg-Whitney): sum_j T_j N_j(g_a) = T(g_a).
    Eigen::MatrixXd collocation = Eigen::MatrixXd::Zero(Eigen::Index(n), Eigen::Index(n));
    Eigen::MatrixX3d values(Eigen::Index(n), 3);
    DoubleVector coefficients;
    for (std::size_t a = 0; a < n; ++a) {
      const double g = std::accumulate(side.knots.begin() + std::ptrdiff_t(a + 1),
                                       side.knots.begin() + std::ptrdiff_t(a + p + 1), 0.0) / double(p);
      const std::size_t span = basis.findSpan(g);
      basis.basisFunctions(span, g, coefficients);
      for (std::size_t c = 0; c <= p; ++c)
        collocation(Eigen::Index(a), Eigen::Index(span - p + c)) = coefficients[c];
      values.row(Eigen::Index(a)) = fromGeom(surface.ribbon(i)->crossDerivative(g)).transpose();
    }
    const Eigen::MatrixX3d tangents = collocation.partialPivLu().solve(values);
    const double d = side.crossDegree > 0 ? side.crossDegree : 3;  // libcdgbs's default for two rows
    side.rows.resize(1);
    side.rows.emplace_back(n);
    for (std::size_t j = 0; j < n; ++j)
      side.rows[1][j] = side.rows[0][j] + tangents.row(Eigen::Index(j)).transpose() / d;
  }
}

}  // namespace patch
