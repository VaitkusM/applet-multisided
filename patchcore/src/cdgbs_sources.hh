// Internal: what an Evaluation over libcdgbs's curved domain computes its
// fields and ribbon surfaces from — the sources of the backend in cdgbs.cc,
// and the pieces of that backend's state which they share with it.
#pragma once

#include "backend.hh"
#include "bridge.hh"
#include "scalars.hh"

#include <libcdgbs/MedialTemplate.hpp>
#include <libcdgbs/SurfGBS.hpp>
#include <libcdgbs/TemplatePatch.hpp>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <memory>
#include <numeric>
#include <optional>
#include <utility>
#include <vector>

namespace patch::cdgbs {

using libcdgbs::SurfGBS;

using Ribbons = std::vector<std::vector<SurfGBS::Ribbon>>;  // [loop][side]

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
  std::vector<double> deformValues;  // Evaluation::deformValues
  // Evaluation::domainShape, domainShapeProblem, domainPolygon
  Settings::DomainShape domainShape = Settings::DomainShape::Curved;
  std::string domainShapeProblem;
  std::vector<af::Vec2> domainPolygon;
  std::optional<Evaluation::SimpleDomain> simpleDomain;  // Evaluation::simpleDomain
  std::optional<Evaluation::ImplicitParameters> implicitParameters;  // Evaluation::implicitParameters
  /// What the implicit parameters are formed from at every vertex of the
  /// domain mesh: computed when a field of them is first asked for (see
  /// CdgbsSource::details).
  mutable std::optional<std::vector<libcdgbs::SimpleDomain::ParameterDetails>> implicitDetails;
};

// The fields that only the implicit local parameters have.
inline bool ofImplicitParameters(FieldId::Kind kind) {
  return kind == FieldId::Distance || kind == FieldId::ViewDistance || kind == FieldId::ViewWeight;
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
  bool has(FieldId::Kind kind) const override {
    if (ofImplicitParameters(kind)) return frame_->implicitParameters && frame_->implicitParameters->applied;
    return kind != FieldId::ControlBlend || !surf_->displacement;
  }

  // What the implicit parameters are formed from, per vertex of the mesh
  // (has(FieldId::Distance) holds).  The library computes it again, as it
  // computed the parameters; once, when first asked for.
  const std::vector<libcdgbs::SimpleDomain::ParameterDetails>& details() const {
    if (!frame_->implicitDetails) {
      std::vector<libcdgbs::SimpleDomain::ParameterDetails> details;
      std::string why;
      if (!surf_->implicit_parameter_details(details, &why) || details.empty())
        throw af::Error("the distances of the implicit parameters could not be computed" +
                        (why.empty() ? std::string() : ": " + why));
      frame_->implicitDetails = std::move(details);
    }
    return *frame_->implicitDetails;
  }
  // The view of a side in ParameterDetails::views: one per side of the
  // perimeter, one for all the sides of a hole.
  static std::size_t viewOf(const FieldId& id) { return id.loop == 0 ? std::size_t(id.side) : 0; }

  std::vector<Evaluation::ImplicitEntry> implicitView(int loop, int side) const override {
    std::vector<Evaluation::ImplicitEntry> entries;
    for (const auto& entry : details().front().views[std::size_t(loop)][viewOf({FieldId::ViewDistance, loop, side})])
      entries.push_back({int(entry.loop), int(entry.side), entry.from, entry.to});
    return entries;
  }

  // The details at points of the plane.  Kept for the points last asked
  // about: the distances of several curves are wanted at the same ones.
  const std::vector<libcdgbs::SimpleDomain::ParameterDetails>& detailsAt(const std::vector<af::Vec2>& points) const {
    if (!at_ || at_->first != points) {
      std::vector<libcdgbs::SimpleDomain::Vec3> places;
      places.reserve(points.size());
      for (const af::Vec2& p : points) places.emplace_back(p.x(), p.y(), 0.0);
      std::vector<libcdgbs::SimpleDomain::ParameterDetails> details;
      std::string why;
      if (!surf_->implicit_parameter_details_at(places, details, &why) || details.size() != points.size())
        throw af::Error("the distances of the implicit parameters could not be computed" +
                        (why.empty() ? std::string() : ": " + why));
      at_ = std::make_shared<std::pair<std::vector<af::Vec2>, std::vector<libcdgbs::SimpleDomain::ParameterDetails>>>(
          points, std::move(details));
    }
    return at_->second;
  }

  std::vector<double> distanceAt(const FieldId& id, const std::vector<af::Vec2>& points) const override {
    const auto& all = detailsAt(points);
    const auto loop = std::size_t(id.loop);
    std::vector<double> values(points.size(), std::numeric_limits<double>::quiet_NaN());
    for (std::size_t k = 0; k < values.size(); ++k) {
      double d = values[k];
      if (id.kind == FieldId::Distance) {
        const std::size_t index = loop == 0 ? std::size_t(id.side) : frame_->loops[0].count + loop - 1;
        if (index < all[k].distance.size()) d = all[k].distance[index];
      } else if (loop < all[k].views.size() && viewOf(id) < all[k].views[loop].size()) {
        const auto& view = all[k].views[loop][viewOf(id)];
        // (As field(): a column there is not is an error, told once.)
        if (id.column < 0 || std::size_t(id.column) >= view.size())
          throw af::Error("the h of the side is not formed from that many curves");
        d = view[std::size_t(id.column)].distance;
      }
      if (std::isfinite(d)) values[k] = d;
    }
    return values;
  }

  // (Evaluation::DistanceZone lists the library's sectors in the library's order.)
  std::vector<Evaluation::DistanceZone> distanceZones(int loop, int side, const std::vector<af::Vec2>& points) const override {
    const libcdgbs::SimpleDomain::ParameterOptions options = surf_->implicit_parameter_options();
    std::vector<Evaluation::DistanceZone> zones;
    zones.reserve(points.size());
    for (const af::Vec2& p : points)
      zones.push_back(Evaluation::DistanceZone(int(surf_->simple_domain_shape.distanceZone(
          {p.x(), p.y(), 0.0}, std::size_t(loop), std::size_t(side), options))));
    return zones;
  }

  std::vector<Evaluation::ZoneSeparator> zoneSeparators(int loop, int side) const override {
    std::vector<Evaluation::ZoneSeparator> separators;
    using Kind = libcdgbs::SimpleDomain::ZoneSeparator::Kind;
    for (const auto& s : surf_->simple_domain_shape.zoneSeparators(std::size_t(loop), std::size_t(side),
                                                                   surf_->implicit_parameter_options())) {
      auto& copy = separators.emplace_back();
      copy.kind = s.kind == Kind::Ray    ? Evaluation::ZoneSeparator::Kind::Ray
                  : s.kind == Kind::Line ? Evaluation::ZoneSeparator::Kind::Line
                                         : Evaluation::ZoneSeparator::Kind::Segment;
      copy.from = {s.from[0], s.from[1]};
      copy.direction = {s.direction[0], s.direction[1]};
      copy.to = {s.to[0], s.to[1]};
      copy.within = s.within;
    }
    return separators;
  }

  std::vector<double> field(const FieldId& id) const override {
    const auto loop = std::size_t(id.loop);
    const auto& domain = frame_->domain;
    if (ofImplicitParameters(id.kind)) {
      const auto& all = details();
      std::vector<double> values(all.size());
      if (id.kind == FieldId::Distance) {
        // The sides of the perimeter, then the holes.
        const std::size_t index = loop == 0 ? std::size_t(id.side) : frame_->loops[0].count + loop - 1;
        for (std::size_t v = 0; v < values.size(); ++v) values[v] = all[v].distance[index];
      } else {
        const std::size_t view = viewOf(id);
        if (id.column < 0 || std::size_t(id.column) >= all.front().views[loop][view].size())
          throw af::Error("the h of the side is not formed from that many curves");
        for (std::size_t v = 0; v < values.size(); ++v) {
          const auto& entry = all[v].views[loop][view][std::size_t(id.column)];
          values[v] = id.kind == FieldId::ViewDistance ? entry.distance : entry.weight;
        }
      }
      return values;
    }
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
        if (has(FieldId::Distance))
          v.distance = details()[vertex].distance[loop == 0 ? side : frame_->loops[0].count + loop - 1];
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
                            int pinnedEnds) const override {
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
    if (!libcdgbs::setScalarValues(edited, value, std::size_t(pinnedEnds), &problem)) throw af::Error(problem);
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
  // detailsAt(): the points last asked about and their details.  (Shared by the copies of the source.)
  mutable std::shared_ptr<std::pair<std::vector<af::Vec2>, std::vector<libcdgbs::SimpleDomain::ParameterDetails>>> at_;
};
static_assert(int(libcdgbs::SimpleDomain::DistanceZone::Circle) == int(Evaluation::DistanceZone::Circle) &&
              int(libcdgbs::SimpleDomain::DistanceZone::Arc) == int(Evaluation::DistanceZone::Arc) &&
              int(libcdgbs::SimpleDomain::DistanceZone::Behind) == int(Evaluation::DistanceZone::Behind) &&
              int(libcdgbs::SimpleDomain::DistanceZone::Overlap) == int(Evaluation::DistanceZone::Overlap) &&
              int(libcdgbs::SimpleDomain::DistanceZone::Uncapped) == int(Evaluation::DistanceZone::Uncapped) &&
              int(Evaluation::DistanceZone::Uncapped) + 1 == Evaluation::kDistanceZones,
              "Evaluation::DistanceZone lists the sectors of libcdgbs in its order");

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
  bool has(FieldId::Kind kind) const override {
    if (ofImplicitParameters(kind)) return gbs_.has(kind);
    return kind != FieldId::ControlBlend || (hybrid_ && gbs_.has(kind));
  }
  std::vector<Evaluation::ImplicitEntry> implicitView(int loop, int side) const override {
    return gbs_.implicitView(loop, side);
  }
  std::vector<double> distanceAt(const FieldId& id, const std::vector<af::Vec2>& points) const override {
    return gbs_.distanceAt(id, points);
  }
  std::vector<Evaluation::DistanceZone> distanceZones(int loop, int side, const std::vector<af::Vec2>& points) const override {
    return gbs_.distanceZones(loop, side, points);
  }
  std::vector<Evaluation::ZoneSeparator> zoneSeparators(int loop, int side) const override {
    return gbs_.zoneSeparators(loop, side);
  }

  std::vector<double> field(const FieldId& id) const override {
    if (hybrid_ || id.kind == FieldId::S || id.kind == FieldId::H || ofImplicitParameters(id.kind)) return gbs_.field(id);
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
                            int pinnedEnds) const override {
    return gbs_.withControlVector(side, scalars, s, vector, pinnedEnds);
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

// The biharmonic surface over the curved domain.  It has the local
// parameters of the domain and the ribbons of the sides (their cross-
// derivatives are its boundary conditions, constrained or not), but it is
// not blended: there are no blend functions of sides or control points.
class BiharmonicSource final : public Source {
public:
  explicit BiharmonicSource(CdgbsSource gbs) : gbs_(std::move(gbs)) {}

  int loops() const override { return gbs_.loops(); }
  int sides(int loop) const override { return gbs_.sides(loop); }
  bool has(FieldId::Kind kind) const override {
    return kind == FieldId::S || kind == FieldId::H || (ofImplicitParameters(kind) && gbs_.has(kind));
  }
  std::vector<Evaluation::ImplicitEntry> implicitView(int loop, int side) const override {
    return gbs_.implicitView(loop, side);
  }
  std::vector<double> distanceAt(const FieldId& id, const std::vector<af::Vec2>& points) const override {
    return gbs_.distanceAt(id, points);
  }
  std::vector<Evaluation::DistanceZone> distanceZones(int loop, int side, const std::vector<af::Vec2>& points) const override {
    return gbs_.distanceZones(loop, side, points);
  }
  std::vector<Evaluation::ZoneSeparator> zoneSeparators(int loop, int side) const override {
    return gbs_.zoneSeparators(loop, side);
  }
  std::vector<double> field(const FieldId& id) const override { return gbs_.field(id); }  // (see has())
  std::vector<SideValues> sideValues(std::size_t vertex) const override {
    std::vector<SideValues> values = gbs_.sideValues(vertex);
    for (SideValues& v : values) {
      v.blend = 0;
      v.plain.reset();
    }
    return values;
  }
  std::vector<af::TriMesh> ribbonSurfaces(double length, int along, int across) const override {
    return gbs_.ribbonSurfaces(length, along, across);
  }
  Scalars withControlVector(std::size_t side, const Scalars& scalars, double s, const af::Vec3& vector,
                            int pinnedEnds) const override {
    return gbs_.withControlVector(side, scalars, s, vector, pinnedEnds);
  }
  Scalars constantScalars(std::size_t side, double alpha, double beta) const override {
    return gbs_.constantScalars(side, alpha, beta);
  }

private:
  CdgbsSource gbs_;
};

}  // namespace patch::cdgbs
