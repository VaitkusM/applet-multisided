// "Pick & Examine": the values the patch is built from at one picked point.
//
// A point of the patch is a triangle of its mesh and barycentric weights
// there (af::MeshPoint) — the same point on the surface and in the domain,
// whichever of the two it was picked in.  The libraries compute everything at
// the vertices of the mesh; inside a triangle the values of its corners are
// interpolated linearly, which is also how the iso-lines are drawn, and what
// is derived from them (shares of a total, the deficiency) is derived from
// the interpolated values, so that the numbers shown for one point agree with
// each other.  At a vertex they are the computed ones exactly.
#pragma once

#include <patch/evaluator.hh>

#include <af/geom/pick.hh>

#include <optional>
#include <vector>

struct Examined {
  // One side of the evaluated patch; see patch::SideValues.
  struct Side {
    double s = 0, h = 0;
    double blend = 0;             // the side's weight, with the weights mu where the type has them
    std::optional<double> plain;  // the same sum without mu (Generalized Bezier and curved-domain patches)
    std::optional<double> distance;  // from the side's curve (implicit local parameters; patch::FieldId::Distance)
  };
  // One curve that the h of a side is formed from, with the point's distance
  // from it and its weight there (patch::FieldId::ViewDistance, ViewWeight).
  struct Curve {
    patch::Evaluation::ImplicitEntry entry;
    double distance = 0, weight = 0;
  };

  af::MeshPoint at;
  std::optional<af::Index> vertex;  // the mesh vertex `at` is, if it is one
  af::Vec2 domain = af::Vec2::Zero();
  af::Vec3 position = af::Vec3::Zero();
  std::vector<Side> sides;  // in the order of patch::Evaluation::outline
  // With implicit local parameters: what the h of side `viewSide` of loop
  // `viewLoop` is formed from (patch::Evaluation::implicitView).
  int viewLoop = 0, viewSide = 0;
  std::vector<Curve> view;
  bool hasBlends = true;  // false: the patch is not blended (the biharmonic surface); `blend` means nothing
  bool hasDeficiency = false;
  // Blend of the control point selected for editing (patch::FieldId::ControlBlend), if there is one.
  std::optional<double> controlBlend;

  // The sums over all sides.
  double blendTotal() const {
    double total = 0;
    for (const Side& side : sides) total += side.blend;
    return total;
  }
  std::optional<double> plainTotal() const {
    double total = 0;
    for (const Side& side : sides) {
      if (!side.plain) return std::nullopt;
      total += *side.plain;
    }
    return sides.empty() ? std::nullopt : std::optional<double>(total);
  }
  // 1 - the sum of all blends (patch::FieldId::Deficiency), for the types that have one.
  std::optional<double> deficiency() const {
    return hasDeficiency ? std::optional<double>(1.0 - blendTotal()) : std::nullopt;
  }
  // "Normalized": a value as a share of the total of its kind; nothing where
  // the total is not positive.
  static std::optional<double> share(std::optional<double> value, std::optional<double> total) {
    if (!value || !total || !(*total > 0.0)) return std::nullopt;
    return *value / *total;
  }
};

// The corner of its triangle that a mesh point is nearest to (the first of
// equals), as a mesh point.
inline af::MeshPoint snapped(af::MeshPoint at) {
  Eigen::Index nearest = 0;
  at.weights.maxCoeff(&nearest);
  at.weights = af::Vec3::Unit(nearest);
  return at;
}

// Everything at a point of the evaluated patch.  `controlPoint`: the control
// point selected for editing, if any; `loop`, `side`: the side whose view is
// given where the local parameters are the implicit ones.  Throws af::Error
// if the triangle does not exist.
inline Examined examine(const patch::Evaluation& e, const af::MeshPoint& at,
                        const std::optional<patch::Handle>& controlPoint, int loop = 0, int side = 0) {
  const auto& triangles = e.surface.triangles;
  if (at.triangle >= triangles.size()) throw af::Error("the patch has no such triangle");
  const std::array<af::Index, 3>& corners = triangles[at.triangle];

  Examined result;
  result.at = at;
  result.domain = af::interpolate<af::Vec2>(at, triangles, e.domain);
  result.position = af::interpolate<af::Vec3>(at, triangles, e.surface.points);
  result.hasBlends = e.has(patch::FieldId::SideBlend);
  result.hasDeficiency = e.has(patch::FieldId::Deficiency);

  // The values of the corners that count, weighted.
  bool first = true;
  for (std::size_t i = 0; i < 3; ++i) {
    const double weight = at.weights[Eigen::Index(i)];
    if (weight == 0.0) continue;
    if (weight == 1.0) result.vertex = corners[i];
    const std::vector<patch::SideValues> values = e.sideValues(corners[i]);
    if (first) result.sides.resize(values.size());
    for (std::size_t k = 0; k < result.sides.size() && k < values.size(); ++k) {
      Examined::Side& side = result.sides[k];
      side.s += weight * values[k].s;
      side.h += weight * values[k].h;
      side.blend += weight * values[k].blend;
      // Present only if every corner has it (a type has it everywhere or nowhere).
      if (first) side.plain = values[k].plain ? std::optional<double>(weight * *values[k].plain) : std::nullopt;
      else if (side.plain && values[k].plain) *side.plain += weight * *values[k].plain;
      else side.plain.reset();
      if (first) side.distance = values[k].distance ? std::optional<double>(weight * *values[k].distance) : std::nullopt;
      else if (side.distance && values[k].distance) *side.distance += weight * *values[k].distance;
      else side.distance.reset();
    }
    first = false;
  }

  if (e.has(patch::FieldId::ViewDistance) && loop >= 0 && loop < e.loops() && side >= 0 && side < e.sides(loop)) {
    result.viewLoop = loop;
    result.viewSide = side;
    const std::vector<patch::Evaluation::ImplicitEntry> view = e.implicitView(loop, side);
    for (std::size_t k = 0; k < view.size(); ++k)
      result.view.push_back(
          {view[k],
           af::interpolate<double>(at, triangles, e.field({patch::FieldId::ViewDistance, loop, side, 0, int(k)})),
           af::interpolate<double>(at, triangles, e.field({patch::FieldId::ViewWeight, loop, side, 0, int(k)}))});
  }

  if (controlPoint && (controlPoint->kind == patch::Handle::Control || controlPoint->kind == patch::Handle::Net) &&
      e.has(patch::FieldId::ControlBlend)) {
    try {
      const std::vector<double> blend = e.field(
          {patch::FieldId::ControlBlend, controlPoint->loop, controlPoint->side, controlPoint->row, controlPoint->column});
      result.controlBlend = af::interpolate<double>(at, triangles, blend);
    } catch (const af::Error&) {
      // The patch has no blend for that point (see Evaluation::field); nothing to show.
    }
  }
  return result;
}
