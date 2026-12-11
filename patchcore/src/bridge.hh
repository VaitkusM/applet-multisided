// Internal: the model in the vocabulary of libgeom, which both geometry
// libraries build on, and the model checks shared by the sources.
#pragma once

#include "patch/model.hh"

#include <geometry.hh>

#include <cstdint>
#include <string>
#include <vector>

namespace patch {

inline Geometry::Point3D toGeom(const af::Vec3& p) { return {p.x(), p.y(), p.z()}; }
inline af::Vec3 fromGeom(const Geometry::Point3D& p) { return {p[0], p[1], p[2]}; }
inline af::Vec2 fromGeom(const Geometry::Point2D& p) { return {p[0], p[1]}; }

/// The types evaluated from the boundary curves alone.
inline bool isTransfinite(PatchType type) {
  return type == PatchType::SideBased || type == PatchType::GeneralizedCoons ||
         type == PatchType::Midpoint;
}

/// The boundary curve of a clamped side (rows[0]), over [0, 1].
Geometry::BSCurve boundaryCurve(const Side& side);

/// Why `model` cannot be evaluated or edited ("" if it is well-formed): every
/// loop has sides, every side consistent degree, knots and rows.
std::string defect(const PatchModel& model);

/// True if `model` is one loop of at least 3 clamped sides, which is what the
/// transfinite surfaces need.
bool isSingleLoop(const PatchModel& model);

/// True if the sides of loop 0 are the Bezier ribbons of model.net.
bool hasBezierNet(const PatchModel& model);

/// What stands for a patch whose sides consist of these sides of the model
/// ([loop][side]: the sides of that loop of the model, in order) in
/// PatchModel::constraintStructure.
std::uint64_t sideStructure(const std::vector<std::vector<std::vector<std::size_t>>>& inputs);

}  // namespace patch
