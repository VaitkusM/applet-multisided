// Internal: the model in the vocabulary of libgeom, which both geometry
// libraries build on, and the model checks shared by the sources.
#pragma once

#include "patch/model.hh"

#include <geometry.hh>

#include <array>
#include <cstdint>
#include <string>
#include <vector>

namespace patch {

inline Geometry::Point3D toGeom(const af::Vec3& p) { return {p.x(), p.y(), p.z()}; }
inline af::Vec3 fromGeom(const Geometry::Point3D& p) { return {p[0], p[1], p[2]}; }
inline af::Vec2 fromGeom(const Geometry::Point2D& p) { return {p[0], p[1]}; }

/// The types evaluated from the boundary curves alone.
inline bool isTransfinite(PatchType type) { return fromBoundaryCurves(type); }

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

/// True if `model` is a GB net the biharmonic S-patch can be made of.
bool hasBiharmonicSPatch(const PatchModel& model);

/// The edges of an S-patch control net, as pairs of point numbers (from
/// every point to those a unit of the index further on), and the class its
/// points are coloured by: by the number of sides they are within one row of.
std::vector<std::array<std::size_t, 2>> spatchNetEdges(const SPatchNet& net);
NetClass spatchNetClass(const std::vector<int>& index, int depth);

/// A number that stands for a sequence of numbers (FNV-1a over their bytes):
/// equal sequences give equal fingerprints, and different ones practically
/// never do.  For telling structures apart, not for security.
class Fingerprint {
public:
  void add(std::uint64_t value) {
    for (int byte = 0; byte < 8; ++byte) {
      hash_ ^= (value >> (8 * byte)) & 0xff;
      hash_ *= 1099511628211ull;
    }
  }
  std::uint64_t value() const { return hash_; }

private:
  std::uint64_t hash_ = 14695981039346656037ull;
};

/// What stands for a patch whose sides consist of these sides of the model
/// ([loop][side]: the sides of that loop of the model, in order) in
/// PatchModel::constraintStructure.
std::uint64_t sideStructure(const std::vector<std::vector<std::vector<std::size_t>>>& inputs);

}  // namespace patch
