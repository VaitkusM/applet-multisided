// The bundled sample files (data/) and small helpers shared by the tests.
#pragma once

#include <patch/evaluator.hh>

#include <af/geom/mesh_io.hh>

#include <doctest.h>
#include <geometry.hh>  // libgeom, for the comparisons with the libraries

#include <array>
#include <fstream>
#include <iterator>
#include <map>
#include <string>

namespace samples {

using patch::PatchType;

struct Sample {
  const char* file;
  int loops, outerSides;
  std::vector<PatchType> types;  ///< as loaded
};

inline const std::vector<PatchType> kTransfinite{PatchType::SideBased,       PatchType::GeneralizedCoons,
                                                 PatchType::Midpoint,        PatchType::CompositeRibbon,
                                                 PatchType::C0Coons,         PatchType::Elastic,
                                                 PatchType::Harmonic};
inline std::vector<PatchType> with(std::vector<PatchType> types, std::initializer_list<PatchType> more) {
  types.insert(types.end(), more);
  return types;
}

// The types over the curved domain, which every model with ribbons offers.
inline const std::initializer_list<PatchType> kCurved{PatchType::CurvedDomainGBS, PatchType::TemplateGBS,
                                                      PatchType::HybridGBS, PatchType::CurvedDomainBiharmonic};

inline const std::vector<Sample> kSamples{
    {"cagd86.lop", 1, 5, kTransfinite},
    {"pocket6sided.lop", 1, 6, kTransfinite},
    {"cagd86.gbp", 1, 5, with(with(kTransfinite, {PatchType::GeneralizedBezier, PatchType::HybridGB, PatchType::BiharmonicSPatch}), kCurved)},
    {"Pocket6.gbp", 1, 6, with(with(kTransfinite, {PatchType::GeneralizedBezier, PatchType::HybridGB, PatchType::BiharmonicSPatch}), kCurved)},
    {"cagd86.sp", 1, 5, with(kTransfinite, {PatchType::SPatch})},
    {"patch-1.mgbs", 1, 4, with(kTransfinite, kCurved)},
    {"pd-pocket.mgbs", 1, 8, with(kTransfinite, kCurved)},  // two smooth corners
    {"DoubleVB.gbs", 1, 8, with(kTransfinite, kCurved)},
    {"Pocket.cgb", 1, 8, with(kTransfinite, kCurved)},
    {"threeloops.mlp", 3, 4, kCurved},
    {"VShape_hole.mgbs", 2, 6, kCurved},
    {"VShape.ngbs", 1, 6, with(kTransfinite, kCurved)},
};

inline std::string path(const std::string& file) { return std::string(PATCH_DATA_DIR) + "/" + file; }

inline std::string read(const std::string& file) {
  std::ifstream in(path(file), std::ios::binary);
  REQUIRE_MESSAGE(in.good(), "cannot read " << path(file));
  return {std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>()};
}

/// The file as it is: every ribbon a side.
inline patch::PatchModel loadRaw(const std::string& file) { return patch::load(read(file), af::formatOf(file)); }
/// The file as the applet opens it by default: smooth corners merged.
inline patch::PatchModel load(const std::string& file) {
  patch::PatchModel model = loadRaw(file);
  patch::mergeSmoothCorners(model);
  return model;
}

inline af::Vec3 vec(const Geometry::Point3D& p) { return {p[0], p[1], p[2]}; }
inline Geometry::Point3D point(const af::Vec3& p) { return {p.x(), p.y(), p.z()}; }

/// Settings for `type` with its default domain and parameterization.
inline patch::Settings settingsFor(PatchType type, int resolution = 12) {
  patch::Settings settings;
  settings.type = type;
  settings.resolution = resolution;
  if (!patch::overCurvedDomain(type)) {
    settings.domain = patch::domains(type).front();
    settings.parameterization = patch::parameterizations(type).front();
  }
  return settings;
}

/// Largest distance between corresponding points; infinite if the counts differ.
inline double distance(const std::vector<af::Vec3>& a, const std::vector<af::Vec3>& b) {
  if (a.size() != b.size()) return std::numeric_limits<double>::infinity();
  double d = 0;
  for (std::size_t i = 0; i < a.size(); ++i) d = std::max(d, (a[i] - b[i]).norm());
  return d;
}

/// The boundary edges of a mesh (those of exactly one triangle), directed as in it.
inline std::vector<std::array<af::Index, 2>> boundaryEdges(const af::TriMesh& mesh) {
  std::map<std::pair<af::Index, af::Index>, int> count;
  for (const auto& t : mesh.triangles)
    for (int k = 0; k < 3; ++k) ++count[std::minmax(t[k], t[(k + 1) % 3])];
  std::vector<std::array<af::Index, 2>> edges;
  for (const auto& t : mesh.triangles)
    for (int k = 0; k < 3; ++k)
      if (count[std::minmax(t[k], t[(k + 1) % 3])] == 1) edges.push_back({t[k], t[(k + 1) % 3]});
  return edges;
}

}  // namespace samples
