// libcdgbs used directly on the sample files: the reference that the tests
// compare patchcore with (test_reference.cc, test_constraints.cc).
#pragma once

#include "samples.hh"

#include <libcdgbs/SurfGBS.hpp>

#include <iostream>
#include <string>
#include <vector>

namespace direct {

using libcdgbs::SurfGBS;

/// Silences what libcdgbs prints while one of these exists.
struct Quiet {
  std::streambuf *cout = std::cout.rdbuf(nullptr), *cerr = std::cerr.rdbuf(nullptr);
  ~Quiet() {
    std::cout.rdbuf(cout);
    std::cerr.rdbuf(cerr);
  }
  Quiet() = default;
  Quiet(const Quiet&) = delete;
  Quiet& operator=(const Quiet&) = delete;
};

/// The library's reader for the format of the file at `path`.
inline bool read(SurfGBS& surf, const std::string& path, const SurfGBS::InputParams& params) {
  const std::string format = af::formatOf(path);
  return format == "mgbs"   ? surf.readMGBS(path, params)
         : format == "gbs"  ? surf.readGBS(path, params)
         : format == "ngbs" ? surf.readNGBS(path, params)
         : format == "cgb"  ? surf.readCGB(path, params)
         : format == "gbp"  ? surf.readGBP(path, params)
                            : surf.readMLP(path, params);
}

/// For SurfGBS::InputParams::global_inner_loop_scale in prepare(): the holes
/// as they project, not scaled (any value above 1 is that to the library).
inline constexpr double kProjectedHoles = 2.0;

/// The edge length of the domain mesh that patch::Settings::resolution stands
/// for: the mean arc length of the sides of the file, as libcdgbs reads it,
/// divided by the resolution.
inline double targetLength(const std::string& path, int resolution) {
  SurfGBS::InputParams params;
  params.merge_smooth_corners = false;
  SurfGBS probe;
  REQUIRE(read(probe, path, params));
  double length = 0;
  std::size_t sides = 0;
  for (const auto& loop : probe.ribbons)
    for (const auto& ribbon : loop) {
      Geometry::PointVector row;
      for (std::size_t c = 0; c < ribbon.numControlPoints()[0]; ++c) row.push_back(ribbon.controlPoint(c, 0));
      length += Geometry::BSCurve(ribbon.basisU().degree(), ribbon.basisU().knots(), row).arcLength(0, 1);
      ++sides;
    }
  return length / double(sides) / resolution;
}

/// libcdgbs's own way from a ribbon file to the local parameters of the patch
/// (Example.cpp), with the target edge length that `resolution` stands for
/// and the one step patchcore adds: the domain boundary is rounded to single
/// precision before meshing (see CdgbsBackend::rebuild).  Without that step
/// Triangle places some vertices elsewhere, on this as on any other change in
/// the last bits.  `params.target_length` is set here; the caller goes on
/// with the blend functions and the evaluation.
///
/// And one default of patchcore's that is not the library's: the local
/// parameters are not deformed (patch::Settings::deformParameters; the
/// library is given the identity, deform_value 1/2, where its own default 0
/// deforms) — unless `libraryDeformation`, which leaves `params.deform_value`
/// as it comes.
inline void prepare(SurfGBS& surf, const std::string& path, int resolution, SurfGBS::InputParams params,
                    bool libraryDeformation = false) {
  if (!libraryDeformation) params.deform_value = 0.5;
  // The holes as the applet has them by default: fitted, where the library
  // by itself has them as projected (a scale of 1).  A scale that was given
  // is kept; kProjectedHoles asks for the library's own.
  if (params.global_inner_loop_scale == 1.0) params.global_inner_loop_scale = 0.0;
  params.target_length = targetLength(path, resolution);
  REQUIRE(read(surf, path, params));
  surf.compute_domain_boundary();
  for (auto& loop : surf.domain_boundary_curves)
    for (auto& side : loop)
      for (Eigen::Vector3d& p : side) p = p.cast<float>().cast<double>();
  surf.compute_domain_mesh();
  REQUIRE(surf.compute_local_parameters());
}

/// The vertices of the library's surface mesh.
inline std::vector<af::Vec3> surfacePoints(const SurfGBS& surf) {
  std::vector<af::Vec3> points;
  for (const auto v : surf.meshSurface.vertices()) {
    const auto& p = surf.meshSurface.point(v);
    points.emplace_back(p[0], p[1], p[2]);
  }
  return points;
}

}  // namespace direct
