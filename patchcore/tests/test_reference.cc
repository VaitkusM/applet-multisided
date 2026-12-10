// patchcore against the libraries used directly on the same files, and the
// desktop build against the WebAssembly build.
#include "samples.hh"

#include <io.hh>  // transfinite's readers
#include <libcdgbs/SurfGBS.hpp>
#include <transfinite/domain.hh>
#include <transfinite/surface-generalized-bezier.hh>
#include <transfinite/surface-generalized-coons.hh>
#include <transfinite/surface-midpoint.hh>
#include <transfinite/surface-side-based.hh>

#include <cmath>
#include <cstdio>

using namespace patch;

namespace {

std::vector<af::Vec3> points(const Geometry::TriMesh& mesh) {
  std::vector<af::Vec3> result;
  for (const auto& p : mesh.points()) result.push_back(samples::vec(p));
  return result;
}

// transfinite's own way from a curve-loop file to a mesh.
template <class Surface>
std::vector<af::Vec3> transfiniteReference(const char* file, int resolution) {
  Surface surface;
  surface.setCurves(readLOP(samples::path(file)));
  surface.setupLoop();
  surface.update();
  return points(surface.eval(std::size_t(resolution)));
}

// libcdgbs's own way from a ribbon file to a mesh (Example.cpp), with the
// target edge length that Settings::resolution stands for.
std::vector<af::Vec3> cdgbsReference(const std::string& file, int resolution) {
  using libcdgbs::SurfGBS;
  const auto read = [&](SurfGBS& surf, const SurfGBS::InputParams& params) {
    const std::string format = af::formatOf(file), path = samples::path(file);
    return format == "mgbs"  ? surf.readMGBS(path, params)
           : format == "gbs" ? surf.readGBS(path, params)
           : format == "cgb" ? surf.readCGB(path, params)
           : format == "gbp" ? surf.readGBP(path, params)
                             : surf.readMLP(path, params);
  };
  SurfGBS::InputParams params;  // the library's defaults
  // The mean side length, from the file as libcdgbs reads it.
  params.merge_smooth_corners = false;
  SurfGBS probe;
  REQUIRE(read(probe, params));
  double length = 0;
  std::size_t sides = 0;
  for (const auto& loop : probe.ribbons)
    for (const auto& ribbon : loop) {
      Geometry::PointVector row;
      for (std::size_t c = 0; c < ribbon.numControlPoints()[0]; ++c) row.push_back(ribbon.controlPoint(c, 0));
      length += Geometry::BSCurve(ribbon.basisU().degree(), ribbon.basisU().knots(), row).arcLength(0, 1);
      ++sides;
    }
  params = SurfGBS::InputParams();
  params.target_length = length / double(sides) / resolution;

  SurfGBS surf;
  REQUIRE(read(surf, params));
  surf.compute_domain_boundary();
  surf.compute_domain_mesh();
  REQUIRE(surf.compute_local_parameters());
  surf.compute_blend_functions();
  REQUIRE(surf.evaluate_mesh(surf.meshSurface, true, SurfGBS::GBS));
  std::vector<af::Vec3> result;
  for (const auto v : surf.meshSurface.vertices()) {
    const auto& p = surf.meshSurface.point(v);
    result.emplace_back(p[0], p[1], p[2]);
  }
  return result;
}

// Silences what libcdgbs prints while the reference runs.
struct QuietStdout {
  std::streambuf *cout = std::cout.rdbuf(nullptr), *cerr = std::cerr.rdbuf(nullptr);
  ~QuietStdout() {
    std::cout.rdbuf(cout);
    std::cerr.rdbuf(cerr);
  }
};

}  // namespace

TEST_CASE("curve loops evaluate exactly as transfinite evaluates them") {
  for (const char* file : {"cagd86.lop", "pocket6sided.lop"}) {
    INFO(std::string(file));
    const PatchModel model = samples::load(file);
    const auto evaluate = [&](PatchType type) {
      return Evaluator().evaluate(model, samples::settingsFor(type))->surface.points;
    };
    CHECK(samples::distance(evaluate(PatchType::SideBased), transfiniteReference<Transfinite::SurfaceSideBased>(file, 12)) == 0);
    CHECK(samples::distance(evaluate(PatchType::GeneralizedCoons), transfiniteReference<Transfinite::SurfaceGeneralizedCoons>(file, 12)) == 0);
    CHECK(samples::distance(evaluate(PatchType::Midpoint), transfiniteReference<Transfinite::SurfaceMidpoint>(file, 12)) == 0);
  }
}

TEST_CASE("GB nets evaluate exactly as transfinite evaluates them") {
  for (const char* file : {"cagd86.gbp", "Pocket6.gbp"}) {
    INFO(std::string(file));
    Transfinite::SurfaceGeneralizedBezier reference;
    loadBezier(samples::path(file), &reference);
    const auto evaluation = Evaluator().evaluate(samples::load(file), samples::settingsFor(PatchType::GeneralizedBezier));
    CHECK(samples::distance(evaluation->surface.points, points(reference.eval(12))) == 0);
    // The blend of a control point is the library's weight, plus that of its
    // twin in the neighbouring side where it has one (near the corners).
    const std::size_t n = reference.domain()->size(), d = reference.degree(), layers = reference.layers();
    const auto& uvs = reference.domain()->parameters(12);
    for (std::size_t k = 0; k < layers; ++k)
      for (std::size_t j = 0; j <= d; ++j) {
        const auto blend = evaluation->field({FieldId::ControlBlend, 0, 1, int(k), int(j)});
        REQUIRE(blend.size() == uvs.size());
        for (std::size_t v = 0; v < uvs.size(); v += 7) {
          double weight = reference.weight(1, j, k, uvs[v]);
          if (j < layers) weight += reference.weight(0, d - k, j, uvs[v]);
          else if (d - j < layers) weight += reference.weight(2 % n, k, d - j, uvs[v]);
          CHECK(blend[v] == weight);
        }
      }
  }
}

TEST_CASE("ribbon files evaluate as libcdgbs evaluates them") {
  const QuietStdout quiet;
  for (const char* file : {"patch-1.mgbs", "pd-pocket.mgbs", "DoubleVB.gbs", "Pocket.cgb", "Pocket6.gbp",
                           "cagd86.gbp", "threeloops.mlp", "VShape_hole.mgbs"}) {
    INFO(std::string(file));
    const int resolution = 10;
    const auto evaluation =
        Evaluator().evaluate(samples::load(file), samples::settingsFor(PatchType::CurvedDomainGBS, resolution));
    const double size = evaluation->surface.bounds().diagonal();
    CHECK(samples::distance(evaluation->surface.points, cdgbsReference(file, resolution)) < 1e-9 * size);
  }
}
