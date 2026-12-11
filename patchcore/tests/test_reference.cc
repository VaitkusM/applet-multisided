// patchcore against the libraries used directly on the same files, and the
// desktop build against the WebAssembly build.
#include "samples.hh"

#include <io.hh>  // transfinite's readers
#include <libcdgbs/SurfGBS.hpp>
#include <libcdgbs/TemplatePatch.hpp>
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
// target edge length that Settings::resolution stands for and the one step
// patchcore adds: the domain boundary is rounded to single precision before
// meshing (see CdgbsBackend::rebuild).  Without that step Triangle places
// some vertices elsewhere, on this as on any other change in the last bits.
//
// With `options` the result is the template or Hybrid GBS patch of
// libcdgbs::evaluateTemplatePatchMesh() instead (the ribbons loaded with the
// depth as their cross-degree for the Hybrid kind, as that asks for), and
// `net`, if given, receives the control point of every template vertex as
// libcdgbs::writeTemplateOBJ() draws the net.
std::vector<af::Vec3> cdgbsReference(const std::string& file, int resolution,
                                     std::vector<std::array<double, 2>>& hWidths,
                                     const libcdgbs::TemplatePatchOptions* options = nullptr,
                                     std::vector<af::Vec3>* net = nullptr) {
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
  if (options && options->kind == libcdgbs::TemplatePatchOptions::Kind::Hybrid)
    params.cross_degree = std::size_t(options->depth);

  SurfGBS surf;
  REQUIRE(read(surf, params));
  surf.compute_domain_boundary();
  for (auto& loop : surf.domain_boundary_curves)
      for (auto& side : loop)
        for (Eigen::Vector3d& p : side) p = p.cast<float>().cast<double>();
  surf.compute_domain_mesh();
  REQUIRE(surf.compute_local_parameters());
  surf.compute_blend_functions();
  if (options) {
    libcdgbs::TemplatePatch patch;
    std::string error;
    const bool ok = libcdgbs::evaluateTemplatePatchMesh(surf, *options, surf.meshSurface, &patch, &error);
    REQUIRE_MESSAGE(ok, error);
    if (net)
      for (std::size_t v = 0; v < patch.tpl.vertices.size(); ++v) {
        Geometry::Point3D point = patch.cps.interior[v];
        if (patch.layers.layer[v] < 2) {
          point = Geometry::Point3D(0, 0, 0);
          std::size_t copies = 0;
          for (const auto& e : patch.layers.entries[v])
            if (e.row == patch.layers.layer[v]) {
              point += patch.cps.exterior[e.side][std::size_t(e.row)][std::size_t(e.col)];
              ++copies;
            }
          point = point / double(copies);
        }
        net->push_back(samples::vec(point));
      }
  } else {
    REQUIRE(surf.evaluate_mesh(surf.meshSurface, true, SurfGBS::GBS));
  }
  for (const auto& loop : surf.h_widths) hWidths.insert(hWidths.end(), loop.begin(), loop.end());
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
  for (const char* file : {"patch-1.mgbs", "pd-pocket.mgbs", "DoubleVB.gbs", "Pocket.cgb", "Pocket6.gbp",
                           "cagd86.gbp", "threeloops.mlp", "VShape_hole.mgbs"}) {
    INFO(std::string(file));
    const int resolution = 10;
    const auto evaluation =
        Evaluator().evaluate(samples::load(file), samples::settingsFor(PatchType::CurvedDomainGBS, resolution));
    const double size = evaluation->surface.bounds().diagonal();
    std::vector<af::Vec3> reference;
    std::vector<std::array<double, 2>> hWidths;
    {
      const QuietStdout quiet;
      reference = cdgbsReference(file, resolution, hWidths);
    }
    CHECK(samples::distance(evaluation->surface.points, reference) < 1e-9 * size);
    // The default settings are the library's automatic h-widths, to the bit.
    CHECK(evaluation->hWidths == hWidths);
  }
}

// The template and the Hybrid GBS patch are assembled here from the library's
// steps (so that an interior change need not repeat those that depend on the
// domain alone); the library's own pipeline must give the same.
TEST_CASE("template and Hybrid GBS patches evaluate as libcdgbs evaluates them") {
  using Options = libcdgbs::TemplatePatchOptions;
  using Interior = Settings::TemplateInterior;
  struct Case {
    const char* file;
    PatchType type;
    int depth;
    Settings::TemplateType templateType;
    Interior interior;
  };
  const PatchType T = PatchType::TemplateGBS, H = PatchType::HybridGBS;
  const auto Auto = Settings::TemplateType::Auto, Bezier = Settings::TemplateType::Bezier,
             BSpline = Settings::TemplateType::BSpline;
  const std::vector<Case> cases{
      {"cagd86.gbp", T, 4, Auto, Interior::Smoothing},      {"cagd86.gbp", H, 4, Auto, Interior::Smoothing},
      {"cagd86.gbp", T, 5, Auto, Interior::Elevation},      {"cagd86.gbp", H, 6, Auto, Interior::Elevation},
      {"cagd86.gbp", T, 5, BSpline, Interior::GuideGBS},    {"cagd86.gbp", H, 5, BSpline, Interior::Smoothing},
      {"Pocket6.gbp", H, 5, Auto, Interior::GuideGBS},      {"Pocket6.gbp", T, 4, Bezier, Interior::GuideBiharmonic},
      {"patch-1.mgbs", T, 6, Auto, Interior::Smoothing},    {"patch-1.mgbs", H, 4, Auto, Interior::GuideBiharmonic},
      {"pd-pocket.mgbs", T, 4, Auto, Interior::Smoothing},  {"pd-pocket.mgbs", H, 5, Auto, Interior::GuideGBS},
      {"DoubleVB.gbs", T, 5, Auto, Interior::GuideGBS},     {"DoubleVB.gbs", H, 4, Auto, Interior::Smoothing},
      {"Pocket.cgb", H, 5, Auto, Interior::Smoothing},      {"threeloops.mlp", T, 4, Auto, Interior::Smoothing},
      {"threeloops.mlp", H, 5, Auto, Interior::Smoothing},  {"VShape_hole.mgbs", T, 5, Auto, Interior::GuideGBS},
      {"VShape_hole.mgbs", H, 4, Auto, Interior::Smoothing},
  };
  for (const Case& c : cases) {
    INFO(std::string(c.file));
    CAPTURE(int(c.type));
    CAPTURE(c.depth);
    CAPTURE(int(c.interior));
    const int resolution = 10;
    Settings settings = samples::settingsFor(c.type, resolution);
    settings.patchDepth = c.depth;
    settings.templateType = c.templateType;
    settings.templateInterior = c.interior;
    const auto evaluation = Evaluator().evaluate(samples::load(c.file), settings);
    const double size = evaluation->surface.bounds().diagonal();

    Options options;
    options.depth = c.depth;
    options.kind = c.type == H ? Options::Kind::Hybrid : Options::Kind::Template;
    options.type = c.templateType == Auto ? Options::Type::Auto
                   : c.templateType == Bezier ? Options::Type::Bezier
                                              : Options::Type::BSpline;
    options.interior = c.interior == Interior::Smoothing   ? Options::Interior::Smoothing
                       : c.interior == Interior::Elevation ? Options::Interior::Elevation
                       : c.interior == Interior::GuideGBS  ? Options::Interior::GuideGBS
                                                           : Options::Interior::GuideBiharmonic;
    std::vector<af::Vec3> reference, net;
    std::vector<std::array<double, 2>> hWidths;
    {
      const QuietStdout quiet;
      reference = cdgbsReference(c.file, resolution, hWidths, &options, &net);
    }
    CHECK(samples::distance(evaluation->surface.points, reference) < 1e-9 * size);
    REQUIRE(evaluation->templateNet);
    CHECK(samples::distance(evaluation->templateNet->points, net) < 1e-9 * size);
  }
}

// --- Desktop build = WebAssembly build -----------------------------------------
//
// Both builds must reproduce the vertex positions below (computed by the
// desktop build on arm64 macOS) to 1e-9 of the patch size.  A digest stands
// for the positions: sum_i cos(i) p_i, which is sensitive to their order.
// To regenerate the table after a deliberate change:
//   patchcore_tests --no-skip -tc="print the digests"

namespace {

struct Digest {
  const char* file;
  PatchType type;
  std::size_t vertices;
  af::Vec3 sum;
};

Digest digestOf(const char* file, PatchType type) {
  const auto evaluation = Evaluator().evaluate(samples::load(file), samples::settingsFor(type));
  af::Vec3 sum = af::Vec3::Zero();
  const auto& points = evaluation->surface.points;
  for (std::size_t i = 0; i < points.size(); ++i) sum += std::cos(double(i)) * points[i];
  return {file, type, points.size(), sum};
}

// Every sample as every type, except where the result is not reproducible:
//  - domains with holes (libcdgbs places the holes with closest-point searches,
//    whose outcome flips with the last bits of the platform's math library,
//    and the domain mesh follows);
//  - the transfinite types on pd-pocket.mgbs, which are ill-defined at its
//    smooth corners.
template <class Visit>
void forEachReproducible(Visit visit) {
  for (const auto& sample : samples::kSamples)
    for (PatchType type : sample.types) {
      if (sample.loops > 1) continue;
      if (std::string(sample.file) == "pd-pocket.mgbs" && !overCurvedDomain(type)) continue;
      visit(sample.file, type);
    }
}

const PatchType SB = PatchType::SideBased, GC = PatchType::GeneralizedCoons, MP = PatchType::Midpoint,
                GB = PatchType::GeneralizedBezier, CD = PatchType::CurvedDomainGBS, TG = PatchType::TemplateGBS,
                HG = PatchType::HybridGBS;
const std::vector<Digest> kDigests{
#include "digests.inc"
};

}  // namespace

TEST_CASE("print the digests" * doctest::skip()) {
  const char* names[] = {"SB", "GC", "MP", "GB", "CD", "TG", "HG"};
  forEachReproducible([&](const char* file, PatchType type) {
    const Digest d = digestOf(file, type);
    std::printf("    {\"%s\", %s, %zu, {%.15g, %.15g, %.15g}},\n", file, names[int(type)], d.vertices, d.sum.x(),
                d.sum.y(), d.sum.z());
  });
}

TEST_CASE("the desktop and the WebAssembly build give the same vertices") {
  std::size_t checked = 0;
  forEachReproducible([&](const char* file, PatchType type) {
    INFO(std::string(file));
    CAPTURE(int(type));
    const auto expected = std::find_if(kDigests.begin(), kDigests.end(), [&](const Digest& d) {
      return std::string(d.file) == file && d.type == type;
    });
    REQUIRE(expected != kDigests.end());
    const Digest actual = digestOf(file, type);
    CHECK(actual.vertices == expected->vertices);
    const double size = samples::load(file).loops[0][0].rows[0][0].norm() + 1;  // scale of the coordinates
    CHECK((actual.sum - expected->sum).norm() < 1e-9 * size);
    ++checked;
  });
  CHECK(checked == kDigests.size());
}
