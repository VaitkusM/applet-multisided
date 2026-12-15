// The layouts of a template and the smoothing in a layout of one's choice
// (src/template_layout.hh), against libcdgbs used directly.
#include "reference.hh"
#include "samples.hh"
#include "template_layout.hh"

#include <libcdgbs/SurfGBS.hpp>
#include <libcdgbs/TemplatePatch.hpp>

#include <cmath>
#include <string>

using namespace patch;

namespace {

// The template patch of a sample as libcdgbs makes it, with everything it
// was made from.
libcdgbs::TemplatePatch templatePatch(const std::string& file, int depth) {
  const direct::Quiet quiet;
  libcdgbs::SurfGBS surf;
  direct::prepare(surf, samples::path(file), 10, {});
  surf.compute_blend_functions();
  libcdgbs::TemplatePatchOptions options;
  options.depth = depth;
  libcdgbs::TemplatePatch patch;
  std::string error;
  const bool ok = libcdgbs::evaluateTemplatePatchMesh(surf, options, surf.meshSurface, &patch, &error);
  REQUIRE_MESSAGE(ok, error);
  return patch;
}

double size(const libcdgbs::TemplatePatch& patch) {
  af::Box3 box;
  for (const auto& p : patch.points) box.extend(samples::vec(p));
  return box.diagonal();
}

double distance(const Geometry::PointVector& a, const Geometry::PointVector& b, const std::vector<int>& layer) {
  REQUIRE(a.size() == b.size());
  double farthest = 0;
  for (std::size_t v = 0; v < a.size(); ++v)
    if (layer[v] >= 2) farthest = std::max(farthest, (a[v] - b[v]).norm());
  return farthest;
}

}  // namespace

TEST_CASE("template layouts: the smoothing is the library's for the library's two layouts") {
  for (const char* file : {"DoubleVB.gbs", "cagd86.gbp", "threeloops.mlp"})
    for (int depth : {5, 6}) {
      INFO(std::string(file));
      CAPTURE(depth);
      const libcdgbs::TemplatePatch patch = templatePatch(file, depth);
      const double scale = size(patch);
      // One interior control point given, as when it is placed by hand.
      std::size_t interior = 0;
      while (interior < patch.layers.layer.size() && patch.layers.layer[interior] < 2) ++interior;
      REQUIRE(interior < patch.layers.layer.size());
      const std::vector<std::pair<std::size_t, Geometry::Point3D>> given{
          {interior, patch.cps.interior[interior] + Geometry::Vector3D(0, 0, 0.1 * scale)}};
      for (int order = 1; order <= 3; ++order)
        for (bool atMaxima : {true, false})
          for (bool fixed : {false, true}) {
            CAPTURE(order);
            CAPTURE(atMaxima);
            CAPTURE(fixed);
            libcdgbs::TemplateInteriorOptions options;
            options.order = order;
            options.at_maxima = atMaxima;
            if (fixed) options.fixed = given;
            libcdgbs::TemplateControlPoints expected = patch.cps, cps = patch.cps;
            std::string why;
            REQUIRE_MESSAGE(libcdgbs::placeTemplateInterior(patch.tpl, patch.layers, patch.blends, patch.domain, options,
                                                            expected, &why),
                            why);
            const cdgbs::Layout layout = atMaxima ? cdgbs::blendMaxima(patch.tpl, patch.blends, patch.domain)
                                                  : cdgbs::templateLayout(patch.tpl);
            cdgbs::SmoothingReport report;
            REQUIRE_MESSAGE(cdgbs::smoothInterior(patch.tpl, patch.layers, layout, order, options.fixed, cps, &why, &report),
                            why);
            CHECK(distance(cps.interior, expected.interior, patch.layers.layer) < 1e-9 * scale);
            if (fixed) CHECK((cps.interior[interior] - given[0].second).norm() == 0);
          }
      // The order is checked.
      libcdgbs::TemplateControlPoints cps = patch.cps;
      std::string why;
      CHECK_FALSE(cdgbs::smoothInterior(patch.tpl, patch.layers, cdgbs::templateLayout(patch.tpl), 4, {}, cps, &why));
      CHECK_FALSE(why.empty());
      // ... and so is the layout.
      CHECK_FALSE(cdgbs::smoothInterior(patch.tpl, patch.layers, {}, 3, {}, cps, &why));
    }
}

TEST_CASE("template layouts: the control net of the domain") {
  for (const char* file : {"DoubleVB.gbs", "cagd86.gbp", "patch-1.mgbs", "threeloops.mlp", "VShape_hole.mgbs"}) {
    INFO(std::string(file));
    const libcdgbs::TemplatePatch patch = templatePatch(file, 6);
    std::string why;
    const auto fitted = cdgbs::domainFit(patch.tpl, patch.layers, patch.blends, patch.domain, 0.02, &why);
    REQUIRE_MESSAGE(fitted.has_value(), why);
    const std::size_t nv = patch.tpl.vertices.size();
    REQUIRE(fitted->size() == nv);
    af::Box3 box;
    for (const auto& p : patch.domain.points) box.extend({p[0], p[1], 0.0});
    const double scale = box.diagonal();
    double moved = 0;
    for (std::size_t v = 0; v < nv; ++v) {
      const Geometry::Point2D& p = (*fitted)[v];
      REQUIRE(std::isfinite(p[0]));
      REQUIRE(std::isfinite(p[1]));
      // It is a control net of the domain: near it, if not inside it.
      CHECK(p[0] > box.min.x() - 0.5 * scale);
      CHECK(p[0] < box.max.x() + 0.5 * scale);
      CHECK(p[1] > box.min.y() - 0.5 * scale);
      CHECK(p[1] < box.max.y() + 0.5 * scale);
      moved = std::max(moved, (p - patch.tpl.vertices[v].uv).norm());
    }
    CHECK(moved > 1e-3 * scale);  // not the template itself

    // The corners of the domain are interpolated: a corner vertex of the
    // template (row 0 of two sides) stays where it is.
    std::size_t corners = 0;
    for (std::size_t v = 0; v < nv; ++v) {
      std::size_t boundaryRows = 0;
      for (const auto& e : patch.layers.entries[v])
        if (e.row == 0) ++boundaryRows;
      const bool onlyBoundary = boundaryRows == patch.layers.entries[v].size();
      if (boundaryRows >= 2 && onlyBoundary) {
        ++corners;
        CHECK(((*fitted)[v] - patch.tpl.vertices[v].uv).norm() < 1e-6 * scale);
      }
    }
    if (std::string(file) == "DoubleVB.gbs") CHECK(corners == 8);

    // The patch with these control points is the domain: the exterior rows
    // reproduce the boundary, the whole the identity map nearly.
    libcdgbs::TemplateControlPoints flat;
    flat.exterior.resize(patch.layers.rows.size());
    bool shared = false;  // a vertex with several exterior control points has their mean in the layout only
    for (std::size_t i = 0; i < patch.layers.rows.size(); ++i) {
      flat.exterior[i].resize(2);
      for (std::size_t r = 0; r < 2; ++r)
        for (std::size_t vertex : patch.layers.rows[i][r]) {
          flat.exterior[i][r].emplace_back((*fitted)[vertex][0], (*fitted)[vertex][1], 0.0);
          std::size_t exteriorEntries = 0;
          for (const auto& e : patch.layers.entries[vertex])
            if (e.row <= 1) ++exteriorEntries;
          if (exteriorEntries > 1) shared = true;
        }
    }
    flat.interior.resize(nv);
    for (std::size_t v = 0; v < nv; ++v) flat.interior[v] = Geometry::Point3D((*fitted)[v][0], (*fitted)[v][1], 0.0);
    const Geometry::PointVector image = libcdgbs::evaluateTemplatePatch(patch.layers, patch.blends, flat);
    REQUIRE(image.size() == patch.domain.points.size());
    double off = 0, mean = 0;
    for (std::size_t p = 0; p < image.size(); ++p) {
      const double d = std::hypot(image[p][0] - patch.domain.points[p][0], image[p][1] - patch.domain.points[p][1]);
      off = std::max(off, d);
      mean += d / double(image.size());
    }
    CAPTURE(shared);
    CAPTURE(off / scale);
    CHECK(mean < 0.02 * scale);

    // Linear precision of the smoothing in this layout: exterior control
    // points that are an affine image of it give interior ones that are.
    const auto affine = [](const Geometry::Point2D& p) {
      return Geometry::Point3D(2.0 * p[0] - 0.5 * p[1] + 3.0, 0.25 * p[0] + 1.5 * p[1] - 1.0, 0.7 * p[0] + 0.3 * p[1] + 5.0);
    };
    libcdgbs::TemplateControlPoints cps = flat;
    for (std::size_t i = 0; i < patch.layers.rows.size(); ++i)
      for (std::size_t r = 0; r < 2; ++r)
        for (std::size_t c = 0; c < patch.layers.rows[i][r].size(); ++c)
          cps.exterior[i][r][c] = affine((*fitted)[patch.layers.rows[i][r][c]]);
    for (int order = 1; order <= 3; ++order) {
      CAPTURE(order);
      cdgbs::SmoothingReport report;
      for (auto& p : cps.interior) p = Geometry::Point3D(0, 0, 0);
      REQUIRE_MESSAGE(cdgbs::smoothInterior(patch.tpl, patch.layers, *fitted, order, {}, cps, &why, &report), why);
      if (report.fallbacks > 0) continue;  // equal weights give linear precision up there
      double error = 0;
      for (std::size_t v = 0; v < nv; ++v)
        if (patch.layers.layer[v] >= 2) error = std::max(error, (cps.interior[v] - affine((*fitted)[v])).norm());
      CHECK(error < 1e-6 * scale);
    }
  }
}

TEST_CASE("template layouts: the nodes of the basis functions") {
  for (const char* file : {"DoubleVB.gbs", "cagd86.gbp", "threeloops.mlp", "VShape_hole.mgbs"})
    for (int depth : {5, 6}) {
      INFO(std::string(file));
      CAPTURE(depth);
      const libcdgbs::TemplatePatch patch = templatePatch(file, depth);
      const cdgbs::Layout nodes = cdgbs::basisNodes(patch.tpl, patch.layers, patch.blends, patch.domain);
      const std::size_t nv = patch.tpl.vertices.size();
      REQUIRE(nodes.size() == nv);
      af::Box3 box;
      for (const auto& p : patch.domain.points) box.extend({p[0], p[1], 0.0});
      const double scale = box.diagonal();
      const libcdgbs::DomainLocator locator(patch.domain.points, patch.domain.tris);
      const bool bspline = patch.blends.type == libcdgbs::MedialTemplateOptions::Type::BSpline;
      double moved = 0;
      for (std::size_t v = 0; v < nv; ++v) {
        // In the domain: within its bounds.
        CHECK(nodes[v][0] >= box.min.x() - 1e-9 * scale);
        CHECK(nodes[v][0] <= box.max.x() + 1e-9 * scale);
        CHECK(nodes[v][1] >= box.min.y() - 1e-9 * scale);
        CHECK(nodes[v][1] <= box.max.y() + 1e-9 * scale);
        moved = std::max(moved, (nodes[v] - patch.tpl.vertices[v].uv).norm());
        const int layer = patch.layers.layer[v];
        std::size_t sides = 0, boundaryRows = 0;
        for (const auto& e : patch.layers.entries[v]) {
          if (e.row == layer) ++sides;
          if (e.row == 0) ++boundaryRows;
        }
        // A corner of the domain stays.
        if (boundaryRows >= 2 && boundaryRows == patch.layers.entries[v].size())
          CHECK((nodes[v] - patch.tpl.vertices[v].uv).norm() < 1e-6 * scale);
        // A vertex of one side only is where that side has the h of its row.
        if (sides != 1) continue;
        for (const auto& e : patch.layers.entries[v]) {
          if (e.row != layer) continue;
          const double h = locator.interpolate(patch.domain.h[e.side], nodes[v]);
          if (layer == 0) CHECK(std::abs(h) < 1e-6);
          if (layer == 1 || (layer >= 2 && !bspline)) CHECK(std::abs(h - double(layer) / depth) < 0.02);
        }
      }
      CHECK(moved > 1e-3 * scale);
      CHECK(moved < 0.5 * scale);
    }
}

TEST_CASE("template layouts: the thin-plate spline has linear precision in any layout") {
  const libcdgbs::TemplatePatch patch = templatePatch("VShape_hole.mgbs", 6);
  const std::size_t nv = patch.tpl.vertices.size();
  std::string why;
  // The layout fitted to the domain folds here; so much the better.
  const auto fitted = cdgbs::domainFit(patch.tpl, patch.layers, patch.blends, patch.domain, 0.02, &why);
  REQUIRE_MESSAGE(fitted.has_value(), why);
  const cdgbs::Layout layouts[] = {cdgbs::templateLayout(patch.tpl), cdgbs::blendMaxima(patch.tpl, patch.blends, patch.domain),
                                   *fitted, cdgbs::basisNodes(patch.tpl, patch.layers, patch.blends, patch.domain)};
  const auto affine = [](const Geometry::Point2D& p) {
    return Geometry::Point3D(2.0 * p[0] - 0.5 * p[1] + 3.0, 0.25 * p[0] + 1.5 * p[1] - 1.0, 0.7 * p[0] + 0.3 * p[1] + 5.0);
  };
  for (const cdgbs::Layout& layout : layouts) {
    double scale = 0;
    for (const auto& p : layout) scale = std::max(scale, (p - layout[0]).norm());
    libcdgbs::TemplateControlPoints cps = patch.cps;
    for (std::size_t i = 0; i < patch.layers.rows.size(); ++i)
      for (std::size_t r = 0; r < 2; ++r)
        for (std::size_t c = 0; c < patch.layers.rows[i][r].size(); ++c)
          cps.exterior[i][r][c] = affine(layout[patch.layers.rows[i][r][c]]);
    for (auto& p : cps.interior) p = Geometry::Point3D(0, 0, 0);
    // One interior point given, on the plane too.
    std::size_t interior = 0;
    while (patch.layers.layer[interior] < 2) ++interior;
    const std::vector<std::pair<std::size_t, Geometry::Point3D>> given{{interior, affine(layout[interior])}};
    REQUIRE_MESSAGE(cdgbs::splineInterior(patch.tpl, patch.layers, layout, given, cps, &why), why);
    double error = 0;
    for (std::size_t v = 0; v < nv; ++v)
      if (patch.layers.layer[v] >= 2) error = std::max(error, (cps.interior[v] - affine(layout[v])).norm());
    CHECK(error < 1e-7 * scale);
    // A given point off the plane is interpolated, and the others follow.
    const Geometry::Point3D off = affine(layout[interior]) + Geometry::Vector3D(0, 0, 0.1 * scale);
    libcdgbs::TemplateControlPoints moved = cps;
    REQUIRE(cdgbs::splineInterior(patch.tpl, patch.layers, layout, {{interior, off}}, moved, &why));
    CHECK((moved.interior[interior] - off).norm() == 0);
    CHECK(distance(moved.interior, cps.interior, patch.layers.layer) > 1e-3 * scale);
  }
}

TEST_CASE("template layouts: the fit to a guide with a smooth net") {
  const libcdgbs::TemplatePatch patch = templatePatch("DoubleVB.gbs", 6);
  const std::size_t nv = patch.tpl.vertices.size();
  const double scale = size(patch);
  const cdgbs::Layout layout = cdgbs::templateLayout(patch.tpl);
  const libcdgbs::TemplateExteriorPart exterior = libcdgbs::templateExteriorPart(patch.layers, patch.blends, patch.cps);
  const std::vector<char> none(nv, 0);
  std::string why;
  // The patch itself as guide: a small weight gives it back.
  const auto deviation = [&](const libcdgbs::TemplateControlPoints& cps) {
    const Geometry::PointVector image = libcdgbs::evaluateHybridPatch(patch.blends, cps.interior, exterior);
    double sum = 0;
    for (std::size_t p = 0; p < image.size(); ++p) sum += (image[p] - patch.points[p]).norm();
    return sum / double(image.size());
  };
  double before = -1;
  for (double weight : {1e-6, 1.0, 100.0}) {
    CAPTURE(weight);
    libcdgbs::TemplateControlPoints cps = patch.cps;
    for (auto& p : cps.interior) p = Geometry::Point3D(0, 0, 0);  // (where they start does not matter)
    REQUIRE_MESSAGE(cdgbs::fitInteriorSmooth(patch.tpl, patch.layers, patch.blends, layout, exterior, patch.points, weight, none,
                                             cps, &why),
                    why);
    const double d = deviation(cps);
    if (weight == 1e-6) CHECK(d < 1e-4 * scale);
    CHECK(d > before);  // more weight: farther from the guide
    before = d;
  }
  // A fixed control point stays.
  std::size_t interior = 0;
  while (patch.layers.layer[interior] < 2) ++interior;
  std::vector<char> fixed(nv, 0);
  fixed[interior] = 1;
  libcdgbs::TemplateControlPoints cps = patch.cps;
  cps.interior[interior] += Geometry::Vector3D(0, 0, 0.1 * scale);
  const Geometry::Point3D kept = cps.interior[interior];
  REQUIRE(cdgbs::fitInteriorSmooth(patch.tpl, patch.layers, patch.blends, layout, exterior, patch.points, 1.0, fixed, cps, &why));
  CHECK((cps.interior[interior] - kept).norm() == 0);
  // The weight is checked.
  CHECK_FALSE(cdgbs::fitInteriorSmooth(patch.tpl, patch.layers, patch.blends, layout, exterior, patch.points, 0.0, none, cps, &why));
}
