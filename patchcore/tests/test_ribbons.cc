// Ribbon surfaces: the strips Evaluation::ribbonSurfaces() gives for display.
#include "samples.hh"

#include <libcdgbs/SurfGBS.hpp>
#include <transfinite/ribbon.hh>
#include <transfinite/surface-side-based.hh>

#include <cmath>
#include <set>

using namespace patch;

namespace {

bool isCdgbs(PatchType type) { return overCurvedDomain(type); }

// The B-spline curve of one control row of a side at u, clamped or closed.
af::Vec3 rowCurve(const Side& side, const std::vector<af::Vec3>& row, double u) {
  Geometry::PointVector points;
  for (const af::Vec3& p : row) points.push_back(samples::point(p));
  const auto degree = std::size_t(side.degree);
  if (side.closed)
    return samples::vec(libcdgbs::SurfGBS::makePeriodicRibbon(degree, side.knots, points, 1).eval(u, 0.0));
  return samples::vec(Geometry::BSCurve(degree, side.knots, points).eval(u));
}

// Row `row` of a strip of `along` vertices per row.
std::vector<af::Vec3> stripRow(const af::TriMesh& strip, int along, int row) {
  const auto first = strip.points.begin() + row * along;
  return {first, first + along};
}

// The sides of `model` that `type` has ribbons for, in ribbonIndex() order.
std::vector<const Side*> ribbonSides(const PatchModel& model, PatchType type) {
  std::vector<const Side*> sides;
  if (type == PatchType::GeneralizedBezier || type == PatchType::SPatch || type == PatchType::BiharmonicSPatch) return sides;
  // (No cross-tangents, no ribbons to show: C0 Coons, harmonic.)
  if (fromBoundaryCurves(type) && !hasCrossTangents(type)) return sides;
  for (std::size_t l = 0; l < (isCdgbs(type) ? model.loops.size() : 1); ++l)
    for (const Side& side : model.loops[l]) sides.push_back(&side);
  return sides;
}

// One strip per side of the model, from its boundary curve and facing as the
// patch does.  `holesRunClockwise`: seen from where the normals of the patch
// point, i.e. against the outer loop, with the patch to their left.
void checkStrips(const PatchModel& model, PatchType type, bool holesRunClockwise) {
  const int along = 17, across = 4;
  const auto evaluation = Evaluator().evaluate(model, samples::settingsFor(type));
  const double size = evaluation->surface.bounds().diagonal();
  const auto strips = evaluation->ribbonSurfaces(0.25, along, across);
  const auto sides = ribbonSides(model, type);
  const auto curves = boundaryCurves(model, along);
  // All sides of the model, also where the patch has merged some (pd-pocket.mgbs).
  REQUIRE(strips.size() == sides.size());

  const auto patchNormals = af::vertexNormals(evaluation->surface);
  std::set<af::Index> boundary;
  for (const auto& edge : samples::boundaryEdges(evaluation->surface)) boundary.insert(edge[0]);
  for (std::size_t k = 0; k < strips.size(); ++k) {
    CAPTURE(k);
    const af::TriMesh& strip = strips[k];
    REQUIRE(strip.points.size() == std::size_t(along * across));
    CHECK(strip.triangles.size() == std::size_t(2 * (along - 1) * (across - 1)));
    // Row 0 is the boundary curve, at the same parameters as boundaryCurves().
    CHECK(samples::distance(stripRow(strip, along, 0), curves[k]) < 1e-12 * size);
    if (sides[k]->closed)
      for (int j = 0; j < across; ++j)
        CHECK((stripRow(strip, along, j).front() - stripRow(strip, along, j).back()).norm() < 1e-9 * size);

    // Orientation.  Along the boundary the strip is tangent to the patch, so
    // the normals of its triangles there are those of the patch (at the
    // nearest boundary vertex, up to the coarseness of the two meshes) — and
    // not their opposites.
    const bool patchOnLeft = k < model.loops[0].size() || holesRunClockwise;
    std::size_t agreeing = 0, first = 0;
    for (const auto& t : strip.triangles) {
      const af::Vec3 normal = (strip.points[t[1]] - strip.points[t[0]]).cross(strip.points[t[2]] - strip.points[t[0]]);
      // All triangles turn the same way.  In the strip's own directions the
      // normal is (along) x (across) where the patch is to the left of the side.
      REQUIRE(t[0] % af::Index(along) + 1 < af::Index(along));
      const af::Vec3 &p = strip.points[t[0]], &alongP = strip.points[t[0] + 1],
                     &acrossP = strip.points[t[0] + af::Index(along)];
      CHECK(normal.dot((alongP - p).cross(acrossP - p)) * (patchOnLeft ? 1 : -1) > 0);
      if (t[0] >= af::Index(along)) continue;  // not at the boundary
      af::Index nearest = *boundary.begin();
      for (af::Index v : boundary)
        if ((evaluation->surface.points[v] - p).norm() < (evaluation->surface.points[nearest] - p).norm())
          nearest = v;
      ++first;
      agreeing += normal.normalized().dot(patchNormals[nearest]) > 0.5;
    }
    CHECK(first == std::size_t(2 * (along - 1)));
    // (The template of a domain with holes has few interior control points
    // around a hole, and the patches built on it can turn away from the
    // ribbon within the first row of triangles at this resolution; the
    // library's own pipeline gives the same patch, see test_reference.cc.)
    if (!(hasTemplateNet(type) && model.loops.size() > 1)) CHECK(agreeing == first);
  }
}

}  // namespace

TEST_CASE("ribbon surfaces: one strip per side of the model, from its boundary curve, facing as the patch") {
  for (const auto& sample : samples::kSamples) {
    const PatchModel model = samples::load(sample.file);
    for (PatchType type : sample.types) {
      // (The transfinite types are ill-defined for this loop, see test_evaluation.cc.)
      if (std::string(sample.file) == "pd-pocket.mgbs" && !isCdgbs(type)) continue;
      INFO(std::string(sample.file));
      CAPTURE(int(type));
      // The holes of the samples run the same way round as the outer loop.
      checkStrips(model, type, false);
    }
  }
}

TEST_CASE("ribbon surfaces: a hole that runs the other way round") {
  // The closed side of the hole reversed: column i is centred on knot i, so
  // the columns are mirrored about column 0 and the knots within the period.
  PatchModel model = samples::load("VShape_hole.mgbs");
  REQUIRE(model.loops.size() == 2);
  Side& hole = model.loops[1][0];
  REQUIRE(hole.closed);
  const std::size_t m = std::size_t(hole.columns());
  const Side original = hole;
  for (std::size_t i = 0; i <= m; ++i)
    hole.knots[i] = original.knots.front() + original.knots.back() - original.knots[m - i];
  for (std::size_t r = 0; r < hole.rows.size(); ++r)
    for (std::size_t i = 0; i < m; ++i) hole.rows[r][i] = original.rows[r][(m - i) % m];
  checkStrips(model, PatchType::CurvedDomainGBS, true);
}

TEST_CASE("ribbon surfaces of CD-GBS: the B-spline surface of the control rows") {
  const int along = 9, across = 3;
  for (const char* file : {"patch-1.mgbs", "threeloops.mlp", "VShape_hole.mgbs", "cagd86.gbp", "pd-pocket.mgbs"}) {
    INFO(std::string(file));
    const PatchModel model = samples::load(file);
    const auto evaluation = Evaluator().evaluate(model, samples::settingsFor(PatchType::CurvedDomainGBS, 6));
    const double size = evaluation->surface.bounds().diagonal();
    const auto whole = evaluation->ribbonSurfaces(1.0, along, across), half = evaluation->ribbonSurfaces(0.5, along, across);
    const auto sides = ribbonSides(model, PatchType::CurvedDomainGBS);
    REQUIRE(whole.size() == sides.size());
    REQUIRE(half.size() == sides.size());
    for (std::size_t k = 0; k < sides.size(); ++k) {
      CAPTURE(k);
      const Side& side = *sides[k];
      for (int i = 0; i < along; ++i) {
        const double u = double(i) / (along - 1);
        const auto at = [&](const std::vector<af::TriMesh>& strips, int row) {
          return strips[k].points[std::size_t(row * along + i)];
        };
        // Length 1 reaches the last control row: v = 1 of a Bezier span.
        CHECK((at(whole, across - 1) - rowCurve(side, side.rows.back(), u)).norm() < 1e-12 * size);
        // The rows of a strip are uniform in v: the middle one of length 1 is the last of length 1/2 ...
        CHECK((at(whole, 1) - at(half, across - 1)).norm() < 1e-12 * size);
        // ... which for a ribbon of two rows, linear in v, lies halfway between their curves.
        if (side.rows.size() == 2)
          CHECK((at(half, across - 1) - (rowCurve(side, side.rows[0], u) + rowCurve(side, side.rows[1], u)) / 2).norm() <
                1e-12 * size);
      }
    }
  }
}

TEST_CASE("ribbon surfaces of the transfinite types: curve + d * transfinite's cross-derivative") {
  const int along = 9, across = 3;
  PatchModel model = samples::load("cagd86.lop");
  const double size = 100;  // of the model, roughly
  // transfinite's ribbons of the same loop, with the settings of `model`.
  const auto reference = [&] {
    auto surface = std::make_unique<Transfinite::SurfaceSideBased>();
    Transfinite::CurveVector curves;
    for (const Side& side : model.loops[0]) {
      Geometry::PointVector points;
      for (const af::Vec3& p : side.rows[0]) points.push_back(samples::point(p));
      curves.push_back(std::make_shared<Transfinite::BSplineCurve>(
          Geometry::BSCurve(std::size_t(side.degree), side.knots, points)));
    }
    surface->setCurves(curves);
    surface->setupLoop();
    for (std::size_t i = 0; i < model.loops[0].size(); ++i) {
      surface->setRibbonMultiplier(i, model.loops[0][i].multiplier);
      if (const auto& handler = model.loops[0][i].handler) surface->setRibbonHandler(i, samples::point(*handler));
    }
    surface->update();
    return surface;
  };
  const auto check = [&](const Evaluation& evaluation, double length) {
    const auto surface = reference();
    const auto strips = evaluation.ribbonSurfaces(length, along, across);
    REQUIRE(strips.size() == model.loops[0].size());
    double tangent = 0;  // the largest cross-derivative
    for (std::size_t k = 0; k < strips.size(); ++k)
      for (int i = 0; i < along; ++i) {
        const double s = double(i) / (along - 1);
        const af::Vec3 point = samples::vec(surface->ribbon(k)->curve()->eval(s)),
                       cross = samples::vec(surface->ribbon(k)->crossDerivative(s));
        for (int j = 0; j < across; ++j)
          CHECK((strips[k].points[std::size_t(j * along + i)] - (point + length / 3 * j / (across - 1) * cross)).norm() <
                1e-10 * size);
        tangent = std::max(tangent, cross.norm());
      }
    return tangent;
  };

  for (PatchType type : samples::kTransfinite) {
    CAPTURE(int(type));
    model = samples::load("cagd86.lop");
    const Settings settings = samples::settingsFor(type, 6);
    Evaluator evaluator;
    // The C0 Coons and the harmonic surface take the curves alone: no ribbons.
    if (!hasCrossTangents(type)) {
      CHECK(evaluator.evaluate(model, settings)->ribbonSurfaces(1.0, along, across).empty());
      continue;
    }
    const double plain = check(*evaluator.evaluate(model, settings), 1.0);
    CHECK(plain > 0.1 * size);  // the strips are not just the curves
    // A multiplier and a handler, as an interior change and from scratch.
    model.loops[0][1].multiplier = 1.7;
    model.loops[0][3].handler = af::Vec3(0.3, -1, 0.2);
    const auto updated = evaluator.evaluate(model, settings, Change::Interior);
    check(*updated, 1.0);
    check(*updated, 0.4);
    check(*Evaluator().evaluate(model, settings), 0.4);
    // The multiplier is in there: the middle of side 1 has moved 1.7 times as far.
    const auto ones = Evaluator().evaluate(samples::load("cagd86.lop"), settings)->ribbonSurfaces(1.0, along, across);
    const auto scaled = updated->ribbonSurfaces(1.0, along, across);
    const std::size_t boundary = along / 2, far = std::size_t((across - 1) * along) + boundary;
    CHECK(((scaled[1].points[far] - scaled[1].points[boundary]) -
           1.7 * (ones[1].points[far] - ones[1].points[boundary])).norm() < 1e-10 * size);
  }
}

TEST_CASE("ribbon surfaces: none for a GB patch; the arguments are checked") {
  const PatchModel model = samples::load("cagd86.gbp");
  CHECK(Evaluator().evaluate(model, samples::settingsFor(PatchType::GeneralizedBezier, 6))->ribbonSurfaces(1, 5, 5).empty());

  for (PatchType type : {PatchType::Midpoint, PatchType::GeneralizedBezier, PatchType::CurvedDomainGBS}) {
    CAPTURE(int(type));
    const auto evaluation = Evaluator().evaluate(model, samples::settingsFor(type, 6));
    CHECK_NOTHROW(evaluation->ribbonSurfaces(1.0, 2, 2));
    CHECK_NOTHROW(evaluation->ribbonSurfaces(1e-3, 2, 2));
    CHECK_THROWS_AS(evaluation->ribbonSurfaces(0.0, 5, 5), af::Error);
    CHECK_THROWS_AS(evaluation->ribbonSurfaces(1.01, 5, 5), af::Error);
    CHECK_THROWS_AS(evaluation->ribbonSurfaces(-0.5, 5, 5), af::Error);
    CHECK_THROWS_AS(evaluation->ribbonSurfaces(std::nan(""), 5, 5), af::Error);
    CHECK_THROWS_AS(evaluation->ribbonSurfaces(0.5, 1, 5), af::Error);
    CHECK_THROWS_AS(evaluation->ribbonSurfaces(0.5, 5, 1), af::Error);
    CHECK_THROWS_AS(evaluation->ribbonSurfaces(0.5, 5, -3), af::Error);
    CHECK_THROWS_AS(evaluation->ribbonSurfaces(0.5, 100000, 5), af::Error);
  }
  // An evaluation that no Evaluator made has no ribbons.
  CHECK(Evaluation().ribbonSurfaces(1, 5, 5).empty());
}
