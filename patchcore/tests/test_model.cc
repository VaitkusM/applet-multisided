// The model: available types, generated ribbons, handles and editing.
#include "samples.hh"

#include <libcdgbs/MedialTemplate.hpp>
#include <libcdgbs/SurfGBS.hpp>
#include <transfinite/ribbon.hh>
#include <transfinite/surface-side-based.hh>

#include <numeric>

using namespace patch;

namespace {

bool offers(const PatchModel& model, PatchType type) {
  const auto types = availableTypes(model);
  return std::find(types.begin(), types.end(), type) != types.end();
}

Geometry::BSCurve curveOf(const Side& side, const std::vector<af::Vec3>& row) {
  Geometry::PointVector points;
  for (const af::Vec3& p : row) points.push_back(samples::point(p));
  return {std::size_t(side.degree), side.knots, points};
}

}  // namespace

TEST_CASE("generateRibbons: rows[1] = rows[0] + T / d reproduces transfinite's cross-derivative") {
  PatchModel model = samples::load("cagd86.lop");
  model.loops[0][1].multiplier = 1.7;
  model.loops[0][3].handler = af::Vec3(0.3, -1, 0.2);
  model.loops[0][2].crossDegree = 5;
  CHECK_FALSE(offers(model, PatchType::CurvedDomainGBS));
  const PatchModel curves = model;
  generateRibbons(model);
  CHECK(offers(model, PatchType::CurvedDomainGBS));

  // The reference: transfinite's ribbons of the same loop.
  Transfinite::SurfaceSideBased reference;
  Transfinite::CurveVector referenceCurves;
  for (const Side& side : curves.loops[0])
    referenceCurves.push_back(std::make_shared<Transfinite::BSplineCurve>(curveOf(side, side.rows[0])));
  reference.setCurves(referenceCurves);
  reference.setupLoop();
  reference.setRibbonMultiplier(1, 1.7);
  reference.setRibbonHandler(3, {0.3, -1, 0.2});
  reference.update();

  // What libcdgbs makes of the generated ribbons: the cross-derivative of the
  // blended ribbon with respect to its distance parameter h, on the boundary.
  std::vector<std::vector<libcdgbs::SurfGBS::Ribbon>> ribbons(1);
  std::vector<std::vector<std::size_t>> crossDegrees(1);
  for (const Side& side : model.loops[0]) {
    Geometry::PointVector points;
    for (std::size_t c = 0; c < side.rows[0].size(); ++c)
      for (const auto& row : side.rows) points.push_back(samples::point(row[c]));
    ribbons[0].emplace_back(std::size_t(side.degree), 1, side.knots, Geometry::DoubleVector{0, 0, 1, 1}, points);
    crossDegrees[0].push_back(std::size_t(side.crossDegree));
  }
  libcdgbs::SurfGBS::InputParams params;
  params.merge_smooth_corners = false;
  libcdgbs::SurfGBS surf;
  surf.load_ribbons(ribbons, params, crossDegrees);
  const libcdgbs::TemplateBoundary boundary = surf.template_boundary();

  const double size = 100;  // of the model, roughly
  for (std::size_t i = 0; i < model.loops[0].size(); ++i) {
    const Side& side = model.loops[0][i];
    CAPTURE(i);
    REQUIRE(side.rows.size() == 2);
    CHECK(side.rows[0] == curves.loops[0][i].rows[0]);
    const double d = side.crossDegree > 0 ? side.crossDegree : 3;
    std::vector<af::Vec3> difference;
    for (std::size_t j = 0; j < side.rows[0].size(); ++j) difference.push_back(side.rows[1][j] - side.rows[0][j]);
    const Geometry::BSCurve tangent = curveOf(side, difference);
    const auto p = std::size_t(side.degree);
    for (std::size_t j = 0; j < side.rows[0].size(); ++j) {
      // Exact at the Greville abscissae ...
      const double g = std::accumulate(side.knots.begin() + long(j + 1), side.knots.begin() + long(j + p + 1), 0.0) / double(p);
      const af::Vec3 expected = samples::vec(reference.ribbon(i)->crossDerivative(g));
      CHECK((d * samples::vec(tangent.eval(g)) - expected).norm() < 1e-10 * size);
      CHECK((samples::vec(boundary.cross(i, g)) - expected).norm() < 1e-10 * size);
    }
    // ... and close in between (the cross-derivative is not a spline).
    for (double s = 0.05; s < 1; s += 0.1) {
      const af::Vec3 expected = samples::vec(reference.ribbon(i)->crossDerivative(s));
      CHECK((samples::vec(boundary.cross(i, s)) - expected).norm() < 0.05 * expected.norm());
    }
  }

  PatchModel holed = samples::load("threeloops.mlp");
  CHECK_THROWS_AS(generateRibbons(holed), af::Error);
}

TEST_CASE("handles: coincident control points are one handle") {
  SUBCASE("curve loop: the corners are shared") {
    const PatchModel model = samples::load("cagd86.lop");
    std::size_t points = 0;
    for (const Side& side : model.loops[0]) points += side.rows[0].size();
    for (PatchType type : samples::kTransfinite)
      CHECK(handles(model, type).size() == points - model.loops[0].size());
    CHECK(handles(model, PatchType::GeneralizedBezier).empty());  // not available
    CHECK(handles(model, PatchType::CurvedDomainGBS).empty());
  }
  SUBCASE("GB net: as many handles as the file has control points") {
    for (const char* file : {"cagd86.gbp", "Pocket6.gbp"}) {
      const PatchModel model = samples::load(file);
      const std::size_t n = model.loops[0].size(), d = std::size_t(model.net->degree);
      const auto all = handles(model, PatchType::GeneralizedBezier);
      CHECK(all.size() == n * (1 + d / 2) * ((d + 1) / 2) + 1);
      CHECK(all.back().kind == Handle::Center);
      CHECK(position(model, all.back()) == model.net->center);
      // The same control points are the handles of the CD-GBS patch.
      CHECK(handles(model, PatchType::CurvedDomainGBS).size() == all.size() - 1);
    }
  }
  SUBCASE("ribbons with holes: every loop has handles") {
    const PatchModel model = samples::load("VShape_hole.mgbs");
    const auto all = handles(model, PatchType::CurvedDomainGBS);
    const Side& hole = model.loops[1][0];
    CHECK(std::count_if(all.begin(), all.end(), [](const Handle& h) { return h.loop == 1; }) ==
          long(hole.rows.size()) * hole.columns());
  }
  SUBCASE("the midpoint is a handle once it is set") {
    PatchModel model = samples::load("cagd86.lop");
    const std::size_t before = handles(model, PatchType::Midpoint).size();
    CHECK(move(model, {Handle::Midpoint}, af::Vec3(1, 2, 3)) == Change::Interior);
    const auto all = handles(model, PatchType::Midpoint);
    REQUIRE(all.size() == before + 1);
    CHECK(position(model, all.back()) == af::Vec3(1, 2, 3));
    CHECK(handles(model, PatchType::SideBased).size() == before);
  }
}

TEST_CASE("move: the loop stays closed, and the change is classified") {
  for (const auto& sample : samples::kSamples) {
    INFO(std::string(sample.file));
    PatchModel model = samples::load(sample.file);
    const PatchType type = availableTypes(model).back();
    const af::Vec3 offset(0.5, -0.25, 1);
    for (const Handle& handle : handles(model, type)) {
      INFO("side " << handle.side << ", row " << handle.row << ", column " << handle.column);
      const af::Vec3 to = position(model, handle) + offset;
      const Change change = move(model, handle, to);
      CHECK(position(model, handle) == to);
      CHECK(change == (handle.kind == Handle::Control && handle.row == 0 ? Change::Boundary : Change::Interior));
    }
    // Every handle moved once by the same offset: if shared points had not
    // moved together, the corners would have come apart.
    for (const auto& loop : model.loops)
      for (std::size_t i = 0; i < loop.size(); ++i)
        if (!loop[i].closed)
          CHECK((loop[i].rows[0].back() - loop[(i + 1) % loop.size()].rows[0].front()).norm() < 1e-9);
    CHECK(availableTypes(model) == sample.types);
  }
}

TEST_CASE("move: a corner of a GB net moves in both sides; a missing point is an error") {
  PatchModel model = samples::load("cagd86.gbp");
  const int d = model.net->degree;
  // Net point (side 1, column 1, layer 1) is also (side 0, column d - 1, layer 1).
  const af::Vec3 to(1, 2, 3);
  CHECK(move(model, {Handle::Control, 0, 1, 1, 1}, to) == Change::Interior);
  CHECK(model.loops[0][0].rows[1][std::size_t(d - 1)] == to);
  // (side 1, column 0, layer 1) is (side 0, column d - 1, layer 0): on the boundary of side 0.
  CHECK(move(model, {Handle::Control, 0, 1, 1, 0}, to) == Change::Boundary);
  CHECK(model.loops[0][0].rows[0][std::size_t(d - 1)] == to);

  CHECK_THROWS_AS(move(model, {Handle::Control, 0, 9, 0, 0}, to), af::Error);
  CHECK_THROWS_AS(position(model, {Handle::Control, 0, 0, 7, 0}), af::Error);
  PatchModel curves = samples::load("cagd86.lop");
  CHECK_THROWS_AS(move(curves, {Handle::Center}, to), af::Error);
  CHECK_THROWS_AS(position(curves, {Handle::Midpoint}), af::Error);
}

TEST_CASE("controlNet: segments of the shown structure") {
  const PatchModel model = samples::load("cagd86.gbp");
  const std::size_t n = model.loops[0].size(), columns = std::size_t(model.net->degree) + 1, rows = columns / 2;
  // Transfinite types: the boundary polygons.
  CHECK(controlNet(model, PatchType::Midpoint).size() == 2 * n * (columns - 1));
  // Ribbon nets: rows along and columns across.
  CHECK(controlNet(model, PatchType::CurvedDomainGBS).size() == 2 * n * (rows * (columns - 1) + (rows - 1) * columns));
  CHECK(controlNet(model, PatchType::GeneralizedBezier) == controlNet(model, PatchType::CurvedDomainGBS));
  // A closed side's rows are closed polygons.
  const PatchModel holed = samples::load("VShape_hole.mgbs");
  PatchModel outer = holed;
  outer.loops.resize(1);
  const Side& hole = holed.loops[1][0];
  CHECK(controlNet(holed, PatchType::CurvedDomainGBS).size() - controlNet(outer, PatchType::CurvedDomainGBS).size() ==
        2 * std::size_t(hole.columns()) * (2 * hole.rows.size() - 1));
}
