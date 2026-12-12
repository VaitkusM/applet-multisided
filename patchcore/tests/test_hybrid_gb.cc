// PatchType::HybridGB: transfinite's SurfaceHybrid — the weights of a GB net
// with the first two rows of every side replaced by its transfinite ribbon.
#include "samples.hh"

#include <patch/evaluator.hh>

#include <transfinite/domain.hh>
#include <transfinite/surface-hybrid.hh>
#include <io.hh>

#include <doctest.h>

#include <algorithm>

using namespace patch;

namespace {

const PatchType kHybrid = PatchType::HybridGB;

std::vector<af::Vec3> points(const Geometry::TriMesh& mesh) {
  std::vector<af::Vec3> result;
  for (const auto& p : mesh.points()) result.push_back(samples::vec(p));
  return result;
}

}  // namespace

TEST_CASE("Hybrid GB: offered for GB nets, evaluated exactly as transfinite evaluates it") {
  for (const samples::Sample& sample : samples::kSamples) {
    const PatchModel model = samples::load(sample.file);
    const auto types = availableTypes(model);
    CHECK((std::find(types.begin(), types.end(), kHybrid) != types.end()) == model.net.has_value());
  }
  CHECK(hasCrossTangents(kHybrid));
  CHECK_FALSE(fromBoundaryCurves(kHybrid));
  CHECK(grouping(kHybrid) == Grouping::Class);
  CHECK(domains(kHybrid) == domains(PatchType::GeneralizedBezier));
  CHECK(parameterizations(kHybrid) == parameterizations(PatchType::GeneralizedBezier));
  for (const char* file : {"cagd86.gbp", "Pocket6.gbp"}) {
    INFO(std::string(file));
    // As the library's own test program does it.
    Transfinite::SurfaceHybrid reference;
    loadBezier(samples::path(file), &reference);
    reference.update();
    const auto evaluation = Evaluator().evaluate(samples::load(file), samples::settingsFor(kHybrid));
    CHECK(samples::distance(evaluation->surface.points, points(reference.eval(12))) == 0);
    CHECK(evaluation->has(FieldId::SideBlend));
    CHECK(evaluation->has(FieldId::ControlBlend));
    CHECK(evaluation->has(FieldId::Deficiency));
    CHECK_FALSE(evaluation->midpoint.has_value());
  }
}

TEST_CASE("Hybrid GB: the control points it uses are the handles, and it follows them by their blend") {
  for (const char* file : {"cagd86.gbp", "Pocket6.gbp"}) {
    INFO(std::string(file));
    const PatchModel original = samples::load(file);
    const int d = original.net->degree, layers = (d + 1) / 2, n = int(original.loops[0].size());
    const Settings settings = samples::settingsFor(kHybrid, 8);
    Evaluator evaluator;
    const auto before = evaluator.evaluate(original, settings);
    const double size = before->surface.bounds().diagonal();
    const std::vector<Handle> all = handles(original, PatchType::GeneralizedBezier), used = handles(original, kHybrid);
    CHECK(used.back().kind == Handle::Center);
    CHECK(used.size() < all.size());
    std::size_t boundary = 0, inner = 0;
    for (const Handle& handle : all) {
      if (handle.kind != Handle::Control) continue;
      CAPTURE(handle.side);
      CAPTURE(handle.row);
      CAPTURE(handle.column);
      const bool isUsed = std::find(used.begin(), used.end(), handle) != used.end();
      // Moving the point: the patch changes exactly if it is one of the handles.
      PatchModel model = original;
      const af::Vec3 step(0.0, 0.0, 0.05 * size);
      const Change change = move(model, handle, position(model, handle) + step);
      const auto after = Evaluator().evaluate(model, settings);
      const bool sameMesh = after->surface.points.size() == before->surface.points.size();
      const double moved = sameMesh ? samples::distance(after->surface.points, before->surface.points) : 1.0;
      CHECK((moved > 1e-9 * size) == isUsed);
      if (!isUsed) {
        CHECK(handle.row == 1);  // (named after its lowest row: a point of the second row only)
        CHECK_THROWS_AS(before->field({FieldId::ControlBlend, 0, handle.side, handle.row, handle.column}), af::Error);
        continue;
      }
      if (handle.row == 0) {
        ++boundary;
        CHECK(change == Change::Boundary);
        continue;
      }
      ++inner;
      // A point with a weight of its own: the patch moves by its blend times the step.
      CHECK(change == Change::Interior);
      const std::vector<double> blend = before->field({FieldId::ControlBlend, 0, handle.side, handle.row, handle.column});
      const auto updated = evaluator.evaluate(model, settings, Change::Interior);
      CHECK(samples::distance(updated->surface.points, after->surface.points) == 0);
      double worst = 0, largest = 0;
      for (std::size_t v = 0; v < blend.size(); ++v) {
        worst = std::max(worst, (after->surface.points[v] - before->surface.points[v] - blend[v] * step).norm());
        largest = std::max(largest, blend[v]);
      }
      CHECK(worst < 1e-9 * size);
      CHECK(largest > 0.01);
      evaluator.evaluate(original, settings, Change::Interior);
    }
    // The boundary curves in full; inside, the points between the diagonals from the third row on.
    CHECK(boundary == std::size_t(n * d));
    std::size_t expected = 0;
    for (int k = 2; k < layers; ++k)
      // (A point on a diagonal is stored in two sides: it counts half in each.)
      for (int j = k; j <= d - k; ++j) expected += (j == k || j == d - k) ? 1 : 2;
    CHECK(2 * inner == std::size_t(n) * expected);

    // The central point takes what the weights leave.
    PatchModel model = original;
    const af::Vec3 step(0.0, 0.0, 0.1 * size);
    CHECK(move(model, {Handle::Center}, model.net->center + step) == Change::Interior);
    const auto lifted = evaluator.evaluate(model, settings, Change::Interior);
    const std::vector<double> deficiency = before->field({FieldId::Deficiency});
    double worst = 0;
    for (std::size_t v = 0; v < deficiency.size(); ++v)
      worst = std::max(worst, (lifted->surface.points[v] - before->surface.points[v] - deficiency[v] * step).norm());
    CHECK(worst < 1e-9 * size);

    // The control net drawn: only between points that are used.
    const std::vector<af::Vec3> net = controlNet(original, kHybrid);
    CHECK(net.size() < controlNet(original, PatchType::GeneralizedBezier).size());
    CHECK(net.size() == 2 * controlNetGroups(original, kHybrid).size());
    CHECK(net.size() == 2 * controlNetRows(original, kHybrid).size());
    std::vector<af::Vec3> usedPositions;
    for (const Handle& handle : used) usedPositions.push_back(position(original, handle));
    for (const af::Vec3& p : net)
      CHECK(std::any_of(usedPositions.begin(), usedPositions.end(), [&](const af::Vec3& q) { return (p - q).norm() < 1e-9 * size; }));
  }
}

TEST_CASE("Hybrid GB: its ribbons are the transfinite ones, with their lengths") {
  PatchModel model = samples::load("cagd86.gbp");
  const Settings settings = samples::settingsFor(kHybrid, 8);
  Evaluator evaluator;
  const auto before = evaluator.evaluate(model, settings);
  const double size = before->surface.bounds().diagonal();
  CHECK(before->ribbonSurfaces(1.0, 9, 3).size() == model.loops[0].size());
  // The same strips as the side-based patch of the same boundary shows.
  const auto sideBased = Evaluator().evaluate(model, samples::settingsFor(PatchType::SideBased, 8));
  const auto a = before->ribbonSurfaces(1.0, 9, 3), b = sideBased->ribbonSurfaces(1.0, 9, 3);
  for (std::size_t k = 0; k < a.size(); ++k) CHECK(samples::distance(a[k].points, b[k].points) < 1e-9 * size);
  // A longer cross-tangent, a handler: interior changes, as from scratch.
  model.loops[0][1].multiplier = 1.8;
  model.loops[0][3].handler = af::Vec3(0.2, -1, 0.3);
  const auto updated = evaluator.evaluate(model, settings, Change::Interior);
  CHECK(samples::distance(updated->surface.points, before->surface.points) > 1e-3 * size);
  CHECK(samples::distance(updated->surface.points, Evaluator().evaluate(model, settings)->surface.points) == 0);
  // The Generalized Bezier patch of the same net does not care.
  const Settings gb = samples::settingsFor(PatchType::GeneralizedBezier, 8);
  CHECK(samples::distance(Evaluator().evaluate(model, gb)->surface.points,
                          Evaluator().evaluate(samples::load("cagd86.gbp"), gb)->surface.points) == 0);
  // The two are different patches of one boundary.
  const auto bezier = Evaluator().evaluate(samples::load("cagd86.gbp"), gb);
  CHECK(samples::distance(bezier->surface.points, before->surface.points) > 1e-3 * size);
}
