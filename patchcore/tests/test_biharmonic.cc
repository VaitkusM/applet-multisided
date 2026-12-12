// PatchType::CurvedDomainBiharmonic: libcdgbs's biharmonic surface over the
// curved domain.
#include "reference.hh"
#include "samples.hh"

#include <patch/evaluator.hh>

#include <af/geom/mesh.hh>

#include <doctest.h>

#include <algorithm>
#include <set>

using namespace patch;

namespace {

const PatchType kBiharmonic = PatchType::CurvedDomainBiharmonic;

// The library used directly: its own pipeline up to the blend functions,
// then SurfGBS::evaluate_mesh with the biharmonic type.
std::vector<af::Vec3> libraryBiharmonic(const std::string& file, int resolution) {
  const direct::Quiet quiet;
  libcdgbs::SurfGBS surf;
  direct::prepare(surf, samples::path(file), resolution, {});
  surf.compute_blend_functions();
  REQUIRE(surf.evaluate_mesh(surf.meshSurface, true, libcdgbs::SurfGBS::BIHARMONIC));
  return direct::surfacePoints(surf);
}

// The vertices on the sides of loop `loop`: where a side's h vanishes.
std::set<std::size_t> loopVertices(const Evaluation& e, int loop) {
  std::set<std::size_t> vertices;
  for (int side = 0; side < e.sides(loop); ++side) {
    const std::vector<double> h = e.field({FieldId::H, loop, side});
    for (std::size_t v = 0; v < h.size(); ++v)
      if (h[v] < 1e-9) vertices.insert(v);
  }
  return vertices;
}

}  // namespace

TEST_CASE("biharmonic: offered with the other patches over the curved domain") {
  for (const samples::Sample& sample : samples::kSamples) {
    const auto types = availableTypes(samples::load(sample.file));
    const bool curved = std::find(types.begin(), types.end(), PatchType::CurvedDomainGBS) != types.end();
    CHECK((std::find(types.begin(), types.end(), kBiharmonic) != types.end()) == curved);
    if (curved) CHECK(types.back() == kBiharmonic);  // in the order of PatchType
  }
  CHECK(overCurvedDomain(kBiharmonic));
  CHECK_FALSE(hasTemplateNet(kBiharmonic));
  CHECK(grouping(kBiharmonic) == Grouping::Ribbon);
}

TEST_CASE("biharmonic: the patch is the library's") {
  for (const char* file : {"patch-1.mgbs", "pd-pocket.mgbs", "DoubleVB.gbs", "Pocket.cgb", "Pocket6.gbp", "cagd86.gbp",
                           "VShape.ngbs", "threeloops.mlp", "VShape_hole.mgbs"}) {
    INFO(std::string(file));
    const int resolution = 10;
    const auto evaluation = Evaluator().evaluate(samples::load(file), samples::settingsFor(kBiharmonic, resolution));
    const double size = evaluation->surface.bounds().diagonal();
    CHECK(samples::distance(evaluation->surface.points, libraryBiharmonic(file, resolution)) < 1e-9 * size);
  }
}

TEST_CASE("biharmonic: the same mesh and local parameters as the GBS patch, another surface, no blends") {
  for (const char* file : {"patch-1.mgbs", "DoubleVB.gbs", "VShape_hole.mgbs"}) {
    INFO(std::string(file));
    const PatchModel model = samples::load(file);
    Evaluator a, b;
    const auto gbs = a.evaluate(model, samples::settingsFor(PatchType::CurvedDomainGBS, 12));
    const auto biharmonic = b.evaluate(model, samples::settingsFor(kBiharmonic, 12));
    CHECK(biharmonic->surface.triangles == gbs->surface.triangles);
    CHECK(biharmonic->domain == gbs->domain);
    CHECK(biharmonic->outline == gbs->outline);
    CHECK(biharmonic->hWidths == gbs->hWidths);
    REQUIRE(biharmonic->loops() == gbs->loops());
    for (int loop = 0; loop < gbs->loops(); ++loop)
      for (int side = 0; side < gbs->sides(loop); ++side) {
        CHECK(biharmonic->field({FieldId::S, loop, side}) == gbs->field({FieldId::S, loop, side}));
        CHECK(biharmonic->field({FieldId::H, loop, side}) == gbs->field({FieldId::H, loop, side}));
      }
    // The two agree on the boundary, and differ inside.
    const double size = gbs->surface.bounds().diagonal();
    std::set<std::size_t> boundary;
    for (int loop = 0; loop < gbs->loops(); ++loop)
      for (std::size_t v : loopVertices(*gbs, loop)) boundary.insert(v);
    double onBoundary = 0, inside = 0;
    for (std::size_t v = 0; v < gbs->surface.points.size(); ++v) {
      const double d = (gbs->surface.points[v] - biharmonic->surface.points[v]).norm();
      (boundary.count(v) ? onBoundary : inside) = std::max(boundary.count(v) ? onBoundary : inside, d);
    }
    // (The one takes the boundary from the curves, the other from the blends.)
    CHECK(onBoundary < 1e-6 * size);
    CHECK(inside > 1e-3 * size);

    CHECK(biharmonic->has(FieldId::S));
    CHECK(biharmonic->has(FieldId::H));
    CHECK_FALSE(biharmonic->has(FieldId::SideBlend));
    CHECK_FALSE(biharmonic->has(FieldId::ControlBlend));
    CHECK_FALSE(biharmonic->has(FieldId::Deficiency));
    CHECK_THROWS_AS(biharmonic->field({FieldId::ControlBlend, 0, 0, 1, 1}), af::Error);
    const std::vector<SideValues> values = biharmonic->sideValues(3), reference = gbs->sideValues(3);
    REQUIRE(values.size() == reference.size());
    for (std::size_t i = 0; i < values.size(); ++i) {
      CHECK(values[i].s == reference[i].s);
      CHECK(values[i].h == reference[i].h);
      CHECK(values[i].blend == 0.0);
      CHECK_FALSE(values[i].plain.has_value());
    }
    // The ribbons are the same ribbons.
    CHECK(biharmonic->ribbonSurfaces(0.5, 9, 3).size() == gbs->ribbonSurfaces(0.5, 9, 3).size());
    CHECK(biharmonic->constraints.size() == gbs->constraints.size());
    CHECK_FALSE(biharmonic->templateNet.has_value());
  }
}

TEST_CASE("biharmonic: the surface leaves every boundary loop on the side of its ribbon") {
  // Along a boundary the tangent plane is that of the ribbon, as it is for
  // the GBS patch over the same mesh: the normals of the two agree, with
  // their orientation — also around holes, whichever way round they run
  // (those of these samples run counter-clockwise in the domain; libcdgbs
  // took their cross-derivatives with the wrong sign before its fix, and the
  // surface folded back at the hole: an agreement of -1).
  for (const char* file : {"patch-1.mgbs", "VShape.ngbs", "VShape_hole.mgbs", "threeloops.mlp"}) {
    INFO(std::string(file));
    const PatchModel model = samples::load(file);
    Evaluator a, b;
    const auto gbs = a.evaluate(model, samples::settingsFor(PatchType::CurvedDomainGBS, 30));
    const auto biharmonic = b.evaluate(model, samples::settingsFor(kBiharmonic, 30));
    const auto expected = af::vertexNormals(gbs->surface), normals = af::vertexNormals(biharmonic->surface);
    for (int loop = 0; loop < biharmonic->loops(); ++loop) {
      CAPTURE(loop);
      double mean = 0, worst = 1;
      const std::set<std::size_t> vertices = loopVertices(*biharmonic, loop);
      REQUIRE(vertices.size() > 10);
      for (std::size_t v : vertices) {
        const double agreement = expected[v].dot(normals[v]);
        mean += agreement / double(vertices.size());
        worst = std::min(worst, agreement);
      }
      CHECK(mean > 0.99);
      CHECK(worst > 0.9);
    }
  }
}

TEST_CASE("biharmonic: the second row moves the patch over the domain it has") {
  // (As for the GBS patch: libcdgbs develops the domain from the ribbons'
  // normals, so a full evaluation after such a move has another mesh; see
  // Evaluator::evaluate.)
  for (const char* file : {"patch-1.mgbs", "pd-pocket.mgbs", "VShape_hole.mgbs"}) {
    INFO(std::string(file));
    const PatchModel original = samples::load(file);
    PatchModel model = original;
    const Settings settings = samples::settingsFor(kBiharmonic, 10);
    Evaluator evaluator;
    const auto before = evaluator.evaluate(model, settings);
    const double size = before->surface.bounds().diagonal();
    for (const Handle& handle : handles(model, settings.type))
      if (handle.row == 1)
        CHECK(move(model, handle, position(model, handle) + af::Vec3(0.01, 0.02, 0.03) * size) == Change::Interior);
    const auto updated = evaluator.evaluate(model, settings, Change::Interior);
    CHECK(updated->domain == before->domain);
    CHECK(updated->surface.triangles == before->surface.triangles);
    CHECK(samples::distance(updated->surface.points, before->surface.points) > 1e-4 * size);
    // The boundary stays where it is.
    for (int loop = 0; loop < before->loops(); ++loop)
      for (std::size_t v : loopVertices(*before, loop))
        CHECK((updated->surface.points[v] - before->surface.points[v]).norm() < 1e-9 * size);
    // Moving back restores the patch: nothing accumulates.
    const auto restored = evaluator.evaluate(original, settings, Change::Interior);
    CHECK(samples::distance(restored->surface.points, before->surface.points) < 1e-9 * size);
    // A change of the boundary is evaluated in full whatever it is called.
    Side& side = model.loops[0][0];
    side.rows[0][1] += af::Vec3(0.0, 0.0, 0.02 * size);
    const auto full = evaluator.evaluate(model, settings, Change::Boundary);
    CHECK(samples::distance(full->surface.points, Evaluator().evaluate(model, settings)->surface.points) < 1e-9 * size);
  }
}

TEST_CASE("biharmonic: only the first two rows of the ribbons count") {
  // A Generalized Bezier net of degree 5 has ribbons of three rows.
  PatchModel model = samples::load("cagd86.gbp");
  REQUIRE(model.loops[0][0].rows.size() == 3);
  const Settings settings = samples::settingsFor(kBiharmonic, 10);
  Evaluator evaluator;
  const auto before = evaluator.evaluate(model, settings);
  const double size = before->surface.bounds().diagonal();
  for (const Handle& handle : handles(model, settings.type))
    if (handle.row == 2) move(model, handle, position(model, handle) + af::Vec3(0.0, 0.0, 0.1 * size));
  const auto third = evaluator.evaluate(model, settings, Change::Interior);
  CHECK(samples::distance(third->surface.points, before->surface.points) < 1e-9 * size);
  CHECK(samples::distance(Evaluator().evaluate(model, settings)->surface.points, before->surface.points) < 1e-9 * size);
  for (const Handle& handle : handles(model, settings.type))
    if (handle.row == 1) move(model, handle, position(model, handle) + af::Vec3(0.0, 0.0, 0.02 * size));
  const auto second = evaluator.evaluate(model, settings, Change::Interior);
  CHECK(samples::distance(second->surface.points, before->surface.points) > 1e-4 * size);
}

TEST_CASE("biharmonic: constrained ribbons are its boundary conditions too") {
  PatchModel model = samples::load("patch-1.mgbs");
  const Settings settings = samples::settingsFor(kBiharmonic, 10);
  Evaluator evaluator;
  const auto before = evaluator.evaluate(model, settings);
  const double size = before->surface.bounds().diagonal();
  REQUIRE(before->constraints.size() == 4);
  setConstantScalars(model, *before, 1.6, 0.0);
  const auto scaled = evaluator.evaluate(model, settings, Change::Interior);
  CHECK(samples::distance(scaled->surface.points, before->surface.points) > 1e-4 * size);
  CHECK(samples::distance(scaled->surface.points, Evaluator().evaluate(model, settings)->surface.points) < 1e-9 * size);
  for (const Evaluation::Constraint& c : scaled->constraints) CHECK(c.constrained);
  // A control vector moved: the same.
  const auto& vector = scaled->constraints[1].vectors[1];
  moveControlVector(model, *scaled, 1, 1, vector.base + 0.7 * (vector.tip - vector.base));
  const auto moved = evaluator.evaluate(model, settings, Change::Interior);
  CHECK(samples::distance(moved->surface.points, scaled->surface.points) > 1e-5 * size);
  CHECK(samples::distance(moved->surface.points, Evaluator().evaluate(model, settings)->surface.points) < 1e-9 * size);
  // And the initial placement works from the same domain.
  PatchModel placed = samples::load("patch-1.mgbs");
  Evaluator other;
  other.evaluate(placed, settings);
  const std::vector<Placement> report = other.placeRibbons(placed, settings);
  CHECK(std::any_of(report.begin(), report.end(), [](const Placement& p) { return p.placed; }));
  CHECK_NOTHROW(other.evaluate(placed, settings, Change::Interior));
}

TEST_CASE("biharmonic: the settings of the blends leave it alone") {
  const PatchModel model = samples::load("DoubleVB.gbs");
  Settings settings = samples::settingsFor(kBiharmonic, 10);
  const auto plain = Evaluator().evaluate(model, settings);
  const double size = plain->surface.bounds().diagonal();
  Settings other = settings;
  other.baseRefinedMu = !other.baseRefinedMu;
  other.displacement = !other.displacement;
  CHECK(samples::distance(Evaluator().evaluate(model, other)->surface.points, plain->surface.points) < 1e-9 * size);
  // The h-widths shape h, whose slope at the boundary the surface is built with.
  other = settings;
  other.hWidths = HWidths::Off;
  const auto wide = Evaluator().evaluate(model, other);
  CHECK(wide->surface.points.size() == plain->surface.points.size());
  // Evaluating one type after the other in one evaluator: each is itself.
  Evaluator evaluator;
  const auto first = evaluator.evaluate(model, samples::settingsFor(PatchType::CurvedDomainGBS, 10));
  const auto second = evaluator.evaluate(model, settings);
  CHECK(samples::distance(second->surface.points, plain->surface.points) < 1e-9 * size);
  const auto third = evaluator.evaluate(model, samples::settingsFor(PatchType::CurvedDomainGBS, 10));
  CHECK(samples::distance(third->surface.points, first->surface.points) == 0);
}
