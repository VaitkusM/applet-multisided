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

TEST_CASE("the deformation of the parameters is a setting, off by default") {
  using libcdgbs::SurfGBS;
  const Settings defaults;
  CHECK_FALSE(defaults.deformParameters);
  CHECK(defaults.deformValue == 0.0);  // what it starts from when it is switched on: the library's default
  CHECK(SurfGBS::InputParams().deform_value == 0.0);

  // DoubleVB has B-spline sides with more control points than their degree
  // plus one, which the library deforms; patch-1 has Bezier sides, which it
  // leaves alone.
  for (const PatchType type : {kBiharmonic, PatchType::CurvedDomainGBS}) {
    CAPTURE(int(type));
    const PatchModel model = samples::load("DoubleVB.gbs");
    Settings off = samples::settingsFor(type, 10), on = off, identity = off, faster = off;
    on.deformParameters = true;
    identity.deformParameters = faster.deformParameters = true;
    identity.deformValue = 0.5;
    faster.deformValue = 1.0;
    const auto plain = Evaluator().evaluate(model, off), deformed = Evaluator().evaluate(model, on);
    const double size = plain->surface.bounds().diagonal();
    REQUIRE(plain->surface.triangles == deformed->surface.triangles);  // the domain is not touched
    CHECK(samples::distance(plain->surface.points, deformed->surface.points) > 1e-3 * size);
    // 1/2 is the identity, and what "off" gives the library.
    CHECK(samples::distance(plain->surface.points, Evaluator().evaluate(model, identity)->surface.points) == 0);
    CHECK(samples::distance(plain->surface.points, Evaluator().evaluate(model, faster)->surface.points) > 1e-3 * size);
    // Out of range is clamped, and the value does not count while the setting is off.
    // Below 0 down to -1/4: slower still.
    Settings beyond = on, unused = off, lowest = on;
    beyond.deformValue = -3;
    unused.deformValue = 0.8;
    lowest.deformValue = -0.25;
    const auto slowest = Evaluator().evaluate(model, lowest);
    CHECK(slowest->deformValues == std::vector<double>(8, -0.25));
    CHECK(samples::distance(deformed->surface.points, slowest->surface.points) > 1e-3 * size);
    CHECK(samples::distance(slowest->surface.points, Evaluator().evaluate(model, beyond)->surface.points) == 0);
    for (int i = 0; i < slowest->sides(0); ++i) {
      // h stays in [0, 1], below the undeformed one, and zero on the side only.
      const auto h = slowest->field({FieldId::H, 0, i}), h0 = plain->field({FieldId::H, 0, i});
      REQUIRE(h.size() == h0.size());
      std::size_t wrong = 0;
      for (std::size_t v = 0; v < h.size(); ++v)
        // (To rounding: the library takes h through the deformation spline.)
        wrong += !(h[v] >= -1e-12 && h[v] <= 1 + 1e-12 && h[v] <= h0[v] + 1e-12 && (h[v] < 1e-12) == (h0[v] < 1e-12));
      CHECK(wrong == 0);
    }
    CHECK(samples::distance(plain->surface.points, Evaluator().evaluate(model, unused)->surface.points) == 0);
    Settings invalid = on;
    invalid.deformValue = std::nan("");
    CHECK_THROWS_AS(Evaluator().evaluate(model, invalid), af::Error);
    // A change of the setting is a new evaluation, also in an evaluator that has one.
    Evaluator evaluator;
    evaluator.evaluate(model, off);
    CHECK(samples::distance(evaluator.evaluate(model, on, Change::Interior)->surface.points, deformed->surface.points) == 0);
    CHECK(samples::distance(evaluator.evaluate(model, off, Change::Interior)->surface.points, plain->surface.points) == 0);

    const PatchModel bezier = samples::load("patch-1.mgbs");
    CHECK(samples::distance(Evaluator().evaluate(bezier, off)->surface.points,
                            Evaluator().evaluate(bezier, on)->surface.points) == 0);
  }

  // Switched on at 0, the biharmonic patch is the library's with its own defaults ...
  const PatchModel model = samples::load("DoubleVB.gbs");
  Settings on = samples::settingsFor(kBiharmonic, 10);
  on.deformParameters = true;
  const auto deformed = Evaluator().evaluate(model, on);
  const double size = deformed->surface.bounds().diagonal();
  SurfGBS surf;
  direct::prepare(surf, samples::path("DoubleVB.gbs"), 10, {}, true);
  libcdgbs::Mesh mesh;
  REQUIRE(surf.evaluate_mesh_biharmonic(mesh, true));
  std::vector<af::Vec3> library;
  for (const auto v : mesh.vertices()) library.emplace_back(mesh.point(v)[0], mesh.point(v)[1], mesh.point(v)[2]);
  CHECK(samples::distance(deformed->surface.points, library) < 1e-9 * size);

  // ... whose cross-derivatives are halved at the middle of a deformed side:
  // next to the middle of the longest side, the deformed surface has moved
  // half as far from the boundary as the plain one.
  const auto plain = Evaluator().evaluate(model, samples::settingsFor(kBiharmonic, 40));
  Settings on40 = samples::settingsFor(kBiharmonic, 40);
  on40.deformParameters = true;
  const auto slow = Evaluator().evaluate(model, on40);
  REQUIRE(plain->surface.triangles == slow->surface.triangles);
  const std::vector<double> s = plain->field({FieldId::S, 0, 1}), h = plain->field({FieldId::H, 0, 1});
  std::vector<char> onSide(s.size(), 0);
  for (std::size_t v = 0; v < s.size(); ++v) onSide[v] = h[v] < 1e-12 && s[v] > 0.45 && s[v] < 0.55;
  double ratio = 0;
  std::size_t count = 0;
  for (const auto& t : plain->surface.triangles)
    for (int corner = 0; corner < 3; ++corner) {
      const auto a = std::size_t(t[std::size_t(corner)]), b = std::size_t(t[std::size_t((corner + 1) % 3)]),
                 c = std::size_t(t[std::size_t((corner + 2) % 3)]);
      if (!onSide[a] || !onSide[b] || h[c] < 1e-12) continue;
      // How far the third vertex is from the boundary edge, across it.
      const auto across = [&](const std::vector<af::Vec3>& p) {
        const af::Vec3 edge = (p[b] - p[a]).normalized(), to = p[c] - p[a];
        return (to - to.dot(edge) * edge).norm();
      };
      ratio += across(slow->surface.points) / across(plain->surface.points);
      ++count;
    }
  REQUIRE(count > 3);
  // (1 - 2 s (1 - s) is 1/2 there on the boundary itself; a mesh edge inside, a little more.)
  CAPTURE(ratio / double(count));
  CHECK(ratio / double(count) > 0.45);
  CHECK(ratio / double(count) < 0.65);
}

TEST_CASE("another deformation of the parameters alone keeps the domain, and gives what an evaluation in full gives") {
  // The deformation is the last step before the blend functions: an evaluator that has
  // evaluated this model in full takes the domain and the parameters as they are for the
  // next value.  Nothing may tell the result from that of an evaluator that starts afresh.
  const auto same = [](const Evaluation& a, const Evaluation& b) {
    CHECK(a.surface.points == b.surface.points);
    CHECK(a.surface.triangles == b.surface.triangles);
    CHECK(a.domain == b.domain);
    CHECK(a.hWidths == b.hWidths);
    CHECK(a.deformValues == b.deformValues);
    CHECK(a.warning == b.warning);
    CHECK(bool(a.templateNet) == bool(b.templateNet));
    if (a.templateNet && b.templateNet) CHECK(a.templateNet->points == b.templateNet->points);
    for (int loop = 0; loop < a.loops() && loop < b.loops(); ++loop)
      for (int side = 0; side < a.sides(loop) && side < b.sides(loop); ++side)
        for (const FieldId::Kind kind : {FieldId::S, FieldId::H, FieldId::SideBlend}) {
          CHECK(a.has(kind) == b.has(kind));
          if (!a.has(kind) || !b.has(kind)) continue;
          FieldId id;
          id.kind = kind;
          id.loop = loop;
          id.side = side;
          CHECK(a.field(id) == b.field(id));
        }
  };
  for (const PatchType type : {PatchType::CurvedDomainGBS, PatchType::HybridGBS, kBiharmonic})
    for (const char* file : {"pd-pocket.mgbs", "VShape_hole.mgbs"})
      for (const bool implicit : {false, true}) {
        CAPTURE(int(type));
        CAPTURE(implicit);
        INFO(std::string(file));
        PatchModel model = samples::load(file);
        Settings settings = samples::settingsFor(type, 6);
        if (implicit) settings.localParameters = Settings::LocalParameters::Implicit;
        Evaluator evaluator;
        std::shared_ptr<const Evaluation> last = evaluator.evaluate(model, settings);
        const auto step = [&](const char* what) {
          INFO(std::string(what));
          const std::shared_ptr<const Evaluation> before = last;
          FieldId h;
          h.kind = FieldId::H;
          const std::vector<double> hBefore = before->field(h);
          const std::vector<af::Vec3> pointsBefore = before->surface.points;
          last = evaluator.evaluate(model, settings);
          same(*last, *Evaluator().evaluate(model, settings));
          // (And the evaluation before is still what it was: its fields are read when asked for.)
          CHECK(before->field(h) == hBefore);
          CHECK(before->surface.points == pointsBefore);
        };
        settings.deformParameters = true;
        settings.deformValue = 0.2;
        step("on, 0.2");
        const std::vector<af::Vec3> deformed = last->surface.points;
        settings.deformValue = 0.9;
        step("0.9");
        CHECK(last->surface.points != deformed);  // (the case: it is another patch)
        settings.deformPerSide = true;
        settings.deformValues = {0.3, 0.8, -0.1, 1.0, 0.5, 0.2};
        step("per side");
        settings.deformValues = {0.6};
        step("per side, one value given");
        settings.deformPerSide = false;
        settings.deformValue = 0.5;
        step("the identity");
        settings.deformParameters = false;
        step("off");
        // After an interior change the domain is that of the model before it: the next
        // deformation is evaluated in full, like any change of the settings.
        for (const Handle& handle : handles(model, settings.type))
          if (handle.row == 1 && handle.column >= 1) {
            CHECK(move(model, handle, position(model, handle) + af::Vec3(0.02, 0.01, -0.03) * last->surface.bounds().diagonal()) == Change::Interior);
            break;
          }
        last = evaluator.evaluate(model, settings, Change::Interior);
        settings.deformParameters = true;
        settings.deformValue = 0.3;
        step("0.3 after an interior change");
        settings.deformValue = 0.7;
        step("0.7");
        // With something else changed along with it: in full as well.
        settings.deformValue = 0.4;
        settings.resolution = 7;
        step("0.4 and another resolution");
      }
}

TEST_CASE("the deformation of the parameters, side by side") {
  const PatchModel model = samples::load("DoubleVB.gbs");  // 8 sides, all with more than degree + 1 control points
  const PatchModel bezier = samples::load("patch-1.mgbs");  // 4 Bezier sides
  for (const PatchType type : {kBiharmonic, PatchType::CurvedDomainGBS}) {
    CAPTURE(int(type));
    Settings off = samples::settingsFor(type, 10), on = off;
    on.deformParameters = true;
    const auto plain = Evaluator().evaluate(model, off), deformed = Evaluator().evaluate(model, on);
    const double size = plain->surface.bounds().diagonal();
    // The values in effect: 1/2 everywhere when off, the common value on the sides the library deforms.
    CHECK(plain->deformValues == std::vector<double>(8, 0.5));
    CHECK(deformed->deformValues == std::vector<double>(8, 0.0));
    CHECK(Evaluator().evaluate(bezier, on)->deformValues == std::vector<double>(4, 0.5));

    // Per side without values of its own: nothing changes.
    Settings perSide = on;
    perSide.deformPerSide = true;
    CHECK(samples::distance(Evaluator().evaluate(model, perSide)->surface.points, deformed->surface.points) < 1e-12 * size);
    // The same value on every side is the common value.
    perSide.deformValues.assign(8, 0.0);
    CHECK(samples::distance(Evaluator().evaluate(model, perSide)->surface.points, deformed->surface.points) < 1e-12 * size);
    perSide.deformValues.assign(8, 0.5);
    CHECK(samples::distance(Evaluator().evaluate(model, perSide)->surface.points, plain->surface.points) < 1e-12 * size);
    // One side deformed, the others not: between the two, and reported.
    perSide.deformValues = {0.5, 0.2, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5};
    const auto one = Evaluator().evaluate(model, perSide);
    CHECK(one->deformValues == perSide.deformValues);
    CHECK(samples::distance(one->surface.points, plain->surface.points) > 1e-4 * size);
    CHECK(samples::distance(one->surface.points, deformed->surface.points) > 1e-4 * size);
    // A shorter list: the other sides as without it (here: the common value 0);
    // a longer one: the rest is ignored; out of range: clamped.
    perSide.deformValues = {0.5, 0.2};
    const auto few = Evaluator().evaluate(model, perSide);
    CHECK(few->deformValues == std::vector<double>{0.5, 0.2, 0, 0, 0, 0, 0, 0});
    perSide.deformValues = {0.5, 0.2, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.9, 0.9};
    CHECK(samples::distance(Evaluator().evaluate(model, perSide)->surface.points, one->surface.points) == 0);
    perSide.deformValues = {0.5, 0.2, 0.5, 0.5, 0.5, 0.5, 0.5, 7.0};
    CHECK(Evaluator().evaluate(model, perSide)->deformValues.back() == 1.0);
    perSide.deformValues = {-0.1, -7.0, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5};
    CHECK(Evaluator().evaluate(model, perSide)->deformValues ==
          std::vector<double>{-0.1, -0.25, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5});
    perSide.deformValues = {0.5, std::nan("")};
    CHECK_THROWS_AS(Evaluator().evaluate(model, perSide), af::Error);
    // The values do not count while either switch is off.
    Settings unused = off;
    unused.deformPerSide = true;
    unused.deformValues.assign(8, 0.9);
    CHECK(samples::distance(Evaluator().evaluate(model, unused)->surface.points, plain->surface.points) == 0);
    unused = on;
    unused.deformValues.assign(8, 0.9);
    CHECK(samples::distance(Evaluator().evaluate(model, unused)->surface.points, deformed->surface.points) == 0);

    // With values per side a Bezier side is deformed too.
    Settings bz = on;
    const auto bezierPlain = Evaluator().evaluate(bezier, bz);
    bz.deformPerSide = true;
    bz.deformValues = {0.5, 0.0, 0.5, 0.5};
    const auto bezierOne = Evaluator().evaluate(bezier, bz);
    CHECK(bezierOne->deformValues == bz.deformValues);
    CHECK(samples::distance(bezierOne->surface.points, bezierPlain->surface.points) >
          1e-4 * bezierPlain->surface.bounds().diagonal());
  }
  // A closed side (a hole without corners) is deformed too: in h alone, the
  // same all around it.
  const PatchModel hole = samples::load("VShape_hole.mgbs");
  for (const PatchType type : {kBiharmonic, PatchType::CurvedDomainGBS}) {
    CAPTURE(int(type));
    Settings settings = samples::settingsFor(type, 10);
    const auto off = Evaluator().evaluate(hole, settings);  // not deformed at all
    settings.deformParameters = settings.deformPerSide = true;
    const std::size_t sides = Evaluator().evaluate(hole, settings)->deformValues.size();
    const int loop = 1, holeSide = int(sides) - 1;
    settings.deformValues.assign(sides, 0.5);
    const auto before = Evaluator().evaluate(hole, settings);
    CHECK(samples::distance(before->surface.points, off->surface.points) == 0);
    for (const double value : {0.0, -0.25, 1.0}) {
      CAPTURE(value);
      settings.deformValues.back() = value;  // the hole
      const auto after = Evaluator().evaluate(hole, settings);
      CHECK(after->deformValues.back() == value);
      CHECK(after->warning == before->warning);
      CHECK(samples::distance(after->surface.points, before->surface.points) > 1e-4 * before->surface.bounds().diagonal());
      // h of the hole is h + (value - 1/2) h (1 - h), s as it was; the sides of the perimeter untouched.
      const auto h0 = before->field({FieldId::H, loop, 0}), h1 = after->field({FieldId::H, loop, 0});
      REQUIRE(h0.size() == h1.size());
      double worst = 0;
      for (std::size_t v = 0; v < h0.size(); ++v) worst = std::max(worst, std::abs(h1[v] - (h0[v] + (value - 0.5) * h0[v] * (1 - h0[v]))));
      CHECK(worst < 1e-12);
      CHECK(after->field({FieldId::S, loop, 0}) == before->field({FieldId::S, loop, 0}));
      for (int i = 0; i < before->sides(0); ++i) CHECK(after->field({FieldId::H, 0, i}) == before->field({FieldId::H, 0, i}));
      // The boundary of the patch stays where it was.
      const auto edges = samples::boundaryEdges(before->surface);
      double moved = 0;
      for (const auto& edge : edges) moved = std::max(moved, (after->surface.points[edge[0]] - before->surface.points[edge[0]]).norm());
      CHECK(moved < 1e-9 * before->surface.bounds().diagonal());
      (void)holeSide;
    }
    // Out of range: clamped.
    settings.deformValues.back() = -3.0;
    const auto low = Evaluator().evaluate(hole, settings);
    settings.deformValues.back() = -0.25;
    CHECK(samples::distance(low->surface.points, Evaluator().evaluate(hole, settings)->surface.points) == 0);
    // One value for all: the closed ribbon has more control points than its
    // degree plus one, so it is deformed with the others.
    Settings common = samples::settingsFor(type, 10);
    common.deformParameters = true;
    common.deformValue = 0.1;
    const auto all = Evaluator().evaluate(hole, common);
    REQUIRE(all->deformValues.size() == sides);
    CHECK(all->deformValues.back() == 0.1);
  }

  // The other types have no such values.
  CHECK(Evaluator().evaluate(samples::load("cagd86.lop"), samples::settingsFor(PatchType::Midpoint, 8))->deformValues.empty());
}
