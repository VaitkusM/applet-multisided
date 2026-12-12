// The further patches of the transfinite library: Composite Ribbon, C0 Coons,
// elastic and harmonic.  (That each is the library's own surface is checked
// in test_reference.cc; that every offered combination interpolates the
// boundary and has sound fields, in test_evaluation.cc.)
#include "samples.hh"

#include <patch/evaluator.hh>

#include <doctest.h>

#include <algorithm>
#include <numeric>
#include <set>

using namespace patch;

namespace {

const std::vector<PatchType> kNew{PatchType::CompositeRibbon, PatchType::C0Coons, PatchType::Elastic,
                                  PatchType::Harmonic};

// The vertices on the boundary of a mesh.
std::set<af::Index> boundaryVertices(const af::TriMesh& mesh) {
  std::set<af::Index> boundary;
  for (const auto& edge : samples::boundaryEdges(mesh)) boundary.insert(edge[0]);
  return boundary;
}

}  // namespace

TEST_CASE("more transfinite types: offered for every single loop, with the library's defaults first") {
  for (const samples::Sample& sample : samples::kSamples) {
    const auto types = availableTypes(samples::load(sample.file));
    for (PatchType type : kNew)
      CHECK((std::find(types.begin(), types.end(), type) != types.end()) == (sample.loops == 1));
  }
  for (PatchType type : kNew) {
    CHECK(fromBoundaryCurves(type));
    CHECK_FALSE(overCurvedDomain(type));
    CHECK(domains(type) == std::vector<DomainType>{DomainType::Regular, DomainType::Circular, DomainType::Angular});
  }
  CHECK(hasCrossTangents(PatchType::CompositeRibbon));
  CHECK(hasCrossTangents(PatchType::Elastic));
  CHECK_FALSE(hasCrossTangents(PatchType::C0Coons));
  CHECK_FALSE(hasCrossTangents(PatchType::Harmonic));
  CHECK(parameterizations(PatchType::CompositeRibbon).front() == ParamType::Barycentric);
  CHECK(parameterizations(PatchType::C0Coons) == std::vector<ParamType>{ParamType::Barycentric, ParamType::MeanValue});
  CHECK(parameterizations(PatchType::Elastic).front() == ParamType::Bilinear);
  CHECK(parameterizations(PatchType::Harmonic) == std::vector<ParamType>{ParamType::Barycentric});
  // What is not offered is refused.
  Settings settings = samples::settingsFor(PatchType::C0Coons);
  settings.parameterization = ParamType::Bilinear;
  CHECK_THROWS_AS(Evaluator().evaluate(samples::load("cagd86.lop"), settings), af::Error);
}

TEST_CASE("Composite Ribbon and C0 Coons: the weights of the sides") {
  const PatchModel model = samples::load("cagd86.lop");
  for (PatchType type : {PatchType::CompositeRibbon, PatchType::C0Coons})
    for (ParamType param : parameterizations(type)) {
      CAPTURE(int(type));
      CAPTURE(int(param));
      Settings settings = samples::settingsFor(type, 8);
      settings.parameterization = param;
      const auto e = Evaluator().evaluate(model, settings);
      const int n = e->sides();
      std::vector<std::vector<double>> blend, h;
      for (int i = 0; i < n; ++i) {
        blend.push_back(e->field({FieldId::SideBlend, 0, i}));
        h.push_back(e->field({FieldId::H, 0, i}));
      }
      for (std::size_t v = 0; v < e->surface.points.size(); ++v) {
        double total = 0;
        for (int i = 0; i < n; ++i) {
          total += blend[std::size_t(i)][v];
          CHECK(blend[std::size_t(i)][v] >= -1e-12);
          // C0 Coons: (1 - d) / 2.
          if (type == PatchType::C0Coons)
            CHECK(blend[std::size_t(i)][v] == doctest::Approx(0.5 * (1 - h[std::size_t(i)][v])).epsilon(1e-12));
        }
        CHECK(total == doctest::Approx(1.0).epsilon(1e-9));
      }
      CHECK_FALSE(e->has(FieldId::Deficiency));
      CHECK_FALSE(e->has(FieldId::ControlBlend));
    }
}

TEST_CASE("elastic patch: s within [0, 1] and the distance in the domain, no blends") {
  const PatchModel model = samples::load("pocket6sided.lop");
  for (DomainType domain : domains(PatchType::Elastic))
    for (ParamType param : parameterizations(PatchType::Elastic)) {
      CAPTURE(int(domain));
      CAPTURE(int(param));
      Settings settings = samples::settingsFor(PatchType::Elastic, 8);
      settings.domain = domain;
      settings.parameterization = param;
      const auto e = Evaluator().evaluate(model, settings);
      CHECK_FALSE(e->has(FieldId::SideBlend));
      CHECK_THROWS_AS(e->field({FieldId::SideBlend, 0, 0}), af::Error);
      for (int i = 0; i < e->sides(); ++i) {
        const auto s = e->field({FieldId::S, 0, i}), h = e->field({FieldId::H, 0, i});
        // The side of the domain polygon: from the outline's first point to its last.
        const af::Vec2 a = e->outline[std::size_t(i)].front(), b = e->outline[std::size_t(i)].back();
        for (std::size_t v = 0; v < s.size(); ++v) {
          CHECK(s[v] >= 0.0);
          CHECK(s[v] <= 1.0);
          // h is the distance from the point of the side at s.
          CHECK(h[v] == doctest::Approx((e->domain[v] - ((1 - s[v]) * a + s[v] * b)).norm()).epsilon(1e-12));
        }
      }
      const std::vector<SideValues> values = e->sideValues(5);
      for (const SideValues& v : values) {
        CHECK(v.blend == 0.0);
        CHECK_FALSE(v.plain.has_value());
      }
    }
  // The three parameterizations are three patches (on a domain that is not regular).
  Settings settings = samples::settingsFor(PatchType::Elastic, 8);
  settings.domain = DomainType::Circular;
  std::vector<std::vector<af::Vec3>> patches;
  for (ParamType param : parameterizations(PatchType::Elastic)) {
    settings.parameterization = param;
    patches.push_back(Evaluator().evaluate(model, settings)->surface.points);
  }
  CHECK(samples::distance(patches[0], patches[1]) > 1e-3);
  CHECK(samples::distance(patches[0], patches[2]) > 1e-3);
  CHECK(samples::distance(patches[1], patches[2]) > 1e-3);
}

TEST_CASE("harmonic surface: the boundary curves, and inside the mean of the neighbours") {
  const PatchModel model = samples::load("cagd86.lop");
  for (DomainType domain : domains(PatchType::Harmonic)) {
    CAPTURE(int(domain));
    Settings settings = samples::settingsFor(PatchType::Harmonic, 10);
    settings.domain = domain;
    Evaluator evaluator;
    const auto e = evaluator.evaluate(model, settings);
    const auto boundary = boundaryVertices(e->surface);
    CHECK_FALSE(e->has(FieldId::SideBlend));
    CHECK(e->has(FieldId::S));
    CHECK(e->ribbonSurfaces(1.0, 5, 3).empty());
    // A harmonic function takes its extremes on the boundary: every vertex
    // inside lies in the box of the boundary vertices.
    af::Box3 box;
    for (af::Index v : boundary) box.extend(e->surface.points[v]);
    const double size = box.diagonal();
    for (std::size_t v = 0; v < e->surface.points.size(); ++v) {
      const af::Vec3& p = e->surface.points[v];
      for (int c = 0; c < 3; ++c) {
        CHECK(p[c] >= box.min[c] - 1e-9 * size);
        CHECK(p[c] <= box.max[c] + 1e-9 * size);
      }
    }
    // The cross-tangents are no part of it; a boundary point is.
    PatchModel changed = model;
    changed.loops[0][1].multiplier = 2.5;
    CHECK(samples::distance(evaluator.evaluate(changed, settings, Change::Interior)->surface.points, e->surface.points) == 0);
    Handle handle{Handle::Control, 0, 1, 0, 1};
    CHECK(move(changed, handle, position(changed, handle) + af::Vec3(0, 0, 0.1 * size)) == Change::Boundary);
    const auto moved = evaluator.evaluate(changed, settings, Change::Boundary);
    CHECK(samples::distance(moved->surface.points, Evaluator().evaluate(changed, settings)->surface.points) == 0);
    if (moved->surface.points.size() == e->surface.points.size())
      CHECK(samples::distance(moved->surface.points, e->surface.points) > 1e-3 * size);
  }
}

TEST_CASE("more transfinite types: evaluated one after the other in one evaluator, each is itself") {
  const PatchModel model = samples::load("cagd86.lop");
  Evaluator evaluator;
  for (int round = 0; round < 2; ++round)
    for (PatchType type : samples::kTransfinite) {
      CAPTURE(int(type));
      const Settings settings = samples::settingsFor(type, 8);
      CHECK(samples::distance(evaluator.evaluate(model, settings)->surface.points,
                              Evaluator().evaluate(model, settings)->surface.points) == 0);
    }
}
