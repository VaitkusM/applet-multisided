// Evaluation::sideValues(): what every side has at one vertex of the patch.
#include "samples.hh"

#include <cmath>
#include <numeric>

using namespace patch;

namespace {

double bernstein(int degree, int k, double t) {
  double binomial = 1;
  for (int i = 0; i < k; ++i) binomial = binomial * (degree - i) / (i + 1);
  return binomial * std::pow(t, k) * std::pow(1 - t, degree - k);
}

// A handful of vertices spread over the mesh, the first and the last included.
std::vector<std::size_t> someVertices(std::size_t count) {
  std::vector<std::size_t> vertices;
  for (std::size_t i = 0; i < 12; ++i) vertices.push_back(i * (count - 1) / 11);
  return vertices;
}

bool hasWeights(PatchType type) {
  return type == PatchType::GeneralizedBezier || type == PatchType::HybridGB ||
         (overCurvedDomain(type) && type != PatchType::CurvedDomainBiharmonic);
}

}  // namespace

TEST_CASE("sideValues: agree with the fields, for every sample and type") {
  for (const samples::Sample& sample : samples::kSamples) {
    const PatchModel model = samples::load(sample.file);
    for (PatchType type : sample.types) {
      CAPTURE(sample.file);
      CAPTURE(int(type));
      // (The transfinite types are ill-defined at the smooth corners of this
      // loop; see test_evaluation.cc, which checks how they fail.)
      if (std::string(sample.file) == "pd-pocket.mgbs" && !overCurvedDomain(type)) continue;
      Evaluator evaluator;
      const std::shared_ptr<const Evaluation> e = evaluator.evaluate(model, samples::settingsFor(type));
      // The fields, per side in outline order.
      std::vector<std::vector<double>> s, h, blend;
      for (int loop = 0; loop < e->loops(); ++loop)
        for (int side = 0; side < e->sides(loop); ++side) {
          s.push_back(e->field({FieldId::S, loop, side}));
          h.push_back(e->field({FieldId::H, loop, side}));
          // (The biharmonic surface is not blended: no such field, and 0 in sideValues().)
          if (e->has(FieldId::SideBlend)) blend.push_back(e->field({FieldId::SideBlend, loop, side}));
          else blend.emplace_back(h.back().size(), 0.0);
        }
      CHECK(e->has(FieldId::SideBlend) ==
            (type != PatchType::CurvedDomainBiharmonic && type != PatchType::Elastic && type != PatchType::Harmonic &&
             type != PatchType::SPatch && type != PatchType::BiharmonicSPatch));
      REQUIRE(s.size() == e->outline.size());
      const std::vector<double> deficiency =
          e->has(FieldId::Deficiency) ? e->field({FieldId::Deficiency}) : std::vector<double>{};

      for (std::size_t vertex : someVertices(e->surface.points.size())) {
        CAPTURE(vertex);
        const std::vector<SideValues> values = e->sideValues(vertex);
        REQUIRE(values.size() == s.size());
        double total = 0;
        for (std::size_t i = 0; i < values.size(); ++i) {
          CAPTURE(i);
          CHECK(values[i].s == doctest::Approx(s[i][vertex]).epsilon(1e-12));
          CHECK(values[i].h == doctest::Approx(h[i][vertex]).epsilon(1e-12));
          CHECK(values[i].blend == doctest::Approx(blend[i][vertex]).epsilon(1e-12));
          total += values[i].blend;
          // Without the weights mu, which are in [0, 1], a side has no less.
          REQUIRE(values[i].plain.has_value() == hasWeights(type));
          if (values[i].plain) {
            CHECK(std::isfinite(*values[i].plain));
            CHECK(*values[i].plain >= values[i].blend - 1e-12);
            CHECK(*values[i].plain <= 1.0 + 1e-12);
          }
        }
        if (!deficiency.empty()) CHECK(1.0 - total == doctest::Approx(deficiency[vertex]).epsilon(1e-9));
        else if (e->has(FieldId::SideBlend)) CHECK(total == doctest::Approx(1.0).epsilon(1e-9));
        else CHECK(total == 0.0);
      }
      CHECK_THROWS_AS(e->sideValues(e->surface.points.size()), af::Error);
    }
  }
}

// Without mu the sum over a side's control points is that of the Bernstein
// polynomials of its layers in h: the basis functions in s add up to 1.
TEST_CASE("sideValues: the plain sum is the Bernstein sum of the layers") {
  // A Generalized Bezier net: degree d in both directions, `layers` rows.
  {
    const PatchModel model = samples::load("cagd86.gbp");
    REQUIRE(model.net);
    const auto e = Evaluator().evaluate(model, samples::settingsFor(PatchType::GeneralizedBezier));
    const int degree = model.net->degree, layers = int(model.loops[0][0].rows.size());
    for (std::size_t vertex : someVertices(e->surface.points.size()))
      for (const SideValues& v : e->sideValues(vertex)) {
        double expected = 0;
        for (int k = 0; k < layers; ++k) expected += bernstein(degree, k, v.h);
        CHECK(*v.plain == doctest::Approx(expected).epsilon(1e-12));
      }
  }
  // B-spline ribbons of two rows, which get the cubic cross-degree.
  {
    const PatchModel model = samples::load("patch-1.mgbs");
    const auto e = Evaluator().evaluate(model, samples::settingsFor(PatchType::CurvedDomainGBS));
    for (std::size_t vertex : someVertices(e->surface.points.size()))
      for (const SideValues& v : e->sideValues(vertex)) {
        const double h = std::clamp(v.h, 0.0, 1.0);
        CHECK(*v.plain == doctest::Approx(bernstein(3, 0, h) + bernstein(3, 1, h)).epsilon(1e-9));
      }
  }
}

// The weights mu share control points between the two sides of a corner; a
// hole given as one closed ribbon has no corner, and nothing is taken away.
TEST_CASE("sideValues: a closed loop has no corners and no weights") {
  const PatchModel model = samples::load("VShape_hole.mgbs");
  const auto e = Evaluator().evaluate(model, samples::settingsFor(PatchType::CurvedDomainGBS));
  int closedLoops = 0;
  std::size_t first = 0;  // index of the first side of the loop
  for (int loop = 0; loop < e->loops(); first += std::size_t(e->sides(loop)), ++loop) {
    const bool closed = std::size_t(loop) < model.loops.size() && model.loops[std::size_t(loop)].size() == 1 &&
                        model.loops[std::size_t(loop)][0].closed;
    if (!closed) continue;
    ++closedLoops;
    for (std::size_t vertex : someVertices(e->surface.points.size())) {
      const SideValues v = e->sideValues(vertex)[first];
      CHECK(*v.plain == doctest::Approx(v.blend).epsilon(1e-12));
    }
  }
  CHECK(closedLoops > 0);
}
