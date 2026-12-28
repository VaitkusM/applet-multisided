// patch::distortion(): the conformal and the symmetric ARAP distortion of a
// map given at the vertices of a mesh.
#include "samples.hh"

#include <patch/distortion.hh>

#include <cmath>

using namespace patch;

namespace {

struct Grid {
  std::vector<af::Vec2> domain;
  std::vector<std::array<af::Index, 3>> triangles;
};

// [x0, x0 + w] x [y0, y0 + h] in n x n cells, each cut along one diagonal.
Grid grid(int n, double x0 = 0, double y0 = 0, double w = 1, double h = 1) {
  Grid g;
  for (int j = 0; j <= n; ++j)
    for (int i = 0; i <= n; ++i) g.domain.push_back({x0 + w * i / n, y0 + h * j / n});
  const auto at = [n](int i, int j) { return af::Index(j * (n + 1) + i); };
  for (int j = 0; j < n; ++j)
    for (int i = 0; i < n; ++i) {
      g.triangles.push_back({at(i, j), at(i + 1, j), at(i + 1, j + 1)});
      g.triangles.push_back({at(i, j), at(i + 1, j + 1), at(i, j + 1)});
    }
  return g;
}

template <class Map>
std::vector<af::Vec3> mapped(const Grid& g, Map map) {
  std::vector<af::Vec3> image;
  for (const af::Vec2& p : g.domain) image.push_back(map(p));
  return image;
}

void checkAll(const std::vector<double>& values, double expected, double tolerance) {
  for (const double v : values) CHECK(v == doctest::Approx(expected).epsilon(tolerance));
}

}  // namespace

TEST_CASE("distortion: a map that keeps lengths has none") {
  const Grid g = grid(6, -2, 1, 3, 5);
  // A rotation in space and a shift.
  const af::Vec3 u = af::Vec3(1, 2, 2) / 3, v = af::Vec3(2, 1, -2) / 3;
  const auto image = mapped(g, [&](const af::Vec2& p) -> af::Vec3 { return af::Vec3(7, -1, 4) + p.x() * u + p.y() * v; });
  checkAll(distortion(g.domain, g.triangles, image, Distortion::Conformal), 1.0, 1e-12);
  for (const double a : distortion(g.domain, g.triangles, image, Distortion::SymmetricArap)) CHECK(std::abs(a) < 1e-20);
}

TEST_CASE("distortion: the scale of the image does not count") {
  const Grid g = grid(5);
  for (const double scale : {1e-3, 3.0, 250.0}) {
    const auto image = mapped(g, [&](const af::Vec2& p) { return af::Vec3(scale * p.y(), 0, -scale * p.x()); });
    checkAll(distortion(g.domain, g.triangles, image, Distortion::Conformal), 1.0, 1e-12);
    for (const double a : distortion(g.domain, g.triangles, image, Distortion::SymmetricArap)) CHECK(std::abs(a) < 1e-18);
  }
}

TEST_CASE("distortion: a stretch has the values of its singular values") {
  const Grid g = grid(4, 0, 0, 2, 3);
  // Singular values 2 and 1/2: the area stays.
  //   conformal (2 / 0.5 + 0.5 / 2) / 2 = 2.125
  //   ARAP      (2 - 1)^2 + (0.5 - 1)^2 + (0.5 - 1)^2 + (2 - 1)^2 = 2.5
  const auto stretched = mapped(g, [](const af::Vec2& p) { return af::Vec3(2 * p.x(), 0.5 * p.y(), 0); });
  checkAll(distortion(g.domain, g.triangles, stretched, Distortion::Conformal), 2.125, 1e-12);
  checkAll(distortion(g.domain, g.triangles, stretched, Distortion::SymmetricArap), 2.5, 1e-12);
  // 8 and 2 are 2 and 1/2 once the area is that of the domain; a rotation
  // in front changes no singular value.
  const double c = std::cos(0.7), s = std::sin(0.7);
  const auto larger = mapped(g, [&](const af::Vec2& p) {
    const double x = c * p.x() - s * p.y(), y = s * p.x() + c * p.y();
    return af::Vec3(0, 8 * x, 2 * y);
  });
  checkAll(distortion(g.domain, g.triangles, larger, Distortion::Conformal), 2.125, 1e-12);
  checkAll(distortion(g.domain, g.triangles, larger, Distortion::SymmetricArap), 2.5, 1e-12);
  // A shear by 1: singular values (sqrt(5) + 1) / 2 and its inverse.
  const auto sheared = mapped(g, [](const af::Vec2& p) { return af::Vec3(p.x() + p.y(), p.y(), 0); });
  const double golden = (std::sqrt(5.0) + 1) / 2;
  checkAll(distortion(g.domain, g.triangles, sheared, Distortion::Conformal), (golden * golden + 1 / (golden * golden)) / 2, 1e-12);
  checkAll(distortion(g.domain, g.triangles, sheared, Distortion::SymmetricArap),
           2 * ((golden - 1) * (golden - 1) + (1 / golden - 1) * (1 / golden - 1)), 1e-12);
}

TEST_CASE("distortion: a conformal map that is not rigid") {
  // z -> z^2 away from 0 keeps angles and changes lengths by 2 |z|.
  const Grid g = grid(160, 1, 1, 1, 1);
  const auto image = mapped(g, [](const af::Vec2& p) { return af::Vec3(p.x() * p.x() - p.y() * p.y(), 2 * p.x() * p.y(), 0); });
  const std::vector<double> conformal = distortion(g.domain, g.triangles, image, Distortion::Conformal);
  const std::vector<double> arap = distortion(g.domain, g.triangles, image, Distortion::SymmetricArap);
  double largest = 0;
  for (const double c : conformal) {
    CHECK(c >= 1 - 1e-12);
    largest = std::max(largest, c);
  }
  CHECK(largest < 1 + 1e-4);
  // The scale: the area of the image over that of the domain is the mean of
  // 4 |z|^2 over the square, 4 * 2 * (7 / 3) = 56 / 3; at the corner (2, 2)
  // the factor is 2 sqrt(8) / sqrt(56 / 3), at (1, 1) 2 sqrt(2) / sqrt(56 / 3).
  const double root = std::sqrt(56.0 / 3);
  const auto expected = [&](double factor) {
    const double s = factor / root;
    return 2 * ((s - 1) * (s - 1) + (1 / s - 1) * (1 / s - 1));
  };
  CHECK(arap.back() == doctest::Approx(expected(2 * std::sqrt(8.0))).epsilon(0.02));
  CHECK(arap.front() == doctest::Approx(expected(2 * std::sqrt(2.0))).epsilon(0.02));
}

TEST_CASE("distortion: what is flattened has the largest value, and what has no area is left out") {
  Grid g = grid(3);
  const auto line = mapped(g, [](const af::Vec2& p) { return af::Vec3(p.x() + p.y(), 0, 0); });
  checkAll(distortion(g.domain, g.triangles, line, Distortion::Conformal), kLargestDistortion, 1e-12);
  checkAll(distortion(g.domain, g.triangles, line, Distortion::SymmetricArap), kLargestDistortion, 1e-12);
  const auto point = mapped(g, [](const af::Vec2&) { return af::Vec3(1, 2, 3); });
  checkAll(distortion(g.domain, g.triangles, point, Distortion::Conformal), kLargestDistortion, 1e-12);
  for (const double v : distortion(g.domain, g.triangles, line, Distortion::SymmetricArap)) CHECK(v <= kLargestDistortion);

  // A vertex that no triangle uses, and a triangle without area in the domain.
  const auto same = mapped(g, [](const af::Vec2& p) { return af::Vec3(p.x(), p.y(), 0); });
  g.domain.push_back({5, 5});
  std::vector<af::Vec3> image = same;
  image.push_back({9, 9, 9});
  g.triangles.push_back({0, 1, 2});  // three vertices of the bottom row
  const std::vector<double> conformal = distortion(g.domain, g.triangles, image, Distortion::Conformal);
  CHECK(conformal.back() == 0.0);
  for (std::size_t i = 0; i + 1 < conformal.size(); ++i) CHECK(conformal[i] == doctest::Approx(1.0));
  CHECK(distortion({}, {}, {}, Distortion::Conformal).empty());
}

TEST_CASE("distortion: what is flattened does not count in the scale of the rest") {
  // Lengths kept for x < 1, everything beyond taken to the line x = 1: as h
  // of a side that is 1 from some distance on.
  const Grid g = grid(8, 0, 0, 2, 1);
  const auto image = mapped(g, [](const af::Vec2& p) { return af::Vec3(std::min(p.x(), 1.0), p.y(), 0); });
  const std::vector<double> arap = distortion(g.domain, g.triangles, image, Distortion::SymmetricArap);
  const std::vector<double> conformal = distortion(g.domain, g.triangles, image, Distortion::Conformal);
  for (std::size_t i = 0; i < arap.size(); ++i) {
    const double x = g.domain[i].x();
    if (x < 1 - 1e-9) {
      CHECK(std::abs(arap[i]) < 1e-18);
      CHECK(conformal[i] == doctest::Approx(1.0));
    } else if (x > 1 + 1e-9) {
      CHECK(arap[i] == kLargestDistortion);
      CHECK(conformal[i] == kLargestDistortion);
    }
  }
}

TEST_CASE("distortion: input that does not fit is refused") {
  const Grid g = grid(2);
  std::vector<af::Vec3> image = mapped(g, [](const af::Vec2& p) { return af::Vec3(p.x(), p.y(), 0); });
  image.pop_back();
  CHECK_THROWS_AS(distortion(g.domain, g.triangles, image, Distortion::Conformal), af::Error);
  image.push_back({0, 0, 0});
  auto triangles = g.triangles;
  triangles.push_back({0, 1, af::Index(g.domain.size())});
  CHECK_THROWS_AS(distortion(g.domain, triangles, image, Distortion::SymmetricArap), af::Error);
}

TEST_CASE("distortion: of a patch and of the local parameters of its sides") {
  const PatchModel model = samples::load("cagd86.lop");
  const std::shared_ptr<const Evaluation> evaluation =
      Evaluator().evaluate(model, samples::settingsFor(PatchType::SideBased, 20));
  const Evaluation& e = *evaluation;
  for (const Distortion measure : {Distortion::Conformal, Distortion::SymmetricArap}) {
    const double least = measure == Distortion::Conformal ? 1.0 : 0.0;
    const std::vector<double> ofPatch = distortion(e.domain, e.surface.triangles, e.surface.points, measure);
    REQUIRE(ofPatch.size() == e.surface.points.size());
    for (const double v : ofPatch) {
      CHECK(v >= least - 1e-9);
      CHECK(v < 100);
    }
    const std::vector<double> s = e.field({FieldId::S, 0, 1, 0, 0}), h = e.field({FieldId::H, 0, 1, 0, 0});
    std::vector<af::Vec3> image;
    for (std::size_t i = 0; i < s.size(); ++i) image.push_back({s[i], h[i], 0});
    for (const double v : distortion(e.domain, e.surface.triangles, image, measure)) {
      CHECK(std::isfinite(v));
      CHECK(v >= least - 1e-9);
      CHECK(v <= kLargestDistortion);
    }
  }
}
