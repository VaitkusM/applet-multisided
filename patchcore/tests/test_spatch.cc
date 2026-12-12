// PatchType::SPatch: transfinite's S-patch, its control net in the model
// (PatchModel::spatch) and its file format (.sp).
#include "samples.hh"

#include <patch/evaluator.hh>

#include <transfinite/domain.hh>
#include <transfinite/surface-spatch.hh>
#include <io.hh>

#include <doctest.h>

#include <algorithm>
#include <map>
#include <numeric>

using namespace patch;

namespace {

const PatchType kSPatch = PatchType::SPatch;

std::vector<af::Vec3> points(const Geometry::TriMesh& mesh) {
  std::vector<af::Vec3> result;
  for (const auto& p : mesh.points()) result.push_back(samples::vec(p));
  return result;
}

// A small S-patch as text: `n` sides, depth `d`, the control point of index
// I at (sum_k I_k cos(2 pi k / n), sum_k I_k sin(2 pi k / n), bump) / d — over
// the regular polygon, lifted by `height` times a function of the index.
std::string smallSPatch(int n, int d, double height = 0.3) {
  std::string text = std::to_string(n) + " " + std::to_string(d) + "\n";
  std::vector<int> index(std::size_t(n), 0);
  const auto emit = [&](auto&& self, int position, int left) -> void {
    if (position == n - 1) {
      index[std::size_t(position)] = left;
      double x = 0, y = 0, z = 0;
      for (int k = 0; k < n; ++k) {
        const double angle = 2 * 3.14159265358979323846 * k / n;
        x += index[std::size_t(k)] * std::cos(angle) / d;
        y += index[std::size_t(k)] * std::sin(angle) / d;
        z += height * index[std::size_t(k)] * index[std::size_t((k + 1) % n)] / double(d * d);
      }
      for (int k = 0; k < n; ++k) text += std::to_string(index[std::size_t(k)]) + " ";
      char buffer[120];
      std::snprintf(buffer, sizeof buffer, "%.17g %.17g %.17g\n", x, y, z);
      text += buffer;
      return;
    }
    for (int i = 0; i <= left; ++i) {
      index[std::size_t(position)] = i;
      self(self, position + 1, left - i);
    }
  };
  emit(emit, 0, d);
  return text;
}

}  // namespace

TEST_CASE("S-patch: the file is read as transfinite reads it, and evaluated exactly as it evaluates it") {
  const PatchModel model = samples::load("cagd86.sp");
  REQUIRE(model.spatch.has_value());
  CHECK(model.spatch->depth == 8);
  CHECK(model.spatch->points.size() == 495);  // (5 + 8 - 1 over 8)
  CHECK(model.loops.size() == 1);
  CHECK(model.loops[0].size() == 5);
  CHECK_FALSE(availableTypes(model).empty());
  CHECK(defaults(model).type == kSPatch);
  const auto types = availableTypes(model);
  CHECK(std::find(types.begin(), types.end(), kSPatch) != types.end());
  CHECK(std::find(types.begin(), types.end(), PatchType::GeneralizedBezier) == types.end());
  CHECK(std::find(types.begin(), types.end(), PatchType::CurvedDomainGBS) == types.end());
  CHECK(std::find(types.begin(), types.end(), PatchType::SideBased) != types.end());  // its boundary is a curve loop

  // The library's own reader and evaluation (regular domain, Wachspress
  // coordinates — the applet's defaults).
  Transfinite::SurfaceSPatch reference = loadSPatch(samples::path("cagd86.sp"));
  const auto evaluation = Evaluator().evaluate(model, samples::settingsFor(kSPatch));
  CHECK(samples::distance(evaluation->surface.points, points(reference.eval(12))) == 0);
  // Every control point is the library's.
  for (std::size_t k = 0; k < model.spatch->points.size(); ++k) {
    const auto& index = model.spatch->indices[k];
    CHECK((model.spatch->points[k] - samples::vec(reference.controlPoint(Transfinite::SurfaceSPatch::Index(index.begin(), index.end())))).norm() == 0);
  }
  // The sides: Bezier curves of the depth, side i from corner i - 1 to corner i.
  std::map<std::vector<int>, std::size_t> numbers;
  for (std::size_t k = 0; k < model.spatch->indices.size(); ++k) numbers[model.spatch->indices[k]] = k;
  for (int i = 0; i < 5; ++i) {
    const Side& side = model.loops[0][std::size_t(i)];
    CHECK(side.degree == 8);
    REQUIRE(side.rows.size() == 1);
    REQUIRE(side.columns() == 9);
    std::vector<int> start(5, 0), end(5, 0);
    start[std::size_t((i + 4) % 5)] = 8;
    end[std::size_t(i)] = 8;
    CHECK(side.rows[0].front() == model.spatch->points[numbers.at(start)]);
    CHECK(side.rows[0].back() == model.spatch->points[numbers.at(end)]);
    CHECK(side.rows[0].back() == model.loops[0][std::size_t((i + 1) % 5)].rows[0].front());
  }
}

TEST_CASE("S-patch: every domain and kind of barycentric coordinates; the boundary is the Bezier curves") {
  for (const std::string& text : {samples::read("cagd86.sp"), smallSPatch(3, 4), smallSPatch(4, 3), smallSPatch(6, 2)}) {
    const PatchModel model = load(text, "sp");
    CHECK(domains(kSPatch) == std::vector<DomainType>{DomainType::Regular, DomainType::Circular, DomainType::Angular});
    CHECK(parameterizations(kSPatch) == std::vector<ParamType>{ParamType::Barycentric, ParamType::MeanValue});
    for (DomainType domain : domains(kSPatch))
      for (ParamType param : parameterizations(kSPatch)) {
        CAPTURE(int(domain));
        CAPTURE(int(param));
        Settings settings = samples::settingsFor(kSPatch, 8);
        settings.domain = domain;
        settings.parameterization = param;
        const auto e = Evaluator().evaluate(model, settings);
        const double size = e->surface.bounds().diagonal();
        CHECK_FALSE(e->has(FieldId::SideBlend));
        CHECK_FALSE(e->has(FieldId::Deficiency));
        CHECK(e->has(FieldId::ControlBlend));
        CHECK(e->ribbonSurfaces(1.0, 5, 3).empty());
        // The blends of the control points: a partition of unity, and the patch.
        std::vector<double> total(e->surface.points.size(), 0.0);
        std::vector<af::Vec3> patch(e->surface.points.size(), af::Vec3::Zero());
        for (std::size_t k = 0; k < model.spatch->points.size(); ++k) {
          const std::vector<double> blend = e->field({FieldId::ControlBlend, 0, 0, 0, int(k)});
          for (std::size_t v = 0; v < blend.size(); ++v) {
            CHECK(blend[v] >= -1e-12);  // (a coordinate that is zero on a side comes out as -1e-17)
            total[v] += blend[v];
            patch[v] += blend[v] * model.spatch->points[k];
          }
        }
        for (double t : total) CHECK(t == doctest::Approx(1.0).epsilon(1e-10));
        CHECK(samples::distance(patch, e->surface.points) < 1e-10 * size);
        // On side i the patch is the Bezier curve of the side, at the s of the domain.
        for (int i = 0; i < e->sides(); ++i) {
          const std::vector<double> s = e->field({FieldId::S, 0, i}), h = e->field({FieldId::H, 0, i});
          const Side& side = model.loops[0][std::size_t(i)];
          for (std::size_t v = 0; v < s.size(); ++v) {
            if (h[v] > 1e-12) continue;
            af::Vec3 curve = af::Vec3::Zero();
            double binomial = 1;
            for (int j = 0; j <= side.degree; ++j) {
              curve += binomial * std::pow(s[v], j) * std::pow(1 - s[v], side.degree - j) * side.rows[0][std::size_t(j)];
              binomial = binomial * (side.degree - j) / (j + 1);
            }
            CHECK((e->surface.points[v] - curve).norm() < 1e-9 * size);
          }
        }
        CHECK_THROWS_AS(e->field({FieldId::ControlBlend, 0, 0, 0, int(model.spatch->points.size())}), af::Error);
        CHECK_THROWS_AS(e->field({FieldId::ControlBlend, 0, 0, 0, -1}), af::Error);
      }
  }
}

TEST_CASE("S-patch: the control points are the handles; the patch follows them by their blend") {
  const PatchModel original = load(smallSPatch(5, 3), "sp");
  const Settings settings = samples::settingsFor(kSPatch, 8);
  Evaluator evaluator;
  const auto before = evaluator.evaluate(original, settings);
  const double size = before->surface.bounds().diagonal();
  const std::vector<Handle> all = handles(original, kSPatch);
  REQUIRE(all.size() == original.spatch->points.size());
  CHECK(grouping(kSPatch) == Grouping::Class);
  std::size_t boundary = 0;
  for (const Handle& handle : all) {
    REQUIRE(handle.kind == Handle::Net);
    CAPTURE(handle.column);
    CHECK(position(original, handle) == original.spatch->points[std::size_t(handle.column)]);
    CHECK(sidesOf(original, handle).empty());
    const int group = patch::group(original, kSPatch, handle);
    CHECK((group == int(NetClass::Corner) || group == int(NetClass::Outer) || group == int(NetClass::Interior)));
    PatchModel model = original;
    const af::Vec3 step(0.02 * size, 0.0, 0.05 * size);
    const Change change = move(model, handle, position(model, handle) + step);
    CHECK_FALSE(availableTypes(model).empty());  // the sides have followed
    const bool onBoundary = layer(original, handle) == 0;
    boundary += onBoundary;
    CHECK(change == (onBoundary ? Change::Boundary : Change::Interior));
    const std::vector<double> blend = before->field({FieldId::ControlBlend, 0, 0, 0, handle.column});
    const auto after = Evaluator().evaluate(model, settings);
    if (!onBoundary) {
      const auto updated = evaluator.evaluate(model, settings, Change::Interior);
      CHECK(samples::distance(updated->surface.points, after->surface.points) == 0);
      evaluator.evaluate(original, settings, Change::Interior);
    }
    // (On the regular domain a boundary change leaves domain and mesh alone.)
    REQUIRE(after->surface.points.size() == before->surface.points.size());
    double worst = 0;
    for (std::size_t v = 0; v < blend.size(); ++v)
      worst = std::max(worst, (after->surface.points[v] - before->surface.points[v] - blend[v] * step).norm());
    CHECK(worst < 1e-10 * size);
  }
  CHECK(boundary == 5 * 3);  // n * d points on the boundary curves
  CHECK_THROWS_AS(position(original, {Handle::Net, 0, 0, 0, 1000}), af::Error);
  PatchModel model = original;
  CHECK_THROWS_AS(move(model, {Handle::Net, 0, 0, 0, -1}, af::Vec3::Zero()), af::Error);
  CHECK_THROWS_AS(move(model, {Handle::Net, 0, 0, 0, 0}, af::Vec3(0, std::nan(""), 0)), af::Error);

  // The control net: every point reached, a segment per step of a unit of the index.
  const std::vector<af::Vec3> net = controlNet(original, kSPatch);
  const std::vector<int> groups = controlNetGroups(original, kSPatch), rows = controlNetRows(original, kSPatch);
  CHECK(net.size() == 2 * groups.size());
  CHECK(net.size() == 2 * rows.size());
  // (Each point has one segment per positive entry of its index.)
  std::size_t expected = 0;
  for (const auto& index : original.spatch->indices) expected += std::count_if(index.begin(), index.end(), [](int i) { return i > 0; });
  CHECK(groups.size() == expected);
  // The segments of row 0 are the boundary polygons: n * d of them.
  CHECK(std::count(rows.begin(), rows.end(), 0) == 5 * 3);
}

TEST_CASE("S-patch: shown as a patch of its boundary curves, and edited as one") {
  PatchModel model = load(smallSPatch(5, 3), "sp");
  const Settings spatch = samples::settingsFor(kSPatch, 8);
  const auto before = Evaluator().evaluate(model, spatch);
  for (PatchType type : samples::kTransfinite) {
    CAPTURE(int(type));
    CHECK_NOTHROW(Evaluator().evaluate(model, samples::settingsFor(type, 8)));
    CHECK(handles(model, type).size() == 5 * 3);  // the boundary control points
  }
  // A boundary control point moved as a point of a curve is moved in the net.
  const Handle corner{Handle::Control, 0, 2, 0, 0};
  const af::Vec3 to = position(model, corner) + af::Vec3(0.1, 0.2, 0.3);
  CHECK(move(model, corner, to) == Change::Boundary);
  CHECK_FALSE(availableTypes(model).empty());
  CHECK(model.loops[0][1].rows[0].back() == to);  // the end of the side before
  const auto index = std::find(model.spatch->indices.begin(), model.spatch->indices.end(), std::vector<int>{0, 3, 0, 0, 0});
  REQUIRE(index != model.spatch->indices.end());
  CHECK(model.spatch->points[std::size_t(index - model.spatch->indices.begin())] == to);
  const auto after = Evaluator().evaluate(model, spatch);
  CHECK(samples::distance(after->surface.points, before->surface.points) > 0.01);
  // Ribbons generated for the patches over the curved domain leave the net alone.
  generateRibbons(model);
  CHECK_FALSE(availableTypes(model).empty());
  const auto types = availableTypes(model);
  CHECK(std::find(types.begin(), types.end(), kSPatch) != types.end());
  CHECK(std::find(types.begin(), types.end(), PatchType::CurvedDomainGBS) != types.end());
  CHECK(samples::distance(Evaluator().evaluate(model, spatch)->surface.points, after->surface.points) == 0);
}

TEST_CASE("S-patch: what is not an S-patch file is refused, with a reason") {
  const auto fails = [](const std::string& text, const char* word) {
    try {
      load(text, "sp");
      FAIL("read without an error: " << text.substr(0, 40));
    } catch (const af::Error& e) {
      CAPTURE(std::string(e.what()));
      CHECK(std::string(e.what()).find(word) != std::string::npos);
    }
  };
  fails("", "number of sides");
  fails("2 3\n", "number of sides");
  fails("5 0\n", "depth");
  fails("5 99\n", "depth");
  fails("12 20\n", "more control points");
  fails("3 1\n1 0 0 0 0 0\n0 1 0 1 0 0\n", "file ends");
  fails("3 1\n1 0 0 0 0 0\n0 1 0 1 0 0\n0 0 2 0 1 0\n", "index");
  fails("3 1\n1 0 0 0 0 0\n0 1 0 1 0 0\n0 1 0 0 1 0\n", "twice");
  fails("3 1\n1 0 0 0 0 0\n0 1 0 1 0 0\n1 1 0 0 1 0\n", "sum");
  fails("3 1\n1 0 0 0 0 0\n0 1 0 1 0 x\n0 0 1 0 1 0\n", "control point");
  fails("3 1\n1 0 0 0 0 0\n0 1 0 1 0 inf\n0 0 1 0 1 0\n", "control point");
  // A triangle of depth 1 is fine: three points, a plane.
  const PatchModel triangle = load("3 1\n1 0 0 0 0 0\n0 1 0 1 0 0\n0 0 1 0 1 0\n", "sp");
  const auto e = Evaluator().evaluate(triangle, samples::settingsFor(kSPatch, 4));
  for (const af::Vec3& p : e->surface.points) CHECK(std::abs(p.z()) < 1e-12);

  // A net that is tampered with is no model of anything.
  PatchModel model = load(smallSPatch(4, 2), "sp");
  PatchModel bad = model;
  bad.spatch->points.pop_back();
  CHECK(availableTypes(bad).empty());
  bad = model;
  bad.spatch->indices[0] = bad.spatch->indices[1];
  CHECK(availableTypes(bad).empty());
  bad = model;
  bad.loops[0][0].rows[0][1] += af::Vec3(1, 0, 0);  // a side that is not the net's any more
  CHECK(availableTypes(bad).empty());
  bad = model;
  bad.spatch->depth = 3;
  CHECK(availableTypes(bad).empty());
  CHECK(availableTypes(bad).empty());
}
