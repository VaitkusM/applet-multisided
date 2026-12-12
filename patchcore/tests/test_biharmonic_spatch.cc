// PatchType::BiharmonicSPatch: the S-patch made from the ribbons of a GB net
// (biharmonicSPatch()), a port of P. Salvi's reference implementation.
#include "samples.hh"

#include <patch/evaluator.hh>

#include <doctest.h>

#include <algorithm>
#include <cmath>
#include <map>

using namespace patch;

namespace {

const PatchType kType = PatchType::BiharmonicSPatch;

std::map<std::vector<int>, af::Vec3> byIndex(const SPatchNet& net) {
  std::map<std::vector<int>, af::Vec3> points;
  for (std::size_t k = 0; k < net.indices.size(); ++k) points[net.indices[k]] = net.points[k];
  return points;
}

// The neighbours of an index: a unit moved to the next or the previous entry.
std::vector<std::vector<int>> neighbours(const std::vector<int>& index) {
  std::vector<std::vector<int>> result;
  const std::size_t n = index.size();
  for (std::size_t i = 0; i < n; ++i)
    for (std::size_t to : {(i + 1) % n, (i + n - 1) % n}) {
      if (index[i] < 1) continue;
      std::vector<int> other = index;
      --other[i];
      ++other[to];
      result.push_back(other);
    }
  return result;
}

// Whether two consecutive entries of the index sum to at least `least`.
bool pairAtLeast(const std::vector<int>& index, int least) {
  for (std::size_t i = 0; i < index.size(); ++i)
    if (index[i] + index[(i + 1) % index.size()] >= least) return true;
  return false;
}

af::Vec3 bezier(const std::vector<af::Vec3>& points, double t) {
  std::vector<af::Vec3> p = points;
  for (std::size_t level = p.size() - 1; level > 0; --level)
    for (std::size_t i = 0; i < level; ++i) p[i] = (1 - t) * p[i] + t * p[i + 1];
  return p[0];
}

}  // namespace

TEST_CASE("biharmonic S-patch: the net of cagd86.gbp is the one the reference implementation made of it") {
  // transfinite's models/cagd86.sp is that net, written by spatch.jl; there
  // side i has its boundary points at entries i and i + 1 of the index, here
  // at i - 1 and i.
  const PatchModel model = samples::load("cagd86.gbp");
  const SPatchNet net = biharmonicSPatch(model);
  const PatchModel reference = samples::load("cagd86.sp");
  REQUIRE(reference.spatch.has_value());
  CHECK(net.depth == reference.spatch->depth);
  REQUIRE(net.points.size() == reference.spatch->points.size());
  const auto expected = byIndex(*reference.spatch);
  double size = 0, worst = 0;
  for (const af::Vec3& p : net.points) size = std::max(size, p.norm());
  for (std::size_t k = 0; k < net.points.size(); ++k) {
    const std::size_t n = net.indices[k].size();
    std::vector<int> theirs(n);
    for (std::size_t q = 0; q < n; ++q) theirs[q] = net.indices[k][(q + n - 1) % n];
    worst = std::max(worst, (net.points[k] - expected.at(theirs)).norm());
  }
  CAPTURE(worst);
  CHECK(worst < 1e-9 * size);
}

TEST_CASE("biharmonic S-patch: boundary curves, panels and masks of the net") {
  for (const char* file : {"cagd86.gbp", "Pocket6.gbp"}) {
    CAPTURE(std::string(file));
    const PatchModel model = samples::load(file);
    const SPatchNet net = biharmonicSPatch(model);
    const int n = int(model.loops[0].size()), d = model.net->degree, depth = d + 3;
    CHECK(net.depth == depth);
    const auto points = byIndex(net);
    REQUIRE(points.size() == net.points.size());  // every index once
    double size = 0;
    for (const af::Vec3& p : net.points) {
      REQUIRE(p.allFinite());
      size = std::max(size, p.norm());
    }
    for (int i = 0; i < n; ++i) {
      // The boundary curve of side i: the same curve as that of the net.
      std::vector<af::Vec3> curve;
      for (int j = 0; j <= depth; ++j) {
        std::vector<int> index(std::size_t(n), 0);
        index[std::size_t((i + n - 1) % n)] = depth - j;
        index[std::size_t(i)] += j;
        curve.push_back(points.at(index));
      }
      for (double t : {0.0, 0.13, 0.5, 0.77, 1.0})
        CHECK((bezier(curve, t) - bezier(model.loops[0][std::size_t(i)].rows[0], t)).norm() < 1e-12 * size);
      // The panels along it: affine images of the regular n-gon, so that
      // they are planar and their centroid is that of every other vertex (n even)
      // — and, for any n, the sum of the vertices weighted by cos and sin of
      // twice their angle vanishes.
      for (int j = 0; j < depth; ++j) {
        std::vector<af::Vec3> panel;
        std::vector<int> base(std::size_t(n), 0);
        base[std::size_t((i + n - 1) % n)] = depth - j - 1;
        base[std::size_t(i)] = j;
        // Around the panel: the unit at i, i - 1, i - 2, ...
        for (int m = 0; m < n; ++m) {
          std::vector<int> index = base;
          ++index[std::size_t(((i - m) % n + n) % n)];
          panel.push_back(points.at(index));
        }
        // An affine image of a regular polygon is  c + a cos(t_k) + b sin(t_k):
        // its discrete Fourier components other than 0 and +-1 vanish.
        for (int frequency = 2; frequency <= n - 2; ++frequency) {
          af::Vec3 re = af::Vec3::Zero(), im = af::Vec3::Zero();
          for (int k = 0; k < n; ++k) {
            const double angle = 2 * 3.14159265358979323846 * frequency * k / n;
            re += std::cos(angle) * panel[std::size_t(k)];
            im += std::sin(angle) * panel[std::size_t(k)];
          }
          CHECK(re.norm() < 1e-10 * size);
          CHECK(im.norm() < 1e-10 * size);
        }
      }
    }
    // The points that are not in a panel satisfy the biharmonic mask.
    const auto laplacian = [&](const std::vector<int>& index) {
      const auto around = neighbours(index);
      af::Vec3 sum = -double(around.size()) * points.at(index);
      for (const auto& other : around) sum += points.at(other);
      return sum;
    };
    std::size_t free = 0;
    for (const auto& [index, point] : points) {
      if (pairAtLeast(index, depth - 1)) continue;
      ++free;
      const auto around = neighbours(index);
      af::Vec3 mask = -double(around.size()) * laplacian(index);
      for (const auto& other : around) mask += laplacian(other);
      CHECK(mask.norm() < 1e-8 * size);
    }
    CHECK(free > 0);
  }
}

TEST_CASE("biharmonic S-patch: the patch has the boundary and the tangent planes of the GB patch") {
  for (const char* file : {"cagd86.gbp", "Pocket6.gbp"}) {
    CAPTURE(std::string(file));
    const PatchModel model = samples::load(file);
    CHECK(domains(kType) == std::vector<DomainType>{DomainType::Regular});
    for (ParamType param : parameterizations(kType)) {
      CAPTURE(int(param));
      double angles[2] = {0, 0};
      for (int pass = 0; pass < 2; ++pass) {
        Settings settings = samples::settingsFor(kType, pass == 0 ? 30 : 60);
        settings.parameterization = param;
        Settings gb = settings;
        gb.type = PatchType::GeneralizedBezier;
        gb.parameterization = ParamType::Barycentric;
        const auto s = Evaluator().evaluate(model, settings), g = Evaluator().evaluate(model, gb);
        REQUIRE(s->surface.triangles == g->surface.triangles);  // the same mesh of the same domain
        const double size = g->surface.bounds().diagonal();
        REQUIRE(s->derivedNet.has_value());
        CHECK(s->derivedNet->depth == model.net->degree + 3);
        CHECK(s->derivedNet->points.size() == s->derivedNet->classes.size());
        CHECK_FALSE(s->has(FieldId::SideBlend));
        CHECK(s->has(FieldId::ControlBlend));
        CHECK(s->ribbonSurfaces(1.0, 5, 3).empty());
        // Which vertices are on the boundary.
        std::vector<char> boundary(s->surface.points.size(), 0);
        for (int i = 0; i < s->sides(); ++i) {
          const std::vector<double> h = s->field({FieldId::H, 0, i});
          for (std::size_t v = 0; v < h.size(); ++v)
            if (h[v] < 1e-12) boundary[v] = 1;
        }
        for (std::size_t v = 0; v < boundary.size(); ++v)
          if (boundary[v]) CHECK((s->surface.points[v] - g->surface.points[v]).norm() < 1e-10 * size);
        // In a triangle with an edge on the boundary, the third vertex of
        // either patch is off the plane of the other's triangle by an angle
        // that goes with the size of the triangle: the tangent planes agree.
        for (const auto& t : s->surface.triangles)
          for (int corner = 0; corner < 3; ++corner) {
            const std::size_t a = std::size_t(t[std::size_t(corner)]), b = std::size_t(t[std::size_t((corner + 1) % 3)]),
                              c = std::size_t(t[std::size_t((corner + 2) % 3)]);
            if (!boundary[a] || !boundary[b] || boundary[c]) continue;
            const af::Vec3 edge = g->surface.points[b] - g->surface.points[a];
            const af::Vec3 normal = edge.cross(g->surface.points[c] - g->surface.points[a]).normalized();
            const af::Vec3 mine = s->surface.points[c] - s->surface.points[a];
            const af::Vec3 across = mine - mine.dot(edge) / edge.squaredNorm() * edge;
            angles[pass] = std::max(angles[pass], std::abs(across.dot(normal)) / across.norm());
          }
      }
      CAPTURE(angles[0]);
      CAPTURE(angles[1]);
      CHECK(angles[1] < 0.02);
      CHECK(angles[1] < 0.65 * angles[0]);  // (halves with the mesh size)
    }
  }
}

TEST_CASE("biharmonic S-patch: its handles are the first two rows of the net, and it follows them by their blend") {
  const PatchModel original = samples::load("Pocket6.gbp");
  const Settings settings = samples::settingsFor(kType, 8);
  Evaluator evaluator;
  const auto before = evaluator.evaluate(original, settings);
  const double size = before->surface.bounds().diagonal();
  const std::vector<Handle> mine = handles(original, kType), all = handles(original, PatchType::GeneralizedBezier);
  CHECK(grouping(kType) == Grouping::Class);
  CHECK_FALSE(mine.empty());
  for (const Handle& handle : mine) {
    CHECK(handle.kind == Handle::Control);
    CHECK(std::find(all.begin(), all.end(), handle) != all.end());
  }
  std::size_t used = 0, unused = 0;
  for (const Handle& handle : all) {
    CAPTURE(int(handle.kind));
    CAPTURE(handle.side);
    CAPTURE(handle.row);
    CAPTURE(handle.column);
    const bool isMine = std::find(mine.begin(), mine.end(), handle) != mine.end();
    PatchModel model = original;
    const af::Vec3 step(0.03 * size, -0.02 * size, 0.05 * size);
    const Change change = move(model, handle, position(model, handle) + step);
    const auto after = Evaluator().evaluate(model, settings);
    const double moved = samples::distance(after->surface.points, before->surface.points);
    if (!isMine) {
      ++unused;
      CHECK(moved < 1e-12 * size);  // not a point of the first two rows: nothing happens
      if (handle.kind == Handle::Control)
        CHECK_THROWS_AS(before->field({FieldId::ControlBlend, 0, handle.side, handle.row, handle.column}), af::Error);
      continue;
    }
    ++used;
    CHECK(moved > 1e-4 * size);
    const std::vector<double> blend = before->field({FieldId::ControlBlend, 0, handle.side, handle.row, handle.column});
    REQUIRE(blend.size() == before->surface.points.size());
    double worst = 0;
    for (std::size_t v = 0; v < blend.size(); ++v)
      worst = std::max(worst, (after->surface.points[v] - before->surface.points[v] - blend[v] * step).norm());
    CHECK(worst < 1e-8 * size);
    // The same patch when it is updated in place.
    const auto updated = evaluator.evaluate(model, settings, change);
    CHECK(samples::distance(updated->surface.points, after->surface.points) < 1e-12 * size);
    evaluator.evaluate(original, settings, change);
  }
  CHECK(used == mine.size());
  CHECK(unused > 0);  // (the centre, at least)
  // The blends of all the handles: a partition of unity (the net is an affine combination of them).
  std::vector<double> total(before->surface.points.size(), 0.0);
  for (const Handle& handle : mine) {
    const auto blend = before->field({FieldId::ControlBlend, 0, handle.side, handle.row, handle.column});
    for (std::size_t v = 0; v < blend.size(); ++v) total[v] += blend[v];
  }
  for (double t : total) CHECK(t == doctest::Approx(1.0).epsilon(1e-8));
  CHECK_THROWS_AS(before->field({FieldId::ControlBlend, 0, 0, 0, 99}), af::Error);

  // The control net drawn: between the points of the first two rows only.
  const auto net = controlNet(original, kType);
  CHECK_FALSE(net.empty());
  CHECK(net.size() < controlNet(original, PatchType::GeneralizedBezier).size() + 1);
  CHECK(net.size() == 2 * controlNetGroups(original, kType).size());
  CHECK(net.size() == 2 * controlNetRows(original, kType).size());
}

TEST_CASE("biharmonic S-patch: what it is not made of") {
  const auto offered = [](const PatchModel& model) {
    const auto types = availableTypes(model);
    return std::find(types.begin(), types.end(), kType) != types.end();
  };
  CHECK(offered(samples::load("cagd86.gbp")));
  CHECK_FALSE(offered(samples::load("cagd86.lop")));
  CHECK_FALSE(offered(samples::load("cagd86.sp")));
  CHECK_FALSE(offered(samples::load("patch-1.mgbs")));
  CHECK_THROWS_AS(biharmonicSPatch(samples::load("cagd86.lop")), af::Error);
  // A GB net of degree 2 has one row per side: no ribbons.
  std::string text = "4 2\n0.5 0.5 0.3\n";
  const double square[4][2] = {{0, 0}, {1, 0}, {1, 1}, {0, 1}};
  for (int i = 0; i < 4; ++i)
    for (int j = 0; j < 2; ++j) {
      const double x = square[i][0] + 0.5 * j * (square[(i + 1) % 4][0] - square[i][0]);
      const double y = square[i][1] + 0.5 * j * (square[(i + 1) % 4][1] - square[i][1]);
      text += std::to_string(x) + " " + std::to_string(y) + " 0\n";
    }
  const PatchModel quadratic = load(text, "gbp");
  const auto types = availableTypes(quadratic);
  CHECK(std::find(types.begin(), types.end(), PatchType::GeneralizedBezier) != types.end());
  CHECK_FALSE(offered(quadratic));
  CHECK_THROWS_AS(biharmonicSPatch(quadratic), af::Error);
}
