// The biharmonic ribbon-based S-patch: an S-patch that takes the boundary
// curves and the tangent planes of a Generalized Bezier net, with the rest of
// its control points placed by biharmonic masks.
//
// The method is that of P. Salvi, "G1 hole filling with S-patches made easy"
// (arXiv:2002.11109); this file follows his reference implementation
// (github.com/salvipeter/biharmonic-spatch, spatch.jl: g1_patch, panel_legs,
// set_panels!, optimize_controlnet!) step by step, in the same order, so that
// it gives the same control net.  What differs is the numbering of the
// entries of an index: there side i has its boundary points at entries i and
// i + 1, here at i - 1 and i, as SPatchNet has it (entry k belongs to the
// corner where side k ends).
#include "bridge.hh"

#include <Eigen/Sparse>

#include <cmath>
#include <map>
#include <memory>

namespace patch {
namespace {

using Index = std::vector<int>;

// What depends on the number of sides and the depth alone: the indices, which
// of them the boundary constraints fix, and the linear system of the others.
struct Structure {
  int n = 0, depth = 0;
  std::vector<Index> indices;
  std::map<Index, std::size_t> numbers;  // where each index is in `indices`
  std::vector<char> fixed;               // one per index: on a boundary curve or in a boundary panel
  std::vector<std::size_t> movable;      // the others
  // For the movable points x and the fixed ones f, the biharmonic masks of
  // the movable points say  A x + B f = 0.
  Eigen::SparseLU<Eigen::SparseMatrix<double>> solver;  // of A
  Eigen::SparseMatrix<double> toRightSide;              // B: movable x all (zero columns for the movable)
};

// All indices of `n` entries that sum to `depth`, in lexicographic order.
void enumerate(int n, int depth, Index& index, int position, std::vector<Index>& all) {
  if (position == n - 1) {
    index[std::size_t(position)] = depth;
    all.push_back(index);
    return;
  }
  for (int i = 0; i <= depth; ++i) {
    index[std::size_t(position)] = i;
    enumerate(n, depth - i, index, position + 1, all);
  }
}

// spatch.jl, isribbon: two consecutive entries sum to the depth (a point of a
// boundary curve) or to one less (a point of a boundary panel).
bool isRibbon(const Index& index, int depth) {
  const std::size_t n = index.size();
  for (std::size_t i = 0; i < n; ++i)
    if (index[i] + index[(i + 1) % n] >= depth - 1) return true;
  return false;
}

std::shared_ptr<const Structure> makeStructure(int n, int depth) {
  auto s = std::make_shared<Structure>();
  s->n = n;
  s->depth = depth;
  Index index(std::size_t(n), 0);
  enumerate(n, depth, index, 0, s->indices);
  const std::size_t count = s->indices.size();
  for (std::size_t k = 0; k < count; ++k) s->numbers.emplace(s->indices[k], k);
  std::vector<int> movableNumber(count, -1);
  for (std::size_t k = 0; k < count; ++k) {
    s->fixed.push_back(isRibbon(s->indices[k], depth));
    if (!s->fixed.back()) {
      movableNumber[k] = int(s->movable.size());
      s->movable.push_back(k);
    }
  }
  // The harmonic masks (spatch.jl, harmonic_mask), as the rows of a matrix:
  // 1 for every neighbour — a unit of the index moved to the next or the
  // previous entry — and minus their number for the point itself.
  std::vector<Eigen::Triplet<double>> entries;
  for (std::size_t k = 0; k < count; ++k) {
    int neighbours = 0;
    for (int i = 0; i < n; ++i) {
      if (s->indices[k][std::size_t(i)] < 1) continue;
      for (int direction : {1, n - 1}) {
        Index other = s->indices[k];
        --other[std::size_t(i)];
        ++other[std::size_t((i + direction) % n)];
        entries.emplace_back(int(k), int(s->numbers.at(other)), 1.0);
        ++neighbours;
      }
    }
    entries.emplace_back(int(k), int(k), -double(neighbours));
  }
  const auto size = Eigen::Index(count);
  Eigen::SparseMatrix<double> harmonic(size, size);
  harmonic.setFromTriplets(entries.begin(), entries.end());
  // The biharmonic mask of a point is the harmonic mask of its harmonic mask.
  const Eigen::SparseMatrix<double> biharmonic = harmonic * harmonic;
  std::vector<Eigen::Triplet<double>> system, rightSide;
  for (int column = 0; column < biharmonic.outerSize(); ++column)
    for (Eigen::SparseMatrix<double>::InnerIterator it(biharmonic, column); it; ++it) {
      const int row = movableNumber[std::size_t(it.row())];
      if (row < 0) continue;
      if (movableNumber[std::size_t(column)] >= 0) system.emplace_back(row, movableNumber[std::size_t(column)], it.value());
      else rightSide.emplace_back(row, column, it.value());
    }
  const auto m = Eigen::Index(s->movable.size());
  Eigen::SparseMatrix<double> a(m, m);
  a.setFromTriplets(system.begin(), system.end());
  s->toRightSide.resize(m, size);
  s->toRightSide.setFromTriplets(rightSide.begin(), rightSide.end());
  if (m > 0) {
    a.makeCompressed();
    s->solver.compute(a);
    if (s->solver.info() != Eigen::Success)
      throw af::Error("the control net of the S-patch could not be computed (the biharmonic system is singular)");
  }
  return s;
}

// The structure for `n` sides and this depth; the last one is kept, since a
// patch is evaluated again and again while it is edited.  (No threads here.)
std::shared_ptr<const Structure> structureFor(int n, int depth) {
  static std::shared_ptr<const Structure> last;
  if (!last || last->n != n || last->depth != depth) last = makeStructure(n, depth);
  return last;
}

double binomial(int n, int k) {
  double value = 1;
  for (int i = 1; i <= k; ++i) value = value * (n - k + i) / i;
  return value;
}

// spatch.jl, elevated_points: the control polygon of the same Bezier curve, one degree higher.
std::vector<af::Vec3> elevated(const std::vector<af::Vec3>& points) {
  const int d = int(points.size()) - 1;
  std::vector<af::Vec3> result{points.front()};
  for (int i = 1; i <= d; ++i) {
    const double x = double(d + 1 - i) / (d + 1);
    result.push_back(points[std::size_t(i - 1)] * (1 - x) + points[std::size_t(i)] * x);
  }
  result.push_back(points.back());
  return result;
}

// spatch.jl, panel_legs: for the side with boundary row `row0` and second row
// `row1` of a GB net of degree d over n sides, the vectors from the boundary
// points 1 ... d + 2 of the S-patch (of degree d + 3) to the points beside
// them in the panels, such that the S-patch has the cross-derivatives of the
// GB ribbon up to a factor along the side — the same tangent planes.
std::vector<af::Vec3> panelLegs(const std::vector<af::Vec3>& row0, const std::vector<af::Vec3>& row1, int n) {
  const int d = int(row0.size()) - 1;
  const double c = -std::cos(2 * 3.14159265358979323846 / n);
  std::vector<af::Vec3> result;
  for (int k = 0; k <= d + 2; ++k) {
    af::Vec3 p = af::Vec3::Zero();
    // A term of the product of the cross-derivative of the ribbon (along the
    // side: `du`; across it: not) with a quadratic factor, in Bernstein form.
    const auto add = [&](int lo, int hi, double scale, bool du) {
      if (k < lo || k > hi) return;
      const auto j = std::size_t(k - lo);
      const af::Vec3 v = (du ? row0[j + 1] : row1[j]) - row0[j];
      p += v * scale * binomial(du ? d - 1 : d, int(j));
    };
    add(1, d, 2 * c, true);
    add(2, d + 1, 4 * c, true);
    add(3, d + 2, 2 * c, true);
    add(0, d, 1, false);
    add(1, d + 1, 2 + 2 * c, false);
    add(2, d + 2, 1, false);
    result.push_back(p / binomial(d + 2, k) * (double(d) / (d + 3)));
  }
  return result;
}

}  // namespace

bool hasBiharmonicSPatch(const PatchModel& model) {
  if (!hasBezierNet(model) || model.net->degree < 3) return false;
  // (Two rows per side: a GB net of degree 3 or more has them.)
  for (const Side& side : model.loops[0])
    if (side.rows.size() < 2) return false;
  return true;
}

SPatchNet biharmonicSPatch(const PatchModel& model) {
  if (!hasBiharmonicSPatch(model))
    throw af::Error("the biharmonic S-patch needs a Generalized Bezier net of degree 3 or more");
  const std::vector<Side>& sides = model.loops[0];
  const int n = int(sides.size()), d = model.net->degree, depth = d + 3;
  // The number of control points: the binomial coefficient (n + depth - 1 over depth).
  constexpr double kMaxPoints = 5000;
  const double count = binomial(n + depth - 1, depth);
  if (count > kMaxPoints)
    throw af::Error("the S-patch of this net (" + std::to_string(n) + " sides, depth " + std::to_string(depth) +
                    ") would have more than " + std::to_string(int(kMaxPoints)) + " control points: more than this viewer takes");
  const std::shared_ptr<const Structure> structure = structureFor(n, depth);

  SPatchNet net;
  net.depth = depth;
  net.indices = structure->indices;
  net.points.assign(net.indices.size(), af::Vec3::Zero());
  std::vector<char> set(net.indices.size(), 0);
  // An index by its entries, (position, value) with positions taken around
  // the loop; position p of side i is p + 1 in spatch.jl, whose make_index this is.
  const auto number = [&](std::initializer_list<std::pair<int, int>> entries) {
    Index index(std::size_t(n), 0);
    for (const auto& [position, value] : entries) index[std::size_t(((position % n) + n) % n)] = value;
    return structure->numbers.at(index);
  };
  const auto place = [&](std::size_t k, const af::Vec3& p) {
    net.points[k] = p;
    set[k] = 1;
  };

  // spatch.jl, g1_patch: the boundary curves, raised by three degrees, and
  // beside each of their points the first point of its panel.
  for (int i = 0; i < n; ++i) {
    const Side& side = sides[std::size_t(i)];
    std::vector<af::Vec3> points = side.rows[0];
    for (int j = 0; j < 3; ++j) points = elevated(points);
    for (int j = 0; j <= depth; ++j) place(number({{i - 1, depth - j}, {i, j}}), points[std::size_t(j)]);
    const std::vector<af::Vec3> legs = panelLegs(side.rows[0], side.rows[1], n);
    for (int j = 1; j <= d + 2; ++j)
      place(number({{i - 2, 1}, {i - 1, d + 2 - j}, {i, j}}), points[std::size_t(j)] + legs[std::size_t(j)]);
  }

  // spatch.jl, set_panels!: every panel — the n points around a boundary
  // segment — is made the affine image of the regular n-gon that its first
  // three points define: the two of the boundary and the one just set.
  // Corner k of the regular polygon, from corner 0, as a combination of the
  // steps to corners 1 and 2.
  std::vector<std::array<double, 2>> combination;
  {
    const auto corner = [&](int k) {
      const double angle = 2 * 3.14159265358979323846 * k / n;
      return af::Vec2(std::cos(angle), std::sin(angle));
    };
    Eigen::Matrix2d steps;
    steps << corner(1) - corner(0), corner(2) - corner(0);
    for (int k = 0; k < n; ++k) {
      const af::Vec2 ab = steps.inverse() * (corner(k) - corner(0));
      combination.push_back({ab.x(), ab.y()});
    }
  }
  for (int i = 0; i < n; ++i)
    for (int j = 0; j < depth; ++j) {
      // (Side i here: the panels along the curve with entries i - 1 and i.)
      std::vector<std::size_t> panel{number({{i - 1, depth - j - 1}, {i, j + 1}}), number({{i - 1, depth - j}, {i, j}})};
      for (int m = 2; m < n; ++m) {
        // The unit that is not at i - 1 or i, further back each time.
        Index index(std::size_t(n), 0);
        index[std::size_t((i - 1 + n) % n)] = depth - j - 1;
        index[std::size_t(i)] = j;
        ++index[std::size_t(((i - m) % n + n) % n)];
        panel.push_back(structure->numbers.at(index));
      }
      // (Set by g1_patch above, or by a panel before this one.)
      if (!set[panel[0]] || !set[panel[1]] || !set[panel[2]])
        throw af::Error("the boundary panels of the S-patch could not be built");
      const af::Vec3 origin = net.points[panel[0]], u = net.points[panel[1]] - origin, v = net.points[panel[2]] - origin;
      for (int k = 3; k < n; ++k)
        place(panel[std::size_t(k)], origin + combination[std::size_t(k)][0] * u + combination[std::size_t(k)][1] * v);
    }
  for (std::size_t k = 0; k < net.points.size(); ++k)
    if (structure->fixed[k] && !set[k]) throw af::Error("the boundary panels of the S-patch could not be built");

  // spatch.jl, optimize_controlnet!: the other points, by the biharmonic masks.
  if (!structure->movable.empty()) {
    Eigen::MatrixXd fixed = Eigen::MatrixXd::Zero(Eigen::Index(net.points.size()), 3);
    for (std::size_t k = 0; k < net.points.size(); ++k)
      if (structure->fixed[k]) fixed.row(Eigen::Index(k)) = net.points[k].transpose();
    const Eigen::MatrixXd rightSide = -(structure->toRightSide * fixed);
    const Eigen::MatrixXd x = structure->solver.solve(rightSide);
    if (structure->solver.info() != Eigen::Success || !x.allFinite())
      throw af::Error("the control net of the S-patch could not be computed");
    for (std::size_t k = 0; k < structure->movable.size(); ++k)
      net.points[structure->movable[k]] = x.row(Eigen::Index(k)).transpose();
  }
  return net;
}

}  // namespace patch
