// Structure checks and control-point editing of the patch model.
#include "bridge.hh"

#include <algorithm>
#include <map>
#include <cmath>
#include <tuple>

namespace patch {

Geometry::BSCurve boundaryCurve(const Side& side) {
  Geometry::PointVector points;
  points.reserve(side.rows[0].size());
  for (const af::Vec3& p : side.rows[0]) points.push_back(toGeom(p));
  return {std::size_t(side.degree), side.knots, points};
}

namespace {

// --- S-patch nets (PatchModel::spatch) ------------------------------------------

// How many steps the control point with this index is from the boundary curve
// of side `side`: what its index has elsewhere than at side - 1 and side.
int spatchLayer(const std::vector<int>& index, int depth, int side) {
  const int n = int(index.size());
  return depth - index[std::size_t((side + n - 1) % n)] - index[std::size_t(side)];
}
// ... and from the nearest boundary curve.
int spatchLayer(const std::vector<int>& index, int depth) {
  int nearest = depth;
  for (int side = 0; side < int(index.size()); ++side) nearest = std::min(nearest, spatchLayer(index, depth, side));
  return nearest;
}

// The class of a control point, as that of a point of a Generalized Bezier
// net: by the number of sides it is within one row of.
NetClass spatchClass(const std::vector<int>& index, int depth) {
  int near = 0;
  for (int side = 0; side < int(index.size()); ++side) near += spatchLayer(index, depth, side) <= 1;
  return near >= 2 ? NetClass::Corner : near == 1 ? NetClass::Outer : NetClass::Interior;
}

// The index of Bezier point `column` of the boundary curve of side `side`.
std::vector<int> spatchBoundaryIndex(int n, int depth, int side, int column) {
  std::vector<int> index(std::size_t(n), 0);
  index[std::size_t((side + n - 1) % n)] += depth - column;
  index[std::size_t(side)] += column;
  return index;
}

// Where each index is in SPatchNet::points.
std::map<std::vector<int>, std::size_t> spatchNumbers(const SPatchNet& net) {
  std::map<std::vector<int>, std::size_t> numbers;
  for (std::size_t k = 0; k < net.indices.size(); ++k) numbers.emplace(net.indices[k], k);
  return numbers;
}

// The edges of the control net, as pairs of point numbers: from every point
// to those one step on — a unit of the index moved from an entry to the next.
// (The boundary polygons are among them.)
std::vector<std::pair<std::size_t, std::size_t>> spatchEdges(const SPatchNet& net) {
  std::vector<std::pair<std::size_t, std::size_t>> edges;
  const auto numbers = spatchNumbers(net);
  for (std::size_t a = 0; a < net.indices.size(); ++a) {
    const std::size_t n = net.indices[a].size();
    for (std::size_t k = 0; k < n; ++k) {
      if (net.indices[a][k] < 1) continue;
      std::vector<int> next = net.indices[a];
      --next[k];
      ++next[(k + 1) % n];
      if (const auto b = numbers.find(next); b != numbers.end()) edges.emplace_back(a, b->second);
    }
  }
  return edges;
}

// Copies the boundary control points between the net and the sides, which
// both store them (see SPatchNet).  The model is well-formed.
void spatchToSides(PatchModel& model) {
  const SPatchNet& net = *model.spatch;
  const auto numbers = spatchNumbers(net);
  const int n = int(model.loops[0].size());
  for (int side = 0; side < n; ++side)
    for (int column = 0; column <= net.depth; ++column)
      model.loops[0][std::size_t(side)].rows[0][std::size_t(column)] =
          net.points[numbers.at(spatchBoundaryIndex(n, net.depth, side, column))];
}
void sidesToSPatch(PatchModel& model) {
  SPatchNet& net = *model.spatch;
  const auto numbers = spatchNumbers(net);
  const int n = int(model.loops[0].size());
  for (int side = 0; side < n; ++side)
    for (int column = 0; column <= net.depth; ++column)
      net.points[numbers.at(spatchBoundaryIndex(n, net.depth, side, column))] =
          model.loops[0][std::size_t(side)].rows[0][std::size_t(column)];
}

// What is wrong with the S-patch net of a model whose loops are sound ("" if nothing).
std::string spatchDefect(const PatchModel& model) {
  const SPatchNet& net = *model.spatch;
  if (model.loops.size() != 1 || model.loops[0].size() < 3) return "an S-patch has one loop of at least 3 sides";
  const std::size_t n = model.loops[0].size();
  if (net.depth < 1) return "the depth of an S-patch must be at least 1";
  if (net.indices.size() != net.points.size()) return "the S-patch net has not one index per control point";
  // The number of indices: the binomial coefficient (n + d - 1 over d).
  double count = 1;
  for (int k = 1; k <= net.depth; ++k) count = count * double(n - 1 + std::size_t(k)) / k;
  if (double(net.points.size()) != std::round(count)) return "the S-patch net has not one control point per index";
  for (std::size_t k = 0; k < net.indices.size(); ++k) {
    const std::vector<int>& index = net.indices[k];
    if (index.size() != n) return "an index of the S-patch net has not one entry per side";
    int sum = 0;
    for (int entry : index) {
      if (entry < 0) return "an index of the S-patch net has a negative entry";
      sum += entry;
    }
    if (sum != net.depth) return "the entries of an index of the S-patch net do not sum to its depth";
    if (!net.points[k].allFinite()) return "a control point of the S-patch net is not finite";
  }
  const auto numbers = spatchNumbers(net);
  if (numbers.size() != net.indices.size()) return "an index of the S-patch net occurs twice";
  for (std::size_t side = 0; side < n; ++side) {
    const Side& curve = model.loops[0][side];
    if (curve.closed || curve.degree != net.depth || curve.columns() != net.depth + 1)
      return "the sides of an S-patch are Bezier curves of its depth";
    for (int column = 0; column <= net.depth; ++column)
      if (curve.rows[0][std::size_t(column)] !=
          net.points[numbers.at(spatchBoundaryIndex(int(n), net.depth, int(side), column))])
        return "the boundary curves are not those of the S-patch net";
  }
  return {};
}

}  // namespace

std::vector<std::array<std::size_t, 2>> spatchNetEdges(const SPatchNet& net) {
  std::vector<std::array<std::size_t, 2>> edges;
  for (const auto& [a, b] : spatchEdges(net)) edges.push_back({a, b});
  return edges;
}
NetClass spatchNetClass(const std::vector<int>& index, int depth) { return spatchClass(index, depth); }

std::vector<std::vector<af::Vec3>> scaledRows(const Side& side) {
  const double m = side.scale;
  if (m == 1.0 || side.rows.size() < 2) return side.rows;
  const std::size_t rows = side.rows.size(), columns = side.rows[0].size();
  std::vector<std::vector<af::Vec3>> result = side.rows;
  // Per column: the forward differences D^k P_0 by repeated differencing,
  // then Q_j = sum_k C(j, k) m^k D^k P_0 (Newton's forward formula).
  std::vector<af::Vec3> difference(rows);
  for (std::size_t c = 0; c < columns; ++c) {
    for (std::size_t r = 0; r < rows; ++r) difference[r] = side.rows[r][c];
    for (std::size_t k = 1; k < rows; ++k)
      for (std::size_t r = rows - 1; r >= k; --r) difference[r] -= difference[r - 1];
    // difference[k] is now D^k P_0.
    for (std::size_t j = 1; j < rows; ++j) {
      af::Vec3 point = difference[0];
      double binomial = 1.0, power = 1.0;  // C(j, k) and m^k
      for (std::size_t k = 1; k <= j; ++k) {
        binomial = binomial * double(j - k + 1) / double(k);
        power *= m;
        point += binomial * power * difference[k];
      }
      result[j][c] = point;
    }
  }
  return result;
}

std::string defect(const PatchModel& model) {
  if (model.loops.empty()) return "the patch has no boundary loop";
  for (std::size_t l = 0; l < model.loops.size(); ++l) {
    const auto& loop = model.loops[l];
    if (loop.empty()) return "loop " + std::to_string(l) + " has no sides";
    // A loop is one closed side, or sides that follow each other around it:
    // a single open side bounds nothing (and libcdgbs does not survive it).
    if (loop.size() == 1 && !loop[0].closed)
      return "loop " + std::to_string(l) + " has a single side that is not closed: a loop needs at least two";
    for (std::size_t i = 0; i < loop.size(); ++i) {
      const Side& side = loop[i];
      const auto bad = [&](const char* what) {
        return "loop " + std::to_string(l) + ", side " + std::to_string(i) + ": " + what;
      };
      const int columns = side.columns(), knots = int(side.knots.size());
      if (side.degree < 1) return bad("the degree must be at least 1");
      if (side.crossDegree < 0) return bad("the cross-degree must not be negative");
      if (!(side.scale >= kMinRibbonScale && side.scale <= kMaxRibbonScale))
        return bad("the ribbon multiplier must be a number from 0.05 to 5");
      for (const auto& row : side.rows) {
        if (int(row.size()) != columns) return bad("the rows differ in length");
        for (const af::Vec3& p : row)
          if (!p.allFinite()) return bad("a control point is not finite");
      }
      if (!std::all_of(side.knots.begin(), side.knots.end(), [](double k) { return std::isfinite(k); }))
        return bad("a knot is not finite");
      if (side.closed) {
        if (l == 0 || loop.size() != 1) return bad("a closed side must be the only side of a hole loop");
        if (columns < 3 || knots != columns + 1)
          return bad("a closed side needs at least 3 control points per row and one knot more than that");
        // (As libcdgbs's makePeriodicRibbon takes them: a knot may repeat up
        // to `degree` times — the joints of sides merged at smooth corners
        // do — and the period closes with a new knot.)
        if (std::adjacent_find(side.knots.begin(), side.knots.end(), std::greater<>()) != side.knots.end())
          return bad("the knots of a closed side must not decrease");
        if (!(side.knots[std::size_t(knots) - 2] < side.knots.back()))
          return bad("the last knot of a closed side must be greater than the one before");
        for (int k = 0, run = 1; k + 1 < knots; ++k) {
          run = side.knots[std::size_t(k) + 1] == side.knots[std::size_t(k)] ? run + 1 : 1;
          if (run > side.degree) return bad("a knot of a closed side is repeated more often than the degree");
        }
        continue;
      }
      if (columns < side.degree + 1) return bad("too few control points for the degree");
      if (knots != columns + side.degree + 1)
        return bad("the number of knots must be the number of control points + degree + 1");
      if (!std::is_sorted(side.knots.begin(), side.knots.end())) return bad("the knots must not decrease");
      const auto d = std::size_t(side.degree);
      if (side.knots[0] != 0 || side.knots[d] != 0 || side.knots[std::size_t(columns)] != 1 ||
          side.knots.back() != 1)
        return bad("the knots must be clamped to [0, 1]");
    }
  }
  // The scalar functions of constrained ribbons: consistent as arrays (what
  // they need beyond that, the library checks when they are applied).
  for (std::size_t i = 0; i < model.constraints.size(); ++i) {
    const Scalars& scalars = model.constraints[i];
    if (scalars.empty() && scalars.beta.empty()) continue;
    const auto finite = [](const std::vector<double>& values) {
      return std::all_of(values.begin(), values.end(), [](double v) { return std::isfinite(v); });
    };
    if (scalars.degree < 0 || scalars.alpha.size() != scalars.beta.size() ||
        scalars.knots.size() != scalars.alpha.size() + std::size_t(scalars.degree) + 1 ||
        !finite(scalars.knots) || !finite(scalars.alpha) || !finite(scalars.beta))
      return "the scalar functions of side " + std::to_string(i) + " are inconsistent";
  }
  if (model.spatch) return spatchDefect(model);
  return {};
}

std::uint64_t sideStructure(const std::vector<std::vector<std::vector<std::size_t>>>& inputs) {
  Fingerprint print;
  print.add(inputs.size());
  for (const auto& loop : inputs) {
    print.add(loop.size());
    for (const auto& side : loop) {
      print.add(side.size());
      for (std::size_t input : side) print.add(input);
    }
  }
  return print.value();
}

std::uint64_t sideStructure(const PatchModel& model) {
  std::vector<std::vector<std::vector<std::size_t>>> inputs;
  for (const auto& loop : model.loops) {
    auto& sides = inputs.emplace_back();
    for (std::size_t side = 0; side < loop.size(); ++side) sides.push_back({side});
  }
  return sideStructure(inputs);
}

bool isSingleLoop(const PatchModel& model) {
  return model.loops.size() == 1 && model.loops[0].size() >= 3;  // a side of loop 0 is never closed
}

bool hasBezierNet(const PatchModel& model) {
  if (!model.net || !isSingleLoop(model)) return false;
  const int d = model.net->degree;
  return d >= 1 && std::all_of(model.loops[0].begin(), model.loops[0].end(), [&](const Side& side) {
    return side.degree == d && side.columns() == d + 1 && int(side.rows.size()) == (d + 1) / 2;
  });
}

std::vector<PatchType> availableTypes(const PatchModel& model) {
  std::vector<PatchType> types;
  if (!defect(model).empty()) return types;
  if (isSingleLoop(model))
    types = {PatchType::SideBased,       PatchType::GeneralizedCoons, PatchType::Midpoint, PatchType::CompositeRibbon,
             PatchType::C0Coons,         PatchType::Elastic,          PatchType::Harmonic};
  if (hasBezierNet(model)) types.insert(types.end(), {PatchType::GeneralizedBezier, PatchType::HybridGB});
  if (model.spatch) types.push_back(PatchType::SPatch);
  if (hasBiharmonicSPatch(model)) types.push_back(PatchType::BiharmonicSPatch);
  const auto isRibbon = [](const Side& side) { return side.rows.size() >= 2; };
  if (std::all_of(model.loops.begin(), model.loops.end(),
                  [&](const auto& loop) { return std::all_of(loop.begin(), loop.end(), isRibbon); }))
    types.insert(types.end(), {PatchType::CurvedDomainGBS, PatchType::TemplateGBS, PatchType::HybridGBS,
                               PatchType::CurvedDomainBiharmonic});
  return types;
}

namespace {

// A control point by its indices.
struct Ref {
  int loop = 0, side = 0, row = 0, column = 0;
  // Orders coincident points; the first names their handle.  Rows first, so
  // that a handle is in row 0 exactly if it moves a boundary curve.
  auto key() const { return std::tie(row, loop, side, column); }
};

// The point `r` names, or nullptr if the model has none.
const af::Vec3* find(const PatchModel& model, const Ref& r) {
  if (r.loop < 0 || r.loop >= int(model.loops.size())) return nullptr;
  const auto& loop = model.loops[std::size_t(r.loop)];
  if (r.side < 0 || r.side >= int(loop.size())) return nullptr;
  const Side& side = loop[std::size_t(r.side)];
  // (By the row itself: the rows of a malformed model may differ in length.)
  if (r.row < 0 || r.row >= int(side.rows.size()) || r.column < 0 ||
      r.column >= int(side.rows[std::size_t(r.row)].size()))
    return nullptr;
  return &side.rows[std::size_t(r.row)][std::size_t(r.column)];
}

const af::Vec3& at(const PatchModel& model, const Ref& r) {
  if (const af::Vec3* p = find(model, r)) return *p;
  throw af::Error("the patch has no control point (loop " + std::to_string(r.loop) + ", side " +
                  std::to_string(r.side) + ", row " + std::to_string(r.row) + ", column " +
                  std::to_string(r.column) + ")");
}

// Distance below which two control points are the same point.  Files give
// shared points separately, with six or so significant digits.
double coincidenceTolerance(const PatchModel& model) {
  double size = 0;
  for (const auto& loop : model.loops)
    for (const Side& side : loop)
      for (const auto& row : side.rows)
        for (const af::Vec3& p : row) size = std::max(size, p.cwiseAbs().maxCoeff());
  return 1e-5 * size;
}

// `ref` and the control points of the neighbouring sides that coincide with it.
//
// The ribbons of consecutive sides a and b overlap at their common corner: in
// a consistent control structure, point (row k, column last - j) of a is point
// (row j, column k) of b — the corner itself for j = k = 0.  Only these
// candidates are compared, so points that merely happen to touch stay apart.
std::vector<Ref> coincident(const PatchModel& model, const Ref& ref, double tolerance) {
  std::vector<Ref> group{ref};
  const auto& loop = model.loops[std::size_t(ref.loop)];
  if (loop[0].closed) return group;  // a closed side has no corners
  const int n = int(loop.size());
  const auto columns = [&](int side) { return loop[std::size_t(side)].columns(); };
  for (std::size_t i = 0; i < group.size(); ++i) {  // the group grows while we walk it
    const Ref r = group[i];
    const int next = (r.side + 1) % n, prev = (r.side + n - 1) % n;
    const Ref candidates[] = {{r.loop, next, columns(r.side) - 1 - r.column, r.row},
                              {r.loop, prev, r.column, columns(prev) - 1 - r.row}};
    for (const Ref& c : candidates) {
      const af::Vec3* p = find(model, c);
      if (p && (*p - at(model, r)).norm() <= tolerance &&
          std::none_of(group.begin(), group.end(), [&](const Ref& g) { return g.key() == c.key(); }))
        group.push_back(c);
    }
  }
  return group;
}

// A control point of a side, and the segments of the control structure of
// `model` shown as `type`: visit(loop, side, a, b) is called for each, with
// the end `b` in the same or the next row.  This fixes the order of
// controlNet() and of the per-segment lists that go with it.
struct NetPoint {
  std::size_t row, column;
};

// Whether the Hybrid GB patch uses the control point `r` of a GB net: as a
// point of a boundary curve, or with a weight of its own.  The point may be
// stored in two sides (see BezierNet); one of its places has to be in row 0,
// or in a row from the third on between the diagonals of its side (where
// SurfaceGeneralizedBezier::weight is not zero).
bool usedByHybrid(const PatchModel& model, const Ref& r, double tolerance) {
  const int degree = model.net ? model.net->degree : 0;
  const auto group = coincident(model, r, tolerance);
  return std::any_of(group.begin(), group.end(), [&](const Ref& g) {
    return g.row == 0 || (g.row >= 2 && g.column >= g.row && g.column <= degree - g.row);
  });
}
// Whether the biharmonic S-patch uses control point `r` of a GB net: one of
// its places is in the first two rows of a side.
bool usedByRibbons(const PatchModel& model, const Ref& r, double tolerance) {
  const auto group = coincident(model, r, tolerance);
  return std::any_of(group.begin(), group.end(), [](const Ref& g) { return g.row <= 1; });
}
// Whether `type` uses control point `r` at all (see handles()).
bool used(const PatchModel& model, PatchType type, const Ref& r, double tolerance) {
  if (type == PatchType::HybridGB) return usedByHybrid(model, r, tolerance);
  if (type == PatchType::BiharmonicSPatch) return usedByRibbons(model, r, tolerance);
  return true;
}
template <class Visit>
void forEachNetSegment(const PatchModel& model, PatchType type, Visit&& visit) {
  const std::size_t loops = overCurvedDomain(type) ? model.loops.size()
                                                               : std::min<std::size_t>(model.loops.size(), 1);
  for (std::size_t l = 0; l < loops; ++l)
    for (std::size_t s = 0; s < model.loops[l].size(); ++s) {
      const Side& side = model.loops[l][s];
      const std::size_t rows = isTransfinite(type) ? std::min<std::size_t>(side.rows.size(), 1)
                                                   : side.rows.size();
      const std::size_t columns = std::size_t(side.columns());
      // (The patches that leave points of a GB net out: only between the points they use.)
      const bool partly = type == PatchType::HybridGB || type == PatchType::BiharmonicSPatch;
      const double tolerance = partly ? coincidenceTolerance(model) : 0.0;
      const auto shown = [&](std::size_t r, std::size_t c) {
        return !partly || used(model, type, {int(l), int(s), int(r), int(c)}, tolerance);
      };
      const auto edge = [&](const NetPoint& a, const NetPoint& b) {
        if (shown(a.row, a.column) && shown(b.row, b.column)) visit(l, s, a, b);
      };
      for (std::size_t r = 0; r < rows; ++r) {
        // Along the side; a closed side also joins its last point to the first.
        for (std::size_t c = 0; c + 1 < columns + (side.closed ? 1 : 0); ++c)
          edge(NetPoint{r, c}, NetPoint{r, (c + 1) % columns});
        if (r + 1 < rows)  // across the ribbon
          for (std::size_t c = 0; c < columns; ++c) edge(NetPoint{r, c}, NetPoint{r + 1, c});
      }
    }
}

}  // namespace

std::vector<Handle> handles(const PatchModel& model, PatchType type) {
  std::vector<Handle> result;
  const auto available = availableTypes(model);
  if (std::find(available.begin(), available.end(), type) == available.end()) return result;
  if (type == PatchType::SPatch) {
    for (std::size_t k = 0; k < model.spatch->points.size(); ++k) result.push_back({Handle::Net, 0, 0, 0, int(k)});
    return result;
  }

  const int loops = overCurvedDomain(type) ? int(model.loops.size()) : 1;
  const auto shown = [&](const Ref& r) { return r.row == 0 || !isTransfinite(type); };
  const double tolerance = coincidenceTolerance(model);
  for (Ref r; r.loop < loops; ++r.loop) {
    const auto& loop = model.loops[std::size_t(r.loop)];
    for (r.side = 0; r.side < int(loop.size()); ++r.side) {
      const Side& side = loop[std::size_t(r.side)];
      for (r.row = 0; r.row < int(side.rows.size()) && shown(r); ++r.row)
        for (r.column = 0; r.column < side.columns(); ++r.column) {
          // One handle per group of coincident points: its first shown member.
          const auto group = coincident(model, r, tolerance);
          if (!used(model, type, r, tolerance)) continue;
          if (std::none_of(group.begin(), group.end(),
                           [&](const Ref& g) { return shown(g) && g.key() < r.key(); }))
            result.push_back({Handle::Control, r.loop, r.side, r.row, r.column});
        }
    }
  }
  if (type == PatchType::GeneralizedBezier || type == PatchType::HybridGB) result.push_back({Handle::Center});
  if (type == PatchType::Midpoint && model.midpoint) result.push_back({Handle::Midpoint});
  return result;
}

af::Vec3 position(const PatchModel& model, const Handle& handle) {
  switch (handle.kind) {
    case Handle::Control: return at(model, {handle.loop, handle.side, handle.row, handle.column});
    case Handle::Center:
      if (model.net) return model.net->center;
      break;
    case Handle::Midpoint:
      if (model.midpoint) return *model.midpoint;
      break;
    case Handle::Net:
      if (model.spatch && handle.column >= 0 && std::size_t(handle.column) < model.spatch->points.size())
        return model.spatch->points[std::size_t(handle.column)];
      break;
  }
  throw af::Error("the patch has no such handle");
}

Change move(PatchModel& model, const Handle& handle, const af::Vec3& to) {
  if (!to.allFinite()) throw af::Error("a control point must be at a finite position");
  if (handle.kind == Handle::Midpoint) {
    model.midpoint = to;
    return Change::Interior;
  }
  if (handle.kind == Handle::Center) {
    if (!model.net) throw af::Error("the patch has no central control point");
    model.net->center = to;
    return Change::Interior;
  }
  if (handle.kind == Handle::Net) {
    if (!model.spatch || handle.column < 0 || std::size_t(handle.column) >= model.spatch->points.size())
      throw af::Error("the patch has no such handle");
    SPatchNet& net = *model.spatch;
    net.points[std::size_t(handle.column)] = to;
    // A point of a boundary curve is a point of a side (or of two) as well.
    if (spatchLayer(net.indices[std::size_t(handle.column)], net.depth) > 0) return Change::Interior;
    spatchToSides(model);
    return Change::Boundary;
  }
  const Ref ref{handle.loop, handle.side, handle.row, handle.column};
  at(model, ref);  // throws if there is no such point
  Change change = Change::Interior;
  for (const Ref& r : coincident(model, ref, coincidenceTolerance(model))) {
    model.loops[std::size_t(r.loop)][std::size_t(r.side)].rows[std::size_t(r.row)][std::size_t(r.column)] = to;
    if (r.row == 0) change = Change::Boundary;
  }
  // The boundary curves of an S-patch are part of its net.
  if (model.spatch && change == Change::Boundary) sidesToSPatch(model);
  return change;
}

std::vector<af::Vec3> controlNet(const PatchModel& model, PatchType type) {
  std::vector<af::Vec3> segments;
  if (type == PatchType::SPatch) {
    if (!model.spatch) return segments;
    for (const auto& [a, b] : spatchEdges(*model.spatch))
      segments.insert(segments.end(), {model.spatch->points[a], model.spatch->points[b]});
    return segments;
  }
  forEachNetSegment(model, type, [&](std::size_t l, std::size_t s, const NetPoint& a, const NetPoint& b) {
    const auto& rows = model.loops[l][s].rows;
    segments.insert(segments.end(), {rows[a.row][a.column], rows[b.row][b.column]});
  });
  return segments;
}

// --- Display groups ----------------------------------------------------------

namespace {

// The class of point (column, layer) of a side of a Generalized Bezier net
// of degree d.  Its distances from the sides, in rows: `layer` from its own
// side, `column` from the previous side and d - column from the next.
NetClass bezierNetClass(int degree, int column, int layer) {
  const int near = (layer <= 1) + (column <= 1) + (degree - column <= 1);
  return near >= 2 ? NetClass::Corner : near == 1 ? NetClass::Outer : NetClass::Interior;
}

// The central control point is the middle of a net of even degree; in a net
// of odd degree the innermost layer already lies before the middle.
NetClass bezierCenterClass(int degree) { return degree % 2 == 0 ? NetClass::Middle : NetClass::Interior; }

}  // namespace

int ribbonIndex(const PatchModel& model, int loop, int side) {
  int index = side;
  for (int l = 0; l < loop && l < int(model.loops.size()); ++l) index += int(model.loops[std::size_t(l)].size());
  return index;
}

std::vector<int> sidesOf(const PatchModel& model, const Handle& handle) {
  std::vector<int> sides;
  if (handle.kind != Handle::Control || handle.loop < 0 || handle.loop >= int(model.loops.size())) return sides;
  const auto& loop = model.loops[std::size_t(handle.loop)];
  if (handle.side < 0 || handle.side >= int(loop.size())) return sides;
  const Side& side = loop[std::size_t(handle.side)];
  if (handle.row < 0 || handle.row >= int(side.rows.size()) || handle.column < 0 ||
      std::size_t(handle.column) >= side.rows[std::size_t(handle.row)].size())
    return sides;
  for (const Ref& r : coincident(model, {handle.loop, handle.side, handle.row, handle.column},
                                 coincidenceTolerance(model)))
    sides.push_back(ribbonIndex(model, r.loop, r.side));
  std::sort(sides.begin(), sides.end());
  sides.erase(std::unique(sides.begin(), sides.end()), sides.end());
  return sides;
}

int layer(const PatchModel& model, const Handle& handle) {
  if (handle.kind == Handle::Control) return handle.row;
  if (handle.kind == Handle::Net && model.spatch && handle.column >= 0 &&
      std::size_t(handle.column) < model.spatch->indices.size())
    return spatchLayer(model.spatch->indices[std::size_t(handle.column)], model.spatch->depth);
  return 1;
}

int group(const PatchModel& model, PatchType type, const Handle& handle) {
  if (handle.kind == Handle::Midpoint) return -1;
  if (handle.kind == Handle::Net) {
    if (!model.spatch || handle.column < 0 || std::size_t(handle.column) >= model.spatch->indices.size()) return -1;
    return int(spatchClass(model.spatch->indices[std::size_t(handle.column)], model.spatch->depth));
  }
  if (grouping(type) == Grouping::Ribbon) return ribbonIndex(model, handle.loop, handle.side);
  const int degree = model.net ? model.net->degree : 0;
  if (handle.kind == Handle::Center) return int(bezierCenterClass(degree));
  return int(bezierNetClass(degree, handle.column, handle.row));
}

std::vector<int> controlNetGroups(const PatchModel& model, PatchType type) {
  std::vector<int> groups;
  if (type == PatchType::SPatch) {
    if (!model.spatch) return groups;
    const SPatchNet& net = *model.spatch;
    for (const auto& [a, b] : spatchEdges(net))
      groups.push_back(int(edgeClass(spatchClass(net.indices[a], net.depth), spatchClass(net.indices[b], net.depth))));
    return groups;
  }
  const bool byClass = grouping(type) == Grouping::Class;
  const int degree = model.net ? model.net->degree : 0;
  const auto pointClass = [&](const NetPoint& p) { return bezierNetClass(degree, int(p.column), int(p.row)); };
  forEachNetSegment(model, type, [&](std::size_t l, std::size_t s, const NetPoint& a, const NetPoint& b) {
    groups.push_back(byClass ? int(edgeClass(pointClass(a), pointClass(b))) : ribbonIndex(model, int(l), int(s)));
  });
  return groups;
}

std::vector<int> controlNetRows(const PatchModel& model, PatchType type) {
  std::vector<int> rows;
  if (type == PatchType::SPatch) {
    if (!model.spatch) return rows;
    const SPatchNet& net = *model.spatch;
    for (const auto& [a, b] : spatchEdges(net))
      rows.push_back(std::max(spatchLayer(net.indices[a], net.depth), spatchLayer(net.indices[b], net.depth)));
    return rows;
  }
  forEachNetSegment(model, type, [&](std::size_t, std::size_t, const NetPoint&, const NetPoint& b) {
    rows.push_back(int(b.row));  // the second end is never in the lower row
  });
  return rows;
}

}  // namespace patch
