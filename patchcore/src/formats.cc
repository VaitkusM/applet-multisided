// Patch file formats, parsed from memory.
//
// The formats are those of the transfinite library (.lop, .gbp, .sp) and of
// libcdgbs (.gbp, .mgbs, .gbs, .ngbs, .cgb, .mlp), whose own readers take file
// names and report errors on stderr.  Each parser below follows the
// corresponding reader statement by statement (io.cc; ReadMGBS.cpp,
// ReadGBS.cpp, ReadNGBS.cpp, ReadCGB.cpp, ReadMLP.cpp, ReadGBP.cpp), so a file
// means here what it means there; the
// formats are described in extern/libcdgbs/doc/format_specs.
#include "bridge.hh"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <locale>
#include <set>
#include <map>
#include <sstream>
#include <string>

namespace patch {
namespace {

// Bounds on the counts in a file, so that a corrupt header is reported
// instead of driving an allocation.
// Generous for real patches, and small enough that a few bytes of a bogus
// file cannot make a reader allocate more than a few megabytes.
constexpr int kMaxSides = 64, kMaxDegree = 50, kMaxLayers = 25, kMaxKnots = 100000;
// An S-patch net grows fast with sides and depth (5 sides, depth 8: 495 points).
constexpr int kMaxSPatchDepth = 20, kMaxSPatchPoints = 20000;

// A cursor over whitespace-separated numbers that knows its line, for messages.
class Reader {
public:
  explicit Reader(std::string_view data) : text_(data) {}

  [[noreturn]] void fail(const std::string& message) const {
    const auto line = 1 + std::count(text_.begin(), text_.begin() + std::ptrdiff_t(pos_), '\n');
    throw af::Error("line " + std::to_string(line) + ": " + message);
  }

  double number(const char* what) {
    if (atEnd()) fail(std::string("the file ends where ") + what + " is expected");
    const char* begin = text_.c_str() + pos_;  // null-terminated, so strtod stops
    char* end = nullptr;
    const double value = std::strtod(begin, &end);
    if (end == begin || !std::isfinite(value)) fail(std::string("expected ") + what);
    pos_ += std::size_t(end - begin);
    return value;
  }

  // An integer in [min, max].
  int count(const char* what, int min, int max) {
    const double value = number(what);
    if (value != std::floor(value) || value < min || value > max)
      fail(std::string(what) + " must be an integer from " + std::to_string(min) + " to " +
           std::to_string(max));
    return int(value);
  }

  af::Vec3 point() {
    const double x = number("a control point"), y = number("a control point");
    return {x, y, number("a control point")};
  }

  std::vector<af::Vec3> points(int n) {
    std::vector<af::Vec3> result(std::size_t(n), af::Vec3::Zero());
    for (auto& p : result) p = point();
    return result;
  }

  // All numbers on the line after the current one (libcdgbs's knot lines carry
  // no count: the line is the knot vector).
  std::vector<double> nextLine(const char* what) {
    const std::size_t newline = text_.find('\n', pos_);
    pos_ = newline == std::string::npos ? text_.size() : newline + 1;
    const std::size_t end = std::min(text_.find('\n', pos_), text_.size());
    std::vector<double> values;
    for (;;) {
      while (pos_ < end && (text_[pos_] == ' ' || text_[pos_] == '\t' || text_[pos_] == '\r')) ++pos_;
      if (pos_ >= end) break;
      values.push_back(number(what));
    }
    if (int(values.size()) > kMaxKnots) fail(std::string("too many values in ") + what);
    return values;
  }

  // Skips what is left of the current line.
  void skipLine() {
    const std::size_t newline = text_.find('\n', pos_);
    pos_ = newline == std::string::npos ? text_.size() : newline + 1;
  }

  // Consumes `c` if it is the next non-blank character.
  bool accept(char c) {
    skipBlank();
    if (pos_ >= text_.size() || text_[pos_] != c) return false;
    ++pos_;
    return true;
  }

private:
  void skipBlank() { pos_ = std::min(text_.find_first_not_of(" \t\r\n", pos_), text_.size()); }
  bool atEnd() { skipBlank(); return pos_ >= text_.size(); }

  std::string text_;
  std::size_t pos_ = 0;
};

std::vector<double> bezierKnots(int degree) {
  std::vector<double> knots(std::size_t(degree + 1), 0.0);
  knots.insert(knots.end(), std::size_t(degree + 1), 1.0);
  return knots;
}

// `layers` rows of `columns` points each, stored row by row.
std::vector<std::vector<af::Vec3>> readRows(Reader& in, int layers, int columns) {
  std::vector<std::vector<af::Vec3>> rows;
  for (int i = 0; i < layers; ++i) rows.push_back(in.points(columns));
  return rows;
}

// The number of control points per row that `knots` define for a clamped
// side of this degree.
int clampedColumns(Reader& in, const std::vector<double>& knots, int degree) {
  const int columns = int(knots.size()) - degree - 1;
  if (columns < degree + 1)
    in.fail("a side of degree " + std::to_string(degree) + " needs at least " +
            std::to_string(2 * degree + 2) + " knots, found " + std::to_string(knots.size()));
  return columns;
}

// Reverses the direction of a curve-loop side with libgeom, i.e. with the
// arithmetic transfinite applies to the same file.
void reverse(Side& side) {
  Geometry::BSCurve curve = boundaryCurve(side);
  curve.reverse();
  curve.normalize();
  side.knots = curve.basis().knots();
  std::reverse(side.rows[0].begin(), side.rows[0].end());
}

// transfinite: <n>, then per curve <degree> <#knots> <knots> <#points> <points>.
PatchModel readLOP(Reader& in) {
  PatchModel model;
  auto& loop = model.loops.emplace_back();
  const int n = in.count("the number of sides", 3, kMaxSides);
  for (int i = 0; i < n; ++i) {
    Side& side = loop.emplace_back();
    side.degree = in.count("the degree of a curve", 1, kMaxDegree);
    const int knots = in.count("the number of knots", 2 * side.degree + 2, kMaxKnots);
    for (int j = 0; j < knots; ++j) side.knots.push_back(in.number("a knot"));
    const int points = in.count("the number of control points", side.degree + 1, kMaxKnots);
    if (points != knots - side.degree - 1)
      in.fail("a curve of degree " + std::to_string(side.degree) + " with " + std::to_string(knots) +
              " knots has " + std::to_string(knots - side.degree - 1) + " control points, not " +
              std::to_string(points));
    side.rows.push_back(in.points(points));
    // As transfinite's BSplineCurve wrapper does.
    Geometry::BSBasis basis(std::size_t(side.degree), side.knots);
    basis.normalize();
    side.knots = basis.knots();
  }
  // The curves of a file may run in either direction; Surface::setupLoop()
  // turns them so that each starts where the previous one ends, and so do we
  // (the model promises a head-to-tail loop).  Its rule: side 0 by its nearer
  // end to side 1, every other side by its nearer end to the previous end.
  const auto start = [&](int i) -> const af::Vec3& { return loop[std::size_t(i)].rows[0].front(); };
  const auto end = [&](int i) -> const af::Vec3& { return loop[std::size_t(i)].rows[0].back(); };
  const auto distance = [](const af::Vec3& a, const af::Vec3& b) { return (a - b).norm(); };
  if (std::min(distance(start(0), start(1)), distance(start(0), end(1))) <
      std::min(distance(end(0), start(1)), distance(end(0), end(1))))
    reverse(loop[0]);
  for (int i = 1; i < n; ++i)
    if (distance(end(i), end(i - 1)) < distance(start(i), end(i - 1))) reverse(loop[std::size_t(i)]);
  return model;
}

// transfinite / libcdgbs: <n> <degree>, the central control point, then the
// control points layer by layer, side by side, columns layer .. degree-layer-1
// (the remaining columns of a side are the first ones of the next side).
PatchModel readGBP(Reader& in) {
  PatchModel model;
  const int n = in.count("the number of sides", 3, kMaxSides);
  const int d = in.count("the degree", 1, kMaxDegree);
  const int layers = (d + 1) / 2;
  model.net = BezierNet{d, in.point()};
  Side side;
  side.degree = side.crossDegree = d;
  side.knots = bezierKnots(d);
  side.rows.assign(std::size_t(layers), std::vector<af::Vec3>(std::size_t(d + 1), af::Vec3::Zero()));
  auto& loop = model.loops.emplace_back(std::size_t(n), side);
  const auto at = [&](int i, int j, int k) -> af::Vec3& {
    return loop[std::size_t((i + n) % n)].rows[std::size_t(k)][std::size_t(j)];
  };
  for (int k = 0; k < layers; ++k)
    for (int i = 0; i < n; ++i)
      for (int j = k; j < d - k; ++j) {
        // SurfaceGeneralizedBezier::setControlPoint: a point within `layers`
        // columns of a corner also belongs to the neighbouring side.
        const af::Vec3 p = at(i, j, k) = in.point();
        if (j < layers) at(i - 1, d - k, j) = p;
        else if (d - j < layers) at(i + 1, k, d - j) = p;
      }
  return model;
}

// transfinite (loadSPatch): "<#sides> <depth>", then for every control point
// its index — one entry per side, summing to the depth — and its position.
// The points may come in any order; every index once.
PatchModel readSP(Reader& in) {
  PatchModel model;
  const int n = in.count("the number of sides", 3, kMaxSides);
  const int d = in.count("the depth", 1, kMaxSPatchDepth);
  // The number of indices: the binomial coefficient (n + d - 1 over d).
  double count = 1;
  for (int k = 1; k <= d; ++k) count = count * (n - 1 + k) / k;
  if (!(count <= kMaxSPatchPoints))
    in.fail("an S-patch of " + std::to_string(n) + " sides and depth " + std::to_string(d) +
            " has more control points than this viewer takes (" + std::to_string(kMaxSPatchPoints) + ")");
  SPatchNet& net = model.spatch.emplace();
  net.depth = d;
  std::set<std::vector<int>> seen;
  for (int k = 0; k < int(std::round(count)); ++k) {
    std::vector<int> index;
    int sum = 0;
    for (int i = 0; i < n; ++i) sum += index.emplace_back(in.count("an index of a control point", 0, d));
    if (sum != d) in.fail("the entries of an index must sum to the depth");
    if (!seen.insert(index).second) in.fail("an index occurs twice");
    net.indices.push_back(std::move(index));
    net.points.push_back(in.point());
  }
  // The boundary curves: side i from corner i - 1 to corner i (see SPatchNet).
  std::map<std::vector<int>, std::size_t> numbers;
  for (std::size_t k = 0; k < net.indices.size(); ++k) numbers.emplace(net.indices[k], k);
  auto& loop = model.loops.emplace_back();
  for (int i = 0; i < n; ++i) {
    Side& side = loop.emplace_back();
    side.degree = d;
    side.knots = bezierKnots(d);
    auto& row = side.rows.emplace_back();
    for (int j = 0; j <= d; ++j) {
      std::vector<int> index(std::size_t(n), 0);
      index[std::size_t((i + n - 1) % n)] += d - j;
      index[std::size_t(i)] += j;
      row.push_back(net.points[numbers.at(index)]);
    }
  }
  return model;
}

// libcdgbs: <#loops>, per loop <#sides>, per side
// "<h-degree> <s-degree> <#layers> 0", a line of knots, the layers row by row;
// a side whose knot line is not clamped is a closed ribbon (see the format spec).
PatchModel readMGBS(Reader& in) {
  PatchModel model;
  const int loops = in.count("the number of loops", 1, kMaxSides);
  for (int l = 0; l < loops; ++l) {
    auto& loop = model.loops.emplace_back();
    const int n = in.count("the number of sides", 1, kMaxSides);
    for (int i = 0; i < n; ++i) {
      Side& side = loop.emplace_back();
      side.crossDegree = in.count("the h-degree of a side", 0, kMaxDegree);
      side.degree = in.count("the s-degree of a side", 1, kMaxDegree);
      const int layers = in.count("the number of layers", 1, kMaxLayers);
      in.number("the fourth number of a side header");
      side.knots = in.nextLine("the knot line");
      // A clamped knot vector starts with degree + 1 equal knots.
      side.closed = int(side.knots.size()) <= side.degree ||
                    side.knots[std::size_t(side.degree)] != side.knots[0];
      if (!side.closed) {
        side.rows = readRows(in, layers, clampedColumns(in, side.knots, side.degree));
        continue;
      }
      if (l == 0 || n != 1 || side.knots.size() < 4)
        in.fail("unclamped knots are only valid for a closed ribbon, which must be the single "
                "side of a hole loop and have at least 3 control columns");
      // K knots and K points per layer, the last point repeating the first.
      side.rows = readRows(in, layers, int(side.knots.size()));
      double size = 0, gap = 0;
      for (auto& row : side.rows) {
        gap = std::max(gap, (row.back() - row.front()).norm());
        for (const auto& p : row) size = std::max(size, (p - side.rows[0][0]).norm());
        row.pop_back();
      }
      if (gap > 1e-6 * size) in.fail("the last control column of a closed ribbon must repeat the first");
    }
  }
  return model;  // the trailing resolutions are not used
}

// The header shared by .gbs and .cgb: four settings that are fixed in practice,
// the number of sides, and a central control point libcdgbs does not use.
int readGeneralizedHeader(Reader& in) {
  for (const char* what : {"the central weight type", "the domain type", "the parameter dilation",
                           "the domain tolerance"})
    in.number(what);
  const int n = in.count("the number of sides", 1, kMaxSides);
  in.point();
  return n;
}

// libcdgbs: per side "<s-degree> <h-degree> <#layers>", a line of knots, the
// layers row by row; then optionally "#", a weight and a flag per side.  A
// flagged side's last layer is a "Ribbon CP" row, which is not part of the patch.
PatchModel readGBS(Reader& in) {
  PatchModel model;
  auto& loop = model.loops.emplace_back();
  const int n = readGeneralizedHeader(in);
  for (int i = 0; i < n; ++i) {
    Side& side = loop.emplace_back();
    side.degree = in.count("the s-degree of a side", 1, kMaxDegree);
    side.crossDegree = in.count("the h-degree of a side", 0, kMaxDegree);
    const int layers = in.count("the number of layers", 1, kMaxLayers);
    side.knots = in.nextLine("the knot line");
    side.rows = readRows(in, layers, clampedColumns(in, side.knots, side.degree));
  }
  if (in.accept('#')) {
    for (int i = 0; i < n; ++i) in.number("a Ribbon CP weight");
    for (Side& side : loop)
      if (in.number("a Ribbon CP flag") != 0 && side.rows.size() > 1) side.rows.pop_back();
  }
  return model;
}

// libcdgbs: a comment line; settings the reader does not use (domain type and
// resolutions, h-split flag with angle and ratio, mu type, control vector
// mode); <#loops>, per loop <#sides>, per side
//   "<s-degree> <h-degree> <#layers>", a line of knots, two h-splits (unused),
//   the layers row by row,
//   "<#ribbon CPs> <weight> <degree>" and that many points (unused),
//   the scalar functions of the side as a constrained ribbon: <degree>, a line
//   of knots, and per coefficient "<alpha> <beta> 0",
//   <#control vectors> and per vector "<u> <x> <y> <z>" (unused);
// the interior control points that follow are not read.  Functions other than
// alpha = 1, beta = 0 on any side make the functions of all sides the
// constraints of the model's sides.
PatchModel readNGBS(Reader& in) {
  PatchModel model;
  in.skipLine();
  for (const char* what : {"the domain type", "the domain resolution", "the boundary resolution", "the h-split flag",
                           "the h-split angle", "the h-split ratio", "the mu type", "the control vector mode"})
    in.number(what);
  bool constrained = false;
  const int loops = in.count("the number of loops", 1, kMaxSides);
  for (int l = 0; l < loops; ++l) {
    auto& loop = model.loops.emplace_back();
    const int n = in.count("the number of sides", 1, kMaxSides);
    for (int i = 0; i < n; ++i) {
      Side& side = loop.emplace_back();
      side.degree = in.count("the s-degree of a side", 1, kMaxDegree);
      // (The reader takes anything that is not positive as "not given".)
      side.crossDegree = std::max(in.count("the h-degree of a side", -kMaxDegree, kMaxDegree), 0);
      const int layers = in.count("the number of layers", 1, kMaxLayers);
      side.knots = in.nextLine("the knot line");
      in.number("an h-split");
      in.number("an h-split");
      side.rows = readRows(in, layers, clampedColumns(in, side.knots, side.degree));
      const int ribbonPoints = in.count("the number of ribbon CPs", 0, kMaxKnots);
      in.number("the ribbon CP weight");
      in.number("the ribbon CP degree");
      in.points(ribbonPoints);

      Scalars& scalars = model.constraints.emplace_back();
      scalars.degree = in.count("the degree of the alpha/beta functions", 0, kMaxDegree);
      scalars.knots = in.nextLine("the knot line of the alpha/beta functions");
      if (int(scalars.knots.size()) < scalars.degree + 2)
        in.fail("the alpha/beta functions of degree " + std::to_string(scalars.degree) + " need at least " +
                std::to_string(scalars.degree + 2) + " knots");
      bool identity = true;
      for (std::size_t k = 0; k + std::size_t(scalars.degree) + 1 < scalars.knots.size(); ++k) {
        scalars.alpha.push_back(in.number("an alpha coefficient"));
        scalars.beta.push_back(in.number("a beta coefficient"));
        in.number("the third number of an alpha/beta coefficient");
        identity = identity && scalars.alpha.back() == 1 && scalars.beta.back() == 0;
      }
      // (alpha = 1, beta = 0 is the ribbon as it is stored.  Such functions
      // are kept if another side has other ones: where sides are merged, it
      // is the functions as stored that have to fit each other.)
      constrained = constrained || !identity;
      const int vectors = in.count("the number of control vectors", 0, kMaxKnots);
      for (int k = 0; k < 4 * vectors; ++k) in.number("a control vector");
    }
  }
  if (constrained) model.constraintStructure = sideStructure(model);
  else model.constraints.clear();
  return model;
}

// libcdgbs: per side "<degree> <#layers>" and the layers row by row; a
// generalized Bezier ribbon is blended with its own degree across, too.
PatchModel readCGB(Reader& in) {
  PatchModel model;
  auto& loop = model.loops.emplace_back();
  const int n = readGeneralizedHeader(in);
  for (int i = 0; i < n; ++i) {
    Side& side = loop.emplace_back();
    side.degree = side.crossDegree = in.count("the degree of a side", 1, kMaxDegree);
    const int layers = in.count("the number of layers", 1, kMaxLayers);
    side.knots = bezierKnots(side.degree);
    side.rows = readRows(in, layers, side.degree + 1);
  }
  return model;  // the trailing multipliers are not used
}

// libcdgbs: <#loops>, per loop <#sides>, per side <#columns> and per column
// "<2 unused numbers> <boundary point> <inner point>".
PatchModel readMLP(Reader& in) {
  PatchModel model;
  const int loops = in.count("the number of loops", 1, kMaxSides);
  for (int l = 0; l < loops; ++l) {
    auto& loop = model.loops.emplace_back();
    const int n = in.count("the number of sides", 1, kMaxSides);
    for (int i = 0; i < n; ++i) {
      Side& side = loop.emplace_back();
      const int columns = in.count("the number of control points of a side", 2, kMaxDegree + 1);
      side.degree = columns - 1;
      side.knots = bezierKnots(side.degree);
      side.rows.resize(2);
      for (int j = 0; j < columns; ++j) {
        in.number("a control point record");
        in.number("a control point record");
        side.rows[0].push_back(in.point());
        side.rows[1].push_back(in.point());
      }
    }
  }
  return model;
}

// --- Writing -------------------------------------------------------------------
// The files below are read back by the readers above -- and by those of
// libcdgbs -- as the model they were written from.

// Numbers with 17 significant digits: reading one gives the same number.
class Writer {
public:
  Writer() {
    out_.imbue(std::locale::classic());
    out_ << std::setprecision(17);
  }
  template <class T> Writer& operator<<(const T& value) {
    out_ << value;
    return *this;
  }
  Writer& point(const af::Vec3& p) {
    out_ << p.x() << ' ' << p.y() << ' ' << p.z() << '\n';
    return *this;
  }
  // The numbers on one line.
  Writer& line(const std::vector<double>& values) {
    for (std::size_t i = 0; i < values.size(); ++i) out_ << (i ? " " : "") << values[i];
    out_ << '\n';
    return *this;
  }
  Writer& rows(const Side& side) {
    for (const auto& row : side.rows)
      for (const af::Vec3& p : row) point(p);
    return *this;
  }
  std::string text() const { return out_.str(); }

private:
  std::ostringstream out_;
};

// The h-degree a file states for a side: the cross-degree in effect.
int crossDegreeOf(const Side& side) { return side.crossDegree > 0 ? side.crossDegree : 2 * int(side.rows.size()) - 1; }

[[noreturn]] void cannotWrite(std::string_view format, const std::string& why) {
  throw af::Error("the patch cannot be written as ." + std::string(format) + ": " + why);
}

// What the formats with clamped sides only cannot hold.
void needClamped(const PatchModel& model, std::string_view format) {
  for (const auto& loop : model.loops)
    for (const Side& side : loop)
      if (side.closed)
        cannotWrite(format, "a hole without corners is one closed side, which the format does not have "
                            "(.mgbs has; or read the file without merging its smooth corners)");
}

// libcdgbs's writeMGBS: a closed side with the knots of its period and, per
// layer, its columns followed by the first once more.
std::string writeMGBS(const PatchModel& model, const SaveOptions&) {
  Writer out;
  out << model.loops.size() << '\n';
  for (const auto& loop : model.loops) {
    out << loop.size() << '\n';
    for (const Side& side : loop) {
      out << crossDegreeOf(side) << ' ' << side.degree << ' ' << side.rows.size() << " 0\n";
      out.line(side.knots);
      if (!side.closed) {
        out.rows(side);
        continue;
      }
      for (const auto& row : side.rows) {
        for (const af::Vec3& p : row) out.point(p);
        out.point(row.front());
      }
    }
  }
  out << "400 200\n";  // two resolutions that no reader uses (as writeMGBS has them)
  return out.text();
}

// The header as the examples of libcdgbs have it; the central control point is
// that of a Generalized Bezier net, or the mean of the innermost rows (what
// libcdgbs takes for the formats without one).  The trailer marks no row as
// "Ribbon CPs".
std::string writeGBS(const PatchModel& model, const SaveOptions&) {
  if (model.loops.size() != 1) cannotWrite("gbs", "the format has one loop, and the patch has holes (.mgbs has several)");
  needClamped(model, "gbs");
  const auto& loop = model.loops[0];
  af::Vec3 centre = af::Vec3::Zero();
  if (model.net) {
    centre = model.net->center;
  } else {
    std::size_t count = 0;
    for (const Side& side : loop)
      for (const af::Vec3& p : side.rows.back()) {
        centre += p;
        ++count;
      }
    centre /= double(count);
  }
  Writer out;
  out << "1\n3\n0\n0\n" << loop.size() << '\n';
  out.point(centre);
  for (const Side& side : loop) {
    out << side.degree << ' ' << crossDegreeOf(side) << ' ' << side.rows.size() << '\n';
    out.line(side.knots).rows(side);
  }
  out << "#\n";
  out.line(std::vector<double>(loop.size(), 1.0)).line(std::vector<double>(loop.size(), 0.0));
  out << "0 0 1\n";
  return out.text();
}

// alpha = 1, beta = 0 for a side that has no functions: cubic over the
// breakpoints of the side, on [0, 1] (the default basis of libcdgbs).
Scalars identityScalars(const Side& side) {
  Scalars scalars;
  scalars.degree = 3;
  const double first = side.knots[std::size_t(side.degree)], last = side.knots[std::size_t(side.columns())];
  scalars.knots.assign(4, 0.0);
  for (int k = side.degree + 1; k < side.columns(); ++k) {
    const double t = (side.knots[std::size_t(k)] - first) / (last - first);
    if (t > scalars.knots.back() && t < 1.0) scalars.knots.push_back(t);
  }
  scalars.knots.insert(scalars.knots.end(), 4, 1.0);
  scalars.alpha.assign(scalars.knots.size() - 4, 1.0);
  scalars.beta.assign(scalars.knots.size() - 4, 0.0);
  return scalars;
}

// The sides as they are -- the direction blends -- each with its functions
// alpha and beta, and its h-widths as its h-splits.  The other settings of
// the header are those of libcdgbs's example (no reader here uses them); a
// side has no "ribbon CPs" and no control vectors in the file, and the file
// no interior control points.
std::string writeNGBS(const PatchModel& model, const SaveOptions& options) {
  needClamped(model, "ngbs");
  const bool constrained = model.constraintStructure == sideStructure(model);
  Writer out;
  for (const auto& widths : options.hWidths)
    if (!std::isfinite(widths[0]) || !std::isfinite(widths[1])) cannotWrite("ngbs", "an h-width is not a number");
  if (!std::isfinite(options.hWidthAngle) || !std::isfinite(options.hWidthRatio))
    cannotWrite("ngbs", "the angle or the ratio of the automatic h-widths is not a number");
  out << "# applet-multisided\n3\n75\n40\n"
      << (options.automaticHWidths ? 1 : 0) << ' ' << options.hWidthAngle << ' ' << options.hWidthRatio << "\n0\n3\n"
      << model.loops.size() << '\n';
  std::size_t index = 0;
  for (const auto& loop : model.loops) {
    out << loop.size() << '\n';
    for (const Side& side : loop) {
      out << side.degree << ' ' << crossDegreeOf(side) << ' ' << side.rows.size() << '\n';
      out.line(side.knots);
      // The h-splits: the side's own h-widths (0 0: automatic).
      if (index < options.hWidths.size()) out.line({options.hWidths[index][0], options.hWidths[index][1]});
      else out << "0 0\n";
      out.rows(side);
      out << "0 1 3\n";
      const Scalars scalars = constrained && index < model.constraints.size() && !model.constraints[index].empty()
                                  ? model.constraints[index]
                                  : identityScalars(side);
      if (scalars.periodic || scalars.alpha.size() != scalars.beta.size() ||
          scalars.knots.size() != scalars.alpha.size() + std::size_t(scalars.degree) + 1)
        cannotWrite("ngbs", "the scalar functions of side " + std::to_string(index) + " are not clamped B-splines");
      out << scalars.degree << '\n';
      out.line(scalars.knots);
      for (std::size_t k = 0; k < scalars.alpha.size(); ++k) out << scalars.alpha[k] << ' ' << scalars.beta[k] << " 0\n";
      out << "0\n";
      ++index;
    }
  }
  out << "0\n";
  return out.text();
}

struct OutFormat {
  std::string_view name;
  std::string (*write)(const PatchModel&, const SaveOptions&);
};
constexpr OutFormat kOutFormats[] = {{"gbs", writeGBS}, {"mgbs", writeMGBS}, {"ngbs", writeNGBS}};

struct Format {
  std::string_view name;
  PatchModel (*read)(Reader&);
};
constexpr Format kFormats[] = {{"lop", readLOP},   {"gbp", readGBP}, {"sp", readSP},   {"mgbs", readMGBS},
                               {"gbs", readGBS},   {"cgb", readCGB}, {"mlp", readMLP},
                               {"ngbs", readNGBS}};

}  // namespace

bool isPatchFormat(std::string_view format) {
  return std::any_of(std::begin(kFormats), std::end(kFormats),
                     [&](const Format& f) { return f.name == format; });
}

PatchModel load(std::string_view data, std::string_view format) {
  for (const Format& f : kFormats) {
    if (f.name != format) continue;
    Reader in(data);
    PatchModel model = f.read(in);
    if (const std::string problem = defect(model); !problem.empty()) throw af::Error(problem);
    return model;
  }
  throw af::Error("unknown patch format '" + std::string(format) +
                  "' (expected lop, gbp, sp, mgbs, gbs, ngbs, cgb or mlp)");
}

bool isSaveFormat(std::string_view format) {
  return std::any_of(std::begin(kOutFormats), std::end(kOutFormats), [&](const OutFormat& f) { return f.name == format; });
}

std::string save(const PatchModel& model, std::string_view format, const SaveOptions& options) {
  for (const OutFormat& f : kOutFormats) {
    if (f.name != format) continue;
    if (const std::string problem = defect(model); !problem.empty()) cannotWrite(format, problem);
    for (const auto& loop : model.loops)
      for (const Side& side : loop)
        if (side.rows.size() < 2)
          cannotWrite(format, "its sides are boundary curves without ribbons (a ribbon has two rows of control points or more)");
    return f.write(model, options);
  }
  throw af::Error("unknown format '" + std::string(format) + "' to write a patch in (expected gbs, mgbs or ngbs)");
}

}  // namespace patch
