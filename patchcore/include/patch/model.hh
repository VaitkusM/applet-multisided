// The patch model: one multi-sided surface patch described by the ribbons
// along its boundary loops, the file formats it is read from, and the editing
// of its control points.
//
// The model is plain data and independent of how the patch is evaluated; see
// evaluator.hh for that.  Nothing here depends on graphics or on the headers
// of the geometry libraries behind it.
#pragma once

#include <af/geom/types.hh>

#include <array>
#include <cstdint>
#include <map>
#include <optional>
#include <string_view>
#include <vector>

namespace patch {

/// The surface representations a model can be shown as.
enum class PatchType {
  SideBased,          ///< transfinite: Kato-type blend of the side ribbons
  GeneralizedCoons,   ///< transfinite: blend of corner interpolants
  Midpoint,           ///< transfinite: corner interpolants plus a central point
  GeneralizedBezier,  ///< control-point based: Generalized Bezier (GB) patch
  CurvedDomainGBS,    ///< Generalized B-spline patch over a curved domain (libcdgbs)
  /// The same ribbons and curved domain, with an interior control structure
  /// from the medial-axis template of the domain (libcdgbs):
  TemplateGBS,        ///< the template patch, which approximates the ribbons with the template's own exterior
  HybridGBS,          ///< the Hybrid GBS patch: the ribbons as in CurvedDomainGBS, the template's interior
};

/// The types evaluated over libcdgbs's curved domain, from ribbons with at
/// least two rows; they take every loop of the model.
constexpr bool overCurvedDomain(PatchType type) {
  return type == PatchType::CurvedDomainGBS || type == PatchType::TemplateGBS || type == PatchType::HybridGBS;
}
/// The types with the interior control points of a template.
constexpr bool hasTemplateNet(PatchType type) {
  return type == PatchType::TemplateGBS || type == PatchType::HybridGBS;
}

/// One boundary side: a B-spline ribbon.
///
/// rows[0] holds the control points of the boundary curve; rows[1], rows[2], ...
/// are the inner layers that carry the cross-derivative data (absent in a pure
/// curve loop).  All rows have the same number of control points ("columns").
/// The sides of a loop follow each other head to tail: the last point of
/// rows[0] is the first point of the next side's rows[0].
struct Side {
  int degree = 3;             ///< degree along the side
  /// Clamped side: columns + degree + 1 non-decreasing knots spanning [0, 1].
  /// Closed side: columns + 1 strictly increasing knots of one period; the
  /// basis function of column j is centred on knot j (libcdgbs's convention).
  std::vector<double> knots;
  std::vector<std::vector<af::Vec3>> rows;
  /// The side is a whole loop without corners, periodic along the side.  Only
  /// as the single side of a hole loop, and only for PatchType::CurvedDomainGBS.
  bool closed = false;
  /// CurvedDomainGBS: Bezier degree d of the blend across the ribbon, so that
  /// the cross-derivative on the boundary is d * (rows[1] - rows[0]);
  /// 0 = the library default, 2 * rows.size() - 1.
  int crossDegree = 0;
  /// Transfinite types: length factor of the automatic cross-tangent.
  double multiplier = 1.0;
  /// Transfinite types: direction of the cross-tangent at the middle of the
  /// side (any length; projected into the tangent plane); nullopt = automatic.
  std::optional<af::Vec3> handler;

  /// Number of control points per row.
  int columns() const { return rows.empty() ? 0 : int(rows.front().size()); }
};

/// What a Generalized Bezier patch has beyond its sides.  The control net
/// itself is stored in the sides of loop 0: control point (side i, column j,
/// layer k) is loops[0][i].rows[k][j], every side being a Bezier ribbon of
/// this degree with (degree + 1) / 2 rows.  Points near a corner belong to two
/// sides, (i, j, k) = (i - 1, degree - k, j) for j < rows, and are stored in
/// both; handles() and move() treat them as one.
struct BezierNet {
  int degree = 0;
  af::Vec3 center = af::Vec3::Zero();  ///< central control point
};

struct PatchModel {
  /// loops[0] is the outer boundary, its sides in order; further loops are
  /// holes (the types overCurvedDomain() only).
  std::vector<std::vector<Side>> loops;
  /// Present if the model is a Generalized Bezier control net (read from .gbp).
  std::optional<BezierNet> net;
  /// Midpoint patch: the point the patch passes through at the centre of its
  /// domain; nullopt = chosen automatically (see Evaluation::midpoint).
  std::optional<af::Vec3> midpoint;
  /// TemplateGBS, HybridGBS: the interior control points of the template that
  /// have been placed by hand (see Evaluation::templateNet and
  /// moveTemplatePoint() in evaluator.hh); the others are computed.  A point
  /// is named by its place in the control net, {side, row, column}: the
  /// template's vertices form a grid of rows and columns along every side of
  /// the evaluated patch (sides in the running order of Evaluation::outline,
  /// row 0 on the boundary), and this is the place with the smallest row,
  /// then side, then column that the vertex has.  The points belong to the
  /// template with the structure `templateStructure` and are left out of
  /// the evaluation of any other.
  std::map<std::array<int, 3>, af::Vec3> templatePoints;
  std::uint64_t templateStructure = 0;
};

// --- Files -------------------------------------------------------------------

/// True for the formats load() understands (names as returned by
/// af::formatOf(): the file extension in lower case, without the dot):
/// "lop", "gbp", "mgbs", "gbs", "cgb", "mlp".
bool isPatchFormat(std::string_view format);

/// Parses a patch file; `data` is the complete file contents.
///
///  - lop:  loop of B-spline curves (transfinite).  One row per side; knots are
///          normalized to [0, 1] and sides reversed where needed to make the
///          loop continuous, as transfinite does.
///  - gbp:  Generalized Bezier control net (transfinite, libcdgbs).
///  - mgbs: multi-loop B-spline ribbons, hole loops possibly closed (libcdgbs).
///  - gbs:  B-spline ribbons of one loop (libcdgbs); "Ribbon CP" rows are dropped.
///  - cgb:  Bezier ribbons of one loop (libcdgbs).
///  - mlp:  multi-loop Bezier ribbons with two rows (libcdgbs).
///
/// The control points are those of the file, and the result evaluates to the
/// same surface as the library the format belongs to.  Throws af::Error with a
/// message for the user if the format is unknown or the data is malformed.
PatchModel load(std::string_view data, std::string_view format);

/// The types `model` can be shown as, in the order of PatchType:
///  - SideBased, GeneralizedCoons, Midpoint: a single loop of 3 or more clamped
///    sides (only rows[0] is used; the ribbons are computed from the loop);
///  - GeneralizedBezier: a model with a `net` of consistent structure;
///  - CurvedDomainGBS, TemplateGBS, HybridGBS: every side has at least two
///    rows.  A curve loop does not qualify until generateRibbons() has been
///    called on it — there is no implicit ribbon generation.  (Whether the
///    domain has a template of the wanted depth is found out by evaluating.)
/// Empty for a model that is not valid at all.
std::vector<PatchType> availableTypes(const PatchModel& model);

/// Gives every side of a single-loop model the ribbon the transfinite types
/// use for it: rows[1..] are replaced by one row with
///     rows[1] = rows[0] + T / d,
/// where T are the control points, in the side's own B-spline basis, of the
/// interpolant at the Greville abscissae of transfinite's cross-derivative
/// function (which honours `multiplier` and `handler`), and d is the side's
/// cross-degree (crossDegree, or 3 if that is 0).  The CurvedDomainGBS patch
/// then has the cross-derivative T along the side with respect to its distance
/// parameter h.  Throws af::Error if the model is not a single loop of 3 or
/// more clamped sides.
void generateRibbons(PatchModel& model);

// --- Editing -----------------------------------------------------------------

/// A draggable control point.  Control points of neighbouring sides that
/// coincide (the corners, and the points of two ribbons that overlap near a
/// corner) are ONE handle: moving it moves all of them, so the loop stays
/// closed.  handles() names it after the one in the lowest row (then the
/// lowest side and column), so a handle is in row 0 exactly if it belongs to
/// a boundary curve; the other functions accept any of the points.
struct Handle {
  enum Kind {
    Control,   ///< loops[loop][side].rows[row][column]
    Center,    ///< BezierNet::center
    Midpoint,  ///< PatchModel::midpoint
  } kind = Control;
  int loop = 0, side = 0, row = 0, column = 0;  ///< Control only

  bool operator==(const Handle&) const = default;
};

/// The handles of `model` when shown as `type`:
///  - transfinite types: the boundary control points (row 0) of loop 0, and for
///    Midpoint the midpoint if PatchModel::midpoint is set;
///  - GeneralizedBezier: all control points of loop 0 and the centre;
///  - CurvedDomainGBS, TemplateGBS, HybridGBS: all control points of all
///    loops (the ribbons; the interior control points of a template are not
///    part of the model until they are moved, see Evaluation::templateNet).
/// Empty if `type` is not available for the model.
std::vector<Handle> handles(const PatchModel& model, PatchType type);

/// Where a handle is.  Throws af::Error if the model has no such point.
af::Vec3 position(const PatchModel& model, const Handle& handle);

/// What a change of the model invalidates in an evaluation of it.
enum class Change {
  Everything,  ///< anything, including the structure of the model
  Boundary,    ///< control points only, among them some of a boundary curve
  Interior,    ///< control points only, none of a boundary curve (rows >= 1,
               ///< centre, midpoint), or a side's multiplier / handler
};

/// Moves a handle, together with the control points coincident with it, to
/// `to` and returns what that changed.  Throws af::Error if the model has no
/// such point.
Change move(PatchModel& model, const Handle& handle, const af::Vec3& to);

/// The control structure of `model` when shown as `type`, as line segments
/// (two points each): the control polygons of the boundary curves for the
/// transfinite types, the control nets of the ribbons otherwise.
std::vector<af::Vec3> controlNet(const PatchModel& model, PatchType type);

// --- Display groups ----------------------------------------------------------
// What a viewer needs to colour the control structure the customary way.

/// The role of a control point in a net whose points are shared between the
/// sides (a Generalized Bezier net, a medial template), by its distances
/// from the sides counted in rows:
///  - Outer:    in the first two rows of exactly one side;
///  - Corner:   in the first two rows of two (or more) sides — the 2 x 2
///              blocks at the corners;
///  - Middle:   on the middle row of a net of even depth (the row that
///              belongs to no side more than to the opposite one);
///  - Interior: everything else.
/// The enumerators are ordered by display precedence: an edge between points
/// of different classes is drawn as the higher one (see edgeClass()).
enum class NetClass { Corner, Outer, Interior, Middle };

/// The class an edge between two control points is drawn as.
constexpr NetClass edgeClass(NetClass a, NetClass b) { return a > b ? a : b; }

/// How the control structure of a patch type is grouped for display.
enum class Grouping {
  Ribbon,  ///< by side: every side has its own, independent ribbon
  Class,   ///< by NetClass: the sides share control points (GeneralizedBezier)
};
constexpr Grouping grouping(PatchType type) {
  return type == PatchType::GeneralizedBezier ? Grouping::Class : Grouping::Ribbon;
}

/// The running number of a side over all loops: the sides of loop 0 are
/// 0, 1, ..., those of loop 1 follow, and so on.
int ribbonIndex(const PatchModel& model, int loop, int side);

/// The display group of a handle of `model` shown as `type`: its ribbonIndex()
/// under Grouping::Ribbon (of the side it is named after, see handles()), its
/// NetClass as an int under Grouping::Class.  The midpoint of a Midpoint patch
/// belongs to no side: -1.
int group(const PatchModel& model, PatchType type, const Handle& handle);

/// The display group of every segment of controlNet(model, type), in the
/// same order: the ribbonIndex() of its side, or the edgeClass() of its ends.
std::vector<int> controlNetGroups(const PatchModel& model, PatchType type);

/// For every segment of controlNet(model, type), in the same order: the
/// higher row of its two ends — 0 for an edge of a boundary control polygon,
/// >= 1 for an edge that involves an inner row of a ribbon / net (so hiding
/// the segments above row r hides the rows beyond r together with the edges
/// that lead to them).
std::vector<int> controlNetRows(const PatchModel& model, PatchType type);

/// The boundary curve of every side (all loops, in ribbonIndex() order) as a
/// polyline of `samples` points, uniform in the curve's parameter; a closed
/// side's polyline ends where it starts.  Throws af::Error for a malformed model.
std::vector<std::vector<af::Vec3>> boundaryCurves(const PatchModel& model, int samples);

}  // namespace patch
