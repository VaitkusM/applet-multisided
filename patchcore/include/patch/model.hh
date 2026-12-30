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
  /// transfinite: blend of composite ribbons — each a side's interpolant
  /// completed with those of its two neighbours, Coons-fashion.
  CompositeRibbon,
  /// transfinite: the C0 Coons patch — Coons ribbons built from the boundary
  /// curves alone, blended by the barycentric distances.  It interpolates
  /// the curves and no cross-derivatives.
  C0Coons,
  /// transfinite: the elastic patch (M. Sabin) — at every point of the domain
  /// a least-squares plane through the nearest points of all sides, with
  /// their cross-derivatives, weighted by the inverse cube of the distance.
  Elastic,
  /// transfinite: the discrete harmonic surface over the mesh of the domain,
  /// with the boundary curves as its boundary.  No cross-derivatives.
  Harmonic,
  GeneralizedBezier,  ///< control-point based: Generalized Bezier (GB) patch
  /// transfinite's hybrid of the two: the weights of a GB net, with the first
  /// two rows of every side — its ribbon — replaced by the side interpolant
  /// of the transfinite ribbon along that side's boundary curve.  Of the net
  /// it uses the boundary curves (row 0), the control points from the third
  /// row on that have a weight (those between the diagonals of a side), and
  /// the central point; the others have no effect and are no handles.
  HybridGB,
  /// The S-patch (Loop and DeRose): a control net over the simplex, with the
  /// Bernstein polynomials of the barycentric coordinates of the domain
  /// polygon as blend functions (transfinite's SurfaceSPatch).  For models
  /// with PatchModel::spatch.
  SPatch,
  /// The biharmonic ribbon-based S-patch (Salvi): an S-patch three degrees
  /// above a Generalized Bezier net, with the boundary curves and the tangent
  /// planes of the first two rows of the net; the rest of its control points
  /// is placed by biharmonic masks (see biharmonicSPatch()).  For GB nets of
  /// degree 3 or more, over the regular domain.
  BiharmonicSPatch,
  CurvedDomainGBS,    ///< Generalized B-spline patch over a curved domain (libcdgbs)
  /// The same ribbons and curved domain, with an interior control structure
  /// from the medial-axis template of the domain (libcdgbs):
  TemplateGBS,        ///< the template patch, which approximates the ribbons with the template's own exterior
  HybridGBS,          ///< the Hybrid GBS patch: the ribbons as in CurvedDomainGBS, the template's interior
  /// The biharmonic surface over the same curved domain (libcdgbs): the
  /// discrete solution of the biharmonic equation on the domain mesh that
  /// takes the boundary curves and the cross-derivatives of the ribbons —
  /// their first two rows — as boundary conditions.  It is not blended from
  /// control points: it has local parameters, but no blend functions.
  CurvedDomainBiharmonic,
};

/// The types evaluated over libcdgbs's curved domain, from ribbons with at
/// least two rows; they take every loop of the model.
constexpr bool overCurvedDomain(PatchType type) {
  return type == PatchType::CurvedDomainGBS || type == PatchType::TemplateGBS || type == PatchType::HybridGBS ||
         type == PatchType::CurvedDomainBiharmonic;
}
/// The types defined by the boundary curves of loop 0 alone (with the
/// cross-tangents the transfinite library derives from them, where the type
/// has any): their control points are those of the curves.
constexpr bool fromBoundaryCurves(PatchType type) {
  return type == PatchType::SideBased || type == PatchType::GeneralizedCoons || type == PatchType::Midpoint ||
         type == PatchType::CompositeRibbon || type == PatchType::C0Coons || type == PatchType::Elastic ||
         type == PatchType::Harmonic;
}
/// The types that use the cross-tangents the transfinite library computes
/// along the boundary curves — its ribbons, with Side::multiplier and
/// Side::handler.
constexpr bool hasCrossTangents(PatchType type) {
  return type == PatchType::SideBased || type == PatchType::GeneralizedCoons || type == PatchType::Midpoint ||
         type == PatchType::CompositeRibbon || type == PatchType::Elastic || type == PatchType::HybridGB;
}
/// The types whose sides have ribbons that can be shown as surfaces
/// (Evaluation::ribbonSurfaces).
constexpr bool hasRibbonSurfaces(PatchType type) { return hasCrossTangents(type) || overCurvedDomain(type); }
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
  /// Closed side: columns + 1 non-decreasing knots of one period (a knot at
  /// most `degree` times, the last one greater than the one before); the
  /// basis function of column j is centred on knot j (libcdgbs's convention).
  std::vector<double> knots;
  std::vector<std::vector<af::Vec3>> rows;
  /// The side is a whole loop without corners, periodic along the side.  Only
  /// as the single side of a hole loop, and so only for the types
  /// overCurvedDomain().
  bool closed = false;
  /// The types overCurvedDomain(): Bezier degree d of the blend across the
  /// ribbon, so that the cross-derivative on the boundary is
  /// d * (rows[1] - rows[0]); 0 = the library default, 2 * rows.size() - 1.
  /// (HybridGBS blends with the depth of its template as cross-degree, for
  /// which the library rescales the rows so that this derivative stays.)
  int crossDegree = 0;
  /// The types hasCrossTangents(): length factor of the automatic cross-tangent.
  double multiplier = 1.0;
  /// The types hasCrossTangents(): direction of the cross-tangent at the middle of the
  /// side (any length; projected into the tangent plane); nullopt = automatic.
  std::optional<af::Vec3> handler;

  /// The types overCurvedDomain(): the number of Bezier ribbons that were
  /// merged into this side at smooth corners (mergeSmoothCorners()), each a
  /// 1 / segments part of its parameter; 1: none.  libcdgbs samples such a
  /// side part by part and ends the windows of its neighbours' parameters
  /// with its first and last part, as it does for the sides it merges itself.
  int segments = 1;

  /// Number of control points per row.
  int columns() const { return rows.empty() ? 0 : int(rows.front().size()); }
  bool operator==(const Side&) const = default;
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
  bool operator==(const BezierNet&) const = default;
};

/// The control net of an S-patch with n sides and depth (degree) d: one
/// control point for every index (i_0, ..., i_{n-1}) of non-negative whole
/// numbers that sum to d.
///
/// Entry k of an index belongs to the corner where side k ends and side k + 1
/// begins — vertex k of the domain polygon, whose barycentric coordinate is
/// raised to that power.  The control point at d * e_k is that corner, and
/// the points whose index has entries at k - 1 and k only are the Bezier
/// points of side k: column j of its boundary curve has (d - j) at k - 1 and
/// j at k.  These are also stored in the sides, loops[0][k].rows[0], like
/// the boundary of any model; move() keeps the two in step.
struct SPatchNet {
  int depth = 0;
  std::vector<std::vector<int>> indices;  ///< of the points, in any order; each once
  std::vector<af::Vec3> points;
  bool operator==(const SPatchNet&) const = default;
};

/// The scalar functions alpha and beta of a side with a constrained ribbon
/// (see PatchModel::constraints): two B-splines of one degree over the same
/// knots, on [0, 1] (libcdgbs's RibbonScalars).
struct Scalars {
  int degree = 3;
  /// Clamped over [0, 1].  For a closed side the wrapped periodic form:
  /// knots[degree] = 0, knots[alpha.size()] = 1, and the first `degree`
  /// coefficients are repeated at the end.
  std::vector<double> knots;
  /// knots.size() - degree - 1 coefficients each.
  std::vector<double> alpha, beta;
  bool periodic = false;  ///< of a closed side

  /// No functions given: stands for alpha = 1, beta = 0.
  bool empty() const { return alpha.empty(); }
  bool operator==(const Scalars&) const = default;
};

struct PatchModel {
  /// loops[0] is the outer boundary, its sides in order; further loops are
  /// holes (the types overCurvedDomain() only).
  std::vector<std::vector<Side>> loops;
  /// Present if the model is a Generalized Bezier control net (read from .gbp).
  std::optional<BezierNet> net;
  /// Present if the model is an S-patch (read from .sp): its control net.
  /// The sides of loop 0 are then its boundary curves, Bezier curves of
  /// degree SPatchNet::depth with one row.
  std::optional<SPatchNet> spatch;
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
  /// The types overCurvedDomain(): constrained ribbons, after Salvi, Vaitkus
  /// and Varady, "Constrained modeling of multi-sided patches" (2023), as
  /// libcdgbs implements them.  A ribbon with two rows is read as a
  /// DIRECTION BLEND: with d its cross-degree, its cross-derivative
  /// D(s) = d (rows[1] - rows[0]) only fixes the tangent plane along the
  /// side, together with the derivative R_s(s) of the boundary curve.  The
  /// ribbon that is blended has the cross-derivative
  ///     R_h(s) = alpha(s) D(s) + beta(s) R_s(s),
  /// alpha scaling and beta shearing it within that plane; alpha = 1,
  /// beta = 0 is the ribbon as given, and alpha should stay positive.
  ///
  /// One entry per side of the MODEL, in ribbonIndex() order (empty Scalars:
  /// alpha = 1, beta = 0; fewer entries than sides: the rest likewise), or
  /// empty: no side is constrained.  The sides of an evaluation are those
  /// of the model; where mergeSmoothCorners() merges sides of the model, it
  /// joins their functions into those of the merged side (they need one
  /// degree for that; an empty entry fits any).
  ///
  /// `constraintStructure` says which sides the entries were made for: it
  /// must be sideStructure(model) (load() and the editing functions set
  /// it).  Constraints of another structure — of a model whose sides have
  /// changed since — are left out of an evaluation, with a note.  The
  /// control points of the model stay those of the direction blends; see
  /// Evaluation::constraints for what the sides are blended with.
  std::vector<Scalars> constraints;
  std::uint64_t constraintStructure = 0;

  /// The same model, number for number.
  bool operator==(const PatchModel&) const = default;
};

/// A number that stands for the sides of `model` as they are, each by itself
/// (see PatchModel::constraintStructure).
std::uint64_t sideStructure(const PatchModel& model);

// --- Files -------------------------------------------------------------------

/// True for the formats load() understands (names as returned by
/// af::formatOf(): the file extension in lower case, without the dot):
/// "lop", "gbp", "sp", "mgbs", "gbs", "ngbs", "cgb", "mlp".
bool isPatchFormat(std::string_view format);

/// Parses a patch file; `data` is the complete file contents.
///
///  - lop:  loop of B-spline curves (transfinite).  One row per side; knots are
///          normalized to [0, 1] and sides reversed where needed to make the
///          loop continuous, as transfinite does.
///  - gbp:  Generalized Bezier control net (transfinite, libcdgbs).
///  - sp:   S-patch control net (transfinite): the number of sides and the
///          depth, then every control point as its index and its position.
///  - mgbs: multi-loop B-spline ribbons, hole loops possibly closed (libcdgbs).
///  - gbs:  B-spline ribbons of one loop (libcdgbs); "Ribbon CP" rows are dropped.
///  - ngbs: multi-loop B-spline ribbons, each with the scalar functions alpha
///          and beta of a constrained ribbon (libcdgbs); functions other than
///          alpha = 1, beta = 0 become PatchModel::constraints.  The settings
///          in the header, the "ribbon CPs", the control vectors and the
///          interior control points of the file are not used, as in libcdgbs.
///  - cgb:  Bezier ribbons of one loop (libcdgbs).
///  - mlp:  multi-loop Bezier ribbons with two rows (libcdgbs).
///
/// The control points are those of the file, and the result evaluates to the
/// same surface as the library the format belongs to.  Throws af::Error with a
/// message for the user if the format is unknown or the data is malformed.
PatchModel load(std::string_view data, std::string_view format);

/// True for the formats save() writes: "gbs", "mgbs", "ngbs".
bool isSaveFormat(std::string_view format);

/// What save() writes into an .ngbs file beside the model: the h-widths of
/// the patch (see HWidths in evaluator.hh).
struct SaveOptions {
  /// The "h-splits" of every side, in ribbonIndex() order: its own h-widths,
  /// {towards the previous side, towards the next side}, as fractions of
  /// the neighbour's parameter range (Evaluation::hWidths).  A side without
  /// an entry is written with 0 0, which stands for "automatic".
  std::vector<std::array<double, 2>> hWidths;
  /// The "auto h-split" line of the header: whether the widths are the
  /// automatic ones, and the angle (degrees) and ratio they are made with
  /// (Settings::hWidthAngle, hWidthRatio).
  bool automaticHWidths = true;
  double hWidthAngle = 30.0, hWidthRatio = 2.0;
};

/// The sides of `model` as a patch file of libcdgbs, the complete file
/// contents; load() reads it as the same sides, number for number (the
/// cross-degree of a side that has none, 0, is written as the one in effect,
/// 2 * rows - 1).  For models whose sides are ribbons, with two rows or more.
///
///  - mgbs: every loop; a closed side in its periodic form.
///  - gbs:  the one loop of a model without holes.  The central control point
///          is that of a Generalized Bezier net, else the mean of the
///          innermost rows; no row is marked as "Ribbon CPs".
///  - ngbs: every loop, each side with its scalar functions alpha and beta
///          (PatchModel::constraints, if they belong to the sides as they
///          are; alpha = 1, beta = 0 as cubic B-splines over the breakpoints
///          of the side where there are none).  The sides are the direction
///          blends as they are, so the file holds the constraints as what
///          they are: changes to given ribbons.  No closed sides.  The
///          h-splits of a side are its h-widths and the header has how they
///          are made (`options`; 0 0 and "automatic, 30, 2" without).  The
///          other settings of the header are those of libcdgbs's example;
///          "ribbon CPs", control vectors and interior control points are
///          not written (the control vectors of the viewer only show alpha
///          and beta).
///
/// gbs and mgbs have no scalar functions: PatchModel::constraints are NOT in
/// those files, which hold the sides as they are -- see blendedModel() in
/// evaluator.hh for the model whose sides are the constrained ribbons
/// themselves.  What belongs to other patch types (multiplier, handler,
/// midpoint, an S-patch net, template points) is not written either.
/// Throws af::Error with a message for the user if the format is unknown or
/// cannot hold the model.
std::string save(const PatchModel& model, std::string_view format, const SaveOptions& options = {});

/// The angle below which a corner counts as smooth, in degrees: the default
/// and the largest that mergeSmoothCorners() is meant for.
inline constexpr double kMergeAngleDefault = 5.0;
inline constexpr double kMaxMergeAngle = 45.0;

/// Merges the sides of every loop that join smoothly (libcdgbs's
/// merge_smooth_corners), in place: such sides become ONE side, a B-spline
/// ribbon, and a hole on which no corner is left ONE closed side
/// (Side::closed).  What follows the reading of a file works with the merged
/// model and knows nothing of the sides it was made from.  How they are
/// joined (`continuity`, see also below):
///
///  - 1, the default: C1 along the side.  The control column at the joint
///    is dropped and the joint is a knot of multiplicity degree - 1 (the seam
///    of a closed side likewise).  The side then passes midway between the
///    columns next to the joint: it is the sides as given only if they were
///    C1 there with equal parameter speeds, and otherwise near them — a kink
///    is smoothed away, and a joint of sides whose end tangents differ in
///    length moves by half the difference of the two control handles.
///  - 0: C0.  Every column is kept and the joint is a knot of full
///    multiplicity: the side is exactly the sides as given, kink and all,
///    and what is blended along it has a crease across the joint.
///  - 2: C2, from the C1 form.
///
/// Which sides, and what becomes of what they carry:
///
///  - Two sides join smoothly if their boundary curves turn by less than
///    `angleTolerance` degrees at the corner (0: nothing is merged).
///  - Only Bezier ribbons (single spans along the side) of one degree and one
///    number of rows are merged, in models whose sides all have two rows or
///    more; a model with a control net of its own (`net`, `spatch`) is left
///    as it is.
///  - A loop that keeps a corner keeps enough sides for its local parameters:
///    a hole three, the perimeter two (three if all its sides would merge).
///  - The cross-degree of a merged side is that of its first side, and the
///    rows of the others are rescaled to it.  Its scalar functions (see
///    PatchModel::constraints) are those of its sides joined; they are dropped
///    — with a line in `note` — if they cannot be joined, or belong to a
///    side that became closed.
///  - Template points placed by hand belong to the sides as they were and
///    are dropped.
///
/// Returns the number of sides the model has fewer now (0: nothing was
/// merged, and the model is untouched) — or, if only a single side was
/// closed, 1.
///
/// `continuity`: how the sides are joined, 0, 1 or 2 (libcdgbs's
/// `merge_continuity`; other values count as the nearer).  0: every control
/// point is kept.  1: the control points at the joint are dropped, and the
/// side is C1 along its length.  2: as 1, and the two columns next to the
/// joint become one (the joint knot removed once more, the new column the
/// mean of what the removal gives from either side), so that the side is
/// C2; sides of degree 2 along their length are joined as with 1.
int mergeSmoothCorners(PatchModel& model, std::string* note = nullptr, double angleTolerance = kMergeAngleDefault,
                       int continuity = 1);

/// What compatibleCorners() found and did: over all corners of the model
/// (where two sides of a loop meet at an angle).
struct CornerReport {
  int corners = 0;  ///< corners looked at
  int changed = 0;  ///< of them, where control points were moved
  /// Before the change, at worst and relative to the sizes of what is
  /// compared (0: they agree): how far the cross-derivative of a side is from
  /// the derivative of its neighbour's boundary curve over that curve's end
  /// knot span — for cubic sides, how far the end of the second row is from
  /// the neighbour's control point next to the corner —; and how far the
  /// twists of the two sides are from each other, each at the rate of its
  /// ribbon.
  double derivativeGap = 0.0, twistGap = 0.0;
  /// The smallest and the largest rate of a ribbon at a corner: the length of
  /// its cross-derivative there over that of the neighbouring curve's
  /// derivative (1 where the ribbon reaches as far as the neighbour's control
  /// point next to the corner, for equal degrees).
  double rateMin = 0.0, rateMax = 0.0;
  /// The farthest a control point was moved.
  double moved = 0.0;
};

/// Makes the ribbons that meet at a corner agree there
/// (libcdgbs::makeCornersCompatible) — gives them the control points of one
/// control net —, by changing control points of their second rows; the
/// boundary curves stay.
///  - `derivatives`: the end point of the second row of each of the two
///    sides is put on the control point next to the corner of the other's
///    boundary curve (for equal degrees; in proportion otherwise): the
///    cross-derivative of each is the derivative of the other's curve over
///    its end knot span.  This changes how far the ribbons reach.
///  - `twists`: the twist points — next to those ends in the second rows —
///    move so that the mixed derivatives become the same vector, the mean of
///    the two, each ribbon giving way by half; with compatible derivatives
///    and equal degrees they become one point.  (Where the derivatives are
///    left, each twist is taken at the rate of its ribbon.)
/// With neither nothing is changed and the gaps are reported.  For the sides
/// with at least two rows, in loops that have corners; joints where the
/// boundary turns by less than 5 degrees are not corners; twists need four
/// control points along both sides.  Like mergeSmoothCorners() it is meant
/// for a model as it comes from a file, after the merging: the sides are
/// changed, and what refers to their control points as given (template
/// points placed by hand) is not adjusted.
CornerReport compatibleCorners(PatchModel& model, bool twists, bool derivatives);

/// The types `model` can be shown as, in the order of PatchType:
///  - the types fromBoundaryCurves(): a single loop of 3 or more clamped
///    sides (only rows[0] is used; the ribbons are computed from the loop);
///  - GeneralizedBezier, HybridGB: a model with a `net` of consistent structure;
///  - SPatch: a model with an S-patch net (`spatch`);
///  - BiharmonicSPatch: a GB net of degree 3 or more;
///  - CurvedDomainGBS, TemplateGBS, HybridGBS, CurvedDomainBiharmonic: every side has at least two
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
/// cross-degree (crossDegree, or 3 if that is 0).  A patch over the curved domain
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
    Net,       ///< SPatchNet::points[column]
  } kind = Control;
  int loop = 0, side = 0, row = 0, column = 0;  ///< Control (all four), Net (column)

  bool operator==(const Handle&) const = default;
};

/// The handles of `model` when shown as `type`:
///  - the types fromBoundaryCurves(): the boundary control points (row 0) of
///    loop 0, and for Midpoint the midpoint if PatchModel::midpoint is set;
///  - GeneralizedBezier: all control points of loop 0 and the centre;
///  - HybridGB: of those, the ones the patch uses (see PatchType::HybridGB);
///  - SPatch: all control points of the S-patch net (Handle::Net);
///  - BiharmonicSPatch: the first two rows of the GB net, which are all it uses;
///  - the types overCurvedDomain(): all control points of all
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
               ///< centre, midpoint), a side's multiplier / handler, the
               ///< interior control points of a template (templatePoints) or
               ///< the constraints of the ribbons
};

/// Moves a handle, together with the control points coincident with it, to
/// `to` and returns what that changed.  Throws af::Error, changing nothing,
/// if the model has no such point or `to` is not a finite position.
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
  return type == PatchType::GeneralizedBezier || type == PatchType::HybridGB || type == PatchType::SPatch ||
                 type == PatchType::BiharmonicSPatch
             ? Grouping::Class
             : Grouping::Ribbon;
}

/// The running number of a side over all loops: the sides of loop 0 are
/// 0, 1, ..., those of loop 1 follow, and so on.
int ribbonIndex(const PatchModel& model, int loop, int side);

/// The display group of a handle of `model` shown as `type`: its ribbonIndex()
/// under Grouping::Ribbon (of the side it is named after, see handles()), its
/// NetClass as an int under Grouping::Class.  The midpoint of a Midpoint patch
/// belongs to no side: -1.
int group(const PatchModel& model, PatchType type, const Handle& handle);

/// The control net of the biharmonic ribbon-based S-patch of a GB net
/// (PatchType::BiharmonicSPatch; P. Salvi, "G1 hole filling with S-patches
/// made easy", arXiv:2002.11109): of depth degree + 3; its boundary curves
/// are those of the net, raised in degree, and the points beside them — the
/// boundary panels, affine images of the regular polygon — are such that
/// over the regular domain the S-patch has the tangent planes of the ribbons
/// of the net along its sides.  The other points satisfy the biharmonic
/// masks.  It depends on rows 0 and 1 of the net only, and linearly.
/// Throws af::Error if `model` is not a GB net of degree 3 or more, or if
/// the S-patch would have more than 5000 control points.
SPatchNet biharmonicSPatch(const PatchModel& model);

/// How far a handle is from the boundary, in rows of the control structure:
/// 0 for a point of a boundary curve.  The row of a control point of a side;
/// for a point of an S-patch net the smallest number of steps to a boundary
/// curve; 1 for the points that belong to no side (centre, midpoint).
int layer(const PatchModel& model, const Handle& handle);

/// The sides a handle belongs to, as their ribbonIndex(), ascending: the side
/// it is named after and, for a control point that sides share (a corner; a
/// handle stands for all the coincident points, see handles()), the others.
/// Empty for a handle that is not a control point of a side, or that the
/// model does not have.
std::vector<int> sidesOf(const PatchModel& model, const Handle& handle);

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
