// Evaluation of a patch model: the surface as a triangle mesh over its
// parametric domain, with the local parameters and blend functions as scalar
// fields.
#pragma once

#include "patch/model.hh"

#include <af/geom/mesh.hh>

#include <array>
#include <memory>
#include <optional>
#include <string>

namespace patch {

/// Shape of the polygonal domain of the transfinite types and the GB patch.
enum class DomainType {
  Regular,   ///< regular n-gon
  Circular,  ///< vertices on a circle, arcs proportional to the side lengths
  Angular,   ///< side lengths and corner angles follow the boundary (circular if that is not convex)
};

/// How a domain point is mapped to the local parameters (s, d) of each side.
enum class ParamType {
  Bilinear,
  Barycentric,             ///< from Wachspress coordinates
  MeanValue,               ///< from mean value coordinates
  Interconnected,          ///< bilinear s; d blended from the s of the neighbouring sides
  Parallel,                ///< bilinear s; d is the distance from the side
  ConstrainedBarycentric,  ///< Wachspress s; d constrained to the s of the neighbouring sides
};

/// CurvedDomainGBS: how far the local parameters (s, h) of a side are
/// prescribed along its two neighbouring sides (libcdgbs's SurfGBS::h_widths).
/// Each side has a window on either neighbour that begins at the common
/// corner; its width is a fraction in (0, 1] of the neighbour's parameter
/// range.  Within the window h rises linearly in the neighbour's parameter
/// from 0 at the corner to 1 at the window's end, and s is constant (0 on the
/// previous side, 1 on the next); beyond it h is 1 and s is left free.  Long
/// or strongly curved neighbours are what narrower windows are for.
enum class HWidths {
  /// No windows (InputParams::use_h_widths = false): h and s are prescribed
  /// on the whole of both neighbours.  As width 1 everywhere, except that s
  /// is then also held at the far end of the previous side.
  Off,
  Automatic,  ///< widths from the shape of the neighbours (Settings::hWidthAngle, hWidthRatio)
  Manual,     ///< as Automatic, then set per side from Settings::hWidthValues
};

struct Settings {
  PatchType type = PatchType::CurvedDomainGBS;
  DomainType domain = DomainType::Regular;            ///< transfinite types and GB
  ParamType parameterization = ParamType::Barycentric;  ///< transfinite types and GB
  /// Mesh density.  Transfinite types and GB: subdivisions per side.
  /// CurvedDomainGBS: the domain mesh has the target edge length
  /// (mean arc length of the sides) / resolution, whatever the scale of the model.
  int resolution = 30;

  // CurvedDomainGBS only.
  HWidths hWidths = HWidths::Automatic;
  /// Automatic h-widths: a side's window on a neighbour ends at the first
  /// sample of the neighbour (in the domain, counted from the common corner)
  ///  - that is seen from the corner at this angle or more, in degrees, off
  ///    the direction in which the neighbour leaves the corner, or
  ///  - up to which the neighbour is this many times as long as the side
  ///    itself or longer,
  /// whichever comes first; a neighbour that reaches neither keeps the whole
  /// width 1.  So smaller values narrow the windows, larger ones widen them.
  /// The defaults are libcdgbs's.  The angle is clamped to [1, 180], the ratio
  /// to [0.1, 100]; not-a-number is an error.  Only the sides of loop 0 get
  /// automatic widths; those of the holes stay at 1.
  double hWidthAngle = 30.0;
  double hWidthRatio = 2.0;
  /// Manual h-widths: {towards the previous side, towards the next side} for
  /// every side of the EVALUATED patch, in the running order of
  /// Evaluation::outline (the sides of loop 0, then those of loop 1, ...);
  /// each is clamped to [0.01, 1], not-a-number is an error.  Sides without an
  /// entry (the vector is shorter) keep their automatic width; entries beyond
  /// the last side are ignored.  A closed side has no neighbours: its entry
  /// has no effect.
  std::vector<std::array<double, 2>> hWidthValues;
  // (The fields of libcdgbs::SurfGBS::InputParams of the same names.)
  bool baseRefinedMu = true;       ///< corner weights refined from the base patch (false: on the ribbon's own columns)
  bool displacement = false;       ///< Displacement GBS: base patch plus the displacements of the ribbons
  /// Treat sides of loop 0 that join smoothly as one side.  Only if all its
  /// sides are Bezier ribbons of one degree and one number of rows.  At such
  /// a joint the merged side has the control points of the earlier side, so
  /// rows >= 1 of the later side's column 0 have no effect.
  bool mergeSmoothCorners = true;
  /// > 0: also build libcdgbs's medial-axis template of this depth.
  int templateDepth = 0;
  /// With a template (templateDepth > 0): what to build along with it, to be
  /// shown under it for comparison.
  enum class TemplateOverlay {
    None,
    MedialAxis,     ///< the parametric medial axis the template is built on, as traced
    PreviousDepth,  ///< the template of depth templateDepth - 1
    Base,           ///< the template of depth 2, which the deeper ones refine
  };
  TemplateOverlay templateOverlay = TemplateOverlay::None;

  bool operator==(const Settings&) const = default;
};

/// The domain types valid for a patch type, the library's default first; empty
/// for CurvedDomainGBS, whose domain is computed from the ribbons.
std::vector<DomainType> domains(PatchType type);

/// The parameterizations valid for a patch type, the library's default first;
/// empty for CurvedDomainGBS.
std::vector<ParamType> parameterizations(PatchType type);

/// Settings to start with for a freshly loaded model: GeneralizedBezier if it
/// is a GB net, else CurvedDomainGBS if it has ribbons, else Midpoint, with
/// the type's default domain and parameterization.
Settings defaults(const PatchModel& model);

/// A scalar function on the patch.  `side` counts the sides of the evaluated
/// patch (Evaluation::sides), which are those of the model unless
/// Settings::mergeSmoothCorners merged some; `row` and `column` are used by
/// ControlBlend only.
struct FieldId {
  enum Kind {
    /// Parameter along the side: 0 at its start, 1 at its end.
    S,
    /// Distance parameter of the side: 0 on it, growing into the patch (the
    /// `d` of the transfinite parameterizations, the harmonic `h` of libcdgbs,
    /// in both cases as the blends use it).
    H,
    /// Weight of the side in the patch.  SideBased: of its ribbon;
    /// GeneralizedCoons, Midpoint: of the corner interpolant of sides `side`
    /// and `side + 1`; GeneralizedBezier, CurvedDomainGBS: sum of ControlBlend
    /// over the side's control points.
    SideBlend,
    /// Blend function of one control point.  GeneralizedBezier: of net point
    /// (side, column, row = layer), including what it gets as a point of the
    /// neighbouring side.  CurvedDomainGBS: of control point `row`, `column`
    /// of the MODEL's side `side` — the blend libcdgbs computes, before the
    /// patch divides by the sum of all blends.
    ControlBlend,
    /// 1 - the sum of all blends: the weight of the central control point
    /// (Midpoint, GeneralizedBezier), or what the normalization of the patch
    /// makes up for (CurvedDomainGBS).
    Deficiency,
  } kind = S;
  int loop = 0, side = 0, row = 0, column = 0;
};

/// What one side of the evaluated patch has at one point of the patch: its
/// local parameters and its weight, the values of FieldId::S, H and SideBlend
/// there.
struct SideValues {
  double s = 0, h = 0;
  double blend = 0;
  /// GeneralizedBezier and CurvedDomainGBS, whose `blend` is a sum of control
  /// point blends that carry the weights mu (which share the control points
  /// near a corner between the two sides meeting there): the same sum without
  /// those weights, i.e. of the plain products of the basis functions in s
  /// and h over the side's control points,
  ///     sum_j N_j(s) * sum_{k < layers} B_k(h),
  /// with s and h as the blends take them.  Nothing for the other types,
  /// whose blends are not built from such weights.
  std::optional<double> plain;
};

class Source;  // internal: what an Evaluation computes its fields and ribbon surfaces from

/// The result of Evaluator::evaluate().  The meshes, outline, h-widths and
/// template are plain data and stay valid for good.  field(), sideValues() and
/// ribbonSurfaces() read the state of the Evaluator that made the result: ask
/// for them before evaluating again with that Evaluator (a later update
/// overwrites the control points and ribbons they are computed from).
struct Evaluation {
  /// The patch.  Triangles are counter-clockwise in the domain; their normals
  /// are then on the side from which the boundary loop runs counter-clockwise.
  af::TriMesh surface;
  /// Domain position of every surface vertex (same indices, same triangles).
  std::vector<af::Vec2> domain;
  /// Domain boundary polyline of every side, from its start corner to its end
  /// corner: the sides of loop 0 in order, then those of loop 1, ...
  std::vector<std::vector<af::Vec2>> outline;
  /// Midpoint patch: the point of the patch at the centre of its domain,
  /// automatic or user-set (assign it to PatchModel::midpoint to edit it).
  std::optional<af::Vec3> midpoint;
  /// The medial-axis template (see Settings::templateDepth) in the domain
  /// and lifted to the patch: its edges as line segments (two points each)
  /// and its vertices, each with the class it is customarily coloured by.
  struct Template {
    std::vector<af::Vec2> domainSegments;
    std::vector<af::Vec3> surfaceSegments;
    std::vector<NetClass> segmentClasses;  ///< one per segment: edgeClass() of the edge's ends
    std::vector<af::Vec2> domainVertices;
    std::vector<af::Vec3> surfaceVertices;
    std::vector<NetClass> vertexClasses;   ///< one per vertex
  };
  std::optional<Template> medialTemplate;
  /// What Settings::templateOverlay asks for, if it exists.
  ///  - PreviousDepth, Base: that template, like `medialTemplate`.  A template
  ///    of depth 2 has no previous depth and is its own base: nothing then.
  ///  - MedialAxis: the parametric medial axis of the domain — where the two
  ///    smallest h of the sides are equal — as libcdgbs traces it, corner
  ///    spurs included, before it is simplified into the skeleton of the
  ///    template.  Segments only, all of class NetClass::Middle (the middle
  ///    row of a template follows the axis); no vertices.
  std::optional<Template> templateOverlay;
  /// CurvedDomainGBS: the h-widths in effect (see HWidths), {towards the
  /// previous side, towards the next side} per evaluated side in the order of
  /// `outline` ({1, 1} everywhere when they are off); empty for the other
  /// types.  On a neighbour that Settings::mergeSmoothCorners merged from n
  /// sides, libcdgbs moreover ends the window with the neighbour's first
  /// (last) part: there the window is the smaller of the width and 1 / n,
  /// which these values do not show.
  std::vector<std::array<double, 2>> hWidths;
  std::string warning;  ///< non-fatal notes of the libraries, for the user; usually empty
  double seconds = 0;   ///< wall time of this evaluation

  /// Number of boundary loops, and of sides in a loop, of the evaluated patch.
  int loops() const;
  int sides(int loop = 0) const;
  /// Whether fields of this kind exist for the evaluated patch type.
  bool has(FieldId::Kind kind) const;
  /// One value per surface vertex, computed on request.  Throws af::Error if
  /// the kind is not available or the indices are out of range.
  std::vector<double> field(const FieldId& id) const;
  /// The values of every side at one surface vertex, in the order of
  /// `outline` (the sides of loop 0, then those of loop 1, ...); they agree
  /// with field() of S, H and SideBlend at that vertex.  Throws af::Error if
  /// there is no such vertex.
  std::vector<SideValues> sideValues(std::size_t vertex) const;

  /// The ribbon of every side as a small mesh for display, one per side of
  /// the MODEL in patch::ribbonIndex() order (only loop 0 for the transfinite
  /// types): a strip from the boundary curve into the patch.
  ///  - CurvedDomainGBS: the B-spline surface of the side's rows (the ribbon
  ///    as libcdgbs is given it) for the cross parameter v in [0, length];
  ///    v = 1 reaches the last control row.
  ///  - SideBased, GeneralizedCoons, Midpoint: transfinite's ribbon of the
  ///    side, curve(s) + d * crossDerivative(s) — honouring the side's
  ///    multiplier and handler — for d in [0, length / 3], so that length 1
  ///    reaches where the first inner control row of an equivalent cubic
  ///    ribbon would be (rows[1] = rows[0] + T / 3, see generateRibbons()).
  ///  - GeneralizedBezier: none (the result is empty); its sides share their
  ///    control points, there are no separate ribbons.
  /// `length` is in (0, 1].  A strip has `along` x `across` vertices (2 to
  /// 10000 each), uniform in the side's parameter and in the cross parameter:
  /// vertex j * along + i is at step i along the side in row j, row 0 being
  /// the boundary curve.  The strip of a closed side closes on itself: its
  /// first and last columns coincide (they are not merged).  The triangles
  /// are oriented like the patch: counter-clockwise seen from the side the
  /// normals of `surface` point to.  Throws af::Error for arguments out of
  /// range.
  std::vector<af::TriMesh> ribbonSurfaces(double length, int along, int across) const;

  std::shared_ptr<const Source> source;  ///< internal; set by the Evaluator
};

/// Evaluates models, keeping the state of the libraries between calls so that
/// a control point dragged by the user costs as little as possible.
class Evaluator {
public:
  Evaluator();
  ~Evaluator();
  Evaluator(Evaluator&&) noexcept;
  Evaluator& operator=(Evaluator&&) noexcept;

  /// Evaluates `model` as `settings` say.  `change` tells what differs from
  /// the model of the previous successful call (it is ignored, and everything
  /// is recomputed, if the settings differ or the previous call failed):
  ///
  ///  - Everything, Boundary: the domain, the parameterization and the blends
  ///    are recomputed as far as they depend on the model.
  ///  - Interior: they are kept and only the surface points are recomputed.
  ///    The result equals a full evaluation for the transfinite types and GB.
  ///    For CurvedDomainGBS it is the patch over the PREVIOUS domain: libcdgbs
  ///    develops the domain from the ribbons' normals, so after moving rows[1]
  ///    a full evaluation gives a slightly different domain and mesh (not
  ///    after moving rows[2] and beyond).  Use Interior while dragging and
  ///    evaluate fully when the drag ends.
  ///
  /// Throws af::Error if the type is not available for the model, the
  /// settings are not valid for the type, or a library fails (invalid domain,
  /// meshing failure, ...).  The evaluator stays usable after a failure.
  std::shared_ptr<const Evaluation> evaluate(const PatchModel& model, const Settings& settings,
                                             Change change = Change::Everything);

private:
  struct State;
  std::unique_ptr<State> state_;
};

}  // namespace patch
