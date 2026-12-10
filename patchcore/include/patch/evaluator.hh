// Evaluation of a patch model: the surface as a triangle mesh over its
// parametric domain, with the local parameters and blend functions as scalar
// fields.
#pragma once

#include "patch/model.hh"

#include <af/geom/mesh.hh>

#include <memory>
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

struct Settings {
  PatchType type = PatchType::CurvedDomainGBS;
  DomainType domain = DomainType::Regular;            ///< transfinite types and GB
  ParamType parameterization = ParamType::Barycentric;  ///< transfinite types and GB
  /// Mesh density.  Transfinite types and GB: subdivisions per side.
  /// CurvedDomainGBS: the domain mesh has the target edge length
  /// (mean arc length of the sides) / resolution, whatever the scale of the model.
  int resolution = 30;

  // CurvedDomainGBS only (the fields of libcdgbs::SurfGBS::InputParams of the same names).
  bool useHWidths = true;          ///< limit a side's distance parameter to a window of long or strongly turning neighbours
  bool baseRefinedMu = true;       ///< corner weights refined from the base patch (false: on the ribbon's own columns)
  bool displacement = false;       ///< Displacement GBS: base patch plus the displacements of the ribbons
  /// Treat sides of loop 0 that join smoothly as one side.  Only if all its
  /// sides are Bezier ribbons of one degree and one number of rows.  At such
  /// a joint the merged side has the control points of the earlier side, so
  /// rows >= 1 of the later side's column 0 have no effect.
  bool mergeSmoothCorners = true;
  /// > 0: also build libcdgbs's medial-axis template of this depth.
  int templateDepth = 0;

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

class FieldSource;  // internal: what an Evaluation computes its fields from

/// The result of Evaluator::evaluate().  The meshes, outline and template are
/// plain data and stay valid for good.  field() reads the state of the
/// Evaluator that made the result: ask for fields before evaluating again
/// with that Evaluator (a later Change::Interior update overwrites the
/// control points they are computed from).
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

  std::shared_ptr<const FieldSource> source;  ///< internal; set by the Evaluator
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
