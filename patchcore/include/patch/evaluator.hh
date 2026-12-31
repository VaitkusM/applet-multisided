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

/// The types overCurvedDomain(): how far the local parameters (s, h) of a side are
/// prescribed along its two neighbouring sides (libcdgbs's SurfGBS::h_widths).
/// Each side has a window on either neighbour that begins at the common
/// corner; its width is a fraction in (0, 1] of the neighbour's parameter
/// range.  Within the window h rises linearly in the neighbour's parameter
/// from 0 at the corner to 1 at the window's end, and s is constant (0 on the
/// previous side, 1 on the next); beyond it h is 1 and s is left free.  Long
/// or strongly curved neighbours are what narrower windows are for.
enum class HWidths {
  /// No windows (InputParams::use_h_widths = false): h and s are prescribed
  /// on the whole of both neighbours.  The same as width 1 everywhere (a
  /// window includes the sample at its edge).
  Off,
  Automatic,  ///< widths from the shape of the neighbours (Settings::hWidthAngle, hWidthRatio)
  Manual,     ///< as Automatic, then set per side from Settings::hWidthValues
  /// Widths from the knots (libcdgbs's `restrict_params`): the width of a
  /// side towards each of its two neighbours is the neighbour's knot span
  /// at the shared corner — its first span of non-zero length from there,
  /// as a fraction of its parameter range.  That is the ribbon at the
  /// corner of a side merged of several, the first or last span of any
  /// other B-spline side, and all of a Bezier side (width 1).  On the
  /// perimeter and on the holes with corners, for the harmonic and the
  /// implicit parameters alike.
  KnotSpans,
};

struct Settings {
  PatchType type = PatchType::CurvedDomainGBS;
  DomainType domain = DomainType::Regular;            ///< transfinite types and GB
  ParamType parameterization = ParamType::Barycentric;  ///< transfinite types and GB
  /// Mesh density.  Transfinite types and GB: subdivisions per side.
  /// The types overCurvedDomain(): the domain mesh has the target edge length
  /// (mean arc length of the ribbons of the file) / resolution, whatever the scale of the
  /// model (so merging sides does not change it).
  int resolution = 30;

  // The types overCurvedDomain().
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
  /// Deform the local parameters of the sides (libcdgbs's free-form
  /// deformation, InputParams::deform_value): on every side of an outer or
  /// hole loop with corners whose ribbon has more control points along it
  /// than its degree plus one, h becomes
  ///     h + 4 (deformValue - 1/2) s (1 - s) h (1 - h),
  /// so that it leaves the boundary slower (deformValue < 1/2) or faster
  /// (> 1/2) in the middle of the side and as before at its ends; 1/2
  /// changes nothing.  At 0, libcdgbs's own default, the cross-derivative
  /// of such a side is halved at its middle — which the blends of a GBS
  /// patch absorb, and which shapes a biharmonic surface directly; at the
  /// lowest value, -1/4, it is a quarter.  Off:
  /// the local parameters, harmonic or implicit, stay as they are (the library is given 1/2).
  /// deformValue is clamped to [kMinDeformValue, kMaxDeformValue] = [-1/4, 1]
  /// (h still increases across the side there); not-a-number is an error.
  static constexpr double kMinDeformValue = -0.25, kMaxDeformValue = 1.0;
  bool deformParameters = false;
  double deformValue = 0.0;
  /// A deformation value of its own for every side (with deformParameters):
  /// one per side of the EVALUATED patch, in the running order of
  /// Evaluation::outline, each clamped to [-1/4, 1], as deformValue is; not-a-number is an error.
  /// Here any side can be deformed, whatever its ribbon; 1/2
  /// leaves a side as it is.  Sides without an entry (the vector is shorter)
  /// are deformed as without this setting — by deformValue, if their ribbon
  /// has more control points than its degree plus one; entries beyond the
  /// last side are ignored.  A closed side (a hole without corners) is
  /// deformed in h alone, the same all around it: h + (value - 1/2) h (1 - h),
  /// what another side has in its middle.  Evaluation::deformValues has the
  /// values in effect.
  bool deformPerSide = false;
  std::vector<double> deformValues;
  // (The fields of libcdgbs::SurfGBS::InputParams of the same names.)
  bool baseRefinedMu = true;       ///< corner weights refined from the base patch (false: on the ribbon's own columns)
  bool displacement = false;       ///< Displacement GBS: base patch plus the displacements of the ribbons
  /// The shape of the domain of the types overCurvedDomain()
  /// (libcdgbs::SurfGBS::DomainType, `domain_type`).
  ///  - Curved: the boundary developed into the plane, the sides curved as
  ///    the boundary is.
  ///  - Polygonal: a polygon with one straight side per side of the
  ///    perimeter; the lengths of the sides and the corner angles follow the
  ///    boundary (as transfinite's angular domain, DomainType::Angular; but
  ///    it keeps the size of the boundary and need not be convex).
  ///  - Regular: a regular polygon with one side per side of the perimeter
  ///    and the perimeter's length.
  /// A polygon needs a perimeter of three sides or more and, for now, a
  /// patch without holes; Polygonal also that its polygon does not cross
  /// itself.  Otherwise the curved domain is used: Evaluation::domainShape
  /// tells, and Evaluation::domainShapeProblem why.  The h-widths, the mesh,
  /// the local parameters (harmonic or implicit), the simplified domain and
  /// the templates are those of the polygon.
  enum class DomainShape { Curved, Polygonal, Regular };
  DomainShape domainShape = DomainShape::Curved;
  /// The simplified domain of libcdgbs (SimpleDomain.hpp) in place of the
  /// curved one: every side of the perimeter becomes the straight line
  /// between its ends or, where it curves into the domain by enough, a
  /// parabolic arc; every hole becomes a circle, or an ellipse
  /// (simpleDomainMinEllipse).  The h-widths, the mesh, the
  /// local parameters and the templates are those of the simplified domain.
  /// If the simplified loops would cross or leave no area, the curved domain
  /// is kept: Evaluation::simpleDomain tells, and why.
  bool simpleDomain = false;
  /// Simplified domain: a side becomes a parabola if it curves into the
  /// domain by at least this fraction of its chord, else the straight line
  /// (libcdgbs::SimpleDomain::Options::min_bulge).  The measure is the
  /// distance of the middle control point of the fitted parabola from the
  /// chord, twice as far as the arc itself departs from it: a side as
  /// round as a half circle has about 1.  From 0 to 2.
  double simpleDomainMinBulge = 0.1;
  static constexpr double kMaxMinBulge = 2.0;
  /// Simplified domain: the same for a side that curves OUT of the domain,
  /// which becomes a reversed parabola -- one with the domain in its hollow
  /// (libcdgbs::SimpleDomain::Options::min_reverse_bulge).  Small: such a
  /// side is a straight line only if it is very nearly straight.  From 0 to
  /// 2.  (A reversed parabola whose distance, for the implicit parameters,
  /// would have a zone node in the domain is pulled towards its chord until
  /// it has none: Evaluation::SimpleDomain::repairs.)
  double simpleDomainMinReverseBulge = 0.01;
  /// Simplified domain: a hole becomes an ellipse instead of a circle if the
  /// major axis of the ellipse that fits its samples best differs from the
  /// diameter of its circle by more than this fraction
  /// (libcdgbs::SimpleDomain::Options::min_ellipse).  0: every hole that has
  /// such an ellipse.  From 0 to 10 (at 10 no hole does: one would have to
  /// be eleven times as long as its circle is wide).
  double simpleDomainMinEllipse = 0.05;
  static constexpr double kMaxMinEllipse = 10.0;
  /// Simplified domain: how the parabola of a side is fitted
  /// (libcdgbs::SimpleDomain::Options::Fit).  Parameter: by least squares
  /// with the samples of the side at parameters given in advance, which
  /// drags the parabola off a side that turns far (a U).  Distance: to the
  /// shape of the side, every sample at the parameter of its nearest point
  /// of the arc, again and again.  Which sides are parabolas is the same.
  enum class ParabolaFit { Parameter, Distance };
  ParabolaFit simpleDomainFit = ParabolaFit::Parameter;
  /// Simplified domain: the samples of a parabolic side at equal arc lengths
  /// along it instead of at uniform parameters (`arc_length_samples`):
  /// evenly spaced in the domain, as the samples of the boundary are in 3D.
  bool simpleDomainArcSamples = false;
  /// Simplified domain: its lines, parabolas, circles and ellipses as set by hand, in
  /// place of the fitted ones (libcdgbs::SimpleDomainGiven) -- in the
  /// coordinates of the domain, as Evaluation::simpleDomain reports the
  /// fitted ones, which is where an edit starts from.  It counts while the
  /// domain is simplified (simpleDomain, or implicit parameters) and stays
  /// as it is when the patch is edited: the developed domain is no longer
  /// looked at, but for the numbers of samples of the sides and the
  /// direction in which the loops run.  simpleDomainArcSamples still says
  /// where the samples of a parabola lie; simpleDomainMinBulge and
  /// simpleDomainFit have nothing left to decide.
  ///
  /// It must have the sides of the perimeter and the holes of the patch, in
  /// the order of Evaluation::outline, with every side ending exactly where
  /// the next begins; the middle control point of a parabola on the
  /// domain's side of its chord (a side that would curve away from the
  /// domain is a straight line, as in a fitted domain); radii above 0 (the
  /// other radius of a hole 0, for a circle, or more); and
  /// the curves must bound a valid domain (no crossings, the holes inside
  /// and apart).  Otherwise the evaluation fails and says why: the curved
  /// domain is not shown in its place.
  struct SimpleDomainShape {
    struct Side {
      bool parabola = false;  ///< false: the straight line from points[0] to points[2] (points[1] is not read)
      std::array<af::Vec2, 3> points{af::Vec2::Zero(), af::Vec2::Zero(), af::Vec2::Zero()};
      bool operator==(const Side& other) const { return parabola == other.parabola && points == other.points; }
    };
    struct Hole {
      af::Vec2 center = af::Vec2::Zero();
      /// Of a circle its radius; of an ellipse one of its semi-axes.
      double radius = 0.0;
      /// Above 0 (and not `radius`): an ellipse, this its other semi-axis,
      /// with the axis of `radius` at the angle `axisAngle` from the x axis
      /// of the domain, in radians.  0: a circle.
      double otherRadius = 0.0;
      double axisAngle = 0.0;
      bool operator==(const Hole& other) const {
        return center == other.center && radius == other.radius && otherRadius == other.otherRadius && axisAngle == other.axisAngle;
      }
    };
    std::vector<Side> sides;
    std::vector<Hole> holes;
    bool operator==(const SimpleDomainShape&) const = default;
  };
  std::optional<SimpleDomainShape> simpleDomainShape;

  // ---- How the domain of the types overCurvedDomain() is generated -------
  // (libcdgbs::SurfGBS::InputParams, of the names given.  The defaults are
  // the library's, but for the holes, which are fitted here and projected
  // there; a number that is not one is an error, and one outside its range
  // is clamped into it.)

  /// The samples of a side evenly by arc length (false: by the parameter of
  /// its curve); `arclength_sampling`.
  bool arcLengthSampling = true;
  /// The holes sampled evenly in the parameter of their curves, whatever
  /// arcLengthSampling is, with as many samples on every side of a hole;
  /// `uniform_hole_sampling`.  With the implicit local parameters the s of a
  /// hole is then the angle around it itself, a smooth function; without,
  /// that angle is mapped piecewise linearly between the samples, and the
  /// patch has a faint crease on the ray through each.
  bool uniformHoleSampling = false;
  /// Where the holes are in the domain (`global_inner_loop_scale`).
  /// Projected: as they project onto the patch of the perimeter.  Scaled:
  /// that, shrunk about their centroids to holeScale of their size.  Fitted:
  /// each placed by a shift and a scale that bring the distances in the
  /// domain between the hole and the other loops, and across the hole, near
  /// the ones measured in space (holeFit).  A patch without holes has no use
  /// for any of this.
  enum class HolePlacement { Projected, Scaled, Fitted };
  HolePlacement holePlacement = HolePlacement::Fitted;
  double holeScale = 0.7;  ///< Scaled: from kMinHoleScale to 1 (1: as projected)
  static constexpr double kMinHoleScale = 0.05;
  /// Fitted: the solve (`hole_fit`, libcdgbs::LoopFlattener::PlacementOptions).
  struct HoleFit {
    int iterations = 100;          ///< most steps, 0 to kMaxIterations (0: the hole as the fit starts, at half its size)
    double damping = 1e-3;         ///< the damping the solve starts with, kMinDamping to kMaxDamping
    double stepTolerance = 1e-9;   ///< done when a step is shorter; 0 to 1
    double costTolerance = 1e-13;  ///< done when a step lowers the cost by a smaller fraction; 0 to 1
    bool relative = true;          ///< residuals relative to the distances (false: absolute)
    bool rotate = false;           ///< the holes may turn as well
    int diameterStride = 5;        ///< distances across a hole from every n-th of its samples, 0 to kMaxStride (0: none)
    static constexpr int kMaxIterations = 10000, kMaxStride = 1000;
    static constexpr double kMinDamping = 1e-9, kMaxDamping = 1e6;
    bool operator==(const HoleFit&) const = default;
  };
  HoleFit holeFit;
  /// The mesh of the domain: the smallest angle of its triangles in degrees
  /// (`mesh_min_angle`; 0: no bound, at most kMaxMeshAngle), and their
  /// largest area as a multiple of the equilateral triangle whose edge is
  /// the edge length of the boundary (`mesh_area_factor`, kMinMeshArea to
  /// kMaxMeshArea: above 1 the interior is coarser than the boundary, below
  /// finer).  The samples of the boundary stay as they are, so the bounds
  /// hold inside the domain but not for every triangle at its boundary.
  double meshMinAngle = 25.0;
  double meshAreaFactor = 1.0;
  static constexpr double kMaxMeshAngle = 33.0, kMinMeshArea = 0.05, kMaxMeshArea = 20.0;
  /// The local parameters (s, h) of the types overCurvedDomain(): libcdgbs's
  /// harmonic ones, solved for on the mesh of the domain, or the implicit
  /// (side-based) ones, in closed form from the distances of a point to the
  /// lines, parabolas, circles and ellipses of the simplified domain.  Implicit
  /// parameters need the simplified domain, which is then used whatever
  /// simpleDomain says, a perimeter of three sides or more and holes without
  /// corners; where they cannot be had the harmonic ones are used instead
  /// and Evaluation::implicitParameters tells why.
  enum class LocalParameters { Harmonic, Implicit };
  LocalParameters localParameters = LocalParameters::Harmonic;
  /// Implicit parameters: how the distance from a parabolic side is measured
  /// (libcdgbs::SimpleDomain::Distance).  Holes have what
  /// implicitHoleDistance says; straight sides what implicitSmoothLines says.
  enum class ImplicitDistance { Euclidean, Algebraic, Radial };
  ImplicitDistance implicitDistance = ImplicitDistance::Radial;
  /// Implicit parameters: how the distance from a hole -- a circle or an
  /// ellipse -- is measured (libcdgbs::SimpleDomain::HoleDistance).
  /// Euclidean: from its nearest point.  Algebraic: its implicit equation,
  /// scaled to about 1 at unit distance.  AlgebraicGradient: that equation
  /// over the length of its gradient.  Radial: the "simple radial" distance,
  /// from the osculating circle of the ellipse where the hyperbola through
  /// the point that has its foci meets it -- in closed form, within a few
  /// percent of the Euclidean one.  For a circle the first and the last are
  /// the distance from the circle.
  enum class ImplicitHoleDistance { Euclidean, Algebraic, AlgebraicGradient, Radial };
  ImplicitHoleDistance implicitHoleDistance = ImplicitHoleDistance::Radial;
  /// Implicit parameters: what a hole counts for in h, with d its distance
  /// (libcdgbs::SimpleDomain::HoleWeight).  Partner: 1 / (d (d + r)), with
  /// r = implicitHolePartner times the (mean) radius of the hole, and h of
  /// the hole 1 - its share: the hole has a partner as a side has its
  /// neighbour, and its h starts linearly (the note's "M6").  Square: 1 / d^2, and h of the
  /// hole the square root of 1 - its share (the former form).
  enum class ImplicitHoleWeight { Partner, Square };
  ImplicitHoleWeight implicitHoleWeight = ImplicitHoleWeight::Partner;
  /// From 0 (1 / d^2 without the root) to 10.
  double implicitHolePartner = 1.0;
  static constexpr double kMaxHolePartner = 10.0;
  /// Implicit parameters: which sides the pullback (implicitPullback) takes
  /// as far (libcdgbs::SimpleDomain::FarSides).  Pullback: all but the side
  /// and its two neighbours.  M8: all but the side and the two sides on
  /// either side of it -- those more than two places away, as in the note's
  /// "M8"; none in a perimeter of five sides or fewer.  The two differ in
  /// this alone.
  enum class ImplicitFarSides { Pullback, M8 };
  ImplicitFarSides implicitFarSides = ImplicitFarSides::Pullback;
  /// Implicit parameters, the algebraic and the radial distance: what the
  /// distance from a REVERSED parabola (one that bulges out of the domain,
  /// see simpleDomainMinReverseBulge) is beyond an end of its arc
  /// (libcdgbs::SimpleDomain::ReversedCap).  Blend: blended into the
  /// distance from the end, as beyond the ends of the other sides.  Sinus:
  /// the caps of the note on such parabolas, which have about 0.54 of that
  /// distance on the tangent beyond the end.
  enum class ImplicitReversedCap { Blend, Sinus };
  /// Which distance a reversed parabola has (libcdgbs::SimpleDomain::
  /// ReversedDistance).  Capped: the one of the note, described here: the
  /// implicit equation of the arc over its gradient, with caps beyond the
  /// ends (implicitReversedCap, implicitReversedOverlap,
  /// implicitReversedSeam).  It follows the Euclidean distance from the arc
  /// and has its ridge in the hollow of the arc, where the s of the
  /// neighbouring sides can stall or turn back.  Straightened: the distance
  /// from a straight side in a picture in which the arc is straight; beyond
  /// implicitReversedReach times the length of the control polygon of the
  /// arc it is the distance from the chord.  No ridge, and none of the three
  /// options of the capped distance is read (nor is the domain repaired for
  /// zone nodes).  For arcs whose ends make up to about 45 degrees with their
  /// chord.
  enum class ImplicitReversedDistance { Capped, Straightened };
  ImplicitReversedDistance implicitReversedDistance = ImplicitReversedDistance::Capped;
  double implicitReversedReach = 0.75;
  static constexpr double kMinReversedReach = 0.05, kMaxReversedReach = 10.0;
  /// Straightened: how the arc goes on beyond its ends in the picture
  /// (libcdgbs::SimpleDomain::ReversedContinuation).  Tangent: into its
  /// tangent at the end; it bends the other way before it gets there, and
  /// the iso-lines of the distance on the outer side of the arc ripple.
  /// Faded: its curvature goes to 0 without changing its sign, and it ends
  /// up straight a few degrees off the tangent; no ripples.
  enum class ImplicitReversedContinuation { Tangent, Faded };
  ImplicitReversedContinuation implicitReversedContinuation = ImplicitReversedContinuation::Tangent;
  ImplicitReversedCap implicitReversedCap = ImplicitReversedCap::Blend;
  /// ... and where the caps of its two ends overlap, beyond the point where
  /// the normals at the two ends meet (libcdgbs::SimpleDomain::
  /// ReversedOverlap).  Normals: one blend of the two caps by the distances
  /// past the two normals.  Quarters: the rule of the note, by the quarters
  /// of the caps, which jumps along a normal beyond its crossing with the
  /// tangent of the other end -- a zone node; with it a reversed parabola
  /// that has a zone node in the domain is pulled towards its chord
  /// (Evaluation::SimpleDomain::repairs), whatever the local parameters are.
  enum class ImplicitReversedOverlap { Normals, Quarters };
  ImplicitReversedOverlap implicitReversedOverlap = ImplicitReversedOverlap::Normals;
  /// ... and how that distance is made of q, the implicit equation over the
  /// length of its gradient, and delta, how far the point is beyond the
  /// strip of the arc (libcdgbs::SimpleDomain::ReversedSeam).  The note has
  /// sqrt(q^2 + delta^2), whose second derivative jumps where delta sets in.
  /// Band: that, blended into q in a band of implicitSeamBand degrees next
  /// to the strip, which removes the jump and changes nothing beyond the
  /// band.  Power: (q^p + delta^p)^(1 / p) with p = implicitDeltaPower; 2 is
  /// the note's, a higher one removes the jump too, but makes the distance
  /// less sensitive everywhere, which can stall the s of neighbouring sides.
  enum class ImplicitReversedSeam { Band, Power };
  ImplicitReversedSeam implicitReversedSeam = ImplicitReversedSeam::Band;
  /// The angle of the band, in degrees, from 1 to 90.  Narrow: a wide band
  /// does what a power does (DoubleVB folds from about 30 degrees).
  double implicitSeamBand = 6.0;
  static constexpr double kMinSeamBand = 1.0, kMaxSeamBand = 90.0;
  /// The power: 2, 4, 6 or 8 (other values: the nearest of these, an odd one
  /// the even one above).
  int implicitDeltaPower = 4;
  static constexpr int kMinDeltaPower = 2, kMaxDeltaPower = 8;
  /// Implicit parameters: the distance from a straight side
  /// (libcdgbs::SimpleDomain::LineDistance).  true: Smooth, the distance
  /// from its line blended into the distance from its end beyond the end,
  /// twice continuously differentiable.  false: Segment, the Euclidean
  /// distance from the segment, with which the curvature of the patch jumps
  /// along the perpendiculars through the ends of the side.
  bool implicitSmoothLines = true;
  /// Implicit parameters, for sides with an h-width below 1: how much nearer
  /// the sides beyond the two neighbours are taken to be with the distance
  /// from the side, which makes its h reach 1 sooner
  /// (libcdgbs::SimpleDomain::ParameterOptions::pullback); 0: not at all.
  /// From 0 to 10.  This is not the drawback of the blend functions.
  double implicitPullback = 2.0;
  /// Implicit parameters: the h-widths taken up gradually
  /// (libcdgbs::SimpleDomain::ParameterOptions::cut_fade).  At a width of 1 a
  /// neighbour is whole; just below, it is cut, the piece cut off counts as a
  /// side of its own however short it is, and the pullback sets in in full:
  /// h jumps.  With a fade above 0 both come in smoothly over the widths
  /// from 1 down to 1 - implicitCutFade; widths below that are as without.
  /// From 0 (off, the default) to 1.
  double implicitCutFade = 0.0;
  /// Implicit parameters: in h, a corner of the perimeter counts by the angle
  /// under which the point sees the corner's two sides -- the angle between
  /// the gradients of their distances at the point
  /// (libcdgbs::SimpleDomain::ParameterOptions::angle_weighted_corners).  A
  /// side seen from beyond its end, or from across the domain, then has less
  /// of a share than one that faces the point.  h on the boundary, and s, are
  /// as without.  h has in effect one continuous derivative less (raise
  /// implicitLineOrder and implicitParabolaOrder by one to make up for it).
  /// Off by default.
  bool implicitCornerAngles = false;
  /// Implicit parameters: the smoothness orders of the three blends, 1 to
  /// kMaxBlendOrder (libcdgbs: `implicit_line_blend_order`,
  /// `implicit_parabola_blend_order`, `implicit_cut_fade_order`).  A blend of
  /// order k uses the step polynomial of degree 2k + 1 and is k times
  /// continuously differentiable where it starts and ends.  Of the end of a
  /// straight side with implicitSmoothLines; of the end of a parabola with
  /// the algebraic or the radial distance; of implicitCutFade.
  int implicitLineOrder = 2;
  int implicitParabolaOrder = 2;
  int implicitCutFadeOrder = 1;
  static constexpr int kMaxBlendOrder = 6;
  /// ImplicitS::Calibrated: how many times continuously differentiable the
  /// factor c is as a function of the confocal parameter, and with it s
  /// where the distances and the confocal parameter are as smooth: 2 to
  /// kMaxCalibrationOrder (libcdgbs: `implicit_calibration_order`).  It sets
  /// the degree of the natural spline through the samples of log c -- 3 for
  /// the order 2, 5 for 3 and 4, 7 for 5 and 6 -- and the order of the
  /// levelling of the confocal parameter beyond the ends of the side.
  int implicitCalibrationOrder = 2;
  static constexpr int kMaxCalibrationOrder = 6;
  /// Implicit parameters: what s of a side of the perimeter is
  /// (libcdgbs::SimpleDomain::SideParameter).  Blended: the distance from
  /// the previous side over the sum of those from the previous and the next
  /// one.  Foot: that, mixed with the parameter of the foot point — the
  /// point of the side's line or parabola that the distance is measured to
  /// —, so that on the side s is the parameter of the side's curve and its
  /// isolines leave the side at right angles, while on the two neighbours it
  /// stays the blended s, 0 and 1.  Confocal: as Foot, with another parameter
  /// along a parabolic side — that of the point where the side is met by the
  /// parabola through the point that shares its focus and axis and opens the
  /// other way.  Those cross the side at right angles as the normals do, but
  /// the parameter is one expression, with no root to choose; on the side and
  /// next to it it is the foot parameter.  ConfocalBezier (after the note
  /// "Konfokalis s koordinata", v2.8): the blended s, corrected only on the
  /// sides where it runs badly.  For every side the blended s is measured on
  /// the side itself against the side's parameter t (delta: the largest
  /// | s - t | at t = 1/16 ... 15/16; Evaluation::ImplicitParameters::
  /// sideDeviations); a side whose delta is above
  /// implicitDeviationThreshold gets
  ///     s = (1 - w) sA + w tau,   w = 2 sA (1 - sA),
  /// sA being the blended s and tau the confocal parameter, not clamped (of
  /// a straight side the projection on its line): 0 and 1 on the two
  /// neighbours exactly, the blended s near them, half way to the confocal
  /// parameter in the middle.  The other sides keep the blended s.
  /// implicitArcLength, implicitBlendPower and implicitFootSoftness are not
  /// used by it.  ConfocalShepard (the first form of the confocal s, section
  /// 4.2 of that note): that confocal parameter tau, as it is, 0 on the
  /// previous side and 1 on the next, interpolated by the distances from the
  /// three sides to the power -p (implicitShepardPower),
  ///     s = (tau d^-p + d next^-p) / (d previous^-p + d^-p + d next^-p):
  /// on the side itself s is the side's parameter exactly.  Which sides take
  /// the form is decided as for ConfocalBezier (those whose delta is above
  /// implicitDeviationThreshold; the others keep the blended s).  Where tau
  /// is beyond [0, 1] s is clamped to it.  With implicitArcLength
  /// tau is taken by arc length; implicitFootSoftness and implicitBlendPower
  /// are not used.  Calibrated: the blended s with one of its distances
  /// scaled by a factor c that is a function along the side,
  ///     s = c d previous / (c d previous + d next),  c = c(tau),
  /// tau the confocal parameter of the point and c(t) what makes the blended
  /// s equal to t at the point t of the side: the parameter of the side on
  /// the side, 0 and 1 on the neighbours (each reached with a slope),
  /// strictly between them elsewhere.  On the parabolas that bulge into the
  /// domain; straight sides and reversed parabolas keep the blended s
  /// (Evaluation::ImplicitParameters::sideCalibrations says which).  Twice
  /// continuously differentiable, or more: implicitCalibrationOrder.  None
  /// of the values below is used by it;
  /// implicitReparameterization applies as to any s.
  enum class ImplicitS { Blended, Foot, Confocal, ConfocalBezier, ConfocalShepard, Calibrated };
  ImplicitS implicitS = ImplicitS::Blended;
  /// Implicit parameters: the s of every side of the perimeter, whatever
  /// implicitS is, re-parameterized through a function of one variable
  /// (libcdgbs::SimpleDomain::ParameterOptions::reparameterization): s
  /// becomes g(s), g a cubic spline per side fitted so that ON the side
  /// itself s is the parameter chosen -- that of the side's own curve
  /// (Parabola), its arc length (ArcLength), or the parameter of the
  /// boundary curve of the ribbon there (Ribbon, what the harmonic s has on
  /// the side).  On the two neighbours s stays 0 and 1; inside, the lines of
  /// constant s are the same lines with other values.  A side whose s does
  /// not rise all along it, or whose fit is not close (within 0.02), has no
  /// such function and keeps its s:
  /// Evaluation::ImplicitParameters::sideSplines says which, and how close
  /// the fits are.  None by default.
  enum class ImplicitReparameterization { None, Parabola, ArcLength, Ribbon };
  ImplicitReparameterization implicitReparameterization = ImplicitReparameterization::None;
  /// ImplicitS::ConfocalBezier and ConfocalShepard: the sides whose delta is above this take the
  /// confocal form (libcdgbs::SimpleDomain::ParameterOptions::
  /// deviation_threshold); 0.2 in the note.  From 0 (every side whose
  /// blended s deviates at all) to 1 (none: the blended s).
  double implicitDeviationThreshold = 0.2;
  /// Foot, Confocal and ConfocalShepard (its tau): the parameter along a parabolic side by arc length
  /// (libcdgbs::SimpleDomain::ParameterOptions::arc_length) — s then runs
  /// evenly along the side, where the parabola's own parameter is slow
  /// around its apex and fast along its legs.
  bool implicitArcLength = false;
  /// Foot and Confocal: the exponent k of the weight of the parameter along
  /// the side against the blended s, P^k / (P^k + d^(2k)) with P the product
  /// of the distances from the two neighbours and d the distance from the
  /// side (`blend_power`); 1 by default, kMinBlendPower to kMaxBlendPower.
  double implicitBlendPower = 1.0;
  static constexpr double kMinBlendPower = 0.25, kMaxBlendPower = 4.0;
  /// ImplicitS::ConfocalShepard: the exponent p of the distances in the
  /// weights d^-p (libcdgbs::SimpleDomain::ParameterOptions::shepard_power);
  /// 2 by default, kMinShepardPower to kMaxShepardPower.  Larger: the value
  /// of the nearest of the three sides holds farther and gives way more
  /// abruptly.  Above 1 the s-lines leave the side as the confocal
  /// parabolas do; with 1 the neighbours turn them.
  double implicitShepardPower = 2.0;
  static constexpr double kMinShepardPower = 0.5, kMaxShepardPower = 8.0;
  /// For ImplicitS::Foot and ImplicitS::Confocal: how softly the parameter along the side is kept within the
  /// side beyond the normals at its ends
  /// (libcdgbs::SimpleDomain::ParameterOptions::foot_softness); 0: clamped,
  /// which leaves a bend in s along those normals.  From 0 to
  /// kMaxFootSoftness.
  static constexpr double kMaxFootSoftness = 2.0;
  double implicitFootSoftness = 0.5;
  // TemplateGBS and HybridGBS (the fields of libcdgbs::TemplatePatchOptions).
  /// Depth of the template the patch is built on, 4 to 10; 4 is the lowest
  /// that has interior control points.  For HybridGBS the ribbons are loaded
  /// with this as their cross-degree (libcdgbs rescales their inner rows so
  /// that the cross-derivatives on the boundary stay).
  int patchDepth = 4;
  /// Bezier or B-spline template; Auto: Bezier if the domain has no holes
  /// and every ribbon is a single Bezier span (and no sides were merged),
  /// B-spline otherwise.
  enum class TemplateType { Auto, Bezier, BSpline };
  TemplateType templateType = TemplateType::Auto;
  /// How the interior control points that were not placed by hand are set:
  /// by smoothing the control net, by depth elevation from the ribbons
  /// (Bezier type only), or by smoothing followed by a fit to the GBS or to
  /// the biharmonic surface of the same ribbons.
  enum class TemplateInterior { Smoothing, Elevation, GuideGBS, GuideBiharmonic };
  TemplateInterior templateInterior = TemplateInterior::Smoothing;
  /// The smoothing (every choice above but Elevation; the fields of
  /// libcdgbs::TemplateInteriorOptions).  Its order: 1 harmonic, 2
  /// biharmonic, 3 triharmonic — the power of the Laplacian of the control
  /// net that vanishes at the interior control points.
  int templateSmoothingOrder = 3;
  /// The Laplacian has mean value weights, computed in a layout of the
  /// template's vertices in the domain; the control net takes after it (if
  /// the exterior control points are an affine image of the layout, so are
  /// the interior ones).  The layout:
  ///  - Maxima: every interior vertex at the maximum of its blending
  ///    function, the exterior ones at their places in the template;
  ///  - Vertices: all at their places in the template;
  ///  - DomainFit: the control net of the domain itself in the basis of the
  ///    template patch — rows 0 and 1 of every side fitted to the side of the
  ///    domain and to the derivative of the domain point with respect to the
  ///    side's h, as the exterior control points are fitted to the ribbons,
  ///    and the interior fitted so that the patch is the identity map of the
  ///    domain.  Ribbons that are an affine image of the domain then have
  ///    exterior control points that are the same image of the layout.
  ///  - Nodes: every vertex at the node of its basis function, found in the
  ///    domain by the (s, h) of its side: along the side the Greville abscissa
  ///    of its column, across h = 1 / depth for row 1 (h = row / depth for the
  ///    deeper rows of a Bezier-type template).  Regular, and in the domain.
  enum class TemplateWeights { Maxima, Vertices, DomainFit, Nodes };
  TemplateWeights templateWeights = TemplateWeights::Maxima;
  /// What sets the interior control points from the exterior ones in that
  /// layout:
  ///  - MeanValue: the Laplacian above, to the power templateSmoothingOrder;
  ///  - ThinPlate: the thin-plate spline of the layout through the exterior
  ///    control points, evaluated at the places of the interior ones.  Of the
  ///    second order (templateSmoothingOrder is not used); it has linear
  ///    precision in a layout that folds, where mean value weights fail.
  enum class TemplateOperator { MeanValue, ThinPlate };
  TemplateOperator templateOperator = TemplateOperator::MeanValue;
  /// GuideGBS, GuideBiharmonic: what goes with the deviation from the guide
  /// in the fit.  Off: the displacement of the interior control points from
  /// where the smoothing put them (libcdgbs's fit, with its weight).  On: the
  /// Laplacian of the control net (mean value weights in the layout above),
  /// with the weight templateGuideSmoothness (above 0; about 1 gives a net as
  /// regular as the smoothing's, less follows the guide more closely).
  bool templateGuideSmoothNet = false;
  double templateGuideSmoothness = 1.0;

  /// > 0: also give libcdgbs's medial-axis template for display, of this
  /// depth (2 or more) — unless templateOfPatch says otherwise.
  int templateDepth = 0;
  /// TemplateGBS and HybridGBS, with templateDepth > 0: give the template the
  /// patch is built on (of depth patchDepth), whatever the value there.  Off:
  /// the template of depth templateDepth, of the type of the patch's, as for
  /// the other types.
  bool templateOfPatch = true;
  /// With templateDepth > 0: give that template.  Off: only what
  /// templateOverlays asks for (the previous depth is then the one before
  /// the template that would be given).
  bool templateShown = true;
  /// With templateDepth > 0: what to build for comparison with the template
  /// — any of them, independently of each other and of templateShown.
  struct TemplateOverlays {
    bool medialAxis = false;     ///< the parametric medial axis the template is built on, as traced
    bool previousDepth = false;  ///< the template of the depth before the one given
    bool base = false;           ///< the template of depth 2, which the deeper ones refine
    bool atMaxima = false;       ///< the template with its interior vertices at the maxima of their blending functions
    bool atDomainFit = false;    ///< the template with its vertices where the control net of the domain has them
    bool atNodes = false;        ///< the template with its vertices at the nodes of their basis functions
    bool operator==(const TemplateOverlays&) const = default;
  };
  TemplateOverlays templateOverlays;

  // Constrained ribbons (PatchModel::constraints; the fields of
  // libcdgbs::ConstrainedRibbonOptions).
  /// The form of the ribbon with the cross-derivative alpha D + beta R_s:
  ///  - ExactG1: the product itself.  With scalars of degree a on a ribbon of
  ///    degree p it has degree p + a (6 for cubics) and knots of raised
  ///    multiplicity; the boundary curve is degree-elevated, not changed.
  ///  - ApproxNG1: degree, knots and boundary row of the given ribbon are
  ///    kept and the second row is the least-squares approximation of the
  ///    exact one.  The tangent plane then deviates by a small angle, which
  ///    is measured and compared with ng1Tolerance
  ///    (Evaluation::Constraint::maxAngle, withinTolerance; a side that
  ///    misses the tolerance is noted in Evaluation::warning).  On request
  ///    the knots are refined to meet it: while the angle exceeds the
  ///    tolerance, every knot span is halved and the fit repeated, at most
  ///    ng1Refinements times.
  enum class ConstraintForm { ExactG1, ApproxNG1 };
  ConstraintForm constraintForm = ConstraintForm::ExactG1;
  double ng1Tolerance = 0.1;  ///< degrees, in (0, 90]
  /// ApproxNG1: the second row keeps the end derivatives of the exact one as
  /// well as its end points — the twists at the corners of the patch.  This
  /// takes freedom from the fit (the tangent plane may deviate more near
  /// the ends), so the knots should be allowed to refine (ng1Refinements);
  /// where the tolerance is still missed and the fit without the end
  /// derivatives is better, that fit is used
  /// (Evaluation::Constraint::endDerivativesKept).
  bool ng1KeepEndDerivatives = false;
  int ng1Refinements = 0;     ///< 0 to 6; 0, the library's default, keeps the knots of the given ribbon

  bool operator==(const Settings&) const = default;
};

/// The domain types valid for a patch type, the library's default first; empty
/// for the types overCurvedDomain(), whose domain is computed from the ribbons.
std::vector<DomainType> domains(PatchType type);

/// The smallest depth at which the Hybrid GBS patch of `model` gives its
/// interior control points no negative weight: the ribbons enter with all
/// their rows at the depth as cross-degree, and r rows need a cross-degree of
/// 2 r - 1 for their blends to stay below 1 together (two rows: any depth
/// from 4; three rows: 5).  At least 4, the smallest depth there is.
int hybridDepth(const PatchModel& model);

/// The parameterizations valid for a patch type, the library's default first;
/// empty for the types overCurvedDomain().
std::vector<ParamType> parameterizations(PatchType type);

/// Settings to start with for a freshly loaded model: SPatch if it is an
/// S-patch net, GeneralizedBezier if it
/// is a GB net, else CurvedDomainGBS if it has ribbons, else Midpoint, with
/// the type's default domain and parameterization.
Settings defaults(const PatchModel& model);

/// A scalar function on the patch.  `side` counts the sides of the evaluated
/// patch (Evaluation::sides), which are those of the model (smooth corners
/// are merged in the model, when a file is read: patch::mergeSmoothCorners);
/// `row` and `column` are used by ControlBlend only.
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
    /// and `side + 1`; GeneralizedBezier, CurvedDomainGBS, HybridGBS: sum of
    /// ControlBlend over the side's control points; TemplateGBS: sum of the
    /// blending functions of the exterior control points the template has
    /// along the side.
    SideBlend,
    /// Blend function of one control point.  GeneralizedBezier: of net point
    /// (side, column, row = layer), including what it gets as a point of the
    /// neighbouring side.  HybridGB: the same for the points that have a
    /// weight of their own (field() throws for the others).  SPatch: of
    /// control point `column` of SPatchNet::points — the Bernstein polynomial
    /// of its index in the barycentric coordinates.  BiharmonicSPatch: of
    /// point (side, column, row) of the GB net — how far the patch moves with
    /// it (the S-patch net depends linearly on the net); field() throws for
    /// the points the patch does not use.  CurvedDomainGBS, HybridGBS: of control point `row`,
    /// `column` of the MODEL's side `side` — the blend libcdgbs computes,
    /// before the CurvedDomainGBS patch divides by the sum of all blends.
    /// Not available with Settings::displacement, nor for TemplateGBS (which
    /// does not blend the model's control points); for a side with a
    /// constrained ribbon (Evaluation::constraints) field() throws: the patch
    /// is blended from that ribbon, not from the model's points.
    ControlBlend,
    /// 1 - the sum of all blends: the weight of the central control point
    /// (Midpoint, GeneralizedBezier), what the normalization of the patch
    /// makes up for (CurvedDomainGBS), or the weight that the interior
    /// control points of the template have together (TemplateGBS, HybridGBS).
    Deficiency,
    /// The three that follow exist only while the implicit local parameters
    /// are in effect (Evaluation::implicitParameters is there and applied).
    /// They are what s and h are formed from, before the deformation of the
    /// parameters, if there is one.
    ///
    /// The distance of the point from the side's curve in the simplified
    /// domain — its straight line or parabola, for a side of a hole the
    /// hole's circle or ellipse (one field for all the sides of the hole) —,
    /// measured as Settings::implicitDistance says, and from a hole as
    /// Settings::implicitHoleDistance does.  Zero on the curve.
    Distance,
    /// The distance from entry `column` of the side's view
    /// (Evaluation::implicitView): as Distance, but from a piece of a
    /// neighbouring side where an h-width of the side has cut it, and
    /// shortened by the pullback for the sides that it acts on
    /// (Settings::implicitFarSides).  These are
    /// the distances the side's h is formed from.
    ViewDistance,
    /// The weight of entry `column` of the side's view, as a share of the
    /// sum of the weights of all its entries: 1 / (distance of the entry
    /// before * distance of the entry) for a piece of the perimeter — the
    /// weight of the corner the piece starts at —, and for a hole
    /// 1 / (d (d + r)) or 1 / d^2 (Settings::implicitHoleWeight), with the
    /// distances of ViewDistance.  The side's h is
    /// 1 - (the weights of entries 0 and 1); for a hole
    /// 1 - the weight of the hole's own entry, and with the weight 1 / d^2
    /// the square root of that.
    ViewWeight,
  } kind = S;
  int loop = 0, side = 0, row = 0, column = 0;
};

/// What one side of the evaluated patch has at one point of the patch: its
/// local parameters and its weight, the values of FieldId::S, H and SideBlend
/// there.
struct SideValues {
  double s = 0, h = 0;
  double blend = 0;
  /// GeneralizedBezier and the types overCurvedDomain(), whose `blend` is a
  /// sum of control point blends that carry the weights mu (which share the control points
  /// near a corner between the two sides meeting there): the same sum without
  /// those weights, i.e. of the plain products of the basis functions in s
  /// and h over the side's control points,
  ///     sum_j N_j(s) * sum_{k < layers} B_k(h),
  /// with s and h as the blends take them.  Nothing for the other types,
  /// whose blends are not built from such weights.
  std::optional<double> plain;
  /// With implicit local parameters in effect: FieldId::Distance of the side.
  std::optional<double> distance;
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
  /// TemplateGBS, HybridGBS: the control net of the template the patch is
  /// built on, one point per vertex of the template.
  ///  - An INTERIOR vertex (two or more rows from every side) has one control
  ///    point, which can be placed by hand with moveTemplatePoint(); the ones
  ///    not placed are computed (Settings::templateInterior), following the
  ///    placed ones where that is by smoothing.
  ///  - The other vertices are exterior.  TemplateGBS: their control points
  ///    are fitted to the ribbons, one per side the vertex is exterior for;
  ///    `points` has their mean, for display.  HybridGBS: the exterior of the
  ///    patch is the ribbons themselves; the fitted points are still given,
  ///    but the patch does not use them.
  struct TemplateNet {
    std::vector<af::Vec3> points;
    std::vector<NetClass> classes;                ///< one per vertex
    std::vector<char> interior;                   ///< one per vertex: can be placed
    std::vector<char> placed;                     ///< one per vertex: was placed by hand (PatchModel::templatePoints)
    /// One per vertex: its place {side, row, column} in the grids of rows
    /// and columns the template has along the sides — the one with the
    /// smallest row, then side, then column (a vertex generally belongs to
    /// the grids of several sides).  It names the vertex in
    /// PatchModel::templatePoints, whatever the mesh of the domain.
    std::vector<std::array<int, 3>> places;
    std::vector<std::array<af::Index, 2>> edges;  ///< the edges of the template
    /// Tells templates of different structure apart (depth, type, and the
    /// numbers of rows and columns along every side): points placed in one
    /// are not used in another.
    std::uint64_t structure = 0;
  };
  std::optional<TemplateNet> templateNet;
  /// The control net the patch is evaluated from, where that is not the
  /// model's but made from it — BiharmonicSPatch: the S-patch net
  /// (biharmonicSPatch()).  For display; it cannot be edited.
  struct DerivedNet {
    int depth = 0;                                ///< of the S-patch
    std::vector<af::Vec3> points;
    /// One per point: Interior for the points placed by the biharmonic
    /// masks; Corner and Outer for those the boundary constraints fix (near
    /// two sides, near one).
    std::vector<NetClass> classes;
    std::vector<std::array<af::Index, 2>> edges;
  };
  std::optional<DerivedNet> derivedNet;
  /// The medial-axis template (see Settings::templateDepth, templateShown) in the domain
  /// and lifted to the patch: its edges as line segments (two points each)
  /// and its vertices, each with the class it is customarily coloured by.
  struct Template {
    int depth = 0;  ///< of the template; 0 for the medial axis, which has none
    std::vector<af::Vec2> domainSegments;
    std::vector<af::Vec3> surfaceSegments;
    std::vector<NetClass> segmentClasses;  ///< one per segment: edgeClass() of the edge's ends
    std::vector<af::Vec2> domainVertices;
    std::vector<af::Vec3> surfaceVertices;
    std::vector<NetClass> vertexClasses;   ///< one per vertex
  };
  std::optional<Template> medialTemplate;
  /// What Settings::templateOverlays asks for, each if it exists.
  ///  - previousDepth, base: that template, like `medialTemplate`.  A template
  ///    of depth 2 has no previous depth (nothing then) and is its own base;
  ///    for a template of depth 3 the two are the same template.
  ///  - medialAxis: the parametric medial axis of the domain — where the two
  ///    smallest h of the sides are equal — as libcdgbs traces it, corner
  ///    spurs included, before it is simplified into the skeleton of the
  ///    template.  Segments only, all of class NetClass::Middle (the middle
  ///    row of a template follows the axis); no vertices.
  ///  - atMaxima: the template (the one `medialTemplate` is or would be) with
  ///    every interior vertex — two or more rows from every side — moved to
  ///    the maximum of its blending function in a template patch, which is
  ///    where the smoothing of the interior control points takes it to be
  ///    with Settings::TemplateWeights::Maxima; the edges follow.  The same
  ///    vertices in the same order.  A template of depth 2 or 3 has no
  ///    interior vertex: it is given as it is.
  ///  - atDomainFit: the same template with all its vertices where the
  ///    layout Settings::TemplateWeights::DomainFit has them (they may lie
  ///    outside the domain: on the patch such a point is drawn where the
  ///    nearest triangle of the mesh, continued, takes it).  Needs a depth of
  ///    4 or more, as a template patch does.
  ///  - atNodes: the same template in the layout Settings::TemplateWeights::
  ///    Nodes.  A template of depth 2 or 3 has no blending functions: it is
  ///    given as it is.
  struct TemplateOverlays {
    std::optional<Template> medialAxis, previousDepth, base, atMaxima, atDomainFit, atNodes;
  };
  TemplateOverlays templateOverlays;
  /// The types overCurvedDomain(): the h-widths in effect (see HWidths), {towards the
  /// previous side, towards the next side} per evaluated side in the order of
  /// `outline` ({1, 1} everywhere when they are off); empty for the other
  /// types.  On a neighbour that was merged from n sides at smooth corners
  /// (patch::mergeSmoothCorners), libcdgbs moreover ends the window with the neighbour's first
  /// (last) part: there the window is the smaller of the width and 1 / n,
  /// which these values do not show.
  std::vector<std::array<double, 2>> hWidths;
  /// The types overCurvedDomain(): the deformation of the local parameters in
  /// effect (see Settings::deformParameters), one value per evaluated side in
  /// the order of `outline`; 1/2 for a side that is not deformed.  Empty for
  /// the other types.
  std::vector<double> deformValues;
  /// The types overCurvedDomain(): the shape of the domain of this
  /// evaluation (Settings::domainShape, or Curved where no polygon could be
  /// made: domainShapeProblem then says why, and Evaluation::warning has a
  /// note), and the corners of the polygon, one per side of the perimeter
  /// in the order of `outline` (corner k is where side k begins); empty for
  /// the curved domain.
  Settings::DomainShape domainShape = Settings::DomainShape::Curved;
  std::string domainShapeProblem;
  std::vector<af::Vec2> domainPolygon;
  /// With Settings::simpleDomain (the types overCurvedDomain()): whether the
  /// domain of this evaluation is the simplified one, and its curves.
  struct SimpleDomain {
    bool applied = false;  ///< false: the curved domain was kept
    std::string problem;   ///< why, if it was kept
    /// A side of the perimeter, in the order of `outline`: the Bezier
    /// control points of its parabola, or of its straight line (the two
    /// ends, with the point halfway between them in the middle).
    struct Side {
      bool parabola = false;
      std::array<af::Vec2, 3> points;
      bool reversed = false;  ///< a parabola that bulges out of the domain
    };
    std::vector<Side> sides;
    /// The reversed parabolas that were pulled towards their chords, fitted
    /// or given (libcdgbs::SimpleDomain::repairs): the middle of the arc of
    /// `side` went to C + lambda (M - C), C the middle of its chord; with
    /// lambda = 0 the side is the chord.  `sides` has them as repaired, and
    /// Evaluation::warning a note on each.
    struct Repair {
      std::size_t side = 0;
      double lambda = 1.0;
      /// Why: the arc passed behind the normal at one of its own ends
      /// (always repaired); a zone node of it was in the domain (repaired
      /// with ImplicitReversedOverlap::Quarters).
      bool behindNormal = false;
      bool zoneNode = false;
    };
    std::vector<Repair> repairs;
    /// A hole, in the order of the loops; `clockwise`: the way its side(s)
    /// run in the domain.  A circle, or with `ellipse` an ellipse of the
    /// semi-axes major >= minor, the major one at the angle axisAngle from
    /// the x axis of the domain (radians); `radius` is then its mean radius.
    /// For a circle major = minor = radius and axisAngle = 0.
    struct Circle {
      af::Vec2 center;
      double radius = 0;
      bool clockwise = false;
      bool ellipse = false;
      double major = 0, minor = 0, axisAngle = 0;
    };
    std::vector<Circle> holes;
  };
  std::optional<SimpleDomain> simpleDomain;  ///< nothing unless asked for (also by implicit parameters)
  /// With Settings::localParameters == Implicit (the types
  /// overCurvedDomain()): whether the parameters of this evaluation are the
  /// implicit ones, and why not if they are the harmonic ones.
  struct ImplicitParameters {
    bool applied = false;
    std::string problem;
    /// With Settings::ImplicitS::ConfocalBezier or ConfocalShepard, per side of the perimeter:
    /// how far its blended s is from the parameter of the side, on the side
    /// (delta, in [0, 1)).  Those above Settings::implicitDeviationThreshold
    /// have the confocal parameter mixed in.  Empty otherwise.
    std::vector<double> sideDeviations;
    /// With Settings::ImplicitS::Calibrated, per side of the perimeter:
    /// whether it takes the calibrated form (a parabola that bulges into the
    /// domain), and how far, at worst, its s is from the parameter of the
    /// side on the side (what the spline of the factor leaves).  Empty
    /// otherwise.
    struct SideCalibration {
      bool applied = false;
      double residual = 0.0;
    };
    std::vector<SideCalibration> sideCalibrations;
    /// With Settings::implicitReparameterization, per side of the perimeter:
    /// whether its s is re-parameterized (not if it does not rise all along
    /// the side, or if the fit is not close), and how far, at worst, the
    /// fit is from the parameter wanted at the samples of the side.
    /// Empty otherwise.
    struct SideSpline {
      bool applied = false;
      double residual = 0.0;
    };
    std::vector<SideSpline> sideSplines;
  };
  std::optional<ImplicitParameters> implicitParameters;  ///< nothing unless asked for

  /// A control vector of a constrained ribbon: the cross-derivative
  /// R_h = alpha D + beta R_s of the side at parameter `s`, drawn from the
  /// boundary point `base` and divided by the side's cross-degree, so that
  /// `tip` is on the second control row of the ribbon as the model has it
  /// (for alpha = 1, beta = 0: on the curve of rows[1]).
  struct ControlVector {
    double s = 0;
    af::Vec3 base = af::Vec3::Zero(), tip = af::Vec3::Zero();
    /// Unit normal of the tangent plane of the direction blend at `base`,
    /// D x R_s normalized: the plane the vector stays in (zero where the
    /// ribbon has no tangent plane).
    af::Vec3 normal = af::Vec3::Zero();
    /// The two directions that span that plane, as unit vectors: of D, the
    /// cross-derivative of the direction blend — moving the tip along it
    /// changes alpha only — and of R_s, the derivative of the boundary
    /// curve — along it, beta only.  (Zero where the respective vector is.)
    af::Vec3 direction = af::Vec3::Zero(), tangent = af::Vec3::Zero();
    double alpha = 1, beta = 0;  ///< the scalars at s
    /// How far the vector's coefficient is from the nearer end of an open
    /// side, counted in coefficients: 0 at a corner of the patch, where the
    /// vector is the cross-derivative of the corner, 1 next to it (which
    /// sets the twist there), ...; -1 on a closed side, which has no ends.
    /// The edits leave the vectors with fromEnd < pinnedEnds alone.
    int fromEnd = -1;
  };
  /// The types overCurvedDomain(): one side of the evaluated patch as a
  /// constrained ribbon (see PatchModel::constraints).
  struct Constraint {
    int loop = 0, side = 0;
    /// patch::ribbonIndex() of the first side of the model that the side
    /// consists of, and of all of them in order (several where smooth
    /// corners were merged).
    int ribbon = 0;
    std::vector<int> ribbons;
    /// Why the side cannot be constrained (its ribbon needs exactly two
    /// rows); empty if it can.  The rest is then as for an unconstrained side.
    std::string unavailable;
    /// The scalar functions in effect: those of the model, or alpha = 1,
    /// beta = 0 in the default basis — cubic over the breakpoints of the
    /// ribbon, i.e. Bezier functions for a Bezier ribbon, periodic for a
    /// closed side.  Empty if `unavailable`.
    Scalars scalars;
    bool given = false;        ///< the model has scalars for the side (else the default ones)
    bool constrained = false;  ///< they are other than alpha = 1, beta = 0
    std::array<double, 2> alphaRange{1, 1}, betaRange{0, 0};  ///< {min, max} over the side
    /// The cross-degree the control vectors are drawn with: the one of the
    /// model's side.
    int crossDegree = 3;
    /// One control vector per independent coefficient of the scalars, at its
    /// Greville abscissa — where that coefficient controls the functions
    /// most directly.  Empty if `unavailable`.
    std::vector<ControlVector> vectors;

    // What the side is blended with (libcdgbs::ConstrainedRibbonReport).
    bool built = true;   ///< false: the constrained ribbon could not be built, and the side has its given ribbon
    bool exact = true;   ///< the ribbon has the cross-derivative alpha D + beta R_s exactly
    /// ApproxNG1: the angle between the tangent planes of the ribbon and of
    /// the direction blend along the side, in degrees; how often the knots
    /// were refined; and whether Settings::ng1Tolerance was met.
    double maxAngle = 0, meanAngle = 0;
    int refinements = 0;
    bool withinTolerance = true;
    /// ApproxNG1 with Settings::ng1KeepEndDerivatives: the ribbon has the end
    /// derivatives of the exact second row (not if the fit without them was
    /// the better one, or the ribbon has too few control points).
    bool endDerivativesKept = false;
    int degree = 0, columns = 0;  ///< of the ribbon along the side
    /// The control net of that ribbon if it is another one than the given
    /// (the side is `constrained`, and `built`): its two rows, `columns`
    /// points each, the second to the scale of the model's side — the row
    /// that the tips of the control vectors lie on, as a curve.  Of a
    /// closed side the last `degree` columns repeat the first ones.  Empty
    /// for a side that is blended with its given ribbon.
    std::array<std::vector<af::Vec3>, 2> net;
    /// That ribbon as a side of a model (the same sides as `net`, empty with
    /// it): its degree and knots along the side -- of a closed side those of
    /// its period, with the distinct columns --, its two rows to the scale
    /// of the model's side, and that side's cross-degree.  A model with this
    /// side in place of its own, and no scalar functions for it, is blended
    /// with the same ribbon: see blendedModel().
    std::optional<Side> blended;
  };
  /// One per side, in the order of `outline`; empty for the other types.
  std::vector<Constraint> constraints;
  /// A number that stands for the sides of this patch as they consist of
  /// the model's: equal to sideStructure(model) exactly if no sides were
  /// merged.
  std::uint64_t constraintStructure = 0;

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
  /// With implicit local parameters in effect (has(FieldId::Distance)):
  /// FieldId::Distance or FieldId::ViewDistance at points of the plane of
  /// the domain, in the domain or out of it - the distances are functions of
  /// the whole plane, and how they go on beyond the domain tells much about
  /// them.  One value per point; NaN where the distance is not defined (the
  /// radial distance behind a parabola).  A point is not taken as one of the
  /// boundary, so next to it the values may differ from field()'s by
  /// rounding.  Throws af::Error as field() does, and for any other kind.
  std::vector<double> distanceAt(const FieldId& id, const std::vector<af::Vec2>& points) const;
  /// The sectors of the plane in which the distance from a curve of the
  /// simplified domain is formed in one way (libcdgbs's
  /// SimpleDomain::DistanceZone, which says more).
  enum class DistanceZone {
    Circle,       ///< a hole: one sector
    Beside,       ///< a straight side: between the perpendiculars through its ends
    BeyondStart,  ///< ... beyond its start
    BeyondEnd,    ///< ... beyond its end
    Arc,          ///< a parabola: where the distance is that of the arc as it is
    StartCap,     ///< a parabola that bulges into the domain, or a reversed one straightened: the cap of its start
    EndCap,       ///< ... of its end
    Behind,       ///< ... behind its chord
    StartInner,   ///< a reversed parabola: beyond its start, within a quarter turn of the normal
    StartOuter,   ///< ... beyond that, behind the tangent
    EndInner,     ///< ... the same at its end
    EndOuter,
    Overlap,      ///< ... beyond both ends
    Uncapped      ///< ... one that passes behind its own normal: no sectors
  };
  static constexpr int kDistanceZones = 14;
  /// The sector of each point for the distance from side `side` of loop
  /// `loop` (FieldId::Distance of that side; all sides of a hole have its
  /// circle or ellipse).  Throws af::Error if there is no such side or the implicit
  /// parameters are not in effect.
  std::vector<DistanceZone> distanceZones(int loop, int side, const std::vector<af::Vec2>& points) const;
  /// A line between two of those sectors (or, `within`, one along which the
  /// distance changes its form inside a sector: the lines along the axis of
  /// a reversed parabola through its ends -- straightened: the arc
  /// continued and the closed line at its reach, as polygons --, the line of
  /// a straight side beyond its ends with the smooth line distance).
  struct ZoneSeparator {
    enum class Kind { Ray, Line, Segment } kind = Kind::Ray;  ///< from `from` along `direction`; through it, both ways; to `to`
    af::Vec2 from = af::Vec2::Zero(), direction = af::Vec2::Zero(), to = af::Vec2::Zero();  ///< `direction` has unit length
    bool within = false;
  };
  /// Those of a side (none for a hole).  Throws as distanceZones().
  std::vector<ZoneSeparator> zoneSeparators(int loop, int side) const;
  /// With implicit local parameters in effect: the curves that the h of a
  /// side is formed from, in the order of the formula — for a side of the
  /// perimeter the side itself, then the other sides of the perimeter in
  /// its direction, the two neighbours in two pieces each where an h-width
  /// of the side is below 1 (the near piece is the one next to the side),
  /// then the holes; for a side of a hole the sides of the perimeter from
  /// side 0 on, uncut, then the holes.  FieldId::ViewDistance and ViewWeight
  /// give the distance and the weight of each.  Empty without implicit
  /// parameters; throws af::Error if there is no such side.
  struct ImplicitEntry {
    int loop = 0;  ///< 0: a side of the perimeter or a piece of one; k: hole k (loop k)
    int side = 0;  ///< of the perimeter; 0 for a hole
    double from = 0, to = 1;  ///< the piece, in the parameter of its side
  };
  std::vector<ImplicitEntry> implicitView(int loop, int side) const;

  /// The ribbon of every side as a small mesh for display, one per side of
  /// the MODEL in patch::ribbonIndex() order (only loop 0 for the transfinite
  /// types): a strip from the boundary curve into the patch.
  ///  - The types overCurvedDomain(): the B-spline surface of the side's rows (the ribbon
  ///    as libcdgbs is given it) for the cross parameter v in [0, length];
  ///    v = 1 reaches the last control row.  A side with a constrained
  ///    ribbon (Evaluation::constraints) shows that ribbon instead, the one
  ///    the patch is blended from, to the same scale.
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

/// Places interior control point `vertex` of the template net of
/// `evaluation`, an evaluation of `model`, at `to` (PatchModel::templatePoints).
/// Points placed in a template of another structure are forgotten.  Returns
/// what changed (Change::Interior).  Throws af::Error if the evaluation has no
/// such interior control point.
Change moveTemplatePoint(PatchModel& model, const Evaluation& evaluation, std::size_t vertex, const af::Vec3& to);

// --- Constrained ribbons -------------------------------------------------------
// Editing of PatchModel::constraints.  `evaluation` is an evaluation of
// `model`, `side` counts its sides in the order of Evaluation::outline.  Each
// function writes the scalars of the side it changed to the sides of the
// model that the side consists of (split, where they were merged), leaves the
// other sides as they are, and returns what changed —
// Change::Interior, after which an evaluation gives exactly what a full one
// does: the domain of the patch does not depend on the constraints — and
// throws af::Error, changing nothing, if the side does not exist or cannot be
// constrained (Evaluation::Constraint::unavailable) or the edit is not
// possible.  They need the evaluator of `evaluation` to be in the state in
// which it made it (see Evaluation).

/// How many coefficients of alpha and beta the edits below leave as they are
/// at each end of an open side (`pinnedEnds`, libcdgbs's "pinned ends"):
///   0  none;
///   1  the end values: the cross-derivatives at the corners of the patch stay;
///   2  the end derivatives as well: the twists at the corners stay too (the
///      2 x 2 corner control points of the ribbon).
/// Cubic scalars without interior knots have four coefficients: with 2 none
/// is free, and an edit is refused until elevateScalars() or refineScalars()
/// has added some.  Closed sides have no ends.  Anything but 0, 1, 2 is an
/// error.

/// Moves the tip of control vector `vector` of the side to `tip`: alpha and
/// beta at its parameter become the components of the new vector in the
/// basis (D, R_s).  What `tip` has out of the tangent plane is dropped, so
/// the vector — and the patch — keep the tangent plane of the direction
/// blend.  The scalars change locally: only the coefficient the vector
/// belongs to moves; a vector whose coefficient is pinned
/// (ControlVector::fromEnd < pinnedEnds) cannot be moved.  alpha must stay
/// positive: a tip on the other side of the boundary is an error.
Change moveControlVector(PatchModel& model, const Evaluation& evaluation, int side, std::size_t vector,
                         const af::Vec3& tip, int pinnedEnds = 1);

/// Makes alpha(s) and beta(s) of the side take the given values, s in [0, 1],
/// by moving the one or two coefficients whose Greville abscissae surround s
/// (libcdgbs::setScalarValues), pinned ones excepted.  alpha must be positive.
Change setControlValues(PatchModel& model, const Evaluation& evaluation, int side, double s, double alpha,
                        double beta, int pinnedEnds = 1);

/// Gives every side that can be constrained the constant functions `alpha`
/// (positive) and `beta`, in the default basis; what the sides had is lost.
Change setConstantScalars(PatchModel& model, const Evaluation& evaluation, double alpha, double beta);

/// RIBBON MULTIPLIERS.  The ribbon multiplier of a side is the number m by
/// which its cross-derivative is scaled and nothing else: the scalars
/// alpha = m (one number), beta = 0.  libcdgbs gives such a side its ribbon
/// with the second control row at row0 + m (row1 - row0), in the degree and
/// knots it has, in either form of Settings::constraintForm
/// (libcdgbs::RibbonScalars::isConstantScale).  It is a constrained ribbon
/// like any other — drawn, reported and edited as one — at its simplest.
///
/// The multiplier of a side of the evaluated patch: m if its scalars are
/// such a scale (every coefficient of alpha the same, every one of beta 0),
/// 1 if it has none; nothing if the side is scaled otherwise or sheared, or
/// cannot be constrained (Constraint::unavailable).
std::optional<double> multiplier(const Evaluation::Constraint& constraint);

/// Sets ribbon multipliers: `values` has one entry per side of the evaluated
/// patch (Evaluation::constraints), a positive number to give the side the
/// constant functions alpha = m, beta = 0 in the default basis — what the
/// side had is lost — or nothing to leave it as it is.  1 is the ribbon as
/// given.  All or nothing: throws af::Error, with the model untouched, if
/// the count is wrong, a number is not positive and finite, or a side that
/// is given one cannot be constrained.
Change setMultipliers(PatchModel& model, const Evaluation& evaluation,
                      const std::vector<std::optional<double>>& values);

/// Sets the scalar functions of the sides as they are, coefficient for
/// coefficient (what Evaluation::Constraint::scalars gives, put back):
/// `scalars` has one entry per side of the evaluated patch
/// (Evaluation::constraints), the two B-splines of the side or an empty
/// entry for its ribbon as given; what the sides had is lost.  All or
/// nothing: throws af::Error, with the model untouched, if the count is
/// wrong, a side that is given functions cannot be constrained, or its
/// functions are not consistent (libcdgbs::RibbonScalars::check: sizes,
/// knots clamped over [0, 1] - of a closed side periodic, in wrapped form -,
/// finite coefficients), of a degree above 7 or of more than 64
/// coefficients.
Change setScalars(PatchModel& model, const Evaluation& evaluation, const std::vector<Scalars>& scalars);

/// The domain of an evaluation as a .dom file (libcdgbs::writeDomain, after
/// P. Salvi; extern/libcdgbs/doc/format_specs/dom_format.txt), the complete
/// file contents: a line with the number of sides of the perimeter and the
/// number of holes; per side its degree, 1 or 2, and the x and y of its two
/// ends or its three Bezier control points; per hole the number of its foci,
/// their x and y, and the sum of the distances from them (a circle: 1, its
/// centre and its radius; an ellipse: 2, its foci and twice its major
/// semi-axis).  The curves are those of the simplified domain in use
/// (Evaluation::simpleDomain, applied -- as fitted, repaired or set by hand),
/// or the sides of a polygonal domain (Evaluation::domainPolygon).  Throws
/// af::Error if the domain of the evaluation is neither.
std::string domainFile(const Evaluation& evaluation);

/// The model with the ribbons its patch is blended with: every side that has
/// a constrained ribbon of its own (Evaluation::Constraint::blended) replaced
/// by that ribbon -- degree-elevated with Settings::ConstraintForm::ExactG1,
/// the approximation with ApproxNG1 --, and without scalar functions
/// (PatchModel::constraints); the other sides as they are.  It has the patch
/// of `model` as a patch over the curved domain without constraints, and is
/// what a file format without scalar functions can hold of it (save(), "gbs"
/// and "mgbs").  Template points placed by hand are kept if no side changed.
/// `evaluation` must be the evaluation of `model` as it is.  A model without
/// scalar functions in effect is returned as it is, whatever the evaluation;
/// otherwise throws af::Error if the evaluation is not one of a type
/// overCurvedDomain() with the sides of the model.
PatchModel blendedModel(const PatchModel& model, const Evaluation& evaluation);

/// More freedom for the scalars of a side without changing the functions:
/// the degree raised by one (up to 7), or every knot span halved; either way
/// up to 64 coefficients.  The side then has more control vectors.  The patch itself
/// may still change a little in the exact form, whose ribbon follows the
/// scalars in degree and knots: the weights that share the control points
/// near a corner between two sides depend on those.
Change elevateScalars(PatchModel& model, const Evaluation& evaluation, int side);
Change refineScalars(PatchModel& model, const Evaluation& evaluation, int side);

/// What Evaluator::placeRibbons() found for one side
/// (libcdgbs::SurfGBS::InitialPlacementSide).
struct Placement {
  bool placed = false;  ///< the scalars of the side were set
  int samples = 0;      ///< points of the isoline found
  int extended = 0;     ///< samples that took the values of a neighbour (next to reflex corners)
  double fitError = 0;  ///< largest deviation of the scalars from a sample
  double meanAlpha = 1, minAlpha = 1, maxAlpha = 1;
  std::string note;     ///< why the side was left alone, if it was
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
  ///    For the types overCurvedDomain() it is the patch over the PREVIOUS
  ///    domain: libcdgbs develops the domain from the ribbons' normals, so
  ///    after moving rows[1] a full evaluation gives a slightly different
  ///    domain and mesh (not after moving rows[2] and beyond).  Use Interior
  ///    while dragging and evaluate fully when the drag ends.  (Changes of
  ///    templatePoints and of the constraints do not touch the domain: for
  ///    them an Interior evaluation is the full one.)
  ///
  /// One change of the settings is not computed from the beginning, though
  /// the result is the one of an evaluation that is, to the last bit: for the
  /// types overCurvedDomain(), if the previous successful call was a full one
  /// for this very model and the settings differ from its settings only in
  /// the deformation of the local parameters (deformParameters, deformValue,
  /// deformPerSide, deformValues), the domain and the parameters before the
  /// deformation -- most of the work -- are kept.
  ///
  /// Throws af::Error if the type is not available for the model, the
  /// settings are not valid for the type, or a library fails (invalid domain,
  /// meshing failure, ...).  The evaluator stays usable after a failure.
  std::shared_ptr<const Evaluation> evaluate(const PatchModel& model, const Settings& settings,
                                             Change change = Change::Everything);

  /// The initial placement of the ribbons (Section 4.1 of the paper named at
  /// PatchModel::constraints, libcdgbs::SurfGBS::compute_initial_placement):
  /// with d the cross-degree of a side, the second row of its ribbon stands
  /// for the h = 1 / d isoline of the patch.  The points of that isoline are
  /// found in the domain, and the vectors to them from the boundary, lifted
  /// to the tangent plane of the direction blend, become the first cross
  /// differences of the side: that sets alpha and beta.  With `alphaOnly`
  /// only the lengths are taken (the rule of the paper) and beta stays.
  ///
  /// Evaluates `model` in full as `settings` say (which must be for a type
  /// overCurvedDomain(); errors as evaluate()), then sets the constraints of
  /// the sides that could be placed — in the basis their scalars have (the
  /// default one for a side without scalars; the knots are kept, and
  /// Placement::fitError tells how well the functions fit, so placing again
  /// gives the same) — and leaves the others as they are
  /// (the model is not touched if no side could be placed).
  /// Returns one entry per side of the evaluated patch, in the order of
  /// Evaluation::outline.  The model is to be evaluated again
  /// (Change::Interior is enough).
  ///
  /// `pinnedEnds` (0, 1 or 2; see the editing functions): what the placement
  /// leaves as it is at the ends of the sides — with 1 the cross-derivatives
  /// at the corners, with 2 the twists as well.  A side whose scalars then
  /// have no free coefficient is not placed (its Placement says so).
  std::vector<Placement> placeRibbons(PatchModel& model, const Settings& settings, bool alphaOnly = false,
                                      int pinnedEnds = 0);

private:
  struct State;
  std::unique_ptr<State> state_;
};

}  // namespace patch
