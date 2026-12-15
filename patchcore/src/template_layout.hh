// Layouts of a medial template — where its vertices are taken to be in the
// domain when the weights of the smoothing of the interior control points
// are computed — and that smoothing for a layout of one's choice.
//
// libcdgbs::placeTemplateInterior() knows two layouts (the template itself,
// or its interior vertices at the maxima of their blending functions) and
// keeps them to itself.  The third one here is the control net of the DOMAIN
// in the basis of the template patch, and the smoothing is the library's,
// repeated for a layout that is passed in.
#pragma once

#include <libcdgbs/MedialTemplate.hpp>

#include <cstddef>
#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace patch::cdgbs {

/// One position in the domain per vertex of a template.
using Layout = std::vector<Geometry::Point2D>;

/// The template's own positions.
Layout templateLayout(const libcdgbs::MedialTemplate& tpl);

/// An interior vertex at the maximum of its blending function — the mean,
/// weighted by the function, of the domain vertices where it is within 5% of
/// its maximum —, the others at their places.  The rule of
/// libcdgbs::placeTemplateInterior (TemplateInteriorOptions::at_maxima).
Layout blendMaxima(const libcdgbs::MedialTemplate& tpl, const libcdgbs::TemplateBlendFunctions& blends,
                   const libcdgbs::TemplateDomain& domain);

/// The control net of the domain itself in the basis of the template patch:
/// what the control points of the patch are if its ribbons are the domain.
///  - Rows 0 and 1 of every side: the least-squares fit of the patch's
///    exterior (libcdgbs::fitTemplateExterior), given the side of the domain
///    as boundary curve and the derivative of the domain point with respect
///    to the side's h as cross-derivative.  Both are read off the mesh of the
///    domain: the boundary polyline by its s, and the derivative at every
///    boundary vertex from a local quadratic fit of the domain point as a
///    function of (s, h).
///  - Interior vertices: the fit of the patch to the identity map of the
///    domain (libcdgbs::fitHybridInteriorToGuide), started from the template
///    and held to it with weight `regularization`.
/// A vertex that is exterior for several sides has the mean of its control
/// points, as it has in the smoothing.  With this layout, ribbons that are
/// an affine image of the domain have exterior control points that are the
/// same affine image of the layout.  Nothing, with a reason, if a fit fails.
std::optional<Layout> domainFit(const libcdgbs::MedialTemplate& tpl, const libcdgbs::TemplateLayers& layers,
                                const libcdgbs::TemplateBlendFunctions& blends, const libcdgbs::TemplateDomain& domain,
                                double regularization, std::string* why);

/// Every vertex at the node of its basis function, found in the domain by
/// the parameters (s, h) of the side it has its smallest row for (the mean
/// over the sides if several):
///  - along the side, the Greville abscissa of its column (the g_j with
///    sum_j g_j N_j(s) = s; a closed side keeps the s of the vertex);
///  - across, h = 1 / depth for row 1, the boundary for row 0; h = row / depth
///    for the deeper rows of the Bezier type, while those of the B-spline type
///    keep their h (their functions peak at the vertex by construction).
/// It lies in the domain, along its parameter lines.  A vertex whose node
/// the mesh has no point for stays where it is.
Layout basisNodes(const libcdgbs::MedialTemplate& tpl, const libcdgbs::TemplateLayers& layers,
                  const libcdgbs::TemplateBlendFunctions& blends, const libcdgbs::TemplateDomain& domain);

struct SmoothingReport {
  /// Vertices whose ring of neighbours is no polygon around them in the
  /// layout that mean value coordinates exist for: they get equal weights of
  /// their edge neighbours (as in the library).
  std::size_t fallbacks = 0;
  /// Vertices with a negative weight: they lie outside the kernel of their
  /// ring in the layout.
  std::size_t negative = 0;
};

/// libcdgbs::placeTemplateInterior() with the positions the weights are
/// computed at given by `layout`: sets the interior control points of `cps`
/// so that the `order`-th power (1 ... 3) of the Laplacian of the control
/// net vanishes at them, the exterior control points and the ones in `fixed`
/// (template vertex, position) staying.  With templateLayout() or
/// blendMaxima() it gives what the library gives.
bool smoothInterior(const libcdgbs::MedialTemplate& tpl, const libcdgbs::TemplateLayers& layers, const Layout& layout,
                    int order, const std::vector<std::pair<std::size_t, Geometry::Point3D>>& fixed,
                    libcdgbs::TemplateControlPoints& cps, std::string* why, SmoothingReport* report = nullptr);

/// The interior control points by a thin-plate spline instead: the spline
/// (r^2 log r with an affine part) that takes the place of every given
/// control point in `layout` to that control point — the exterior ones and
/// those in `fixed` — is evaluated at the places of the others.  It has
/// linear precision in any layout, folded or not (there is no polygon of
/// neighbours to be inside of), and is of the second order.
bool splineInterior(const libcdgbs::MedialTemplate& tpl, const libcdgbs::TemplateLayers& layers, const Layout& layout,
                    const std::vector<std::pair<std::size_t, Geometry::Point3D>>& fixed,
                    libcdgbs::TemplateControlPoints& cps, std::string* why);

/// Moves the interior control points of `cps` that are not flagged in
/// `fixed` (one flag per template vertex) so that the patch with the given
/// exterior part approximates `guide` (one point per vertex of the domain
/// mesh) with a smooth control net: minimizes the mean squared deviation
/// from the guide plus `smoothness` times the mean squared Laplacian of the
/// control net (mean value weights in `layout`; over the vertices of rows 1
/// and deeper, the exterior control points being given).  Unlike
/// libcdgbs::fitHybridInteriorToGuide it does not hold the control points to
/// where they are.
bool fitInteriorSmooth(const libcdgbs::MedialTemplate& tpl, const libcdgbs::TemplateLayers& layers,
                       const libcdgbs::TemplateBlendFunctions& blends, const Layout& layout,
                       const libcdgbs::TemplateExteriorPart& exterior, const Geometry::PointVector& guide,
                       double smoothness, const std::vector<char>& fixed, libcdgbs::TemplateControlPoints& cps,
                       std::string* why, SmoothingReport* report = nullptr);

}  // namespace patch::cdgbs
