# Interior control points of template patches

This document describes how the applet computes the interior control points
of the *Template GBS* and *Hybrid GBS* patch types: the methods available,
their options, what each one guarantees, and where each one fails.

It was written for `applet-multisided` with libcdgbs at `8663d2e`; the
measurements of section 8 are of that state. The
library provides the template, the blending functions, the exterior fit, the
mean-value smoothing with two of the layouts, depth elevation, and the guide
fit of Section 4.1. Everything else described here is implemented in
`patchcore/src/template_layout.cc`.

## 1. Setting

### 1.1 Template and rows

A patch is built on the medial-axis template of the curved domain, at depth
$D$ (4 to 8 in the interface, up to 10 from scripts). Along every side $i$
the template vertices form rows $r = 0, 1, \dots, \lfloor D/2 \rfloor$ and
columns $j$; row 0 lies on the boundary, and row $r$ lies at the fraction
$2r/D$ of the way from the boundary to the medial axis, measured along the
template. A vertex generally belongs to the grids of several sides. Its
*layer* is its smallest row over all sides.

- **Exterior vertices** have layer 0 or 1. They carry one control point per
  side they are exterior for, $E_{i,r,j}$.
- **Interior vertices** have layer 2 or more. They carry one control point
  $C_v$. These are what this document is about.

### 1.2 Blending functions and the patch

With the local parameters $s_i$ (along) and $h_i$ (across, 0 on the side) of
side $i$, the blending function of column $j$, row $r$ is

$$\sigma_{i,r,j} = \mu_{i,j}\; N_j(s_i)\; B^D_r(h_i),$$

where $B^D_r$ is the Bernstein polynomial, $\mu$ the rational weights that
remove a side's contribution on its neighbours, and $N_j$ the basis along the
side:

- **Bézier type:** Bernstein polynomials of degree (columns − 1).
- **B-spline type:** clamped cubic B-splines whose interior knots are the
  $s$-values of columns 2 … last − 2 of the template's row 0 (periodic cubic
  B-splines with one knot per column on a closed side). For the interior rows
  only, $h$ is reparameterised per vertex so that $B^D_r$ peaks at the vertex.

The function of an interior vertex, $\varphi_v$, is the mean of $\sigma$ over
its entries of smallest row. The patch is

$$S = \underbrace{\sum E_{i,r,j}\,\sigma_{i,r,j}}_{\text{exterior part}} \;+\; \frac{1 - \sum \sigma_{i,r,j}}{\sum_v \varphi_v}\,\sum_v C_v\,\varphi_v ,$$

so the interior functions share out the weight that the exterior ones leave.

- **Template GBS** uses the exterior part above, with fitted $E$ (Section 1.3).
- **Hybrid GBS** replaces the exterior part by that of the CD-GBS patch of the
  input ribbons (loaded with cross-degree $D$), and so interpolates them.

### 1.3 Exterior control points

For every side, by least squares in the basis $N_j$ over $\max(8\cdot\text{columns}, 64)$ samples:

- **Row 0** is fitted to the boundary curve; on a side with corners the two
  end points are interpolated.
- **Row 1** is fitted to $E_0(s) + T(s)/D$, where $T$ is the cross-derivative
  of the ribbon with respect to $h$. Row 1 is thus the control point belonging
  to $h = 1/D$, as in a Bézier patch of degree $D$.

This fit is done for both patch types. For Hybrid GBS the fitted points do not
enter the surface, but they are still the boundary data of every method below.
Where a vertex has several exterior control points (near a corner), the
methods use their mean.

## 2. Overview of the methods

The **Interior** setting selects the method.

| Interior | Result | Options that apply |
|---|---|---|
| Smoothing (default) | Interior points continue the exterior rows smoothly | Operator, Smoothing order, Weights at |
| Depth elevation | Progressive degree elevation from depth 2; Bézier type only | none |
| GBS guide | Fit of the patch to the CD-GBS surface of the ribbons | all of Smoothing, plus Smooth net and Smoothness |
| Biharmonic guide | Fit of the patch to the biharmonic surface of the ribbons | as GBS guide |

## 3. Smoothing

Smoothing determines the interior control points from the exterior ones (and
from any placed by hand) using only the connectivity of the template and a
**layout**: a position $x_v$ in the domain plane for every template vertex.
An **operator** then works in that layout.

### 3.1 Operators

**Mean value Laplacian** (default). For every vertex $v$ of layer ≥ 1, let
the ring of $v$ be the polygon formed by all vertices of its incident faces,
taken at their layout positions, and let $w_{vu}$ be the mean value
coordinates of $x_v$ in that polygon. The discrete Laplacian has the rows

$$(L P)_v = P_v - \sum_u w_{vu} P_u .$$

The interior control points solve $(L^k P)_v = 0$ for every interior vertex
$v$, with all other control points given. The **Smoothing order** $k$ is
1 (harmonic), 2 (biharmonic) or 3 (triharmonic, default).

- *Linear precision.* The weights reproduce linear functions of the layout.
  If the exterior control points are an affine image of their layout
  positions, the interior control points are the same affine image of theirs.
- *Requirement.* Every vertex must lie inside the kernel of its ring in the
  layout. Otherwise weights become negative and the solution can diverge;
  for the layouts *Fit to domain with template basis* and *Basis nodes* the
  Messages window reports
  the number of such vertices. If the mean value
  coordinates are undefined, the vertex falls back to equal weights of its
  edge neighbours, which gives up linear precision locally.
- *Boundary treatment.* Rows of $L$ exist for layers ≥ 1 only. For $k \ge 2$
  the product $L^k$ therefore treats the Laplacian at row 0 as zero.
- *Scaling.* $L$ is not divided by a local area, so $L^k$ is a power in index
  space, not the geometric polyharmonic operator.

**Thin-plate spline.** The interior control points are the values, at the
interior layout positions, of the thin-plate spline that interpolates the
given control points over their layout positions:

$$P(x) = a_0 + a_1 x_1 + a_2 x_2 + \sum_b c_b\,\phi(\lVert x - x_b\rVert), \qquad \phi(\rho) = \rho^2 \log \rho ,$$

with the usual side conditions $\sum c_b = 0$, $\sum c_b x_b = 0$, lengths in
units of the layout's extent.

- It has linear precision in any layout, including folded ones, because it
  uses distances only and no polygons.
- It is of second order (it minimises bending energy); the Smoothing order is
  not used.
- It fails only if two given control points share a layout position, or
  fewer than three are given.

### 3.2 Layouts ("Weights at")

| Layout | Exterior vertices (rows 0, 1) | Interior vertices |
|---|---|---|
| **Blend maxima** (default) | template position | maximum of $\varphi_v$: mean of the domain mesh vertices where $\varphi_v \ge 0.95 \max \varphi_v$, weighted by $\varphi_v$ |
| **Template vertices** | template position | template position |
| **Fit to domain with template basis** | least-squares fit of Section 1.3 applied to the planar domain: boundary polyline and $\partial(u,v)/\partial h_i$ | least-squares fit of the patch to the identity map of the domain, regularised towards the template positions (weight 0.02) |
| **Basis nodes** | node of the basis function, see below | as exterior for the Bézier type; for the B-spline type, moved along the side only |

**Basis nodes** places a vertex at the point of the domain where the side of
its smallest row has the parameters $(s, h)$ of the node of its function; a
vertex shared by several sides gets the mean. Along the side, $s$ is the
Greville abscissa $g_j$ of the column, defined by $\sum_j g_j N_j(s) = s$ (a
closed side keeps the vertex's own $s$). Across, $h = 0$ for row 0 and
$h = 1/D$ for row 1; deeper rows use $h = r/D$ for the Bézier type and keep
their $h$ for the B-spline type, whose interior functions already peak at the
vertex.

**Fit to domain** reads its data off the domain mesh: the boundary curve from
the boundary polyline by its $s$, and $\partial(u,v)/\partial h$ at each
boundary vertex from a local quadratic least-squares fit of the position as a
function of $(s, h)$.

Properties:

| Layout | Consistency with the control points | Regularity | Known weakness |
|---|---|---|---|
| Blend maxima | rows 0, 1 and the interior follow different conventions | irregular where columns are unevenly spaced | jagged nets at higher depths |
| Template vertices | row 1 is placed by geometry, not at $h = 1/D$ | regular | slopes at the boundary are misjudged where $h$ at the template's row 1 differs from $1/D$; interiors can come out too flat |
| Fit to domain | exact: ribbons that are an affine image of the domain give exterior control points that are the same image of the layout | irregular; rows can leave the domain and fold at concave boundaries and next to holes | mean value Laplacian diverges where it folds |
| Basis nodes | rows 0 and 1 at their nodes in $(s, h)$; not exact, since the Greville abscissa is not the control polygon's position | regular; inside the domain | none observed |

Every layout can be displayed on the patch and in the domain (Inspect tab,
*Medial template*: *At blend maxima*, *Fitted to domain*, *At basis nodes*).

## 4. Fits to a guide surface

The guide $G$ is the CD-GBS surface or the biharmonic surface of the same
ribbons, sampled at the $n_p$ vertices of the domain mesh. The exterior part
is fixed; the interior control points are found by linear least squares. The
smoothing of Section 3 is always run first.

### 4.1 Held to the smoothing (default)

$$\min_C\; \frac{1}{n_p}\sum_p \lVert S(p) - G(p)\rVert^2 \;+\; \frac{\rho}{n_v}\sum_v \lVert C_v - C_v^{0}\rVert^2 ,$$

where $C^0$ is the smoothing result, $n_v$ the number of interior control
points and $\rho = 0.02$ (libcdgbs default, not exposed). The result depends
on the smoothing options through $C^0$.

### 4.2 Smooth net

$$\min_C\; \frac{1}{n_p}\sum_p \lVert S(p) - G(p)\rVert^2 \;+\; \frac{\lambda}{n_r}\sum_{v:\ \text{layer} \ge 1} \lVert (L P)_v\rVert^2 ,$$

where $L$ is the mean value Laplacian of Section 3.1 in the chosen layout,
$P$ all control points (exterior ones given), $n_r$ the number of rows of $L$,
and $\lambda$ the **Smoothness** (default 1; 0.01 to 100 in the interface).

- The result does not depend on the Operator or the Smoothing order, nor on
  $C^0$ (apart from a term of weight $10^{-9}$ that keeps the system definite).
- The layout enters only through the penalty. A folded layout makes it a
  poorer measure of smoothness but cannot make the solve diverge, since the
  penalty is a sum of squares.
- $\lambda$ trades closeness to the guide (small values) against regularity of
  the net (large values).

## 5. Depth elevation

Bézier-type templates only. Starting from the depth-2 template, for each depth
up to $D$:

1. The two outer rows are fitted to the boundary data as in Section 1.3.
2. Interior control points of depth $d + 1$ follow from those of depth $d$ by
   the tensor-product Bézier degree-elevation rule, applied per side in that
   side's rows and columns, and averaged over the sides for which the vertex
   has its smallest row.
3. A medial-axis vertex at an even depth, which has a polygon in its place at
   the preceding odd depth, gets the mean of that polygon's centroid and of
   its own control point two depths earlier.

The rule is exact where the net is a tensor-product one. In general it does
not preserve the surface and flattens the interior as the depth grows.

## 6. Control points placed by hand

An interior control point that has been dragged stays where it was put.

| Method | Treatment |
|---|---|
| Smoothing, either operator | given data, like the exterior control points; the others follow |
| Guide fits, either form | not moved by the fit; its contribution is subtracted from the target |
| Depth elevation | ignored during the computation and written over the result afterwards |

Placed points are stored by their place (side, row, column) and are discarded
when the template's structure changes (depth, type, rows or columns).

## 7. Settings reference

| Interface (Patch tab) | `patch.set` key | Values | Default |
|---|---|---|---|
| Interior | `interior` | `smoothing`, `elevation`, `gbsGuide`, `biharmonicGuide` | `smoothing` |
| Operator | `smoothingOperator` | `meanValue`, `thinPlate` | `meanValue` |
| Smoothing | `smoothingOrder` | 1, 2, 3 | 3 |
| Weights at | `smoothingAt` | `maxima`, `vertices`, `domainFit`, `nodes` | `maxima` |
| Smooth net | `guideSmoothNet` | true, false | false |
| Smoothness | `guideSmoothness` | above 0 | 1 |
| Reset interior points | `resetInterior` | true | |

`patchcli` has the corresponding options `--interior`, `--operator`,
`--smoothing`, `--weights` and `--guide-smooth`.

## 8. Observed behaviour

Measured on the nine bundled models that admit a template patch, as Template
GBS at depths 5, 6 and 8 and mesh resolution 60 (27 cases). "Fairer" means
that the variation of the discrete mean curvature normal across interior mesh
edges is below 0.9 times that of the reference; "failed" means above 1.5
times. The reference is Smoothing with the mean value Laplacian, order 3, at
the template vertices. Distances are means over the mesh, relative to the
reference.

| Method | Fairer | Failed | Distance to the biharmonic surface |
|---|---|---|---|
| Smoothing, mean value, blend maxima | 3 | 4 | 1.19 |
| Smoothing, mean value, fit to domain | 6 | 5 | 0.85 |
| Smoothing, mean value, basis nodes | 4 | 1 | 0.92 |
| Smoothing, thin-plate, template vertices | 5 | 0 | 0.96 |
| Smoothing, thin-plate, basis nodes | 9 | 0 | 0.80 |
| Smoothing, thin-plate, fit to domain | 15 | 1 | 0.69 |
| Biharmonic guide, held to the smoothing | 17 | 0 | 0.34 |
| Biharmonic guide, smooth net, λ = 1, template vertices | 16 | 0 | 0.62 |
| Biharmonic guide, smooth net, λ = 1, basis nodes | 17 | 0 | 0.60 |
| Biharmonic guide, smooth net, λ = 1, blend maxima | 11 | 0 | 0.73 |

The irregularity of the control net (mean length of the umbrella vector over
the mean edge length, at interior vertices; median over the cases) is 0.200
for the reference, 0.302 for the biharmonic guide held to the smoothing, and
0.211 for the smooth-net fit at the template vertices with λ = 1.

Guidance that follows from these measurements:

- For a fair surface with a regular net, use *Biharmonic guide* with *Smooth
  net*, at *Template vertices* or *Basis nodes*. It costs a biharmonic solve
  on the domain mesh per full evaluation.
- Without a guide surface, *Thin-plate spline* at *Basis nodes* had no
  failures and was the most accurate of the regular layouts.
- *Fit to domain* should be used with the thin-plate spline, not with the mean
  value Laplacian.

These figures describe the sample set only. The GBS guide, the Hybrid GBS
type, and depths 4 and 7 were not part of this comparison; the smooth-net
fit was not measured with the *Fit to domain* layout.

## 9. Implementation

| Step | Code |
|---|---|
| Pipeline and caching per domain | `patchcore/src/cdgbs.cc`, `templatePatch` |
| Layouts; mean value smoothing for any layout; thin-plate spline; smooth-net fit | `patchcore/src/template_layout.{hh,cc}` |
| Exterior fit, smoothing at maxima / template vertices, elevation, guide fit of 4.1 | libcdgbs `src/TemplateControl.cpp` |
| Blending functions and knots | libcdgbs `src/TemplateBlends.cpp` |
| Tests | `patchcore/tests/test_template.cc`, `test_template_layout.cc` |

For the *Blend maxima* and *Template vertices* layouts with the mean value
Laplacian, the applet calls libcdgbs directly. For the other combinations it
uses its own implementation of the same smoothing; a unit test holds the two
to agreement within $10^{-9}$ of the model size on the library's two layouts.
