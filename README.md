# applet-multisided

A browser applet for viewing and editing **one ribbon-based multi-sided
surface patch**: side-based, generalized Coons, midpoint, composite ribbon,
C0 Coons, elastic, harmonic, Generalized Bezier, Hybrid GB and S-patches from
[transfinite](https://github.com/salvipeter/transfinite), the
[biharmonic ribbon-based S-patch](https://github.com/salvipeter/biharmonic-spatch),
and Generalized B-spline patches over curved domains, with holes, from
[libcdgbs](https://github.com/VaitkusM/libcdgbs) — also with the interior
control points of a medial-axis template (Template GBS, Hybrid GBS), and the
biharmonic surface over the same domain.  Built on
[applet-framework](https://github.com/VaitkusM/applet-framework): the same
C++ runs in the browser (WebAssembly) and on the desktop.

**Open it:** <https://vaitkusm.github.io/applet-multisided/>

> Not free for commercial use: the domain mesher, Triangle, may be part of
> a commercial system only by arrangement with its author. See
> [LICENSES/](LICENSES/README.md); the applet says so under *About*, and the
> notices of everything it is built from are published beside its page as
> `licenses.txt`.

## What it does

The sidebar has tabs — **Patch** (type, resolution, template and how the
patch is blended), **Inspect** (iso-lines, medial template, Pick & Examine)
and **View** (what is drawn, shading, sizes and colours), and for the
patches over the curved domain also **Domain** (the simplified domain and
how the domain is generated), **Parameters** (the local parameters `s` and
`h`, h-widths, deformation) and **Ribbons** (how the file is read, ribbon
multipliers, constrained ribbons). Within a tab the controls are in groups
under headers that fold. Under the tabs, always in sight, is the selected
control point or control vector with its coordinates.

- **Reads** curve loops (`.lop`), Generalized Bezier control nets (`.gbp`),
  S-patch control nets (`.sp`) and
  ribbon files (`.mgbs`, `.gbs`, `.ngbs`, `.cgb`, `.mlp`), as the two libraries define
  them; also meshes (`.obj`, `.ply`, `.stl`, `.off`) and Bezier surfaces
  (`.bzr`), which are simply displayed. Open a file, drop it onto the page, or
  pick one of the bundled samples. *File > Recent* lists the last twenty
  files, also those of earlier sessions: the list is kept on your computer,
  with the files' contents (a page cannot be given a path to reopen), in the
  browser's storage for this page — files above 512 kB for the session
  only. The *x* before a file takes it off the list, *Clear this list*
  empties it.
- **Writes** the patch on screen (*File > Export*, `patch.export`,
  `--export` of `patchcli`) as ribbons — `.mgbs`, or `.gbs` for a patch
  without holes —, as ribbons with their constraints (`.ngbs`), and its
  simplified domain as `.dom`. The file is named after the one that was
  read: `<name>_out.mgbs`, `<name>.dom`.
  - `.mgbs` and `.gbs` hold **the ribbons the patch is blended with**: a
    side with a constrained ribbon (a multiplier, control vectors, the
    initial placement) is written as the ribbon that was built for it — of
    raised degree in the exact form, the approximation in the approximate
    one —, the other sides as they are. The formats have no scalar
    functions, so the file is a patch without constraints.
  - `.ngbs` holds **the ribbons as given and the changes**: every side with
    the scalar functions `alpha` and `beta` of its constraint (`1` and `0`
    for a side that has none). Control vectors only show those functions
    and are not written; the settings of the file's header are those of
    libcdgbs's example. The h-widths are not in it (the h-splits of the
    sides are written as `0 0` and not read): they belong to the
    configuration, *File > Save configuration*. The format has no closed sides: a hole without
    corners is written after reading the file without *Merge smooth
    corners*.
  - `.dom` holds the curves of the simplified domain as they are in use
    (fitted, repaired or set by hand), after `writeDomain` of P. Salvi's
    libcdgbs: a line with the number of sides and of holes; per side its
    degree, 1 or 2, and its two ends or three Bezier control points; per
    hole the number of its foci, the foci, and the sum of the distances
    from them — a circle is `1 cx cy r`, an ellipse `2 f1x f1y f2x f2y q`
    with `q` twice its major semi-axis
    ([dom_format.txt](https://github.com/VaitkusM/libcdgbs/blob/master/doc/format_specs/dom_format.txt)).
    A polygonal domain is written as its sides. Numbers have 17 significant
    digits.
  - Read back, a file gives the sides that were written, number for number.
    The patch is then the same one if no side was merged at smooth corners
    and, for the constrained ribbons in `.mgbs` or `.gbs`, it has no holes.
    Otherwise it is the same ribbons over a domain that is made anew — a
    merged side is sampled as one ribbon, and holes are placed by the
    ribbons as they are in the file —, and the surface differs slightly
    (by less than a thousandth of its size on the samples tried:
    `VShape_hole.mgbs` and `pd-pocket.mgbs` with placed ribbons).
- **Saves and loads its configuration** (*File > Save configuration* and
  *Load configuration...*, a `.json` file dropped onto the window,
  `patch.config`): how the applet is set, as against the patch it shows.
  The file, `<name>_config.json`, is a JSON object of sections, most of
  them the arguments of the script command that sets the thing — so a
  section can be passed to that command by itself:
  - `settings`: what `patch.set` takes — the type, the resolution, how the
    file is read, the domain and its generation, the local parameters, the
    h-widths, the deformation, the template, the form of constrained
    ribbons;
  - `perPatch`: what belongs to one patch — the manual h-widths and the
    deformations per side, curves of the simplified domain set by hand, and
    the scalar functions `alpha` and `beta` of the constrained ribbons
    (ribbon multipliers and moved control vectors are those). It is applied
    to a patch with as many sides only;
  - `show`, `inspect`, `examine`: what is drawn, the iso-lines and the
    selected side, the picked point;
  - `style`, `look`: the display options, and the applet's own colours and
    sizes;
  - `camera`, `domainCamera`, `views`: the cameras of the main view and of
    the Domain window, and the camera views kept under names.

  Loading one applies its sections one after the other. What cannot be
  applied is left out and listed in the Messages window, the rest still
  applies: an option that this version does not know, or not with that
  value, is left out by itself (`settings.implicitS: unknown s parameter
  ...`); the settings as a whole if the patch on screen cannot be shown
  with them; a camera that does not look at what is shown. The settings may
  read the file of the patch again (*Merge smooth corners* and the like),
  which loses edits of its control points. The control points themselves
  are not part of a configuration: they are the patch, which *File >
  Export* writes.

  **Files of other versions stay usable.** The file has the number of its
  format (`config`) and the commit that wrote it. A setting that a file
  does not have — one written by an earlier version — stays as it is;
  options that were renamed since are read by their new names (the table
  in `src/config_format.hh`, which has the rule for whoever renames one);
  what was taken away is left out with a note. A file of a newer format
  than the applet reads is refused. `patch.config` with `check` tells what
  would be left out of a configuration without applying it.
- **Camera views** (*View tab > Camera views*, *View > Camera views*,
  `patch.views`): the camera of the main view kept under a name, to go back
  to with a click — also after another file was opened, which is how two
  patches are compared from the same place. The list is kept on this
  computer between sessions (as the recent files are) and is part of a
  saved configuration.
- **Merges smooth corners as it reads** (*Merge smooth corners* under *Input* in the Ribbons
  tab, on by default; `mergeSmoothCorners` of `patch.set`): ribbons of a
  file that join smoothly are read as ONE side, a B-spline ribbon, and a hole on which no
  corner is left as one closed side (the two holes of `threeloops.mlp`, four
  ribbons each). The patch, the control nets in the 3D view, the sides and
  their numbers, the constraints and the scripts then know only the sides
  as read: the ribbons of the file are forgotten. A hole that keeps a
  corner keeps three sides, and Bezier ribbons of one degree and one number
  of rows are the ones that merge. A corner is smooth if the boundary turns
  by less than the *Corner angle* there (`mergeAngle`, 5 degrees by
  default, up to 45): files often have the tangents of a loop meant to be
  smooth a degree or two apart. *Joints* (`mergeContinuity`) is how the
  sides are joined there. **C1**, the default, drops the control points at
  the joint, so that the side is smooth along its length: it is the sides
  of the file where they were C1, and otherwise near them — a kink is
  smoothed away, and a joint of unequal tangents moves a little, in the
  second row too. **C0** keeps every control point: the side is exactly the
  sides of the file, kink and all, and the patch has a crease running in
  from the joint. **C2** goes one step beyond C1: the two columns of control
  points next to the joint become one (the joint knot is removed once more,
  and the new column is the mean of what the removal gives from either
  side), so that the side is C2 along its length. It is the sides of the
  file where they were C2 and moves further from them than C1 does where
  they were not; sides of degree 2 along their length are joined as with
  C1. *Compatible twists* and *Compatible derivatives*, with it under *Input* in the Ribbons tab (`compatibleTwists`,
  `compatibleDerivatives`; off by default), changes the ribbons themselves
  where two sides meet at a corner, so that they have the control points
  of one control net there. With *Compatible derivatives* the end of the
  second row of each side is put on the control point next to the corner
  of the other's boundary curve (for cubic ribbons; in proportion for
  other degrees, and over the end knot span of a side that has several),
  which changes how far the ribbons reach. With *Compatible twists* the
  twist points — next to those ends — move so that the mixed derivatives
  become the same vector, the mean of the two, each ribbon giving way by
  half; with both, the twist points of cubic ribbons become one point.
  Where the ribbons disagree, the derivatives of the patch at the corner
  depend on the direction from which it is approached: its curvature, if
  only the twists differ. The section tells how far the file is from
  agreeing and what was moved. The switch, the angle, the joints and the corners are about how the
  file is read: changing them reads the file again, so what was edited
  since the file was opened is lost (the settings stay; with the switch, the
  angle or the joints the sides are other sides, so h-widths set by hand and
  deformation values per side start afresh). The patch is the one libcdgbs
  makes when it merges the ribbons itself.
- **Shows the same data as different patches.** *Type* switches between
  side-based, generalized Coons, midpoint, composite ribbon, C0 Coons,
  elastic, harmonic, Generalized Bezier, Hybrid GB, S-patch, biharmonic
  S-patch, curved-domain
  GBS, Template GBS, Hybrid GBS and biharmonic patches, as far
  as the data allows. The list is sorted into four categories — over a
  polygonal or over the curved domain, shaped by the ribbons along the sides
  alone or by a net of control points that reaches into the interior — and
  each entry, like the "(?)" beside *Type*, says what the type is; a curve
  loop gets ribbons generated for the patches over the curved domain. For the
  types over a polygon, *Domain* (regular, circular,
  angular polygon) and *Parameters* (bilinear, Wachspress, mean value,
  interconnected, parallel, constrained barycentric) offer every combination
  that is valid for the type.
- **More patches of a curve loop** (transfinite). *Composite Ribbon* blends
  corner-wise combinations of the side ribbons; *C0 Coons* blends the
  boundary curves alone, without cross-tangents; *Elastic* joins, at every
  point, the points and directions of the ribbons by an elastic curve
  network; *Harmonic* is the discrete harmonic surface of the boundary
  curves, a mesh rather than a blend. The last three have no ribbon length
  sliders or no side blends to inspect, as their nature has it.
- **Patches of a control net.** *Hybrid GB* is the Generalized Bezier patch
  with the first two rows of every side replaced by the transfinite ribbon
  of its boundary curve: its control points are the boundary curves, the
  rows from the third on between the diagonals, and the centre. *S-patch*
  (`.sp` files) is Loop and DeRose's patch: a control net over the simplex —
  one point for every index of `n` whole numbers summing to the depth — and
  the Bernstein polynomials of the barycentric coordinates of the domain
  polygon; every control point can be dragged, and "Selected CP blend" shows
  its Bernstein polynomial. *Biharmonic S-patch* turns a Generalized Bezier
  net of degree 3 or more into an S-patch three degrees higher that has the
  boundary curves and the tangent planes of the first two rows of the net
  (over the regular domain), and places the remaining control points by
  biharmonic masks; the first two rows are its control points, and the
  S-patch net that follows from them is drawn fainter (*S-patch net*).
- **Edits ribbons.** Control points of boundary curves and of inner
  ribbon rows or the control net (coloured by side or by role, see below) are
  dragged in 3D; the patch follows while dragging. Transfinite ribbons have a length slider per side, and the
  midpoint patch a draggable central point.
- **The biharmonic patch.** *Biharmonic* is libcdgbs's
  biharmonic surface: the discrete solution of the biharmonic equation on
  the mesh of the curved domain, with the boundary curves and the
  cross-derivatives of the ribbons — their first two rows; further rows have
  no effect — as boundary conditions. The boundary is interpolated; the
  cross-derivatives are met the better the finer the mesh (*Resolution*).
  It is a fair filling surface rather than a blend of control points: it has
  the local parameters `s` and `h` of the domain, which the *Inspect* tab
  and *Pick & Examine* show, but no blend functions, and so none of the
  settings that shape blends (*Mu weights*, *Displacement eval.*). The
  ribbons can be scaled and sheared as for the GBS patch (the *Ribbons*
  tab), and holes are supported.
- **Adds interior control.** *Template GBS* and *Hybrid GBS* are libcdgbs's
  patches with the interior control points of the medial-axis template of
  the curved domain. *Template depth* (4 to 8) sets how many there are,
  *Template type* the Bezier or B-spline kind of template, *Interior* how
  they are computed: by smoothing the control net, by depth elevation
  (Bezier templates), or by a fit to the GBS or the biharmonic surface of the
  ribbons. For the smoothing (and the fits, which start from it) *Smoothing*
  sets its order — harmonic, biharmonic or triharmonic — and *Weights at*
  the layout of the template's vertices its weights are computed in, which
  the control net takes after: the interior vertices at the maxima of their
  blending functions, all at their places in the template, or (*Fit to
  domain with template basis*) the control net of the domain itself in the
  basis of the patch — rows 0 and 1 fitted to the sides of the domain and to
  its derivative with respect to h, as the exterior control points are fitted
  to the ribbons, and the interior fitted to the identity map — or (*Basis
  nodes*) every vertex at the node of its basis function: along its side the
  Greville abscissa of its column, across h = 1 / depth for row 1. *Operator*
  chooses what works in that layout: the mean value Laplacian, which needs
  every vertex inside the polygon of its neighbours there (where the layout
  folds, the notes say so and the result can be poor), or the thin-plate
  spline through the control points of rows 0 and 1, which is of the second
  order and at home in any layout. For the fits to a guide, *Smooth net*
  weighs the Laplacian of the control net against the distance from the
  guide (*Smoothness*; small values follow the guide, large ones give a more
  regular net) instead of the distance from the smoothing's control points.
  [docs/interior-control-points.md](docs/interior-control-points.md) describes
  all of these methods precisely. The Template patch has its own control net, shown whole in the
  class colours, and only approximates the ribbons; the Hybrid patch keeps
  the ribbons, which it interpolates, and shows the interior points of the
  net. Drag an interior control point and it stays where you put it (shown
  in white) while the others follow; *Reset interior points* forgets that.
  For the Hybrid patch the ribbons are given the depth as their cross-degree,
  as the library asks; it starts at a depth with room for the ribbons' rows.
- **Constrains ribbons.** For the patches over the curved domain, a ribbon
  with two rows is a *direction blend* (Salvi, Vaitkus, Várady: Constrained
  modeling of multi-sided patches, 2023; implemented in libcdgbs): it only
  fixes the tangent plane along its side. Within that plane the
  cross-derivative of the side is `alpha D + beta R_s` — the given one, `D`,
  scaled by `alpha(s)`, plus the derivative of the boundary curve times
  `beta(s)`, a shear. Whatever these two functions are, the patch keeps its
  G1 connection to the surface the ribbon came from. In the *Ribbons* tab:
  - *Control vectors* draws the cross-derivative of every side where its
    scalars are controlled (one vector per coefficient, at its Greville
    abscissa) as an arrow from the boundary to the second control row,
    lighter than the control nets. *Tangent planes* shows, around every
    arrow, a translucent strip of the plane it is confined to, and for the
    selected vector a larger piece, with its edges along the two drag
    arrows described next, that stays put while the vector is
    edited. A selected vector has two arrows to drag it by, both in that
    plane: the red one scales it (`alpha`), the green one, along the
    boundary, shears it (`beta`). Shift-click a tip and drag it like a
    control point: it stays in the tangent plane, under the pointer, and
    the patch follows without being meshed again. *Pinned ends* says what
    such edits leave alone at the ends of a side: nothing; the vectors at
    the corners (the default: the cross-derivatives at the corners of the
    patch stay); or those and their neighbours, which keeps the twists at
    the corners as well. Pinned vectors are drawn but cannot be dragged; a
    side with four vectors (cubic functions without knots) has none left
    with the twists pinned, until `+d` or `+k` gives it more. A selected
    vector also has its tip, `alpha` and `beta` as numbers at the bottom of
    the sidebar.
  - *Initial placement* sets `alpha` and `beta` of every side from the
    domain, so that the second control row of a ribbon lies where the patch
    has its `h = 1 / cross-degree` isoline — or `alpha` only, the rule of the
    paper. *Placement keeps* can pin the ends for it in the same way (by
    default it keeps nothing); a side left without freedom is not placed. *alpha (all)* and *beta (all)* set constant functions on all
    sides; *Reset* returns to the ribbons as given.
  - *Form*: *Exact (G1)* represents the scaled and sheared ribbon
    exactly, with a raised degree (6 for cubics); *Approximate (NG1)* keeps
    degree and knots and fits the second row; the measured angle between
    the tangent planes is listed, and a side that exceeds *Tolerance* is
    reported. With *Refinements* above 0 the knots of such a ribbon are
    refined, that many times at most, to meet the tolerance. *Keep end
    derivatives* makes the fitted row keep the end derivatives of the exact
    one too (the twists at the corners of the patch).
  - *Sides* lists the range of `alpha` and `beta` per side; `+d` raises the
    degree of a side's functions and `+k` halves their knot spans, which
    gives the side more control vectors without changing the functions.

  What is drawn are always the ribbons the patch is blended from: the
  control net of a scaled or sheared side is that of its constrained ribbon
  (in the exact form with more points, its degree being higher), with
  smaller points, which cannot be dragged — the control vectors are what
  moves them — and *Ribbon surfaces* (in the *View* tab) shows the same
  ribbons. The ribbon such a side was given stays in the model and defines
  the tangent planes; *Input ribbons* (offered while a side is scaled or
  sheared) shows these too, fainter, and only then can their control points
  be dragged — those that the side has to itself, that is: a point it
  shares with a neighbour (a corner, and next to it the points that are the
  neighbour's second row) is part of the neighbour's net and stays a handle. The sides that are not scaled or sheared are blended from
  their given ribbons, which are drawn and edited as ever. `.ngbs` files store `alpha` and `beta` with every ribbon;
  they are applied when the file is loaded. Sides merged at smooth corners
  and closed sides (holes) are constrained like the others; where ribbons
  with functions are merged as the file is read, their functions are joined
  (not into a closed side, and not if their degrees differ: such a side has
  its ribbons as they are, with a note).
- **Ribbon multipliers** (*Ribbon multipliers* at the end of the Ribbons
  tab; `patch.multipliers`). The simplest constrained ribbon: the
  multiplier `m` of a side is the constant `alpha = m` with `beta = 0`, so
  its cross-derivative is `m` times that of the ribbon as given, and
  nothing else changes.
  - libcdgbs gives such a side its ribbon in the degree and knots it has,
    with the second control row at
    `boundary + m * (second row - boundary)`, in the exact and in the
    approximate form alike, also for a side of several spans, one merged at
    smooth corners, or a closed one. The patch is the one that scaling that
    row by hand would give. The boundary and the tangent planes along it
    stay, and so does the domain (with holes, too).
  - A side with a multiplier other than 1 is a scaled side like any other:
    it is listed with its `alpha` under *Sides*, drawn with the net of its
    scaled ribbon, and its control points as given are shown and dragged
    with *Input ribbons*. `+d` and `+k` give it more control vectors without
    changing it; once a vector is moved, so that `alpha` varies along the
    side or the side is sheared, its ribbon follows the general rule (in the
    exact form: a higher degree).
  - Setting a multiplier replaces the `alpha` and `beta` a side has. A side
    whose `alpha` varies, or that is sheared, has no one multiplier: its
    slider says *varies* (`patch.multipliers` gives `null`), and moving it
    replaces the functions by the number. *All sides* gives every side the
    same multiplier — it is *alpha (all)* with *beta (all)* at 0 — and
    *Reset the multipliers* brings those that have one back to 1, the ribbon
    as given.
  - Sides whose ribbons have more than two rows cannot be constrained and
    have no multiplier. The multipliers are 1 again when a file is read
    (also when *Merge smooth corners* reads it again); those stored at the
    end of a `.cgb` file are not read. The types over a polygonal domain
    have their *Ribbon lengths* instead, which are another thing (they
    stretch the cross-tangent at the middle of a side only).
- **Inspects the construction.** The *Domain* window shows the parametric
  domain, in white, and its mesh on request (*Wireframe*). In the *Inspect* tab, tick what to see as iso-lines, on the
  surface and in the domain at once: the distance parameter `h` and the side
  parameter `s` of the selected side (*Side*, or Shift+Left / Shift+Right to
  go round the patch), of its two neighbours, or of all sides;
  the blend functions of sides and of the selected control point; the
  deficiency of the blend sum — whatever the patch type has. The levels are
  evenly spaced or listed explicitly (`0.1 0.25 0.5`). h-lines are blue,
  s-lines red, blends dark magenta, the deficiency dark turquoise; lines of
  sides other than the selected one are drawn a little lighter. The
  iso-lines can be switched off on the surface (*3D*) and in the domain
  (*2D*) separately. While the weight
  deficiency is shown, its minimum and maximum are printed too. *Level surf.*
  lifts the domain by one of the shown fields (a level surface).
  With the implicit local parameters three more rows show what `s` and `h`
  are formed from, measured the way *Distance* and *Hole distance* in the Parameters tab say:
  *d-lines* (orange), the distance of a point from a side's curve in the
  simplified domain — its straight line or parabola, a hole's circle or ellipse —, for
  the selected side, its neighbours or all sides (`s` is the distance from
  the previous side over the sum of those from the previous and the next
  one — with the *s parameter* *Foot point* or one of the *Confocal* ones,
  mixed with a parameter along the side itself, and with *s along side*
  taken through a function of one variable; see below); *d for h* (brown), the distances as the `h` of the selected side
  takes them: from the pieces its neighbours are cut into at its h-widths,
  and for the far sides shortened by the pullback; *w for h* (green), the
  weights of those curves as shares of their sum — of a piece of the
  perimeter `1 / (d of the piece before it * its d)`, of a hole
  `1 / (d (d + r))` or `1 / d^2` (*Hole weight*)
  —, from which `h = 1 - (w of the side + w of the next piece)`, for a hole
  `1 - w of the hole` (with the weight `1 / d^2`: the square root of that). In these two rows the columns choose among the
  curves: the side itself, the previous and the next side — where an
  h-width has cut one in two, its piece next to the selected side, which is
  the neighbour in the formula —, or all of them, the far pieces and the
  holes included. (The values are those before the
  deformation of the parameters, where that is switched on.)
  The distances are functions of the whole plane, and two more switches show
  them as such in the Domain window: *Sectors* colours the sectors of the
  plane in which the distance from the selected side's curve is formed in
  one way each — beside a straight side and beyond its two ends; for a
  parabola the arc's own distance, the caps of its two ends and what is
  behind its chord; for a reversed parabola the part between the normals at
  its ends, the inner and the outer quarter beyond each end, and where both
  ends are passed (straightened: beside the arc and beyond either end, with
  borders that leave the ends along the normals of the arc and bend over to
  the perpendiculars of the chord; the grey lines are then the arc continued
  and the closed line at the reach) —, lists them with their colours, and draws the lines
  between them (dark; grey lines mark a change within a sector: the two
  lines along the axis of a reversed parabola, and the line of a straight
  side beyond its ends). *Lines outside* carries the d-lines and the lines
  of *d for h* that are shown on out of the domain and into its holes, at
  levels continued in the same steps. *Margin* sets how far around the
  domain both reach.
- **Examines a point.** With *Pick & Examine* switched on, a click on the
  surface or in the Domain window picks the point there (a drag still moves
  the view), marks it in both in red, and a window lists what the patch is made of
  at it: `s` and `h` of every side; the sum of the blend functions of each
  side's control points without and with the weights `mu` (Generalized
  Bezier and curved-domain patches; the one blend of the side for the other
  types), the sum with `mu` also normalized, that is, divided by the sum over
  all sides;
  the weight deficiency; the blend of the selected control point. With the
  implicit local parameters there is also the distance `d` of every side's
  curve, and a second table with the curves that the `h` of the side
  selected in the *Inspect* tab is formed from, each with its distance and
  its weight. The
  libraries compute these at the vertices of the mesh: inside a triangle the
  values of its corners are interpolated linearly, as for the iso-lines, and
  *Snap to mesh vertex* shows the computed values of the nearest vertex
  instead. The point stays picked while the patch is edited.
- **Shows what you ask for** (*View* tab): control points and nets, the inner
  rows of the ribbons' nets, the ribbons themselves as translucent surfaces
  in their side's colour, the boundary curves, and — for curved-domain
  patches — the medial-axis template on the surface (3D) and in the domain
  (2D), of the depth you choose from 2 to 8 (*Shown depth*; a Template GBS
  or Hybrid GBS patch shows the template it is built on until *Template of
  the patch* is switched off, which leaves the patch as it is), and any of six things to compare it with, each switched on its own for the surface and for the domain, with the template or without it: the
  parametric medial axis (MAT) as traced, the template of the previous
  depth, the base template of depth 2, the template with its interior
  vertices moved to the maxima of their blending functions (where the
  smoothing of the interior control points takes them to be with *Weights
  at: Blend maxima*), and the template with its vertices where the control
  net of the domain has them (*Weights at: Fit to domain with template
  basis*), or at the nodes of their basis functions (*Basis nodes*). The Domain window has its own switches for its wireframe and its
  iso-lines.
- **Keeps a list of messages** (*View > Messages*, or *Messages* in the *View* tab): the notes of the
  libraries on the patch — a tolerance that is not met, constraints that
  were left out, a side that could not be placed —, errors, and what was
  loaded. The sidebar only says that the patch on screen has notes; a click
  there opens the list.
- **Weights of the GBS blends** (*Mu weights* and *Displacement eval.* in
  the Patch tab; `baseRefinedMu`, `displacement`). The blend of a control
  point carries a weight that keeps a ribbon from contributing on its two
  neighbouring sides: *Base-refined* (the default) takes these weights from
  the base patch of the side, *Corner* puts them on the ribbon's own columns.
  *Displacement eval.* (off by default) evaluates the Displacement GBS
  patch: the base patch plus the displacements of the ribbons' control points
  from their bases. See `doc/blending.md` of libcdgbs.
- **h-widths** of curved-domain patches (how far a side's `h` reaches along
  its neighbours) can be switched off, computed automatically from a turning
  angle and a length ratio (`hWidthAngle`, 15 to 90 degrees, 30 by default;
  `hWidthRatio`, 0.25 to 3, 2 by default), or set by hand per side, towards
  the previous and the next side.
  *First knot span* (`"knotSpans"`; libcdgbs's `restrict_params`) is the
  fourth choice: the width of a side towards a neighbour is the neighbour's
  knot span at the shared corner, its first span of non-zero length from
  there. That is the ribbon at the corner of a side merged of several, the
  first or last span of any other B-spline side, and all of a Bezier side;
  on the perimeter and on holes with corners, for harmonic and implicit
  parameters alike. *Manual* starts from the widths in effect, so
  switching to it from *Automatic* or *First knot span* shows their values
  (`patch.info` reports them as `hWidths`).
- **Polygonal domains** (*Domain* at the top of the Domain tab;
  `domainShape` of `patch.set`, `--domain-shape` of `patchcli`): the shape of
  the domain of the patches over the curved domain. *Curved* (the default)
  is the boundary developed into the plane. *Polygonal* is a polygon with
  one straight side per side of the perimeter whose side lengths and corner
  angles follow the boundary, as the angular domain of the transfinite
  patches does; it keeps the size of the boundary and may be concave.
  *Regular* is a regular polygon with one side per side. The h-widths, the
  mesh, the harmonic and implicit parameters, the simplified domain (which
  is then the polygon itself) and the templates all work on the polygon. A
  polygon needs a perimeter of three sides or more and, for now, a patch
  without holes; *Polygonal* also that its polygon does not cross itself.
  Otherwise the curved domain is used, with a note under the combo and in
  Messages (`patch.info`: `domainShapeApplied`, `domainShapeProblem`, and
  `domainPolygon`, the corners). Changing the shape drops curves of the
  simplified domain that were set by hand.
- **Simplified domain** (*Simplified domain* in the Domain tab, off by
  default; `simpleDomain` of `patch.set`): the patches over the curved
  domain are built over a domain of straight lines and conic sections
  instead. Every side of the perimeter becomes the straight line between its
  corners or, where it curves into the domain by enough, a parabolic arc
  between them; a side that curves OUT of the domain becomes a *reversed*
  parabola, one that has the domain in its hollow, unless it is very nearly
  straight; every hole becomes a circle, or an ellipse (below). The h-widths, the mesh, the
  local parameters and the medial templates are those of the simplified
  domain, which the domain view shows. Where the straightened sides and
  the circles and ellipses would cross each other the curved domain is kept, with a note.
  The construction is P. Salvi's (the `side-params` branch of
  [his fork of libcdgbs](https://github.com/salvipeter/libcdgbs)); see
  `doc/domain.md` of libcdgbs for the rules and the two places
  where they differ from his. `patch.info` reports the lines, parabolas,
  circles and ellipses (`simplifiedDomain`).
- **Elliptic holes** (after the notes *Ellipszis lyukak*, v1.3 and v1.4,
  and *A simple radial távolság*, v1.0, 2026). A hole of the simplified
  domain becomes an ellipse instead of a circle if the ellipse that fits its
  samples best — Fitzgibbon's direct least-squares fit — is far enough from
  the circle: if its major axis differs from the diameter of the circle by
  more than *Ellipse from* (Domain tab, *Simplified domain fit*, shown for
  patches with holes; `simpleDomainMinEllipse`, 0.05 by default; 0: every
  hole, 10: none). The samples of an elliptic hole are spread evenly in its
  eccentric anomaly, and the `s` of the hole is the parameter of the
  hyperbola through the point that has the foci of the ellipse — these leave
  the ellipse at right angles, as the rays from the centre leave a circle.
  Where the domain would not be valid with the ellipses -- the best ellipse
  of a slot-shaped hole is longer than the slot --, the holes are circles.
  Of the samples, the hole of `VShape_hole.mgbs` becomes an ellipse, a third
  longer than wide; the two of `threeloops.mlp` stay circles. For
  the implicit local parameters (Parameters tab, shown for patches with
  holes):
  *Hole distance* (`implicitHoleDistance`) is *Euclidean*, *Algebraic*,
  *Algebraic / gradient* or *Simple radial*, the default: the distance from
  the osculating circle of the ellipse at the point where that hyperbola
  meets it, in closed form and within a few percent of the Euclidean
  distance (exactly the distance from the circle for a circular hole).
  *Hole weight* (`implicitHoleWeight`) is what a hole counts for in `h`:
  *Partner*, the default (the note's "M6"), gives it the weight `1 / (d (d + r))`, as if it
  had a neighbour at the distance `r` beyond it — `r` is *Hole partner*
  (`implicitHolePartner`, 1) times the radius of the hole —, and `h` of the
  hole then starts linearly at its edge without the square root that
  *Square, root*, the former form with `1 / d^2`, needs for it.
  *Far sides* (`implicitFarSides`) is which sides the *Pullback* (below)
  takes as far from a side: *Beyond neighbours*, the default, all but the
  side and its two neighbours; *Beyond two (M8)*, all but the side and the
  two sides on either side of it, as in "M8" of the note (none in a
  perimeter of five sides or fewer). The two differ in this alone. (M8 as
  the note has it pulls back for every side, with or without an h-width, and
  compares with the whole neighbours; that made `h` of a long side between
  two short ones rise too soon -- `DoubleVB.gbs`, `pd-pocket.mgbs` -- and is
  not offered.) The weight with a partner is the note's "M6".
  `patchcli` has `--min-ellipse`, `--hole-distance`,
  `--hole-weight`, `--hole-partner` and `--far-sides`. See
  `doc/domain.md` and `doc/local-parameters.md` of libcdgbs.
- **Reversed parabolas** (after the note *Fordított parabola élek*, v1.3,
  2026). For the implicit local parameters a parabola that bulges out of
  the domain has a distance of its own, since the usual ones are not made
  for the hollow of an arc: the implicit equation over the length of its
  gradient, `q`, which needs no fitted scale, together with `delta`, how far
  the point is beyond the strip between the two ends of the arc, which keeps
  the distance from vanishing on the parabola continued beyond its ends.
  *Reversed distance* (`implicitReversedDistance`) in the Parameters tab
  selects it, *Capped (note)*, the default, or *Straightened*:
  - *Straightened* is the distance from a straight side in a picture in
    which the arc is straight: every point is shifted along the line through
    it across the mean end tangent of the arc, by what takes the arc to its
    chord, less with the distance from the arc and not at all beyond the
    *Reach* (`implicitReversedReach`, 0.75 of the length of the arc's control
    polygon by default). Next to the arc it is `q` to the first order; beyond
    the reach it is the distance from the chord. The capped distance follows
    the Euclidean distance from the arc, which has a ridge in the hollow of
    the arc, beyond where its normals meet: there it hardly grows, the `s`
    of the neighbouring sides stalls or turns back, and the patch gets a
    crease (sides 4 and 6 of `DoubleVB.gbs`). The straightened one has no
    such place, and neither caps that overlap nor zone nodes. It is meant
    for arcs whose ends make up to about 45 degrees with their chord; of
    deeper ones it is still a valid distance, but not an even one. See
    `doc/local-parameters.md` of libcdgbs.
    *Continuation* (`implicitReversedContinuation`) is how the arc goes on
    beyond its two ends in that picture. *Into the tangent* (the default): it
    joins its tangent at the end, bending the other way before it gets
    there, which the iso-lines of the distance on the outer side of the arc
    repeat as ripples (more for a skew arc). *Faded curvature*: its curvature
    goes to 0 without changing its sign and it ends up straight, a few
    degrees off the tangent; no ripples.

  With the capped distance, three choices:
  - *Reversed caps* (`implicitReversedCap`): beyond an end of the arc the
    distance is *Blended* into the distance from the end as for every other
    side (the default), or has the *Sinus* cap of the note, which has about
    0.54 of that distance on the tangent beyond the end and makes the `s` of
    the neighbouring sides stall more.
  - *Reversed overlap* (`implicitReversedOverlap`): where the caps of the two
    ends overlap, beyond the point where the two normals meet, the two are
    blended *By the normals* (the default), which has no jump anywhere, or
    *By quarters*, the rule of the note. That one jumps along the normal of
    one end beyond its crossing with the tangent of the other (a *zone
    node*), so with it neither crossing may be in the domain.
  - *Reversed seam* (`implicitReversedSeam`): how `q` and `delta` make the
    distance off the strip. The note has `sqrt(q^2 + delta^2)`, whose second
    derivative jumps across the two lines along the axis of the parabola
    through the ends of the arc. *Band* (the default) blends that into `q`
    within a narrow band next to the lines (*Seam band*, `implicitSeamBand`,
    6 degrees): no jump, and the note's distance beyond the band. (A wide
    band does what a power does.) *Power* is
    `(q^p + delta^p)^(1/p)` (*Seam power*, `implicitDeltaPower`: 2, 4, 6 or
    8): 2 is the note's; a higher power has no jump either, but makes the
    distance less sensitive everywhere, so that the `s` of neighbouring
    sides can stall (on `DoubleVB.gbs` the patch all but folds with 4).

  The note's own distance is *Sinus*, *By quarters* and *Power* with 2. Such a side
  always keeps the blended `s`, whichever *s parameter* is chosen.

  A reversed parabola is **pulled towards its chord** — as far as it must be
  and no farther, by bisection, whether it was fitted or set by hand — in two
  cases: if it turns so far that part of it lies behind the normal at one of
  its own ends, where its distance would take it to be beyond the end of the
  arc (always); and, with *By quarters*, if it has a zone node in the domain.
  A note in the Messages says which side, by how much and why
  (`simplifiedDomain.repairs` of `patch.info`; `lambda` is the factor by
  which the middle of the arc keeps its distance from the middle of the
  chord). *Reversed from* in the Domain tab (`simpleDomainMinReverseBulge`,
  0.01 by default) is how far a side must curve out, as a fraction of its
  chord, to become a reversed parabola; at 2 none does, as before there were
  any. See `doc/domain.md` and `doc/local-parameters.md` of libcdgbs.
- **The simplified domain set by hand** (*Edit* in the Domain window, or *Edit by hand* in the Domain tab, while
  the domain is the simplified one). The lines, parabolas, circles and ellipses get
  handles in the domain view, and **Shift-drag** moves one (a plain drag
  moves the view, as before): squares are the corners of the perimeter —
  a corner takes the ends of both its sides along —, dots the middle control
  points of the sides, and a hole has its centre and the ends of its two
  axes: of a circle the point to its right, which sets the radius, and the
  point above it, which makes the hole an ellipse with that semi-axis; of an
  ellipse each sets the length of its axis and turns the ellipse, and axes
  left within a fiftieth of each other (or a pixel) when the drag
  ends make the circle again. The dot of a straight side is hollow and sits in
  the middle of the side: drawn into the domain it makes the side a
  parabola, drawn out of it a reversed parabola, and a parabola whose dot is
  put back on the chord (to within a hundredth of its length) is the
  straight line again. A reversed parabola that is not acceptable (see
  above) is pulled towards its chord as it is dragged: the dot then stays
  where the side is still acceptable. The patch follows while
  dragging, coarsely, and is evaluated in full when the button is let go.
  A position at which the curves would not bound a domain (sides that
  cross, a hole that touches the perimeter or another hole) is not taken:
  the handle stays, and the Messages say why.

  Curves set by hand stay as they are while the patch is edited — the
  developed domain then only says how many samples a side has and which way
  the loops run; *Parabola samples by arc* still applies, *Parabola from*
  and *Fit parabolas by distance* have nothing left to decide. *Reset* in
  the Domain window fits them again, and so does a change of what the sides
  are (*Merge smooth corners*, its angle, the joints). The harmonic and the
  implicit parameters both work over them. By script:
  `patch.set {simpleDomainShape: ...}` takes the curves in the form in which
  `patch.info` reports them (`simplifiedDomain`, whose `given` says whether
  they were set by hand) and `null` for the fitted ones;
  `patch.show {domainEdit: true}` switches the handles on, and
  `patch.info`'s `domainEdit` tells where they are.
- **Generation of the domain** (the Domain tab: *Simplified domain fit*,
  *Sampling and mesh* and *Holes*, the last two folded; the names in parentheses are the keys of `patch.set`, and
  `patchcli --help` lists its options for them).
  The parameters of libcdgbs for the three steps that make the curved
  domain, each at the library's default but for the holes, which are fitted
  here (libcdgbs by itself has them as projected):
  - *Sample by arc length* (`arcLengthSampling`): the samples of a side
    evenly by arc length, or by the parameter of its curve.
  - *Sample holes by parameter* (`uniformHoleSampling`, off by default), for
    a patch with holes: the holes are sampled evenly in the parameter of
    their curves, whatever the setting above, with as many samples on every
    side of a hole. With the implicit local parameters the `s` of a hole is
    then the angle around it itself (around an ellipse: its eccentric
    anomaly); without, that angle is mapped
    piecewise linearly between the samples, which leaves a faint crease in
    the patch on the ray from the hole through each sample.
  - *Holes* (`holePlacement`), for a patch with holes: *Fitted*, the
    default, each shifted and scaled so that the distances in the domain
    between the hole and the other loops, and across the hole, come near
    those measured in space; *As projected* onto the patch of the
    perimeter; or *Scaled*, that shrunk about their centres by *Hole scale*
    (`holeScale`). The fit has its
    own values (`holeFit`): the most steps, the damping it starts with, the
    two tolerances that end it, relative or absolute residuals, whether the
    holes may turn, and from every how-manieth sample the distances across
    a hole are taken.
  - *Mesh angle* and *Mesh area* (`meshMinAngle`, `meshAreaFactor`): the
    smallest angle of the triangles (25 degrees; 0: no bound, at most 33)
    and their largest area, as a multiple of the equilateral triangle of
    the boundary's edge length — above 1 the interior is coarser than the
    boundary, below finer. The samples of the boundary are kept, so
    triangles at the boundary may still be worse.
  - *Parabola from* (`simpleDomainMinBulge`), for the simplified domain:
    how far a side must curve into the domain to become a parabola, and
    *Reversed from* (`simpleDomainMinReverseBulge`) how far out of it to
    become a reversed one;
    *Fit parabolas by distance* (`simpleDomainFit: "distance"`) and
    *Parabola samples by arc* (`simpleDomainArcSamples`), both off by
    default, are described with the implicit parameters below.

  *Defaults* sets them all back.
- **Implicit local parameters** (*Parameters* in the Parameters tab: *Harmonic*,
  the default, or *Implicit*; `localParameters` of `patch.set`): instead of
  solving for `s` and `h` on the mesh of the domain, they are computed in
  closed form from the distances of a point to the straight lines, parabolas,
  circles and ellipses of the simplified domain, which is then always used. These are
  P. Salvi's side-based parameters, from the same branch of his fork.
  *Distance* chooses how the distance from a parabolic side is measured —
  *Euclidean* (to the nearest point of the arc), *Algebraic* (the implicit
  equation of the parabola, scaled) or *Radial* (along a line towards the
  centre of the arc's osculating circle; the default); holes have a distance
  of their own (*Hole distance*, above). *Smooth line distance* (`implicitSmoothLines`, on by
  default) is for straight sides: the distance from the side's line,
  blended into the distance from its end beyond the end, which is twice
  continuously differentiable; off, it is the Euclidean distance from the
  segment (that of the fork), with which the curvature of the patch jumps
  along the perpendiculars through the ends of every straight side.
  *Pullback* acts on sides
  with an h-width below 1 only: the far sides (*Far sides*; by default those beyond the two neighbours) count as
  nearer the farther a point is from the side, so that its `h` reaches 1
  sooner (2 by default; 0: off). It has nothing to do with the *drawback* of the blend
  functions in libcdgbs. *Width fade* (`implicitCutFade`, off by default)
  takes the h-widths up gradually: just below a width of 1 a neighbour is
  cut, the piece cut off counts as a side of its own however short it is,
  and the pullback sets in in full, so that `h` jumps; with a fade both
  come in smoothly over the widths from 1 down to 1 − fade. *Corners by
  angle* (`implicitCornerAngles`, off by default) counts a corner of the
  perimeter, in `h`, by the angle under which the point sees the corner's
  two sides: the sine that the weights of Wachspress's coordinates have and
  the formula of `h` leaves out, taken at the point. A side seen from beyond
  its end, or from across the domain, then has less of a share than one that
  faces the point. `h` on the boundary, and `s`, stay as they are; `h` loses
  one order of smoothness, which the orders of the line and parabola ends
  (below), raised by one, make up for. It is an option to try: it was found on a panel with a deep notch,
  and with the blended `s` it can raise the distortion on other shapes. Under
  *Smoothness orders*, three sliders set the order, 1 to 6, of the blends
  in these formulas: *Line ends* (`implicitLineOrder`, 2 by default) for the
  end of a straight side with the smooth line distance, *Parabola ends*
  (`implicitParabolaOrder`, 2) for the end of a parabola with the algebraic
  or the radial distance, and *Width fade* (`implicitCutFadeOrder`, 1) for
  the fade. A blend of order k uses the step polynomial of degree 2k + 1
  and is k times continuously differentiable where it starts and ends; a
  higher order is smoother there and steeper in between. *s parameter* chooses what `s` of a side of the
  perimeter is: *Blended* (the default), the distance from the previous side
  over the sum of those from the previous and the next one, which is 0 and 1
  on the two neighbours but on the side itself not the parameter of its
  curve; or *Foot point*, that mixed with the parameter of the point of the
  side's line or parabola that the distance is measured to, by the weight
  `d previous * d next / (d previous * d next + d of the side^2)`: on the
  side `s` is then the parameter of its curve and the s-lines leave the side
  at right angles, on the two neighbours it is the blended `s` as before.
  *Softness* (0.5 by default) rounds the bend that the s-lines would have
  along the normals at the ends of a side, where the foot point stops at the
  end of the side; 0 leaves it. The patch interpolates its boundary either
  way; its interior differs, and on the samples the *Foot point* surfaces
  are not the fairer ones — the choice is there for study
  (`implicitS`, `implicitFootSoftness` of `patch.set`).
  For a side that turns far — a U, as the long side of a racing car panel —
  the blended `s` stalls around the bend and the patch is badly stretched
  there. Three more choices are for that, to be used together:
  *Fit parabolas by distance* (`simpleDomainFit: "distance"`, under *Domain
  generation*) fits the parabola of a side to the shape of the side, where
  the fit to samples at given parameters drags it off a U; *Confocal* as the
  *s parameter* (`implicitS: "confocal"`) is the foot point's parameter
  written as one expression, with no root to choose — where a parabolic side
  is met by the parabola through the point that shares its focus and opens
  the other way; and *s by arc length* (`implicitArcLength`) converts the
  parameter along a parabola into arc length, in closed form, so that `s`
  runs evenly along the side. *Blend power* (`implicitBlendPower`, 1 by
  default) is the exponent of the weight above, and *Parabola samples by
  arc* (`simpleDomainArcSamples`) places the samples of a parabolic side at
  equal arc lengths. The switches among these are off by default, and the
  *s parameter* is *Blended*.
  *Confocal (Bézier)* (`implicitS: "confocalBezier"`; after the note
  *Konfokális s koordináta*, v2.8) is another answer to the same trouble,
  which leaves the sides alone that do not have it. For every side the
  blended `s` is measured on the side itself against the side's own
  parameter; the largest difference is the side's deviation. A side whose
  deviation is above the *Dev. limit* (`implicitDeviationThreshold`,
  0.2 by default) gets `s = (1 - w) blended + w confocal` with
  `w = 2 blended (1 - blended)`: the blended `s` near the two neighbours,
  where it is 0 and 1 exactly, and half way to the confocal parameter in
  the middle. The other sides keep the blended `s`, so a patch without such
  a side is the patch of *Blended*. The panel says which sides are confocal
  (their deviations in the tooltip; `patch.info` gives them as
  `implicitParameters.sideDeviations`). Softness, arc length and blend
  power are not used by it.
  *Confocal (Shepard)* (`implicitS: "confocalShepard"`; the first form of
  the confocal `s`, section 4.2 of the same note) takes 0 on the previous
  side, the confocal parameter `tau` of the Bézier form — as it is, not
  brought into [0, 1] — on the side, and 1 on the next side, and
  interpolates them by the distances from the three sides to the power −p:
  `s = (tau d^-p + d_next^-p) / (d_prev^-p + d^-p + d_next^-p)`.
  On the side itself `s` is the side's parameter exactly — which the
  Bézier form only approaches. Which sides take the form is decided as for
  *Confocal (Bézier)*, by the same *Dev. limit*; the others keep the
  blended `s`. Where `tau` is beyond [0, 1], `s` is clamped. *Exponent* (`implicitShepardPower`, 2
  by default) is p: larger, the value of the nearest side holds farther
  and gives way more abruptly; above 1 the s-lines leave the side at right
  angles. *s by arc length* takes `tau` by arc length (off by default);
  softness and blend power are not used.
  *Calibrated* (`implicitS: "calibrated"`) is the blended `s` with one of
  its two distances scaled: `s = c d_prev / (c d_prev + d_next)`. The factor
  `c` is a function along the side, taken at the confocal parameter of the
  point, and is exactly what makes `s` the side's own parameter on the
  side. It is 0 and 1 on the two neighbours, reached with a slope as the
  blended `s` reaches them, and strictly between them elsewhere, with no
  clamp and nothing to set. It is meant for a side that turns far (a U),
  where both neighbours lie across the hollow and the blended `s` stalls:
  that defect is the same at the point and on the side, and cancels. The
  s-lines do not, as a rule, leave the side at right angles. Only the
  parabolas that bulge into the domain take the form (the panel says which,
  and how close `s` is to the parameter on them; `patch.info` gives
  `implicitParameters.sideCalibrations`); straight sides and reversed
  parabolas keep the blended `s`. Its factor is twice continuously
  differentiable as a function of the confocal parameter, and so is `s`
  where the distances are; *Calibrated s* under *Smoothness orders*
  (`implicitCalibrationOrder`, 2 to 6) raises that: the samples of the
  factor along the side are then joined by a natural spline of degree 5
  (orders 3 and 4, four continuous derivatives) or 7 (orders 5 and 6, six)
  in place of the cubic one, and the confocal parameter is levelled off
  beyond the ends of the side with the order asked for.
  *s along side* applies to it as to any other `s`, and then also works on
  a side whose blended `s` cannot be re-parameterized.
  *s along side* (`implicitReparameterization`, none by default)
  re-parameterizes the `s` of every side, whatever kind it is: `s` becomes
  `g(s)`, with `g` a cubic spline of one variable per side, fitted once for
  the domain so that on the side itself `s` is the parameter of the
  *Side's curve* (the line or parabola of the simplified domain), its *Arc
  length*, or the parameter of the *Ribbon*'s boundary curve there (what
  the harmonic `s` has on the side). The 0 and 1 on the two neighbours
  stay, and inside the domain the s-lines are the same lines with other
  values. A side whose `s` does not rise all along it (the blended `s` of a
  side that turns far), or stalls so that no such function comes within
  0.02 of the parameter wanted, keeps its `s`; the panel
  says which, and how close the fits are (`patch.info`:
  `implicitParameters.sideSplines`). The h-widths cut the neighbouring sides as for the
  harmonic parameters. Implicit parameters need a perimeter of three sides
  or more and holes without corners (the holes of `threeloops.mlp` have
  corners when it is read with *Merge smooth corners* off); where they cannot be had the harmonic ones are used,
  with a note. On the perimeter the implicit `s` (the blended one) is not the curve parameter
  of the boundary samples, so the surface mesh has its boundary vertices on
  the boundary curves but not at the same places as with the harmonic
  parameters. See `doc/local-parameters.md` of libcdgbs.
- **Control structure in one place.** The *View* tab has one choice for the
  control points and nets of the patch — *Control nets*: hidden, the
  *boundary control polygons* only (the boundary stays editable, the picture
  clear), or the full nets — and under it a switch for every other net the
  patch at hand has, each independent of that choice and of the others: the template net, the S-patch net, the control vectors
  and the input ribbons of constrained sides. The switches in the Patch and
  Ribbons tabs are the same ones.
- **Deformation of the parameters** (*Deform parameters*, off by default):
  libcdgbs can make a side's `h` leave the boundary slower or faster in the
  middle of the side — on sides whose ribbons have more control points than
  their degree plus one — which at its own default, 0, halves the
  cross-derivative there (the value goes from -0.25, a quarter, through
  0.5, no change, to 1, one and a half times). *Per side* gives every side a value of its own
  (0.5 leaves it as it is), and then any side can be deformed. A closed side — a hole
  without corners — is deformed too, in `h` alone and the same all around
  it: `h + (value - 0.5) h (1 - h)`, which is what another side has in its
  middle. A GBS patch absorbs that in its blends; the
  biharmonic surface, which is shaped by the cross-derivatives alone, is
  visibly flatter along such sides with it.
- **Analyses the surface** with the framework's display modes: mean and
  Gauss curvature, isophotes, slicing, environment map, wireframe.
  *Smoothing* (View tab; `style.set {smoothing}`) runs that many Laplace
  passes over the curvature computed from the mesh and over the normals of
  the isophote and environment maps, which takes the noise of the
  triangles out of them (and flattens sharp features with it; 0: off).
  The border of the patch is left out of it.
  Among the scalar fields (View tab, *Field*; `style.set {field}`) are four
  **distortion maps**, shown in the domain view as well: `conformal` and
  `arap` of the patch as a map from its domain to the surface, and
  `sideConformal` and `sideArap` of the map from the domain to the local
  parameters (s, h) of the selected side. In a triangle such a map stretches
  lengths by factors between s2 and s1 (its singular values). *Conformal*
  is (s1/s2 + s2/s1)/2: 1 where angles are kept. *ARAP* is the symmetric
  one, E = (s1 - 1)² + (1/s1 - 1)² + (s2 - 1)² + (1/s2 - 1)², 0 where lengths
  are kept, after the image is scaled as a whole to the area of the domain
  (over the triangles the map does not flatten); the field is log10(1 + E),
  so that a few large values do not take the whole range, and with the
  blue – green – red colours it is blue where there is no distortion. A
  vertex has the mean over its triangles. The maps of a side are grey where
  h of the side is above 0.95: its ribbon has no weight there, the
  parameters are flattened and the measures mean nothing. `patch.info`
  reports the map shown (`distortionField`); `patch.field` also returns the
  vertices in the domain.
  A **colour bar** in the lower right corner of the view gives the values
  of the colours of whatever field is shown (*Colour bar* and *Bar at*, View
  tab: at the left or right edge, top, middle or bottom;
  `style.set {colorBar, colorBarPlace}`).
  *Scale* (View tab; `Q`; `style.set {banding, bands}`) shows a curvature —
  or any field — in steps instead of a smooth colour map: *Quantized*, in
  *Steps* colours of the map, each for an equal part of the range, or
  *Striped*, white and blue in turn, that many pairs across the range and on
  beyond it. Unevenness that a smooth map hides (of the third order: where
  the curvature has a kink) shows as corners and steps in the bands
  (P. Salvi, *On the visualization of curvature*, WAIT 2025; as in his
  QDSViewer). The curvature is that estimated from the mesh, so a fine mesh
  (*Resolution*) and some *Smoothing* are needed to tell the surface from
  its triangles.
- **Colours the control structure the customary way.** Control points are
  small spheres, control nets and boundary curves thin cylinders (or flat dots
  and lines). Where every side has its own ribbon — side-based, generalized
  Coons, midpoint, curved-domain GBS — side *i* has colour *i* of a 16-colour
  palette for its points, net and boundary curve. In a Generalized Bezier net
  and in the medial template, whose points are shared between the sides, the
  colour shows the role of a point: corner blocks red, the outer two rows
  green, the interior yellow, the middle row blue; an edge takes the colour
  of its higher-ranking end (red < green < yellow < blue). Sizes, all of
  these colours, and the opacity of the control structure can be changed in
  the *View* tab (*Appearance*); *Transparent* (`T`), with its opacity, makes
  the surface see-through.

**Keys**, as in the other applets of the framework: `P` plain shading, `M`
mean and `G` Gauss curvature, `Q` their colours (continuous, quantized,
striped; `+` `-` then double and halve the steps), `L` slicing (`+` `-`
denser and sparser, `*` along the view), `I` isophotes, `E` environment; `S` solid, `W` wireframe,
`C` control nets (hidden, boundary control polygons, full), `T` transparent
surface (`+` `-` then change its opacity), `H` white background, `O`
orthographic view, `X` `Y` `Z` look along an axis (with Shift from the other
side), `F` fit the view, `?` help, `Ctrl+O` open a file, and `Shift+Left` /
`Shift+Right` for the selected side.

**Mouse:** drag rotates, right-drag pans, the wheel zooms — in the main view
and in the Domain window. **Editing:** Shift-click a control point, then
Shift-drag an arrow, or Ctrl-drag (Cmd-drag on macOS) to move it in the screen
plane; on touch screens turn on *Tap selects*.

It can be embedded in a web page and scripted from JavaScript, Python and
Julia like every applet of the framework
([embedding](https://github.com/VaitkusM/applet-framework/blob/main/docs/embedding.md),
[scripting](https://github.com/VaitkusM/applet-framework/blob/main/docs/scripting.md)).
Its own commands are `patch.sample`, `patch.info`, `patch.set`, `patch.show`,
`patch.inspect`, `patch.examine`, `patch.net`, `patch.constraints`,
`patch.constrain`, `patch.multipliers`, `patch.move`, `patch.recent`,
`patch.export`, `patch.config`, `patch.views`, `patch.messages` and
`patch.field`.

The quickest way to try them is the Python console of the applet itself:
add `?python` to its address
(<https://vaitkusm.github.io/applet-multisided/?python>), where `app` is the
applet. Ask it how the commands are used:

```python
app.help()                 # how a command is called, and the list of commands
app.help("patch.set")      # one command: its arguments, what it returns, an example
app.help("patch")          # the same for all commands with "patch" in the name
```

A command takes its arguments as a dict; what it returns is the value of the
call, and arrays come back when asked for:

```python
app.call("patch.sample", {"name": "DoubleVB.gbs"})               # load a sample
app.call("patch.set", {"type": "biharmonic", "resolution": 40})  # only what is named changes
info = app.call("patch.info")                                     # a dict
info["sides"], info["types"]
_, arrays = app.call("patch.field", {"field": "h", "side": 0}, return_arrays=True)
arrays["values"]                                                  # one number per vertex
_, mesh = app.call("mesh.get", {"name": "patch"}, return_arrays=True)
mesh["points"], mesh["triangles"]                                 # the surface
```

In the browser's developer console the same commands are
`af.call('patch.set', {type: 'biharmonic'})`, and `af.help('patch.set')`
describes one. The handles of the object
"control points" are the ones on screen, numbered in that order: control
points, then the template net, then the control vectors. A side that gets
scaled or sheared takes the control points it has to itself out of them (unless
`patch.show {inputRibbons: true}`), so ask `patch.constraints` for
`firstHandle` again after constraining a side.

## Limits of this version

- The biharmonic patch is computed anew — one sparse factorization — with
  every change, also while a control point is dragged; on large meshes that
  takes noticeably longer than the blended patches.

- Template GBS and Hybrid GBS use libcdgbs's default for the template's own
  `mu` rule; the subdivision surface of the template is not offered. An interior control
  point placed by hand is remembered by its place in the net (side, row,
  column): it is left out, with a note, while a template of another depth or
  structure is shown. On a domain with holes these patches can look poor
  near a hole at low depths. The interior control points, placed by hand or
  not, are not in the files that *File > Export* writes.

- Constrained ribbons need ribbons with exactly two rows (a Generalized
  Bezier net of degree 5 has three). The constraints are kept per side of
  the model, which is the merged one where *Merge smooth corners* has merged
  ribbons: reading the file again the other way starts without them. In the exact
  form a side's ribbon changes its degree the moment it is constrained, and
  the patch with it, slightly, even where `alpha` and `beta` are still 1 and
  0: the weights that share control points between two sides at a corner
  depend on the representation of the ribbons. For the same reason `+d` and
  `+k` can change the patch a little. The approximate form has no such
  step unless *Refinements* lets it refine the knots of a ribbon.
  The control points of a constrained side have no "Selected CP blend": the
  patch is blended from the constrained ribbon, not from them. The control
  vectors and other settings stored in `.ngbs` files are not used, as in
  libcdgbs.
- One patch at a time. *File > Export* writes ribbons (and the domain):
  what belongs to the other patch types — the midpoint, an S-patch net, the
  cross-tangent settings of the transfinite types — is not saved. The
  settings of the applet are saved apart, as a configuration, which does
  not hold the patch: to go back to a state, keep both files.
- The biharmonic S-patch is the G1 construction of the reference
  implementation; its C0 variant (the boundary curves alone, at the degree of
  the net) is not offered. A net whose S-patch would have more than 5000
  control points is refused (8 sides of degree 5, for instance).
- The harmonic patch and the elastic patch have no side blends; the S-patches
  have the blends of control points only.
- The transfinite types compute their ribbons from the boundary curves; inner
  rows of ribbon files are used by the curved-domain patch only.
- Patches with holes are shown and edited as curved-domain patches only.
- While a boundary point is dragged, the patch is shown at a coarse
  resolution; it is refined when the mouse is released. If the patch cannot
  be evaluated where the drag ended (the domain intersects itself, say), or
  with a position typed in, the edit is undone and the Messages say why.
- Ribbons generated for a curve loop are generated anew each time the
  curved-domain type is chosen, so edits of their inner rows last only until
  the type is switched away and back.
- "Selected CP blend" of a curved-domain patch shows the
  blend of that one point; where two ribbons share a point near a corner, the
  twin's blend is not added.

## Build

Needs CMake >= 3.24, Ninja and a C++20 compiler; for the browser build also
the Emscripten SDK the framework pins (`extern/applet-framework/tools/setup-emsdk.sh`).

```sh
git clone https://github.com/VaitkusM/applet-multisided && cd applet-multisided
git submodule update --init          # NOT --recursive: nested submodules are not used

cmake --preset native && cmake --build --preset native && ctest --preset native -j 8
./build/native/applet-multisided

source extern/applet-framework/tools/env.sh
cmake --preset web && cmake --build --preset web && ctest --preset web -j 8
python3 -m http.server -d build/web/dist/applet-multisided 8000
```

The applet shows the commit it was built from and the date and time of that
commit (in the time zone it was made in) at the right end of its menu bar (`patch.info` has them as `build`): a header
written at every build by `cmake/BuildInfo.cmake`. A `+` after the commit
means that tracked files differed from it when the applet was built;
`unknown` that there was no git to ask.

## Layout

| Path | What |
|---|---|
| `patchcore/` | The patch model, file formats, editing and evaluation: a library without graphics. Start with `include/patch/model.hh` and `evaluator.hh`. |
| `patchcore/cli/` | `patchcli`: evaluate a file from the command line, time it, write OBJ. |
| `patchcore/tests/` | Unit tests (doctest), also run in WebAssembly under node. |
| `tests/` | Unit tests of the applet's own code that needs no window: the format of configuration files across versions (`src/config_format.hh`). |
| `src/` | The applet, class `ms::Multisided`: `multisided.hh` (state, loading, evaluating, editing), `display.cc` (the two scenes), `interface.cc` (menu, sidebar tabs, windows), `commands.cc` (script commands); `names.hh`, `messages.hh`, `controls.hh` (control points, template net and control vectors as draggable scene objects), `look.hh`, `inspect.hh`, `examine.hh`. `main.cc` lists them. |
| `data/` | Sample patches bundled with the applet. |
| `cmake/ThirdParty.cmake` | How the libraries in `extern/` are built. |
| `extern/` | Git submodules: applet-framework, transfinite, libgeom, libcdgbs, OpenMesh, triangle. |

## For developers (and coding agents)

- `patchcore`'s public headers use the framework's `af_geom` types only; the
  libraries' types stay inside `patchcore/src/`.  `src/backend.hh` is the seam
  between the `Evaluator` and the two library families (`transfinite.cc`;
  `cdgbs.cc` with `cdgbs_sources.hh`, what an evaluation reads its fields
  from).
- The libraries are not modified.  Their quirks are handled in
  `cmake/ThirdParty.cmake` and noted where they matter.
- The geometry libraries and `patchcore` are built without floating-point
  contraction, and the domain boundary is rounded before meshing, so that
  both builds give the same vertices; `patchcore/tests/digests.inc` and
  `digests_constrained.inc` hold the fingerprints.
- Constrained ribbons are applied after the domain and the local parameters
  have been computed from the ribbons as given (`CdgbsBackend::constrain` in
  `cdgbs.cc`), so that editing them never rebuilds the domain;
  `tests/test_constraints.cc` checks every operation against libcdgbs used
  directly.
- Always build and test both presets.

```sh
./build/native/patchcore/patchcli data/cagd86.gbp --type cdgbs --res 30 --out patch.obj
./build/native/patchcore/patchcli data/VShape_hole.mgbs --place alphabeta --form ng1
./build/native/patchcore/patchcli data/DoubleVB.gbs --type cdgbs --implicit rad --place alphabeta \
    --export placed.ngbs --export placed.mgbs --export domain.dom
node build/web/patchcore/patchcli.js data/cagd86.gbp --type cdgbs --res 30
```

## Licence

MIT for the code of this repository, see [LICENSE](LICENSE); the third-party
components and their terms are in [LICENSES/](LICENSES/README.md).
