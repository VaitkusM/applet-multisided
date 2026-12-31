// Names, limits and texts of the applet's interface: the tables that map the
// enumerators of patchcore to labels (for the interface) and keys (for the
// script commands), the ranges of the controls, the colours that are not the
// user's to choose, and the texts of the Help and About windows.
#pragma once

#include <af/af.hh>

#include <patch/distortion.hh>

#include <array>
#include <cstddef>
#include <string>
#include <string_view>

namespace ms {

// --- Names --------------------------------------------------------------------------
// Each table is indexed by its enum: `label` is shown in the interface, `key`
// is the name used by the script commands.

struct Name {
  const char* label;
  const char* key;
};
inline constexpr std::array kTypeNames{
    Name{"Side-based", "sideBased"},
    Name{"Generalized Coons", "generalizedCoons"},
    Name{"Midpoint", "midpoint"},
    Name{"Composite Ribbon", "compositeRibbon"},
    Name{"C0 Coons", "c0Coons"},
    Name{"Elastic", "elastic"},
    Name{"Harmonic", "harmonic"},
    Name{"Generalized Bezier", "generalizedBezier"},
    Name{"Hybrid GB", "hybridGB"},
    Name{"S-patch", "sPatch"},
    Name{"Biharmonic S-patch", "biharmonicSPatch"},
    Name{"Curved-domain GBS", "curvedDomainGBS"},
    Name{"Template GBS", "templateGBS"},
    Name{"Hybrid GBS", "hybridGBS"},
    Name{"Biharmonic", "biharmonic"},
};

// The categories the Type list is sorted into: by the domain of the patch — a
// polygon, or the curved domain libcdgbs makes of the boundary — and by what
// shapes it: the ribbons along its sides alone, or a net of control points
// that reaches into the interior.  (A patch that takes both is with the
// control points, which are what it adds.)
inline constexpr std::array kTypeCategories{
    Name{"Polygonal domain - ribbon-based", "polygonalRibbons"},
    Name{"Polygonal domain - control-point-based", "polygonalControlPoints"},
    Name{"Curved domain - ribbon-based", "curvedRibbons"},
    Name{"Curved domain - control-point-based", "curvedControlPoints"},
};
constexpr std::size_t typeCategory(patch::PatchType type) {
  using patch::PatchType;
  switch (type) {
    case PatchType::SideBased:
    case PatchType::GeneralizedCoons:
    case PatchType::Midpoint:
    case PatchType::CompositeRibbon:
    case PatchType::C0Coons:
    case PatchType::Elastic:
    case PatchType::Harmonic:
    // (An S-patch, but one the first two rows of a net — its ribbons — determine.)
    case PatchType::BiharmonicSPatch: return 0;
    case PatchType::GeneralizedBezier:
    case PatchType::HybridGB:
    case PatchType::SPatch: return 1;
    case PatchType::CurvedDomainGBS:
    case PatchType::CurvedDomainBiharmonic: return 2;
    case PatchType::TemplateGBS:
    case PatchType::HybridGBS: return 3;
  }
  return 0;
}

// What each type is, in a few lines (a tooltip under the type; indexed by PatchType).
inline constexpr std::array<const char*, kTypeNames.size()> kTypeNotes{
    // SideBased
    "Side-based patch (transfinite): the ribbons of the sides, each a boundary curve with\n"
    "its cross-tangents, blended by weights that single out a side on its own boundary.",
    // GeneralizedCoons
    "Generalized Coons patch (transfinite): a blend of corner interpolants, each made of\n"
    "the ribbons of the two sides that meet at a corner.",
    // Midpoint
    "Midpoint patch (transfinite): corner interpolants whose weights do not add up to 1;\n"
    "what is missing goes to a central point, which the patch passes through.",
    // CompositeRibbon
    "Composite Ribbon patch (transfinite): every side gets a ribbon completed with those of\n"
    "its two neighbours, Coons-fashion; these composite ribbons are blended.",
    // C0Coons
    "C0 Coons patch (transfinite): Coons ribbons built from the boundary curves alone,\n"
    "blended by (1 - d) / 2. It interpolates the curves; there are no cross-tangents to meet.",
    // Elastic
    "Elastic patch (transfinite, after M. Sabin): at every point a least-squares plane\n"
    "through the points of all sides at its parameter s, with their cross-tangents, weighted\n"
    "by the inverse cube of the distance. Not a blend: it has s and the distance (shown as h),\n"
    "no blend functions.",
    // Harmonic
    "Harmonic surface (transfinite): the discrete harmonic surface over the mesh of the\n"
    "domain, with the boundary curves as its boundary. No cross-tangents, no blend functions.",
    // GeneralizedBezier
    "Generalized Bezier patch (transfinite): a control net of Bezier ribbons that share\n"
    "their points near the corners, with a central control point.",
    // HybridGB
    "Hybrid GB patch (transfinite): the weights of a Generalized Bezier net, with the first\n"
    "two rows of every side replaced by the transfinite ribbon along its boundary curve.\n"
    "Of the net it uses the boundary curves, the control points from the third row on that\n"
    "have a weight, and the central point.",
    // SPatch
    "S-patch (Loop and DeRose; transfinite): a control net over the simplex; the blend\n"
    "function of a control point is the Bernstein polynomial of its index in the barycentric\n"
    "coordinates of the domain polygon.",
    // BiharmonicSPatch
    "Biharmonic ribbon-based S-patch (Salvi): an S-patch three degrees above the net, with the\n"
    "boundary curves and the tangent planes of its first two rows; the other control points of\n"
    "the S-patch are placed by biharmonic masks. Over the regular domain.",
    // CurvedDomainGBS
    "Generalized B-spline patch over a curved domain (libcdgbs): B-spline ribbons blended\n"
    "over a domain developed from the boundary, with holes.",
    // TemplateGBS
    "Template GBS patch (libcdgbs): the control net of a medial-axis template of the curved\n"
    "domain; its exterior is fitted to the ribbons.",
    // HybridGBS
    "Hybrid GBS patch (libcdgbs): the ribbons as in the GBS patch, with the interior control\n"
    "points of a medial-axis template.",
    // CurvedDomainBiharmonic
    "Biharmonic surface over the curved domain (libcdgbs): the discrete solution of the\n"
    "biharmonic equation on the domain mesh; it takes the boundary curves and the\n"
    "cross-derivatives of the ribbons (their first two rows) as boundary conditions. It is\n"
    "not blended from control points: local parameters (s, h) but no blend functions. The\n"
    "cross-derivatives are met the better the finer the mesh (Resolution).",
};
// Indexed by patch::Settings::TemplateType.
inline constexpr std::array kTemplateTypeNames{
    Name{"Auto", "auto"},
    Name{"Bezier", "bezier"},
    Name{"B-spline", "bspline"},
};
inline constexpr std::array kInteriorNames{
    Name{"Smoothing", "smoothing"},
    Name{"Depth elevation", "elevation"},
    Name{"GBS guide", "gbsGuide"},
    Name{"Biharmonic guide", "biharmonicGuide"},
};
// The smoothing of the interior control points: its order (index + 1), and
// the layout its weights are computed in (indexed by Settings::TemplateWeights).
inline constexpr std::array kSmoothingOrderNames{
    Name{"Harmonic", "1"},
    Name{"Biharmonic", "2"},
    Name{"Triharmonic", "3"},
};
inline constexpr std::array kSmoothingAtNames{
    Name{"Blend maxima", "maxima"},
    Name{"Template vertices", "vertices"},
    Name{"Fit to domain with template basis", "domainFit"},
    Name{"Basis nodes", "nodes"},
};
// Indexed by Settings::TemplateOperator.
inline constexpr std::array kSmoothingOperatorNames{
    Name{"Mean value Laplacian", "meanValue"},
    Name{"Thin-plate spline", "thinPlate"},
};
inline constexpr double kMinGuideSmoothness = 0.01, kMaxGuideSmoothness = 100.0;  // in the interface
inline constexpr int kMinPatchDepth = 4, kMaxPatchDepth = 8;  // of a template patch, in the interface
// ... and from scripts, which may go as deep as patchcore does (slow, and crowded on screen).
inline constexpr int kMaxScriptedDepth = 10;
inline constexpr int kMinShownDepth = 2, kMaxShownDepth = 8;  // of the medial template that is shown
inline constexpr int kMinResolution = 4, kMaxResolution = 80;  // of the interface
inline constexpr std::array kDomainNames{
    Name{"Regular polygon", "regular"},
    Name{"Circular (arc lengths)", "circular"},
    Name{"Angular (lengths and angles)", "angular"},
};
inline constexpr std::array kParamNames{
    Name{"Bilinear", "bilinear"},
    Name{"Barycentric (Wachspress)", "barycentric"},
    Name{"Mean value", "meanValue"},
    Name{"Interconnected", "interconnected"},
    Name{"Parallel", "parallel"},
    Name{"Constrained barycentric", "constrainedBarycentric"},
};
inline constexpr std::array kHWidthNames{
    Name{"Off", "off"},
    Name{"Automatic", "automatic"},
    Name{"Manual", "manual"},
    Name{"First knot span", "knotSpans"},
};
// The local parameters of the types over the curved domain, and the distance
// that the implicit ones measure from a parabolic side.
inline constexpr std::array kLocalParameterNames{
    Name{"Harmonic", "harmonic"},
    Name{"Implicit", "implicit"},
};
inline constexpr std::array kImplicitDistanceNames{
    Name{"Euclidean", "euclidean"},
    Name{"Algebraic", "algebraic"},
    Name{"Radial", "radial"},
};
// The distance of the implicit parameters from a hole, what a hole counts for
// in h, and which sides count as nearer than they are.
inline constexpr std::array kHoleDistanceNames{
    Name{"Euclidean", "euclidean"},
    Name{"Algebraic", "algebraic"},
    Name{"Algebraic / gradient", "algebraicGradient"},
    Name{"Simple radial", "radial"},
};
inline constexpr std::array kHoleWeightNames{
    Name{"Partner (M6)", "partner"},
    Name{"Square, root", "square"},
};
inline constexpr std::array kFarSidesNames{
    Name{"Beyond neighbours", "pullback"},
    Name{"Beyond two (M8)", "m8"},
};
inline constexpr std::array kReversedDistanceNames{
    Name{"Capped (note)", "capped"},
    Name{"Straightened", "straightened"},
};
inline constexpr std::array kReversedContinuationNames{
    Name{"Into the tangent", "tangent"},
    Name{"Faded curvature", "faded"},
};
inline constexpr std::array kReversedCapNames{
    Name{"Blended", "blend"},
    Name{"Sinus", "sinus"},
};
inline constexpr std::array kReversedSeamNames{
    Name{"Band", "band"},
    Name{"Power", "power"},
};
inline constexpr std::array kReversedOverlapNames{
    Name{"By the normals", "normals"},
    Name{"By quarters (note)", "quarters"},
};
// What the implicit s of a side of the perimeter is.
inline constexpr std::array kImplicitSNames{
    Name{"Blended", "blended"},
    Name{"Foot point", "foot"},
    Name{"Confocal", "confocal"},
    Name{"Confocal (B\u00e9zier)", "confocalBezier"},
    Name{"Confocal (Shepard)", "confocalShepard"},
    Name{"Calibrated", "calibrated"},
};
// What the implicit s of a side is re-parameterized to on the side itself.
inline constexpr std::array kReparameterizationNames{
    Name{"None", "none"},
    Name{"Side's curve", "parabola"},
    Name{"Arc length", "arcLength"},
    Name{"Ribbon", "ribbon"},
};
// How the parabolas of the simplified domain are fitted.
inline constexpr std::array kParabolaFitNames{
    Name{"By parameter", "parameter"},
    Name{"By distance", "distance"},
};
inline constexpr double kMinBlendPower = patch::Settings::kMinBlendPower, kMaxBlendPower = patch::Settings::kMaxBlendPower;
inline constexpr double kMinShepardPower = patch::Settings::kMinShepardPower, kMaxShepardPower = patch::Settings::kMaxShepardPower;
// The shape of the domain of a patch over the curved domain.
inline constexpr std::array kDomainShapeNames{
    Name{"Curved", "curved"},
    Name{"Polygonal", "polygonal"},
    Name{"Regular", "regular"},
};
// Where the holes are put in the domain.
inline constexpr std::array kHolePlacementNames{
    Name{"As projected", "projected"},
    Name{"Scaled", "scaled"},
    Name{"Fitted", "fitted"},
};
// What can be drawn under the medial template; patch.show's templateOverlay
// takes one of these keys ("none": nothing).
inline constexpr std::array kOverlayNames{
    Name{"None", "none"},
    Name{"Parametric MAT", "mat"},
    Name{"Previous depth", "previousDepth"},
    Name{"Base (depth 2)", "base"},
    Name{"At blend maxima", "maxima"},
    Name{"Fitted to domain", "domainFit"},
    Name{"At basis nodes", "nodes"},
};
// Indexed by patch::Settings::ConstraintForm.
inline constexpr std::array kFormNames{
    Name{"Exact (G1)", "exact"},
    Name{"Approximate (NG1)", "approximate"},
};
// What the initial placement of the ribbons sets; indexed by "alpha only".
inline constexpr std::array kPlacementNames{
    Name{"alpha, beta", "alphaBeta"},
    Name{"alpha only", "alpha"},
};
// The maps of distortion among the scalar fields of the surface (the "Field"
// of the Surface section; style.set {"shading": "field", "field": ...}):
// of the patch as a map from its domain, and of the local parameters (s, h)
// of the selected side as a map from the domain.
struct DistortionName {
  const char* field;
  patch::Distortion measure;
  bool ofSide;
};
inline constexpr std::array kDistortionNames{
    DistortionName{"conformal", patch::Distortion::Conformal, false},
    DistortionName{"arap", patch::Distortion::SymmetricArap, false},
    DistortionName{"sideConformal", patch::Distortion::Conformal, true},
    DistortionName{"sideArap", patch::Distortion::SymmetricArap, true},
};
// The maps of the parameters of a side show nothing where its h is above this.
inline constexpr double kDistortionShownBelow = 0.95;
inline const DistortionName* distortionName(std::string_view field) {
  for (const DistortionName& name : kDistortionNames)
    if (field == name.field) return &name;
  return nullptr;
}
// What the Surface section offers as "Field".
inline constexpr const char* kSurfaceFields[] = {"mean", "gauss", "conformal", "arap", "sideConformal", "sideArap"};

// Indexed by FieldType.
inline constexpr std::array kFieldNames{
    Name{"h-lines", "h"},
    Name{"s-lines", "s"},
    Name{"Side blends", "sideBlend"},
    Name{"Selected CP blend", "controlBlend"},
    Name{"Weight deficiency", "deficiency"},
    Name{"d-lines", "distance"},
    Name{"d for h", "viewDistance"},
    Name{"w for h", "viewWeight"},
};

// The sectors of a distance of the implicit parameters, indexed by
// patch::Evaluation::DistanceZone: what the legend says, the key of
// patch.info, and the colour (the start of a side in blues, its end in
// oranges and reds, where the curve's own distance holds in green).
struct ZoneName {
  const char* label;
  const char* key;
  float r, g, b;
};
inline constexpr std::array<ZoneName, patch::Evaluation::kDistanceZones> kZoneNames{{
    {"the hole's distance", "circle", 0.30f, 0.72f, 0.42f},
    {"beside the side: from its line", "beside", 0.30f, 0.72f, 0.42f},
    {"beyond the start", "beyondStart", 0.25f, 0.52f, 0.95f},
    {"beyond the end", "beyondEnd", 0.98f, 0.60f, 0.15f},
    {"the arc's own distance", "arc", 0.30f, 0.72f, 0.42f},
    {"cap of the start", "startCap", 0.25f, 0.52f, 0.95f},
    {"cap of the end", "endCap", 0.98f, 0.60f, 0.15f},
    {"behind the chord", "behind", 0.55f, 0.55f, 0.58f},
    {"start, inner quarter: the cap", "startInner", 0.25f, 0.52f, 0.95f},
    {"start, outer quarter: interpolated", "startOuter", 0.52f, 0.36f, 0.88f},
    {"end, inner quarter: the cap", "endInner", 0.98f, 0.60f, 0.15f},
    {"end, outer quarter: interpolated", "endOuter", 0.88f, 0.28f, 0.25f},
    {"beyond both ends: the caps blended", "overlap", 0.92f, 0.36f, 0.76f},
    {"no caps: behind its own normal", "uncapped", 0.20f, 0.68f, 0.68f},
}};
inline const af::Vec3 kSeparatorColor{0.04, 0.04, 0.07};       // between two sectors
inline const af::Vec3 kInnerSeparatorColor{0.42, 0.42, 0.48};  // a change of form within one

template <class E, std::size_t N>
E parse(const af::Json& value, const std::array<Name, N>& names, const char* what) {
  const std::string key = value.get<std::string>();
  for (std::size_t i = 0; i < N; ++i)
    if (key == names[i].key) return E(i);
  throw af::Error(std::string("unknown ") + what + " '" + key + "'");
}

// --- Constants ----------------------------------------------------------------------

inline constexpr const char* kPatchFiles = ".lop,.gbp,.sp,.mgbs,.gbs,.ngbs,.cgb,.mlp";
inline constexpr const char* kOtherFiles = ".obj,.ply,.stl,.off,.bzr";
inline constexpr const char* kConfigFiles = ".json";  // a configuration of the applet (patch.config)
inline constexpr const char* kSamples[] = {
    "cagd86.gbp",   "cagd86.lop", "pocket6sided.lop", "Pocket6.gbp",      "patch-1.mgbs",
    "DoubleVB.gbs", "Pocket.cgb", "pd-pocket.mgbs",   "VShape_hole.mgbs", "threeloops.mlp",
    "VShape.ngbs",  "cagd86.sp",
};

// While a boundary control point is dragged, the whole patch is rebuilt on
// every mouse move: do that at a mesh density that keeps the drag fluid.
inline constexpr int kDragResolution = 12;

// Points per boundary curve as drawn; vertices along and across a ribbon surface.
inline constexpr int kCurveSamples = 96;
inline constexpr int kRibbonAlong = 48, kRibbonAcross = 6;

// How much of the control nets is shown (patch.show {controlNets}).
inline constexpr std::array kControlNetNames{
    Name{"Hidden", "none"},
    Name{"Boundary control polygons", "boundary"},
    Name{"Full", "full"},
};
// Limits of the h-width controls.
inline constexpr double kMinHWidth = 0.05, kMaxHWidth = 1.0;
inline constexpr double kMinHWidthAngle = 15.0, kMaxHWidthAngle = 90.0;
inline constexpr double kMinHWidthRatio = 0.25, kMaxHWidthRatio = 3.0;
inline constexpr double kMinDeformValue = patch::Settings::kMinDeformValue,
                        kMaxDeformValue = patch::Settings::kMaxDeformValue;
inline constexpr double kMinImplicitPullback = 0.0, kMaxImplicitPullback = 10.0;
inline constexpr double kMinFootSoftness = 0.0, kMaxFootSoftness = patch::Settings::kMaxFootSoftness;
inline constexpr int kMaxIsolines = 30;
// The domain: the limits of patch::Settings; the fit's tolerances are shown
// from the smallest value a logarithmic slider is given (below: typed).
inline constexpr double kMaxMinBulge = patch::Settings::kMaxMinBulge;
inline constexpr double kMinHoleScale = patch::Settings::kMinHoleScale;
inline constexpr double kMaxMeshAngle = patch::Settings::kMaxMeshAngle;
inline constexpr double kMinMeshArea = patch::Settings::kMinMeshArea, kMaxMeshArea = patch::Settings::kMaxMeshArea;
inline constexpr int kMaxFitIterations = patch::Settings::HoleFit::kMaxIterations;
inline constexpr int kMaxFitStride = patch::Settings::HoleFit::kMaxStride;
inline constexpr double kMinFitDamping = patch::Settings::HoleFit::kMinDamping,
                        kMaxFitDamping = patch::Settings::HoleFit::kMaxDamping;
inline constexpr double kMinFitTolerance = 0.0, kMaxFitTolerance = 1.0;

// Limits of the controls of the constrained ribbons.
inline constexpr double kMinAlpha = 0.1, kMaxAlpha = 3.0;        // constant scaling of all sides
inline constexpr double kMinBeta = -0.5, kMaxBeta = 0.5;         // constant shearing of all sides
inline constexpr double kMinNg1Tolerance = 0.001, kMaxNg1Tolerance = 5.0;  // degrees
inline constexpr int kMaxNg1Refinements = 6;

inline const af::Vec3 kDomainBackground{0.13, 0.14, 0.17};
inline const af::Vec3 kDomainColor{1.0, 1.0, 1.0};
inline const af::Vec3 kNeutralColor{0.85, 0.85, 0.85};  // sides of a patch whose colours mean something else
inline const af::Vec3 kSideColor{1.0, 0.45, 0.7};       // the selected side, in the domain, where sides have no colours of their own
// The parametric medial axis under the template: dark, on the light surface
// and on the white domain.
inline const af::Vec3 kSurfaceAxisColor{0.2, 0.2, 0.2};
inline const af::Vec3 kDomainAxisColor{0.2, 0.2, 0.2};
inline const af::Vec3 kPickColor{1.0, 0.0, 0.0};        // the point picked to examine

inline constexpr const char* kHelp =
    "The sidebar: tabs - Patch (type, resolution, template, blending), Inspect "
    "(iso-lines, medial template, Pick & Examine) and View (what is drawn, "
    "shading, sizes and colours); for patches over the curved domain also "
    "Domain (the simplified domain, how the domain is generated), Parameters "
    "(the local parameters s and h, h-widths, deformation) and Ribbons (how "
    "the file is read, ribbon multipliers, constrained ribbons). The groups "
    "in a tab fold when their header is clicked. The selected control point "
    "or control vector is shown under the tabs, whatever tab is open.\n\n"
    "Views: drag rotates, right-drag pans, the wheel zooms - in the main view "
    "and in the Domain window alike.\n\n"
    "Sliders: double-click one to type its value (Enter applies it, Escape "
    "drops it).\n\n"
    "Configuration: File > Save configuration writes how the applet is set - "
    "the settings of the patch, what is per side (manual h-widths, "
    "deformations, constrained ribbons, a domain edited by hand), what is "
    "shown, the display options, the cameras - as a .json file; Load "
    "configuration, or dropping the file onto the window, applies it to what "
    "is shown. What does not fit the patch, and an option that this version "
    "of the applet does not know, is left out by itself and listed among the "
    "messages; the rest applies. The control points are not in it: File > "
    "Export writes the patch.\n\n"
    "Camera views: \"Camera views\" in the View tab keeps the camera under a "
    "name; a click on the name goes back to it, also after another file was "
    "opened (View > Camera views does the same from the menu).\n\n"
    "Editing: Shift-click a control point, then Shift-drag one of the arrows "
    "to move it along an axis, or Ctrl-drag (Cmd-drag on macOS) to move it in "
    "the screen plane. Shift-click empty space to deselect. On touch screens "
    "turn on \"Tap selects\" (View tab).\n\n"
    "Keys, as in the other applets:\n"
    "  P  plain shading           M  mean curvature     G  Gauss curvature\n"
    "  Q  the colours of a curvature or other field: continuous, quantized,\n"
    "     striped (+ - twice / half as many steps)\n"
    "  L  slicing (+ - denser / sparser, * along the view)\n"
    "  I  isophotes               E  environment\n"
    "  S  solid                   W  wireframe\n"
    "  C  control nets: hidden, boundary control polygons, full\n"
    "  T  transparent surface (+ - change its opacity)\n"
    "  H  white background        O  orthographic view\n"
    "  X Y Z  look along an axis (with Shift: from the other side)\n"
    "  F  fit the view            ?  this help\n"
    "  Ctrl+O  open a file\n\n"
    "Inspecting: Shift+Left and Shift+Right select the previous and the next "
    "side. Tick what to see as iso-lines, on the surface and in the "
    "Domain window: the distance parameter h and the side parameter s of the "
    "selected side, of its neighbours (-1, +1) or of all sides, the blend "
    "functions and the deficiency of their sum. Lines of the selected side "
    "are drawn in the full colour, those of other sides lighter. The levels "
    "are evenly spaced, or the values you list.\n\n"
    "S-patch (.sp files): a control net with one point per index, all of which "
    "can be dragged. Biharmonic S-patch: the S-patch made from the first two "
    "rows of a Generalized Bezier net, which are its control points; the "
    "S-patch net that follows from them is drawn fainter (\"S-patch net\" in "
    "the Patch tab). The (?) beside Type describes every type.\n\n"
    "Biharmonic: the biharmonic surface over the curved domain. "
    "It takes the boundary curves and the cross-derivatives of the ribbons as "
    "boundary conditions and is not blended from control points: it has the "
    "local parameters s and h, but no blend functions.\n\n"
    "Template GBS and Hybrid GBS: patches over the curved domain with interior "
    "control points, which belong to the medial-axis template of the domain "
    "(\"Template depth\" in the Patch tab). The Template patch has its own "
    "control net and approximates the ribbons; the Hybrid patch keeps the "
    "ribbons and interpolates them. The interior control points are computed "
    "(Interior; for the smoothing, its order, the layout its weights "
    "are computed in and the operator can be chosen, and a fit to a guide "
    "can hold the net smooth) until you drag one: it then stays where you put it, shown in "
    "white, and the others follow. \"Reset interior points\" forgets that.\n\n"
    "Constrained ribbons (patches over the curved domain, ribbons with two "
    "rows): a ribbon only fixes the tangent plane along its side. Within that "
    "plane the cross-derivative can be scaled (alpha) and sheared (beta) along "
    "the side, which changes the patch but not its G1 connection to the "
    "neighbouring surface. Switch on \"Control vectors\": each arrow is the "
    "cross-derivative at one place of a side, from the boundary to the second "
    "control row, on a translucent piece of the tangent plane it is confined "
    "to. Shift-click its tip and drag it like a control point; it "
    "stays in that plane (\"Pinned ends\": which vectors at the ends of a side "
    "stay put). The net drawn for a scaled or sheared side is that of its "
    "constrained ribbon; \"Input ribbons\" also shows the ribbon it was given "
    "and lets that be edited. \"Initial placement\" sets alpha and beta of "
    "all sides from the h-isolines of the domain; the two sliders set them "
    "constant; \"+d\" and \"+k\" in the list of sides give a side more control "
    "vectors (a higher degree, more knots). "
    "The simplified domain can be set by hand: \"Edit\" in the Domain window "
    "gives its lines, parabolas, circles and ellipses handles, which Shift-drag moves "
    "(\"Reset\" fits them again). "
    "Exact (G1) ribbons have a raised degree, Approximate (NG1) ones keep "
    "degree and knots and deviate from the tangent plane by the angle shown.\n\n"
    "Pick & Examine: with it switched on, click a point of the patch - on the "
    "surface or in the Domain window - to read the values there: s and h of "
    "every side, the sum of the blend functions of each side without and with "
    "the weights mu, the latter also normalized (divided by the sum over all "
    "sides), the weight deficiency and the blend of the selected control "
    "point. Dragging still moves the view.\n\n"
    "Colours: every side has its own colour for its control points, control "
    "net, ribbon and boundary curve. In a Generalized Bezier net and in the "
    "medial template, where the sides share points, the colour tells the "
    "role: corner blocks red, the outer two rows green, the interior yellow, "
    "the middle row blue. Sizes and colours can be changed in the View tab.\n\n"
    "Control nets (View tab): hidden, the boundary control polygons only, or "
    "the full nets; under that choice, a switch for every other net of the "
    "patch (template net, S-patch net, control vectors, input ribbons), each "
    "shown or not on its own, also while the control nets are hidden.\n\n"
    "Files: curve loops (.lop), Generalized Bezier nets (.gbp), S-patch nets (.sp), ribbon files "
    "(.mgbs .gbs .ngbs .cgb .mlp); meshes (.obj .ply .stl .off) and Bezier surfaces "
    "(.bzr) are shown as in a plain viewer. Drop a file onto the page or use "
    "File > Open. File > Recent lists the files opened lately, also in earlier "
    "sessions; they are kept on this computer only.\n\n"
    "Scripting: everything here can also be done by commands, from Python, "
    "Julia or JavaScript. In the browser, add ?python to the address of the "
    "page for a Python console in which app is this applet; app.help() says "
    "how a command is called and lists them, app.help(\"patch.set\") "
    "describes one with its arguments and an example.";

// What the applet is made of and on what terms; the notices themselves are in
// licenses.txt, which the build writes from LICENSES/ and publishes beside
// the page.
inline constexpr const char* kAbout =
    "applet-multisided - view, edit and inspect a multi-sided surface patch.\n"
    "https://github.com/VaitkusM/applet-multisided\n\n"
    "NOT FREE FOR COMMERCIAL USE. The domains of the patches are meshed by "
    "Triangle (J. R. Shewchuk), which is free for private, research and "
    "institutional use and may be part of a commercial system only by "
    "arrangement with its author.\n\n"
    "The applet's own code is under the MIT licence. It is built from: "
    "applet-framework (MIT) with Dear ImGui (MIT), nlohmann/json (MIT), stb "
    "(MIT / public domain), GLFW (zlib; in the browser emscripten-glfw, "
    "Apache-2.0, and the Emscripten run-time library, MIT / NCSA); "
    "transfinite and libgeom by Peter Salvi (MIT), whose reference "
    "implementation the biharmonic S-patch follows; libcdgbs by Marton Vaitkus "
    "(MIT according to its README); OpenMesh (BSD 3-Clause); Eigen (MPL 2.0); "
    "Triangle (Shewchuk's licence, see above).\n\n"
    "The licence notices: the file licenses.txt beside this page, or the "
    "folder LICENSES of the repository.";

}  // namespace ms
