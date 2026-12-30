// patchcli — load a patch file, evaluate it and report; the command-line
// face of patchcore, used for timing and for comparing the desktop build with
// the WebAssembly build (run that one with node).
#include <patch/evaluator.hh>

#include <af/geom/mesh_io.hh>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iterator>
#include <sstream>
#include <string>

namespace {

const char* const kUsage =
    "usage: patchcli <file> [options]\n"
    "  <file>               .lop, .gbp, .sp, .mgbs, .gbs, .ngbs, .cgb or .mlp\n"
    "  --type <t>           sb | gc | mp | cr | c0 | elastic | harmonic | gb | hybridgb | spatch |\n"
    "                       bspatch | cdgbs | template | hybrid | biharmonic\n"
    "                       (default: the model's default type; the last four generate\n"
    "                       the ribbons of a curve loop first)\n"
    "  --depth <n>          template, hybrid: depth of the template, 4 ... 10 (default:\n"
    "                       4, for hybrid the smallest that has room for the ribbons)\n"
    "  --smoothing <k>      template, hybrid: order of the smoothing of the interior\n"
    "                       control points, 1 ... 3 (default 3)\n"
    "  --weights maxima|vertices|fit|nodes  ... and the layout its weights are computed in:\n"
    "                       the interior vertices at the maxima of the blending functions,\n"
    "                       all at the template vertices, the control net of the domain\n"
    "                       in the basis of the template patch, or the nodes of the basis\n"
    "                       functions (default maxima)\n"
    "  --operator meanvalue|thinplate  ... and what sets the interior control points in\n"
    "                       that layout: the mean value Laplacian or the thin-plate spline\n"
    "                       (default meanvalue)\n"
    "  --interior smoothing|elevation|gbs|biharmonic  template, hybrid: how the interior\n"
    "                       control points are set (default smoothing)\n"
    "  --guide-smooth <w>   the fits to a guide (gbs, biharmonic): hold the control net\n"
    "                       smooth with this weight, instead of near the smoothing\n"
    "  --res <n>            resolution (default 30)\n"
    "  --template <depth>   cdgbs: also build the medial template\n"
    "  --hwidths off|auto|knots  cdgbs: the h-widths (default auto; knots: towards a\n"
    "                       neighbour, its knot span at the shared corner)\n"
    "  --merge-angle <deg>  sides join smoothly where the boundary turns by less than\n"
    "                       this angle, 0 ... 45 (default 5)\n"
    "  --c0-merge           keep the control points at the merged corners: the sides as\n"
    "                       given, with a crease across the joint (default: C1, the\n"
    "                       column at the joint dropped)\n"
    "  --c2-merge           join the merged sides C2: as C1, and the two columns next to a\n"
    "                       joint become one (sides of degree 2: as C1)\n"
    "  --compatible-derivatives  change the ribbons that meet at a corner so that the end of\n"
    "                       the second row of each is on the control point next to the\n"
    "                       corner of the other's curve (equal degrees; else in proportion)\n"
    "  --compatible-twists  ... and so that their twists there are the same vector (their\n"
    "                       twist points one point), each giving way by half\n"
    "  --no-merge           read every ribbon of the file as a side (default: sides that\n"
    "                       join smoothly are read as one, a hole without a corner as\n"
    "                       one closed side)\n"
    "  --domain-shape <s>   the patches over the curved domain: curved (default), polygonal\n"
    "                       (straight sides; lengths and corner angles of the boundary) or\n"
    "                       regular (a regular polygon); a polygon needs three sides or\n"
    "                       more and no holes\n"
    "  --simple-domain      the patches over the curved domain: the simplified domain, of\n"
    "                       straight lines, parabolas and circles or ellipses\n"

    "  --min-bulge <x>      with --simple-domain or --implicit: a side becomes a parabola if\n"
    "                       it curves in by this fraction of its chord, 0 ... 2 (default 0.1)\n"
    "  --min-reverse-bulge <x>  ... and a reversed parabola if it curves out of the domain\n"
    "                       by this fraction, 0 ... 2 (default 0.01)\n"
    "  --min-ellipse <x>    ... and a hole an ellipse instead of a circle if the major axis of\n"
    "                       its best ellipse differs from the diameter of its circle by more\n"
    "                       than this fraction, 0 ... 10 (default 0.05)\n"
    "  --no-arclength       the patches over the curved domain: the samples of the boundary\n"
    "                       by the parameter of the curves (default: by arc length)\n"
    "  --uniform-holes      ... the holes sampled by the parameter of their curves, as many\n"
    "                       samples on every side of a hole; with --implicit the s of a hole\n"
    "                       is then the angle around it, without a crease at the samples\n"
    "  --holes projected|scaled|fitted  ... where the holes are in the domain (default fitted)\n"
    "  --hole-scale <x>     with --holes scaled: 0.05 ... 1 (default 0.7)\n"
    "  --fit-iterations <n>, --fit-damping <x>, --fit-step-tolerance <x>,\n"
    "  --fit-cost-tolerance <x>, --fit-absolute, --fit-rotate, --fit-diameter-stride <n>\n"
    "                       with --holes fitted: the solve (defaults 100, 0.001, 1e-9, 1e-13,\n"
    "                       relative residuals, no rotation, 5)\n"
    "  --mesh-angle <deg>   ... the smallest angle of the triangles of the domain mesh,\n"
    "                       0 ... 33 (default 25; 0: no bound)\n"
    "  --mesh-area <x>      ... their largest area, as a multiple of the equilateral triangle\n"
    "                       of the boundary's edge length, 0.05 ... 20 (default 1)\n"
    "  --implicit euc|alg|rad  the same: implicit local parameters on the simplified domain,\n"
    "                       with the distance from a parabola measured this way\n"
    "  --segment-distance   with --implicit: the distance from a straight side is the Euclidean\n"
    "                       one from the segment (default: the smooth one, twice differentiable)\n"
    "  --straightened       with --implicit alg or rad: the distance from a parabola that bulges\n"
    "                       out of the domain as that from a straight side in a picture in which\n"
    "                       the arc is straight (default: the capped distance of the note, which\n"
    "                       the four options after the next are for)\n"
    "  --reversed-reach <x> ... beyond this fraction of the length of the control polygon of the\n"
    "                       arc, the distance from its chord: 0.05 ... 10 (default 0.75)\n"
    "  --faded-continuation ... and the arc goes on beyond its ends with its curvature faded out\n"
    "                       (default: into its tangent there, which makes the distance ripple)\n"
    "  --sinus-caps         with --implicit alg or rad: beyond the ends of a parabola that bulges\n"
    "                       out of the domain, the caps of the note on such parabolas (default:\n"
    "                       blended into the distance from the end, as for the other sides)\n"
    "  --quarter-overlap    ... where the caps of its two ends overlap, the rule of the note, by\n"
    "                       quarters; a parabola with a zone node in the domain is then pulled\n"
    "                       towards its chord (default: one blend by the two normals)\n"
    "  --seam-band <deg>    ... its distance sqrt(q^2 + delta^2) blended into q in a band of this\n"
    "                       angle next to the strip of the arc, 1 ... 90 (default 6)\n"
    "  --delta-power <p>    ... or (q^p + delta^p)^(1/p) instead: 2 (the note's), 4, 6 or 8\n"
    "  --pullback <x>       with --implicit and h-widths: 0 ... 10 (default 2)\n"
    "  --far-sides pullback|m8  ... which sides it takes as far: all but the two neighbours\n"
    "                       of the side, or all but the two sides on either side of it\n"
    "                       (default pullback)\n"
    "  --hole-distance euc|alg|grad|rad  with --implicit: the distance from a hole: Euclidean,\n"
    "                       algebraic, algebraic over its gradient, or simple radial\n"
    "                       (default rad)\n"
    "  --hole-weight partner|square  with --implicit: what a hole counts for in h:\n"
    "                       1 / (d (d + r)), or 1 / d^2 with the root of h of the hole\n"
    "                       (default partner)\n"
    "  --hole-partner <x>   that r as a multiple of the radius of the hole, 0 ... 10\n"
    "                       (default 1)\n"
    "  --cut-fade <x>       with --implicit: the h-widths taken up gradually between 1 and\n"
    "                       1 - x, 0 ... 1 (default 0: off)\n"
    "  --angle-corners      with --implicit: in h, a corner of the perimeter counts by the angle\n"
    "                       under which the point sees its two sides (default: off)\n"
    "  --line-order <k>, --parabola-order <k>, --cut-fade-order <k>\n"
    "                       with --implicit: the smoothness order, 1 ... 6, of the blend at the\n"
    "                       end of a straight side, at the end of a parabola (alg, rad) and of\n"
    "                       --cut-fade (defaults 2, 2, 1)\n"
    "  --calibration-order <k>\n"
    "                       with --calibrated-s: how many times continuously differentiable the factor\n"
    "                       is, 2 ... 6 (default 2)\n"
    "  --foot-s             with --implicit: s of a side mixed with the parameter of its\n"
    "                       point nearest to the point (default: the blended s alone)\n"
    "  --confocal-s         ... or with the confocal parameter of a parabolic side (one\n"
    "                       expression; next to the side the same)\n"
    "  --confocal-bezier-s  ... or, on the sides whose blended s runs badly, mixed with that\n"
    "                       confocal parameter by the weight 2 s (1 - s)\n"
    "  --confocal-shepard-s ... or, on those sides, 0, that confocal parameter (as it is) and 1\n"
    "                       on the previous side, the side and the next, by their distances to\n"
    "                       the power -p\n"
    "  --deviation-threshold <x>  with the two before: the sides whose blended s is further\n"
    "                       than this from the side's own parameter, 0 ... 1 (default 0.2;\n"
    "                       0: every side)\n"
    "  --shepard-power <p>  with --confocal-shepard-s: 0.5 ... 8 (default 2)\n"
    "  --calibrated-s       ... or the blended s with one distance scaled by a factor along the side\n"
    "                       that makes it the side's parameter on the side (the parabolas that bulge in)\n"
    "  --reparameterize parabola|arc|ribbon\n"
    "                       with --implicit: s of every side through a spline of one variable\n"
    "                       fitted so that on the side it is the parameter of the side's own\n"
    "                       curve, its arc length, or the parameter of the ribbon's curve\n"
    "  --foot-softness <x>  with --foot-s or --confocal-s: 0 ... 2 (default 0.5)\n"
    "  --arc-s              ... that parameter by arc length along the side\n"
    "  --blend-power <k>    ... the exponent of its weight against the blended s,\n"
    "                       0.25 ... 4 (default 1)\n"
    "  --fit-by-distance    with --simple-domain or --implicit: the parabolas fitted to the\n"
    "                       shape of the sides (default: to their samples at given parameters)\n"
    "  --arc-samples        ... the samples of a parabolic side at equal arc lengths\n"
    "                       (default: at uniform parameters)\n"
    "  --deform <v>         the patches over the curved domain: deform the local parameters,\n"
    "                       -0.25 ... 1 (0.5 changes nothing; default: not deformed)\n"
    "  --alpha <a>, --beta <b>  constrained ribbons: constant scaling and shearing of\n"
    "                       the cross-derivatives of all sides (default 1, 0)\n"
    "  --place alphabeta|alpha  constrained ribbons: initial placement of the ribbons,\n"
    "                       setting alpha and beta or alpha only (after --alpha, --beta)\n"
    "  --pins 0|1|2         what --place leaves alone at the ends of a side: nothing, the\n"
    "                       cross-derivatives at the corners, those and the twists (default 0)\n"
    "  --form g1|ng1        constrained ribbons: exact, with the degree raised, or\n"
    "                       approximate with the degree kept (default g1)\n"
    "  --out <mesh.obj>     write the surface mesh\n"
    "  --domain-out <d.obj> write the domain mesh, with the field (if any) as height\n"
    "  --export <file>      write the patch as it is evaluated, in the format of the file's\n"
    "                       extension: .mgbs, .gbs (the ribbons the patch is blended with:\n"
    "                       constrained ones as they are built), .ngbs (the ribbons as given,\n"
    "                       with the scalar functions of the constraints and the h-widths of\n"
    "                       the sides as their h-splits) or .dom (the curves\n"
    "                       of the simplified or polygonal domain); may be given several times\n"
    "  --field <f>          s<i> | h<i> | blend<i> for side i of loop 0, or deficiency:\n"
    "                       print its range\n"
    "  --repeat <n>         time the best of n evaluations (default 1)\n";

struct TypeName {
  const char* name;
  patch::PatchType type;
};
const TypeName kTypes[] = {{"sb", patch::PatchType::SideBased},
                           {"gc", patch::PatchType::GeneralizedCoons},
                           {"mp", patch::PatchType::Midpoint},
                           {"cr", patch::PatchType::CompositeRibbon},
                           {"c0", patch::PatchType::C0Coons},
                           {"elastic", patch::PatchType::Elastic},
                           {"harmonic", patch::PatchType::Harmonic},
                           {"gb", patch::PatchType::GeneralizedBezier},
                           {"hybridgb", patch::PatchType::HybridGB},
                           {"spatch", patch::PatchType::SPatch},
                           {"bspatch", patch::PatchType::BiharmonicSPatch},
                           {"cdgbs", patch::PatchType::CurvedDomainGBS},
                           {"template", patch::PatchType::TemplateGBS},
                           {"hybrid", patch::PatchType::HybridGBS},
                           {"biharmonic", patch::PatchType::CurvedDomainBiharmonic}};

const char* nameOf(patch::PatchType type) {
  return std::find_if(std::begin(kTypes), std::end(kTypes), [&](const TypeName& t) { return t.type == type; })->name;
}

// "s2" -> {S, side 2} etc.
patch::FieldId parseField(const std::string& text) {
  using patch::FieldId;
  if (text == "deficiency") return {FieldId::Deficiency};
  const std::pair<const char*, FieldId::Kind> kinds[] = {
      {"blend", FieldId::SideBlend}, {"s", FieldId::S}, {"h", FieldId::H}};
  for (const auto& [prefix, kind] : kinds) {
    const std::string p = prefix;
    if (text.compare(0, p.size(), p) == 0 && text.size() > p.size())
      return {kind, 0, std::atoi(text.c_str() + p.size())};
  }
  throw af::Error("unknown field '" + text + "'");
}

void writeFile(const std::string& path, const std::string& data) {
  std::ofstream out(path, std::ios::binary);
  if (!(out << data)) throw af::Error("cannot write " + path);
}

int run(int argc, char** argv) {
  std::string file, out, domainOut, field, type, hWidths = "auto", place, form = "g1", deform, weights = "maxima", smoothingOperator = "meanvalue",
              interiorKind = "smoothing", guideSmooth;
  std::vector<std::string> exports;  // --export
  int resolution = 30, repeat = 1, templateDepth = 0, patchDepth = 0, smoothing = 3;
  double alpha = 1.0, beta = 0.0;
  int pins = 0;  // of the placement: Evaluator::placeRibbons
  bool constant = false, simpleDomain = false, merge = true;
  patch::Settings::DomainShape domainShape = patch::Settings::DomainShape::Curved;
  std::string implicit;  // --implicit
  double pullback = patch::Settings().implicitPullback, footSoftness = patch::Settings().implicitFootSoftness;
  double mergeAngle = patch::kMergeAngleDefault;
  // The settings of the domain, as given (the rest of `settings` is made later).
  patch::Settings domain;
  // A number of an option, within its range (`whole`: an integer).
  const auto number = [](const std::string& text, const std::string& option, double min, double max, bool whole = false) {
    char* end = nullptr;
    const double x = std::strtod(text.c_str(), &end);
    if (end == text.c_str() || *end != 0 || !(x >= min && x <= max) || (whole && x != std::floor(x))) {
      std::ostringstream message;
      message << option << " takes " << (whole ? "a whole number" : "a number") << " from " << min << " to " << max;
      throw af::Error(message.str());
    }
    return x;
  };
  int mergeContinuity = 1;
  bool compatibleTwists = false, compatibleDerivatives = false;
  bool footS = false, confocalS = false, bezierS = false, shepardS = false, calibratedS = false;
  for (int i = 1; i < argc; ++i) {
    const std::string arg = argv[i];
    const auto value = [&]() -> std::string {
      if (i + 1 >= argc) throw af::Error(arg + " needs a value");
      return argv[++i];
    };
    if (arg == "--type") type = value();
    else if (arg == "--res") resolution = int(number(value(), arg, 1, 1000, true));
    else if (arg == "--template") templateDepth = int(number(value(), arg, 0, 10, true));
    else if (arg == "--depth") patchDepth = int(number(value(), arg, 4, 10, true));
    else if (arg == "--smoothing") smoothing = int(number(value(), arg, 1, 3, true));
    else if (arg == "--weights") weights = value();
    else if (arg == "--operator") smoothingOperator = value();
    else if (arg == "--interior") interiorKind = value();
    else if (arg == "--guide-smooth") guideSmooth = value();
    else if (arg == "--hwidths") hWidths = value();
    else if (arg == "--simple-domain") simpleDomain = true;
    else if (arg == "--domain-shape") {
      const std::string shape = value();
      if (shape != "curved" && shape != "polygonal" && shape != "regular") throw af::Error("--domain-shape takes curved, polygonal or regular");
      domainShape = shape == "polygonal" ? patch::Settings::DomainShape::Polygonal
                    : shape == "regular" ? patch::Settings::DomainShape::Regular
                                         : patch::Settings::DomainShape::Curved;
    }
    else if (arg == "--no-merge") merge = false;
    else if (arg == "--c0-merge") mergeContinuity = 0;
    else if (arg == "--c2-merge") mergeContinuity = 2;
    else if (arg == "--compatible-twists") compatibleTwists = true;
    else if (arg == "--compatible-derivatives") compatibleDerivatives = true;
    else if (arg == "--merge-angle") mergeAngle = number(value(), arg, 0.0, patch::kMaxMergeAngle);
    else if (arg == "--implicit") implicit = value();
    else if (arg == "--min-bulge") domain.simpleDomainMinBulge = number(value(), arg, 0.0, patch::Settings::kMaxMinBulge);
    else if (arg == "--min-reverse-bulge") domain.simpleDomainMinReverseBulge = number(value(), arg, 0.0, patch::Settings::kMaxMinBulge);
    else if (arg == "--min-ellipse") domain.simpleDomainMinEllipse = number(value(), arg, 0.0, patch::Settings::kMaxMinEllipse);
    else if (arg == "--far-sides") {
      const std::string which = value();
      if (which != "pullback" && which != "m8") throw af::Error("--far-sides takes pullback or m8");
      domain.implicitFarSides = which == "m8" ? patch::Settings::ImplicitFarSides::M8 : patch::Settings::ImplicitFarSides::Pullback;
    }
    else if (arg == "--hole-distance") {
      const std::string which = value();
      if (which != "euc" && which != "alg" && which != "grad" && which != "rad") throw af::Error("--hole-distance takes euc, alg, grad or rad");
      domain.implicitHoleDistance = which == "euc"    ? patch::Settings::ImplicitHoleDistance::Euclidean
                                    : which == "alg"  ? patch::Settings::ImplicitHoleDistance::Algebraic
                                    : which == "grad" ? patch::Settings::ImplicitHoleDistance::AlgebraicGradient
                                                      : patch::Settings::ImplicitHoleDistance::Radial;
    } else if (arg == "--hole-weight") {
      const std::string which = value();
      if (which != "partner" && which != "square") throw af::Error("--hole-weight takes partner or square");
      domain.implicitHoleWeight = which == "square" ? patch::Settings::ImplicitHoleWeight::Square : patch::Settings::ImplicitHoleWeight::Partner;
    } else if (arg == "--hole-partner") domain.implicitHolePartner = number(value(), arg, 0.0, patch::Settings::kMaxHolePartner);
    else if (arg == "--no-arclength") domain.arcLengthSampling = false;
    else if (arg == "--uniform-holes") domain.uniformHoleSampling = true;
    else if (arg == "--holes") {
      const std::string how = value();
      if (how != "projected" && how != "scaled" && how != "fitted") throw af::Error("--holes takes projected, scaled or fitted");
      domain.holePlacement = how == "projected"   ? patch::Settings::HolePlacement::Projected
                             : how == "scaled" ? patch::Settings::HolePlacement::Scaled
                                               : patch::Settings::HolePlacement::Fitted;
    } else if (arg == "--hole-scale") domain.holeScale = number(value(), arg, patch::Settings::kMinHoleScale, 1.0);
    else if (arg == "--fit-iterations")
      domain.holeFit.iterations = int(number(value(), arg, 0, patch::Settings::HoleFit::kMaxIterations, true));
    else if (arg == "--fit-damping")
      domain.holeFit.damping = number(value(), arg, patch::Settings::HoleFit::kMinDamping, patch::Settings::HoleFit::kMaxDamping);
    else if (arg == "--fit-step-tolerance") domain.holeFit.stepTolerance = number(value(), arg, 0.0, 1.0);
    else if (arg == "--fit-cost-tolerance") domain.holeFit.costTolerance = number(value(), arg, 0.0, 1.0);
    else if (arg == "--fit-absolute") domain.holeFit.relative = false;
    else if (arg == "--fit-rotate") domain.holeFit.rotate = true;
    else if (arg == "--fit-diameter-stride")
      domain.holeFit.diameterStride = int(number(value(), arg, 0, patch::Settings::HoleFit::kMaxStride, true));
    else if (arg == "--mesh-angle") domain.meshMinAngle = number(value(), arg, 0.0, patch::Settings::kMaxMeshAngle);
    else if (arg == "--mesh-area")
      domain.meshAreaFactor = number(value(), arg, patch::Settings::kMinMeshArea, patch::Settings::kMaxMeshArea);
    else if (arg == "--pullback") pullback = number(value(), arg, 0.0, 10.0);
    else if (arg == "--cut-fade") domain.implicitCutFade = number(value(), arg, 0.0, 1.0);
    else if (arg == "--line-order") domain.implicitLineOrder = int(number(value(), arg, 1, patch::Settings::kMaxBlendOrder, true));
    else if (arg == "--parabola-order") domain.implicitParabolaOrder = int(number(value(), arg, 1, patch::Settings::kMaxBlendOrder, true));
    else if (arg == "--cut-fade-order") domain.implicitCutFadeOrder = int(number(value(), arg, 1, patch::Settings::kMaxBlendOrder, true));
    else if (arg == "--calibration-order")
      domain.implicitCalibrationOrder = int(number(value(), arg, 2, patch::Settings::kMaxCalibrationOrder, true));
    else if (arg == "--segment-distance") domain.implicitSmoothLines = false;
    else if (arg == "--straightened") domain.implicitReversedDistance = patch::Settings::ImplicitReversedDistance::Straightened;
    else if (arg == "--reversed-reach") {
      domain.implicitReversedDistance = patch::Settings::ImplicitReversedDistance::Straightened;
      domain.implicitReversedReach = number(value(), arg, patch::Settings::kMinReversedReach, patch::Settings::kMaxReversedReach);
    }
    else if (arg == "--faded-continuation") {
      domain.implicitReversedDistance = patch::Settings::ImplicitReversedDistance::Straightened;
      domain.implicitReversedContinuation = patch::Settings::ImplicitReversedContinuation::Faded;
    }
    else if (arg == "--sinus-caps") domain.implicitReversedCap = patch::Settings::ImplicitReversedCap::Sinus;
    else if (arg == "--quarter-overlap") domain.implicitReversedOverlap = patch::Settings::ImplicitReversedOverlap::Quarters;
    else if (arg == "--seam-band") {
      domain.implicitReversedSeam = patch::Settings::ImplicitReversedSeam::Band;
      domain.implicitSeamBand = number(value(), arg, patch::Settings::kMinSeamBand, patch::Settings::kMaxSeamBand);
    } else if (arg == "--delta-power") {
      const int power = int(number(value(), arg, patch::Settings::kMinDeltaPower, patch::Settings::kMaxDeltaPower));
      domain.implicitReversedSeam = patch::Settings::ImplicitReversedSeam::Power;
      domain.implicitDeltaPower = power + power % 2;
    }
    else if (arg == "--angle-corners") domain.implicitCornerAngles = true;
    else if (arg == "--foot-s") footS = true;
    else if (arg == "--confocal-s") confocalS = true;
    else if (arg == "--confocal-bezier-s") bezierS = true;
    else if (arg == "--confocal-shepard-s") shepardS = true;
    else if (arg == "--calibrated-s") calibratedS = true;
    else if (arg == "--deviation-threshold") domain.implicitDeviationThreshold = number(value(), arg, 0.0, 1.0);
    else if (arg == "--reparameterize") {
      const std::string kind = value();
      if (kind != "parabola" && kind != "arc" && kind != "ribbon") throw af::Error("--reparameterize takes parabola, arc or ribbon");
      domain.implicitReparameterization = kind == "parabola" ? patch::Settings::ImplicitReparameterization::Parabola
                                          : kind == "arc"    ? patch::Settings::ImplicitReparameterization::ArcLength
                                                             : patch::Settings::ImplicitReparameterization::Ribbon;
    } else if (arg == "--shepard-power")
      domain.implicitShepardPower = number(value(), arg, patch::Settings::kMinShepardPower, patch::Settings::kMaxShepardPower);
    else if (arg == "--arc-s") domain.implicitArcLength = true;
    else if (arg == "--blend-power")
      domain.implicitBlendPower = number(value(), arg, patch::Settings::kMinBlendPower, patch::Settings::kMaxBlendPower);
    else if (arg == "--fit-by-distance") domain.simpleDomainFit = patch::Settings::ParabolaFit::Distance;
    else if (arg == "--arc-samples") domain.simpleDomainArcSamples = true;
    else if (arg == "--foot-softness") footSoftness = number(value(), arg, 0.0, patch::Settings::kMaxFootSoftness);
    else if (arg == "--deform") deform = value();
    else if (arg == "--alpha" || arg == "--beta") {
      (arg == "--alpha" ? alpha : beta) = number(value(), arg, -1e6, 1e6);
      constant = true;
    } else if (arg == "--place") place = value();
    else if (arg == "--pins") pins = int(number(value(), arg, 0, 2, true));
    else if (arg == "--form") form = value();
    else if (arg == "--out") out = value();
    else if (arg == "--domain-out") domainOut = value();
    else if (arg == "--export") {
      const std::string to = value();
      const std::string format = af::formatOf(to);
      if (format != "dom" && !patch::isSaveFormat(format)) throw af::Error("--export takes a file name that ends in .mgbs, .gbs, .ngbs or .dom");
      exports.push_back(to);
    }
    else if (arg == "--field") field = value();
    else if (arg == "--repeat") repeat = int(number(value(), arg, 1, 1000000, true));
    else if (arg[0] != '-' && file.empty()) file = arg;
    else throw af::Error("unexpected argument '" + arg + "'\n" + kUsage);
  }
  if (file.empty()) throw af::Error(kUsage);

  std::ifstream in(file, std::ios::binary);
  if (!in) throw af::Error("cannot read " + file);
  const std::string data((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
  patch::PatchModel model = patch::load(data, af::formatOf(file));
  std::string mergeNote;
  const int mergedCorners = merge ? patch::mergeSmoothCorners(model, &mergeNote, mergeAngle, mergeContinuity) : 0;
  const patch::CornerReport corners = patch::compatibleCorners(model, compatibleTwists, compatibleDerivatives);


  patch::Settings settings = patch::defaults(model);
  if (!type.empty()) {
    const auto named = std::find_if(std::begin(kTypes), std::end(kTypes), [&](const TypeName& t) { return t.name == type; });
    if (named == std::end(kTypes)) throw af::Error("unknown type '" + type + "'");
    const auto offered = [&] {
      const auto types = patch::availableTypes(model);
      return std::find(types.begin(), types.end(), named->type) != types.end();
    };
    if (patch::overCurvedDomain(named->type) && !offered()) patch::generateRibbons(model);
    if (!offered()) throw af::Error(file + " cannot be shown as " + type);
    settings.type = named->type;
    if (!patch::overCurvedDomain(settings.type)) {
      settings.domain = patch::domains(settings.type).front();
      settings.parameterization = patch::parameterizations(settings.type).front();
    }
  }
  settings.resolution = resolution;
  settings.templateSmoothingOrder = smoothing;
  settings.templateDepth = templateDepth;
  {
    using S = patch::Settings;
    if (weights == "maxima") settings.templateWeights = S::TemplateWeights::Maxima;
    else if (weights == "vertices") settings.templateWeights = S::TemplateWeights::Vertices;
    else if (weights == "fit") settings.templateWeights = S::TemplateWeights::DomainFit;
    else if (weights == "nodes") settings.templateWeights = S::TemplateWeights::Nodes;
    else throw af::Error("unknown --weights '" + weights + "'");
    if (smoothingOperator == "meanvalue") settings.templateOperator = S::TemplateOperator::MeanValue;
    else if (smoothingOperator == "thinplate") settings.templateOperator = S::TemplateOperator::ThinPlate;
    else throw af::Error("unknown --operator '" + smoothingOperator + "'");
    if (interiorKind == "smoothing") settings.templateInterior = S::TemplateInterior::Smoothing;
    else if (interiorKind == "elevation") settings.templateInterior = S::TemplateInterior::Elevation;
    else if (interiorKind == "gbs") settings.templateInterior = S::TemplateInterior::GuideGBS;
    else if (interiorKind == "biharmonic") settings.templateInterior = S::TemplateInterior::GuideBiharmonic;
    else throw af::Error("unknown --interior '" + interiorKind + "'");
    if (!guideSmooth.empty()) {
      char* end = nullptr;
      settings.templateGuideSmoothness = std::strtod(guideSmooth.c_str(), &end);
      if (end == guideSmooth.c_str() || *end != 0 || !(settings.templateGuideSmoothness > 0))
        throw af::Error("--guide-smooth takes a number above 0");
      settings.templateGuideSmoothNet = true;
    }
  }
  if (patchDepth != 0) settings.patchDepth = patchDepth;
  else if (settings.type == patch::PatchType::HybridGBS) settings.patchDepth = patch::hybridDepth(model);
  if (hWidths != "off" && hWidths != "auto" && hWidths != "knots") throw af::Error("--hwidths takes off, auto or knots");
  settings.hWidths = hWidths == "off"     ? patch::HWidths::Off
                     : hWidths == "knots" ? patch::HWidths::KnotSpans
                                          : patch::HWidths::Automatic;
  settings.simpleDomain = simpleDomain;
  settings.domainShape = domainShape;
  settings.simpleDomainMinBulge = domain.simpleDomainMinBulge;
  settings.simpleDomainMinReverseBulge = domain.simpleDomainMinReverseBulge;
  settings.simpleDomainMinEllipse = domain.simpleDomainMinEllipse;
  // (With the simplified domain alone as well: it says whether zone nodes are repaired.)
  settings.implicitReversedOverlap = domain.implicitReversedOverlap;
  settings.simpleDomainFit = domain.simpleDomainFit;
  settings.simpleDomainArcSamples = domain.simpleDomainArcSamples;
  settings.arcLengthSampling = domain.arcLengthSampling;
  settings.uniformHoleSampling = domain.uniformHoleSampling;
  settings.holePlacement = domain.holePlacement;
  settings.holeScale = domain.holeScale;
  settings.holeFit = domain.holeFit;
  settings.meshMinAngle = domain.meshMinAngle;
  settings.meshAreaFactor = domain.meshAreaFactor;
  if (!implicit.empty()) {
    if (implicit != "euc" && implicit != "alg" && implicit != "rad") throw af::Error("--implicit takes euc, alg or rad");
    settings.localParameters = patch::Settings::LocalParameters::Implicit;
    settings.implicitDistance = implicit == "euc"   ? patch::Settings::ImplicitDistance::Euclidean
                                : implicit == "alg" ? patch::Settings::ImplicitDistance::Algebraic
                                                    : patch::Settings::ImplicitDistance::Radial;
    settings.implicitPullback = pullback;
    settings.implicitFarSides = domain.implicitFarSides;
    settings.implicitHoleDistance = domain.implicitHoleDistance;
    settings.implicitHoleWeight = domain.implicitHoleWeight;
    settings.implicitHolePartner = domain.implicitHolePartner;
    settings.implicitShepardPower = domain.implicitShepardPower;
    settings.implicitReparameterization = domain.implicitReparameterization;
    settings.implicitDeviationThreshold = domain.implicitDeviationThreshold;
    settings.implicitS = calibratedS ? patch::Settings::ImplicitS::Calibrated
                         : shepardS  ? patch::Settings::ImplicitS::ConfocalShepard
                         : bezierS   ? patch::Settings::ImplicitS::ConfocalBezier
                         : confocalS ? patch::Settings::ImplicitS::Confocal
                         : footS   ? patch::Settings::ImplicitS::Foot
                                   : patch::Settings::ImplicitS::Blended;
    settings.implicitCutFade = domain.implicitCutFade;
    settings.implicitCornerAngles = domain.implicitCornerAngles;
    settings.implicitLineOrder = domain.implicitLineOrder;
    settings.implicitParabolaOrder = domain.implicitParabolaOrder;
    settings.implicitCutFadeOrder = domain.implicitCutFadeOrder;
    settings.implicitCalibrationOrder = domain.implicitCalibrationOrder;
    settings.implicitSmoothLines = domain.implicitSmoothLines;
    settings.implicitReversedCap = domain.implicitReversedCap;
    settings.implicitReversedDistance = domain.implicitReversedDistance;
    settings.implicitReversedReach = domain.implicitReversedReach;
    settings.implicitReversedContinuation = domain.implicitReversedContinuation;
    settings.implicitReversedSeam = domain.implicitReversedSeam;
    settings.implicitSeamBand = domain.implicitSeamBand;
    settings.implicitDeltaPower = domain.implicitDeltaPower;
    settings.implicitArcLength = domain.implicitArcLength;
    settings.implicitBlendPower = domain.implicitBlendPower;
    settings.implicitFootSoftness = footSoftness;
  }
  if (!deform.empty()) {
    char* end = nullptr;
    settings.deformValue = std::strtod(deform.c_str(), &end);
    if (end == deform.c_str() || *end != 0 || !(settings.deformValue >= patch::Settings::kMinDeformValue && settings.deformValue <= patch::Settings::kMaxDeformValue))
      throw af::Error("--deform takes a number from -0.25 to 1");
    settings.deformParameters = true;
  }
  if (form != "g1" && form != "ng1") throw af::Error("unknown form '" + form + "'");
  settings.constraintForm = form == "g1" ? patch::Settings::ConstraintForm::ExactG1
                                         : patch::Settings::ConstraintForm::ApproxNG1;
  if (!place.empty() && place != "alphabeta" && place != "alpha") throw af::Error("unknown placement '" + place + "'");

  // Constrained ribbons: constant scalars, then the initial placement.
  std::vector<patch::Placement> placement;
  if (constant || !place.empty()) {
    patch::Evaluator evaluator;
    if (constant) patch::setConstantScalars(model, *evaluator.evaluate(model, settings), alpha, beta);
    if (!place.empty()) placement = evaluator.placeRibbons(model, settings, place == "alpha", pins);
  }

  // Full evaluations from scratch, then updates as after an interior edit.
  std::shared_ptr<const patch::Evaluation> evaluation;
  double full = INFINITY, interior = INFINITY;
  patch::Evaluator evaluator;
  for (int i = 0; i < std::max(repeat, 1); ++i) {
    evaluation = evaluator.evaluate(model, settings, patch::Change::Everything);
    full = std::min(full, evaluation->seconds);
  }
  for (int i = 0; i < std::max(repeat, 1); ++i)
    interior = std::min(interior, evaluator.evaluate(model, settings, patch::Change::Interior)->seconds);

  const af::TriMesh& mesh = evaluation->surface;
  std::printf("file       %s: %zu loop(s), %zu side(s) in loop 0\n", file.c_str(), model.loops.size(), model.loops[0].size());
  if (mergedCorners > 0) std::printf("merged     %d smooth corner(s)\n", mergedCorners);
  if (corners.corners > 0 && (compatibleTwists || compatibleDerivatives))
    std::printf("corners    %d of %d changed (as given: derivatives off by %.3g, twists by %.3g, relative; rates %.3g to %.3g; moved by up to %.3g)\n",
                corners.changed, corners.corners, corners.derivativeGap, corners.twistGap, corners.rateMin, corners.rateMax, corners.moved);
  if (!mergeNote.empty()) std::printf("note       %s\n", mergeNote.c_str());
  std::printf("type       %s, resolution %d\n", nameOf(settings.type), resolution);
  std::printf("mesh       %zu vertices, %zu triangles\n", mesh.points.size(), mesh.triangles.size());
  std::printf("time       %.3f ms full, %.3f ms interior update\n", 1e3 * full, 1e3 * interior);
  if (evaluation->medialTemplate)
    std::printf("template   %zu segments\n", evaluation->medialTemplate->surfaceSegments.size() / 2);
  for (std::size_t side = 0; side < placement.size(); ++side)
    if (placement[side].placed)
      std::printf("placement  side %zu: alpha %.4f (%.4f ... %.4f), fit error %.2g\n", side, placement[side].meanAlpha,
                  placement[side].minAlpha, placement[side].maxAlpha, placement[side].fitError);
    else std::printf("placement  side %zu: not placed (%s)\n", side, placement[side].note.c_str());
  for (std::size_t side = 0; side < evaluation->constraints.size(); ++side) {
    const patch::Evaluation::Constraint& c = evaluation->constraints[side];
    if (!c.constrained) continue;
    std::printf("constraint side %zu: alpha in [%.4f, %.4f], beta in [%.4f, %.4f]; ribbon of degree %d with %d columns",
                side, c.alphaRange[0], c.alphaRange[1], c.betaRange[0], c.betaRange[1], c.degree, c.columns);
    if (!c.built) std::printf(" - not built, the given ribbon is used");
    else if (!c.exact) std::printf(", tangent plane off by at most %.4g degrees", c.maxAngle);
    std::printf("\n");
  }
  if (evaluation->domainShape != patch::Settings::DomainShape::Curved)
    std::printf("domain     %s polygon of %zu sides\n",
                evaluation->domainShape == patch::Settings::DomainShape::Regular ? "regular" : "polygonal", evaluation->domainPolygon.size());
  else if (!evaluation->domainShapeProblem.empty())
    std::printf("domain     curved, no polygon: %s\n", evaluation->domainShapeProblem.c_str());
  if (const auto& simple = evaluation->simpleDomain) {
    if (simple->applied) {
      const auto parabolas = std::count_if(simple->sides.begin(), simple->sides.end(), [](const auto& side) { return side.parabola; });
      const auto ellipses = std::count_if(simple->holes.begin(), simple->holes.end(), [](const auto& hole) { return hole.ellipse; });
      std::printf("simplified %zu lines, %zu parabolas, %zu circles", simple->sides.size() - std::size_t(parabolas),
                  std::size_t(parabolas), simple->holes.size() - std::size_t(ellipses));
      if (ellipses > 0) std::printf(", %zu ellipses", std::size_t(ellipses));
      std::printf("\n");
    } else {
      std::printf("simplified no\n");
    }
  }
  if (const auto& parameters = evaluation->implicitParameters) std::printf("implicit   %s\n", parameters->applied ? "yes" : "no");
  if (!evaluation->warning.empty()) std::printf("warning    %s\n", evaluation->warning.c_str());

  // A fingerprint of the vertex positions that is sensitive to their order:
  // equal to ~1e-9 between two builds only if the meshes agree to that.
  af::Vec3 digest = af::Vec3::Zero();
  for (std::size_t i = 0; i < mesh.points.size(); ++i) digest += std::cos(double(i)) * mesh.points[i];
  std::printf("digest     %.12g %.12g %.12g\n", digest.x(), digest.y(), digest.z());

  std::vector<double> values;
  if (!field.empty()) {
    values = evaluation->field(parseField(field));
    const auto [min, max] = std::minmax_element(values.begin(), values.end());
    std::printf("field      %s in [%.12g, %.12g]\n", field.c_str(), *min, *max);
  }
  if (!out.empty()) writeFile(out, af::writeOBJ(mesh));
  // An .ngbs file has the h-widths of the patch.
  patch::SaveOptions saveOptions;
  saveOptions.hWidths = evaluation->hWidths;
  saveOptions.automaticHWidths = settings.hWidths == patch::HWidths::Automatic || settings.hWidths == patch::HWidths::Manual;
  saveOptions.hWidthAngle = std::clamp(settings.hWidthAngle, 1.0, 180.0);  // (as they are used)
  saveOptions.hWidthRatio = std::clamp(settings.hWidthRatio, 0.1, 100.0);
  for (const std::string& to : exports) {
    const std::string format = af::formatOf(to);
    writeFile(to, format == "dom"    ? patch::domainFile(*evaluation)
                  : format == "ngbs" ? patch::save(model, format, saveOptions)
                                     : patch::save(patch::blendedModel(model, *evaluation), format));
    std::printf("exported   %s\n", to.c_str());
  }
  if (!domainOut.empty()) {
    af::TriMesh domain{{}, mesh.triangles};
    for (std::size_t i = 0; i < evaluation->domain.size(); ++i)
      domain.points.emplace_back(evaluation->domain[i].x(), evaluation->domain[i].y(), values.empty() ? 0.0 : values[i]);
    writeFile(domainOut, af::writeOBJ(domain));
  }
  return 0;
}

}  // namespace

int main(int argc, char** argv) {
  try {
    return run(argc, argv);
  } catch (const std::exception& e) {
    std::fprintf(stderr, "patchcli: %s\n", e.what());
    return 1;
  }
}
