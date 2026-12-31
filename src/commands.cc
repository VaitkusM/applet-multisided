// The applet's own script commands (patch.*), on top of the framework's.
#include "multisided.hh"

#include "build_info.hh"

namespace ms {

af::Json Multisided::examinationJson() const {
  const auto orNull = [](std::optional<double> value) { return value ? af::Json(*value) : af::Json(); };
  af::Json r;
  r["on"] = examine_;
  r["snap"] = snapPick_;
  r["picked"] = examined_.has_value();
  if (!examined_) return r;
  const Examined& x = *examined_;
  r["vertex"] = x.vertex ? af::Json(*x.vertex) : af::Json();
  r["triangle"] = x.at.triangle;
  r["weights"] = {x.at.weights[0], x.at.weights[1], x.at.weights[2]};
  r["domain"] = {x.domain.x(), x.domain.y()};
  r["position"] = {x.position.x(), x.position.y(), x.position.z()};
  const std::optional<double> plainTotal = x.plainTotal();
  const double blendTotal = x.blendTotal();
  r["sides"] = af::Json::array();
  for (const Examined::Side& side : x.sides)
    r["sides"].push_back({{"s", side.s},
                          {"h", side.h},
                          {"distance", orNull(side.distance)},
                          {"blend", x.hasBlends ? af::Json(side.blend) : af::Json()},
                          {"blendNormalized", orNull(Examined::share(side.blend, blendTotal))},
                          {"plain", orNull(side.plain)},
                          {"plainNormalized", orNull(Examined::share(side.plain, plainTotal))}});
  r["blendTotal"] = x.hasBlends ? af::Json(blendTotal) : af::Json();
  r["plainTotal"] = orNull(plainTotal);
  r["deficiency"] = orNull(x.deficiency());
  r["controlBlend"] = orNull(x.controlBlend);
  r["view"] = af::Json();
  if (!x.view.empty() && evaluation_) {
    af::Json curves = af::Json::array();
    for (const Examined::Curve& curve : x.view)
      curves.push_back({{"loop", curve.entry.loop}, {"side", curve.entry.side}, {"from", curve.entry.from},
                        {"to", curve.entry.to},     {"distance", curve.distance}, {"weight", curve.weight}});
    r["view"] = {{"side", runningIndex(*evaluation_, {x.viewLoop, x.viewSide})}, {"curves", curves}};
  }
  return r;
}

namespace {

// The number of pinned ends a script gives: 0, 1 or 2 (see patch::moveControlVector).
int pinnedEndsOf(const af::Json& value) {
  if (!value.is_number_integer() || value.get<std::int64_t>() < 0 || value.get<std::int64_t>() > 2)
    throw af::Error("pinnedEnds must be 0, 1 or 2");
  return int(value.get<std::int64_t>());
}

}  // namespace

af::Json Multisided::constraintsJson() const {
  const auto vec = [](const af::Vec3& p) { return af::Json{p.x(), p.y(), p.z()}; };
  af::Json r;
  r["form"] = kFormNames[std::size_t(shown_.constraintForm)].key;
  r["sides"] = af::Json::array();
  for (const patch::Evaluation::Constraint& c : evaluation_->constraints) {
    af::Json side{{"loop", c.loop},
                  {"side", c.side},
                  {"ribbon", c.ribbon},
                  {"unavailable", c.unavailable},
                  {"given", c.given},
                  {"constrained", c.constrained},
                  {"alpha", c.alphaRange},
                  {"beta", c.betaRange},
                  {"degree", c.scalars.degree},
                  {"knots", c.scalars.knots},
                  {"alphaCoefficients", c.scalars.alpha},
                  {"betaCoefficients", c.scalars.beta},
                  {"periodic", c.scalars.periodic},
                  {"crossDegree", c.crossDegree},
                  {"built", c.built},
                  {"exact", c.exact},
                  {"maxAngle", c.maxAngle},
                  {"meanAngle", c.meanAngle},
                  {"refinements", c.refinements},
                  {"withinTolerance", c.withinTolerance},
                  {"endDerivativesKept", c.endDerivativesKept},
                  {"ribbons", c.ribbons},
                  {"ribbonDegree", c.degree},
                  {"ribbonColumns", c.columns}};
    side["vectors"] = af::Json::array();
    for (const patch::Evaluation::ControlVector& v : c.vectors)
      side["vectors"].push_back({{"s", v.s},         {"base", vec(v.base)}, {"tip", vec(v.tip)},
                                 {"alpha", v.alpha}, {"beta", v.beta},      {"corner", v.fromEnd == 0},
                                 {"fromEnd", v.fromEnd}});
    r["sides"].push_back(std::move(side));
  }
  r["firstHandle"] = controls_->firstVectorHandle();
  r["handles"] = af::Json::array();
  for (std::size_t k = 0; k < controls_->vectorHandles(); ++k) {
    const auto vector = *controls_->controlVector(controls_->firstVectorHandle() + k);
    r["handles"].push_back({vector.first, vector.second});
  }
  return r;
}

void Multisided::requirePatch() const {
  if (!hasPatch_) throw af::Error("no patch is loaded");
}

SideScope Multisided::parseScope(const af::Json& value) {
  SideScope scope;
  if (value.is_boolean()) {
    scope.selected = value.get<bool>();
    return scope;
  }
  for (const af::Json& item : value) {
    const std::string name = item.get<std::string>();
    if (name == "selected") scope.selected = true;
    else if (name == "previous") scope.previous = true;
    else if (name == "next") scope.next = true;
    else if (name == "all") scope.all = true;
    else throw af::Error("unknown side scope '" + name + "' (selected, previous, next, all)");
  }
  return scope;
}

Levels Multisided::parseLevelSpec(const af::Json& value) {
  Levels levels;
  if (value.is_array()) {
    // (With the digits a level has: std::to_string would print six decimals, 1e-7 as 0.000000.)
    for (const af::Json& v : value) {
      char text[32];
      std::snprintf(text, sizeof text, "%.9g ", v.get<double>());
      levels.list += text;
    }
  } else {
    levels.count = std::clamp(value.get<int>(), 0, kMaxIsolines);
  }
  return levels;
}

void Multisided::syncLevelText() {
  const Levels* all[] = {&inspector_.hLevels,          &inspector_.sLevels,        &inspector_.blendLevels,
                         &inspector_.deficiencyLevels, &inspector_.distanceLevels, &inspector_.weightLevels};
  for (std::size_t i = 0; i < levelText_.size(); ++i) {
    levelText_[i].fill('\0');
    std::strncpy(levelText_[i].data(), all[i]->list.c_str(), levelText_[i].size() - 1);
  }
}

void Multisided::addCommands() {
  af::commands().add("patch.sample", R"(Load one of the bundled samples.
Arguments:
  name: string - "cagd86.gbp", "cagd86.lop", "cagd86.sp", "pocket6sided.lop", "Pocket6.gbp", "patch-1.mgbs", "DoubleVB.gbs", "Pocket.cgb", "pd-pocket.mgbs", "VShape_hole.mgbs", "VShape.ngbs" or "threeloops.mlp"
Example: {"name": "DoubleVB.gbs"})", [this](const af::Json& args, const af::Arrays&) {
    load(sample(args.at("name").get<std::string>()), true);
    requestRedraw();
    return af::Reply{};
  });

  af::commands().add(
      "patch.info",
      R"(Get the patch that is shown and its settings. The surface itself is the mesh "patch" (mesh.get), its control points are the handles of the object "control points" (object.handles, patch.move). An error if no patch is loaded.
Returns:
  file: string - the file it came from
  type: string - the patch type, as patch.set takes it
  types: list of strings - the types this file can be shown as
  category: string - of the type: polygonalRibbons, polygonalControlPoints, curvedRibbons or curvedControlPoints
  domain, parameterization: strings - as patch.set takes them (they count for the types over a polygonal domain)
  resolution: integer
  sides: integer - the number of sides, over all loops
  vertices, triangles: integers - the size of the surface mesh
  handles: integer - the number of control points that can be moved
  transparent: true or false - the surface is transparent (patch.show)
  controlNets: "none", "boundary" or "full" - how much of the control nets is shown, as patch.show takes it
  mergeSmoothCorners: true or false - as patch.set takes it
  mergeAngle: number - as patch.set takes it, in degrees
  mergeContinuity: "c0", "c1" or "c2" - as patch.set takes it
  compatibleTwists, compatibleDerivatives: true or false - as patch.set takes them
  corners: object - the corners of the ribbons as the file has them: count (corners looked at), derivativeGap (how far, at worst, the cross-derivative of a side is from the derivative of its neighbour's curve over that curve's end knot span - for cubic sides: the end of the second row from the neighbour's control point next to the corner -; relative, 0: they agree), twistGap (how far the twists of the two sides are from each other at worst, each at the rate of its ribbon; relative), rateMin and rateMax (the lengths of the cross-derivatives over those of the neighbours' derivatives: 1 where a ribbon reaches as far as the conditions ask), changed (corners where control points were moved) and moved (the farthest a control point was moved)
  mergedCorners: integer - how many sides fewer the patch has because smooth corners were merged when its file was read
  hWidths: list of [previous, next] - the h-widths in effect, per side (curved domain)
  hWidthMode: "off", "automatic", "knotSpans" or "manual" - how they are set: what patch.set takes as hWidths
  hWidthAngle, hWidthRatio, baseRefinedMu, displacement: as patch.set takes them
  deformParameters, deformValue, deformPerSide: as patch.set takes them
  deformValues: list of numbers - the deformation in effect, per side; 0.5 is none
  simpleDomain, localParameters, implicitDistance, implicitReversedDistance, implicitReversedReach, implicitReversedContinuation, implicitReversedCap, implicitReversedOverlap, implicitReversedSeam, implicitSeamBand, implicitDeltaPower, implicitSmoothLines, implicitFarSides, implicitPullback, implicitHoleDistance, implicitHoleWeight, implicitHolePartner, implicitCutFade, implicitCornerAngles, implicitLineOrder, implicitParabolaOrder, implicitCutFadeOrder, implicitCalibrationOrder, implicitS, implicitFootSoftness, implicitArcLength, implicitBlendPower, implicitShepardPower, implicitReparameterization, implicitDeviationThreshold, simpleDomainFit, simpleDomainArcSamples: as patch.set takes them
  implicitParameters: object - with localParameters "implicit" on a curved domain, else nothing: applied (true: the parameters are the implicit ones; false: the harmonic ones), problem (why, if they are the harmonic ones) and sideDeviations (with implicitS "confocalBezier" or "confocalShepard": per side of the perimeter, how far its blended s is from the side's own parameter on the side; the sides above implicitDeviationThreshold have the confocal parameter mixed in; empty otherwise) and sideSplines (with implicitReparameterization: per side of the perimeter, applied - whether its s is re-parameterized - and residual - how far the result is, at worst, from the parameter wanted at the samples of the side; empty otherwise; and sideCalibrations, only with implicitS "calibrated": per side of the perimeter, applied - whether the side takes the calibrated form, a parabola that bulges into the domain - and residual - how far its s is, at worst, from the parameter of the side on the side)
  simpleDomainMinBulge, simpleDomainMinReverseBulge, simpleDomainMinEllipse, arcLengthSampling, uniformHoleSampling, holePlacement, holeScale, holeFit, meshMinAngle, meshAreaFactor: as patch.set takes them (how the curved domain is generated)
  domainShape: "curved", "polygonal" or "regular" - as patch.set takes it; domainShapeApplied: the shape the domain has ("curved" where no polygon could be made, domainShapeProblem then says why); domainPolygon: the corners of the polygon, [x, y] per side of the perimeter (corner k is where side k begins), empty for the curved domain
  simplifiedDomain: object - with simpleDomain or implicit parameters on a curved domain, else nothing: applied (true: the domain is the simplified one; false: the curved one was kept), problem (why, if it was kept), given (true: its curves were set by hand, see patch.set's simpleDomainShape), sides (per side of the perimeter its type, "line" or "parabola", points: the two ends of the line or the three Bezier control points of the parabola, in the domain, and reversed: true for a parabola that bulges out of the domain), repairs (the reversed parabolas that were pulled towards their chords: side; lambda, the factor by which the arc's middle point keeps its distance from the middle of the chord; and the reason, behindNormal - the arc passed behind the normal at one of its own ends - or zoneNode - with implicitReversedOverlap "quarters", a zone node of its distance was in the domain; sides has them as repaired) and holes (per hole the center; ellipse: true if it is an ellipse, false for a circle; radius: of a circle its radius, of an ellipse its major semi-axis; otherRadius: the minor semi-axis, of a circle the radius again; axisAngle: the angle of the major axis from the x axis of the domain, in radians, 0 for a circle; meanRadius: the mean distance of its points from the centre; and clockwise: whether it runs clockwise)
  domainEdit: object - on (the simplified domain is being edited in the Domain window, patch.show) and handles: while it is, for each handle its kind ("corner": where a side of the perimeter begins; "middle": the middle control point of a side, or the middle of a straight one; "center", "radius" and "otherRadius": the centre of a hole and the ends of its two axes - of a circle the points to its right and above it), index (the side, or the hole), position ([x, y] in the domain) and pixel ([x, y] in the window, where Shift-drag takes it)
  spatchNet: object with depth and points - the S-patch net of a biharmonic S-patch (that type only)
  medialTemplate: object with depth, ofPatch, views, vertices and segments - the medial template that is shown (patch.show), if one is: its depth, whether it is the one the patch is built on, where it is drawn (a list of "3d", "2d"), and how much is drawn
  templateOverlays: object - what is drawn to compare the template with: for each of "mat", "previousDepth", "base", "maxima", "domainFit" and "nodes" that is, the list of views ("3d", "2d") it is drawn in
  depth, templateType, interior, smoothingOrder, smoothingAt, smoothingOperator, guideSmoothNet, guideSmoothness: as patch.set takes them (the types with a template only, as the next three)
  netPoints: integer - control points of the template net
  interiorPoints: integer - those of them that can be placed
  placedPoints: integer - those placed by hand
  constraintForm, ng1Tolerance, ng1Refinements, ng1KeepEndDerivatives: as patch.set takes them
  constrainedSides: integer - sides whose ribbon is scaled or sheared (patch.constraints)
  deficiency: [min, max] - of the weight deficiency while its iso-lines are shown, else nothing
  distortionField: null, or while one of the maps of distortion is the field shown (style.set {"shading": "field", "field": "conformal" | "arap" | "sideConformal" | "sideArap"}) {field, made: boolean, onDomain: whether the domain view shows it too, problem: why there is none, side: the selected side for "sideConformal" and "sideArap" (else null), min, max: the least and the largest value at a vertex that has one, vertices: how many have one}. The values themselves: mesh.getField {"name": "patch", "field": ...}. "conformal", "arap": of the patch as a map from its domain to the surface; "sideConformal", "sideArap": of the map from the domain to the local parameters (s, h) of the selected side (patch.inspect {"side": ...}), with no value (NaN; drawn grey) at the vertices where h of that side is above 0.95: the ribbon of the side has no weight there. Conformal: (s1 / s2 + s2 / s1) / 2 of the two stretches s1 >= s2 of the map in a triangle, 1 where it keeps angles. ARAP (symmetric): E = (s1 - 1)^2 + (1 / s1 - 1)^2 + (s2 - 1)^2 + (1 / s2 - 1)^2 after the image is scaled as a whole to the area of the domain, 0 where it keeps lengths; the field is log10(1 + E), which is 0 there too, and blue with the blue - green - red colours. At a vertex the mean of the measure over its triangles by their areas in the domain; a triangle counts at most 1e6
  isolines: object - the number of iso-line segments drawn at the moment, for h, s, sideBlend, controlBlend, deficiency, distance, viewDistance and viewWeight
  beyondDomain: object - what patch.show's distanceSectors and outsideIsolines draw: distanceSectors, outsideIsolines, outsideMargin as set; sectors: the sectors of the selected side's distance that there are in the region drawn ("beside", "beyondStart", "beyondEnd" of a straight side; "arc", "startCap", "endCap", "behind" of a parabola that bulges into the domain; "arc", "startInner", "startOuter", "endInner", "endOuter", "overlap" of a reversed one, or "uncapped"; "circle" of a hole); separators: the number of lines between and within them that cross the region; outsideSegments: the number of iso-line segments drawn out of the domain
  seconds: number - how long the last evaluation took
  warning: string - what the libraries noted on this patch, empty if nothing
  build: object - what the menu bar shows at its right end: commit (the commit the applet was built from, seven digits; "+" after it: with changes that were not committed; "unknown" if it could not be told) and date (the date and time of that commit, YYYY-MM-DD HH:MM in the time zone it was made in, or empty))",
      [this](const af::Json&, const af::Arrays&) {
        requirePatch();
        af::Reply reply;
        af::Json& r = reply.result;
        r["file"] = fileName_;
        r["build"] = {{"commit", kBuildCommit}, {"date", kBuildDate}};
        r["type"] = kTypeNames[std::size_t(settings_.type)].key;
        r["domain"] = kDomainNames[std::size_t(settings_.domain)].key;
        r["parameterization"] = kParamNames[std::size_t(settings_.parameterization)].key;
        r["resolution"] = settings_.resolution;
        r["category"] = kTypeCategories[typeCategory(settings_.type)].key;
        r["types"] = af::Json::array();
        for (patch::PatchType type : offeredTypes()) r["types"].push_back(kTypeNames[std::size_t(type)].key);
        r["sides"] = sideCount(*evaluation_);
        r["mergeSmoothCorners"] = mergeSmoothCorners_;
        r["mergeAngle"] = mergeAngle_;
        r["mergeContinuity"] = mergeContinuity_ == 0 ? "c0" : mergeContinuity_ == 1 ? "c1" : "c2";
        r["mergedCorners"] = mergedCorners_;
        r["compatibleTwists"] = compatibleTwists_;
        r["compatibleDerivatives"] = compatibleDerivatives_;
        r["corners"] = {{"count", corners_.corners},
                        {"changed", corners_.changed},
                        {"derivativeGap", corners_.derivativeGap},
                        {"rateMin", corners_.rateMin},
                        {"rateMax", corners_.rateMax},
                        {"twistGap", corners_.twistGap},
                        {"moved", corners_.moved}};
        r["vertices"] = evaluation_->surface.points.size();
        r["triangles"] = evaluation_->surface.triangles.size();
        r["handles"] = controls_->patchHandles().size();
        r["controlNets"] = kControlNetNames[std::size_t(controlNetLevel())].key;
        r["transparent"] = style.surfaceOpacity < 1.0;
        r["hWidths"] = evaluation_->hWidths;
        r["hWidthMode"] = kHWidthNames[std::size_t(settings_.hWidths)].key;
        r["hWidthAngle"] = settings_.hWidthAngle;
        r["hWidthRatio"] = settings_.hWidthRatio;
        r["baseRefinedMu"] = settings_.baseRefinedMu;
        r["displacement"] = settings_.displacement;
        r["deformParameters"] = settings_.deformParameters;
        r["deformValue"] = settings_.deformValue;
        r["deformPerSide"] = settings_.deformPerSide;
        r["deformValues"] = evaluation_->deformValues;  // in effect, per side (0.5: not deformed)
        r["domainShape"] = kDomainShapeNames[std::size_t(settings_.domainShape)].key;
        r["domainShapeApplied"] = kDomainShapeNames[std::size_t(evaluation_->domainShape)].key;
        r["domainShapeProblem"] = evaluation_->domainShapeProblem;
        {
          af::Json corners = af::Json::array();
          for (const af::Vec2& corner : evaluation_->domainPolygon) corners.push_back({corner.x(), corner.y()});
          r["domainPolygon"] = corners;
        }
        r["simpleDomain"] = settings_.simpleDomain;
        r["simpleDomainMinBulge"] = settings_.simpleDomainMinBulge;
        r["simpleDomainMinReverseBulge"] = settings_.simpleDomainMinReverseBulge;
        r["simpleDomainMinEllipse"] = settings_.simpleDomainMinEllipse;
        r["arcLengthSampling"] = settings_.arcLengthSampling;
        r["uniformHoleSampling"] = settings_.uniformHoleSampling;
        r["holePlacement"] = kHolePlacementNames[std::size_t(settings_.holePlacement)].key;
        r["holeScale"] = settings_.holeScale;
        r["holeFit"] = {{"iterations", settings_.holeFit.iterations},
                        {"damping", settings_.holeFit.damping},
                        {"stepTolerance", settings_.holeFit.stepTolerance},
                        {"costTolerance", settings_.holeFit.costTolerance},
                        {"relative", settings_.holeFit.relative},
                        {"rotate", settings_.holeFit.rotate},
                        {"diameterStride", settings_.holeFit.diameterStride}};
        r["meshMinAngle"] = settings_.meshMinAngle;
        r["meshAreaFactor"] = settings_.meshAreaFactor;
        r["localParameters"] = kLocalParameterNames[std::size_t(settings_.localParameters)].key;
        r["implicitDistance"] = kImplicitDistanceNames[std::size_t(settings_.implicitDistance)].key;
        r["implicitReversedDistance"] = kReversedDistanceNames[std::size_t(settings_.implicitReversedDistance)].key;
        r["implicitReversedReach"] = settings_.implicitReversedReach;
        r["implicitReversedContinuation"] = kReversedContinuationNames[std::size_t(settings_.implicitReversedContinuation)].key;
        r["implicitReversedCap"] = kReversedCapNames[std::size_t(settings_.implicitReversedCap)].key;
        r["implicitReversedOverlap"] = kReversedOverlapNames[std::size_t(settings_.implicitReversedOverlap)].key;
        r["implicitReversedSeam"] = kReversedSeamNames[std::size_t(settings_.implicitReversedSeam)].key;
        r["implicitSeamBand"] = settings_.implicitSeamBand;
        r["implicitDeltaPower"] = settings_.implicitDeltaPower;
        r["implicitSmoothLines"] = settings_.implicitSmoothLines;
        r["implicitPullback"] = settings_.implicitPullback;
        r["implicitFarSides"] = kFarSidesNames[std::size_t(settings_.implicitFarSides)].key;
        r["implicitHoleDistance"] = kHoleDistanceNames[std::size_t(settings_.implicitHoleDistance)].key;
        r["implicitHoleWeight"] = kHoleWeightNames[std::size_t(settings_.implicitHoleWeight)].key;
        r["implicitHolePartner"] = settings_.implicitHolePartner;
        r["implicitS"] = kImplicitSNames[std::size_t(settings_.implicitS)].key;
        r["implicitCutFade"] = settings_.implicitCutFade;
        r["implicitCornerAngles"] = settings_.implicitCornerAngles;
        r["implicitLineOrder"] = settings_.implicitLineOrder;
        r["implicitParabolaOrder"] = settings_.implicitParabolaOrder;
        r["implicitCutFadeOrder"] = settings_.implicitCutFadeOrder;
        r["implicitCalibrationOrder"] = settings_.implicitCalibrationOrder;
        r["implicitFootSoftness"] = settings_.implicitFootSoftness;
        r["implicitArcLength"] = settings_.implicitArcLength;
        r["implicitBlendPower"] = settings_.implicitBlendPower;
        r["implicitShepardPower"] = settings_.implicitShepardPower;
        r["implicitReparameterization"] = kReparameterizationNames[std::size_t(settings_.implicitReparameterization)].key;
        r["implicitDeviationThreshold"] = settings_.implicitDeviationThreshold;
        r["simpleDomainFit"] = kParabolaFitNames[std::size_t(settings_.simpleDomainFit)].key;
        r["simpleDomainArcSamples"] = settings_.simpleDomainArcSamples;
        if (const auto& implicit = evaluation_->implicitParameters) {
          r["implicitParameters"] = {{"applied", implicit->applied},
                                     {"problem", implicit->problem},
                                     {"sideDeviations", implicit->sideDeviations}};
        if (!implicit->sideCalibrations.empty()) {
          af::Json calibrations = af::Json::array();
          for (const auto& c : implicit->sideCalibrations) calibrations.push_back({{"applied", c.applied}, {"residual", c.residual}});
          r["implicitParameters"]["sideCalibrations"] = calibrations;
        }
          af::Json splines = af::Json::array();
          for (const auto& spline : implicit->sideSplines) splines.push_back({{"applied", spline.applied}, {"residual", spline.residual}});
          r["implicitParameters"]["sideSplines"] = splines;
        }
        if (const auto& simple = evaluation_->simpleDomain) {
          af::Json& s = r["simplifiedDomain"];
          s["applied"] = simple->applied;
          s["problem"] = simple->problem;
          s["given"] = shown_.simpleDomainShape.has_value();  // set by hand (patch.set: simpleDomainShape), not fitted
          s["sides"] = af::Json::array();
          for (const auto& side : simple->sides) {
            af::Json points = af::Json::array();
            for (std::size_t k = 0; k < 3; ++k)
              if (side.parabola || k != 1) points.push_back({side.points[k].x(), side.points[k].y()});
            s["sides"].push_back({{"type", side.parabola ? "parabola" : "line"}, {"points", points}, {"reversed", side.reversed}});
          }
          s["repairs"] = af::Json::array();
          for (const auto& repair : simple->repairs)
            s["repairs"].push_back({{"side", repair.side}, {"lambda", repair.lambda}, {"behindNormal", repair.behindNormal}, {"zoneNode", repair.zoneNode}});
          s["holes"] = af::Json::array();
          for (const auto& hole : simple->holes)
            s["holes"].push_back({{"center", {hole.center.x(), hole.center.y()}},
                                  {"radius", hole.ellipse ? hole.major : hole.radius},
                                  {"otherRadius", hole.ellipse ? hole.minor : hole.radius},
                                  {"axisAngle", hole.axisAngle},
                                  {"ellipse", hole.ellipse},
                                  {"meanRadius", hole.radius},
                                  {"clockwise", hole.clockwise}});
        }
        // The handles of the simplified domain in the Domain window, while it is edited there.
        {
          static constexpr const char* kKinds[] = {"corner", "middle", "center", "radius", "otherRadius"};
          af::Json handles = af::Json::array();
          if (editDomain_ && domainEditable() && !lifted_)
            for (const DomainHandle& handle : domainHandles()) {
              const af::Vec3 pixel = domainView_.project({handle.at.x(), handle.at.y(), 0.0});
              handles.push_back({{"kind", kKinds[std::size_t(handle.kind)]},
                                 {"index", handle.index},
                                 {"position", {handle.at.x(), handle.at.y()}},
                                 {"pixel", {pixel.x(), pixel.y()}}});
            }
          r["domainEdit"] = {{"on", editDomain_}, {"handles", handles}};
        }
        // The template and what it is compared with: what exists, and where it is drawn.
        const auto views = [](bool in3d, bool in2d) {
          af::Json list = af::Json::array();
          if (in3d) list.push_back("3d");
          if (in2d) list.push_back("2d");
          return list;
        };
        if (const auto& shown = evaluation_->medialTemplate)
          r["medialTemplate"] = {{"depth", shown->depth},
                                 {"ofPatch", hasTemplateNet() && shown_.templateOfPatch},
                                 {"views", views(showSurfaceTemplate_, showDomainTemplate_)},
                                 {"vertices", shown->domainVertices.size()},
                                 {"segments", shown->domainSegments.size() / 2}};
        const auto& with = evaluation_->templateOverlays;
        r["templateOverlays"] = af::Json::object();
        if (with.medialAxis) r["templateOverlays"]["mat"] = views(overlays3d_.medialAxis, overlays2d_.medialAxis);
        if (with.previousDepth)
          r["templateOverlays"]["previousDepth"] = views(overlays3d_.previousDepth, overlays2d_.previousDepth);
        if (with.base) r["templateOverlays"]["base"] = views(overlays3d_.base, overlays2d_.base);
        if (with.atMaxima) r["templateOverlays"]["maxima"] = views(overlays3d_.atMaxima, overlays2d_.atMaxima);
        if (with.atDomainFit)
          r["templateOverlays"]["domainFit"] = views(overlays3d_.atDomainFit, overlays2d_.atDomainFit);
        if (with.atNodes) r["templateOverlays"]["nodes"] = views(overlays3d_.atNodes, overlays2d_.atNodes);
        // A patch evaluated from a net made of the model's: the size of that net.
        if (const auto& net = evaluation_->derivedNet) r["spatchNet"] = {{"depth", net->depth}, {"points", net->points.size()}};
        // A patch with a template: its settings and the size of its control net.
        if (const auto& net = evaluation_->templateNet) {
          r["depth"] = settings_.patchDepth;
          r["templateType"] = kTemplateTypeNames[std::size_t(settings_.templateType)].key;
          r["interior"] = kInteriorNames[std::size_t(settings_.templateInterior)].key;
          r["smoothingOrder"] = settings_.templateSmoothingOrder;
          r["smoothingAt"] = kSmoothingAtNames[std::size_t(settings_.templateWeights)].key;
          r["smoothingOperator"] = kSmoothingOperatorNames[std::size_t(settings_.templateOperator)].key;
          r["guideSmoothNet"] = settings_.templateGuideSmoothNet;
          r["guideSmoothness"] = settings_.templateGuideSmoothness;
          r["netPoints"] = net->points.size();
          r["interiorPoints"] = std::count(net->interior.begin(), net->interior.end(), char(1));
          r["placedPoints"] = std::count(net->placed.begin(), net->placed.end(), char(1));
        }
        // Sides whose ribbon is scaled or sheared (see patch.constraints).
        r["constraintForm"] = kFormNames[std::size_t(settings_.constraintForm)].key;
        r["ng1Tolerance"] = settings_.ng1Tolerance;
        r["ng1Refinements"] = settings_.ng1Refinements;
        r["ng1KeepEndDerivatives"] = settings_.ng1KeepEndDerivatives;
        r["constrainedSides"] = std::count_if(evaluation_->constraints.begin(), evaluation_->constraints.end(),
                                              [](const auto& c) { return c.constrained; });
        // [min, max] of the weight deficiency while it is shown, else null.
        r["deficiency"] = deficiencyRange_ ? af::Json{deficiencyRange_->first, deficiencyRange_->second} : af::Json();
        // The map of distortion, if one is the field shown.
        refreshDistortionField();
        if (const DistortionName* shown = style.shading == af::Shading::Field ? distortionName(style.field) : nullptr) {
          const std::span<const double> values = surface_->field(shown->field);
          const bool made = distortionField_.has_value() && distortionProblem_.empty() && !values.empty();
          r["distortionField"] = {{"field", shown->field}, {"made", made}, {"problem", distortionProblem_},
                                  {"onDomain", made && domainMesh_->field(shown->field).size() == values.size()},
                                  {"side", shown->ofSide ? af::Json(inspector_.side) : af::Json()}};
          if (made) {
            // (Of the vertices that have a value: see kDistortionShownBelow.)
            double lo = 0, hi = 0;
            std::size_t count = 0;
            for (const double v : values) {
              if (!std::isfinite(v)) continue;
              lo = count ? std::min(lo, v) : v;
              hi = count ? std::max(hi, v) : v;
              ++count;
            }
            r["distortionField"]["min"] = count ? af::Json(lo) : af::Json();
            r["distortionField"]["max"] = count ? af::Json(hi) : af::Json();
            r["distortionField"]["vertices"] = count;
          }
        } else {
          r["distortionField"] = af::Json();
        }
        // Iso-line segments drawn at the moment, per kind of field.
        for (int i = 0; i < kFieldTypes; ++i) r["isolines"][kFieldNames[std::size_t(i)].key] = isoSegments_[std::size_t(i)];
        // What is drawn of the distances as functions of the plane (patch.show).
        {
          af::Json zones = af::Json::array();
          for (std::size_t zone = 0; zone < kZoneNames.size(); ++zone)
            if (zonesShown_[zone]) zones.push_back(kZoneNames[zone].key);
          r["beyondDomain"] = {{"distanceSectors", showSectors_},   {"outsideIsolines", showOutsideIso_},
                               {"outsideMargin", outsideMargin_},   {"sectors", zones},
                               {"separators", separatorsShown_},    {"outsideSegments", outsideSegments_}};
        }
        r["seconds"] = evaluation_->seconds;
        r["warning"] = evaluation_->warning;
        return reply;
      });

  af::commands().add(
      "patch.set",
      R"(Change the type of the patch and how it is computed. Only what is given changes; if the patch cannot be evaluated with it, it is an error and nothing changes (but a file that an argument had read again stays as read: see mergeSmoothCorners).
Arguments (all optional):
  type: string - one of patch.info's types: "sideBased", "generalizedCoons", "midpoint", "compositeRibbon", "c0Coons", "elastic", "harmonic", "generalizedBezier", "hybridGB", "sPatch", "biharmonicSPatch", "curvedDomainGBS", "templateGBS", "hybridGBS", "biharmonic"
  resolution: integer, 1 to 1000 - how finely the surface is meshed
  domain: "regular", "circular" or "angular" - the polygon of the types over a polygonal domain
  parameterization: "bilinear", "barycentric", "meanValue", "interconnected", "parallel" or "constrainedBarycentric" - as far as the type has it
  mergeSmoothCorners: true or false - how files of ribbons are read: sides that join smoothly as ONE side and a hole without a corner as one closed side (default true). Changing it reads the file of the patch again FIRST - what was edited since it was opened is lost - and the other arguments apply to the patch as read
  mergeAngle: number from 0 to 45 - for mergeSmoothCorners: two sides join smoothly if the boundary turns by less than this angle at their corner, in degrees (default 5; 0: nothing is merged). Changing it reads the file again likewise
  mergeContinuity: "c0", "c1" or "c2" - for mergeSmoothCorners: how the sides are joined at a merged corner. "c1" (default): the control points at the joint are dropped and the side is C1 along its length; it is the sides of the file only if they were C1 there, otherwise near them (a kink is smoothed away, a joint of unequal tangents moves). "c0": every control point is kept and the side is exactly the sides of the file, with a crease in the patch across the joint. "c2": as "c1", and then the two columns of control points next to the joint become one (the joint knot removed once more; the new column is the mean of what the removal gives from either side), so that the side is C2 along its length: the sides of the file where they were C2, otherwise near them, and further from them than with "c1"; sides of degree 2 along their length are joined as with "c1". Changing it reads the file again likewise
  compatibleTwists: true or false - how files of ribbons are read: the ribbons that meet at a corner are changed so that their twists there (the mixed derivative along the one side and across the other) are the same vector, the mean of the two; the twist point of each ribbon - the second control point of its second row - moves, each giving way by half, and with compatibleDerivatives the twist points of cubic ribbons become one point (default false). Where the derivatives are left as they are, each twist is taken at the rate of its ribbon. Without it the curvature of the patch at a corner depends on the direction of approach. Changing it reads the file again, as mergeSmoothCorners does
  compatibleDerivatives: true or false - likewise: the end of the second row of each of the two sides at a corner is put on the control point next to the corner of the other's boundary curve, as in one control net (for equal degrees; in proportion otherwise; over the end knot span of a side of several spans), so that the cross-derivative of each is the derivative of the other's curve (default false). This changes how far the ribbons reach at the corner. Equal twists only describe one surface where the derivatives agree
  domainShape: "curved", "polygonal" or "regular" - the patches over the curved domain: the shape of the domain. "curved" (default): the boundary developed into the plane. "polygonal": a polygon with one straight side per side of the perimeter, whose side lengths and corner angles follow the boundary (it need not be convex). "regular": a regular polygon with one side per side of the perimeter. A polygon needs a perimeter of three sides or more and a patch without holes, and "polygonal" that its polygon does not cross itself: otherwise the curved domain is used, with a warning (patch.info's domainShapeApplied and domainShapeProblem). A change drops a simpleDomainShape set by hand, unless one is given with it
  simpleDomain: true or false - curved domain: use the simplified domain, of straight lines, parabolas, circles and ellipses (default false); see patch.info's simplifiedDomain
  simpleDomainMinBulge: number from 0 to 2 - simplified domain: a side becomes a parabola if it curves into the domain by at least this fraction of its chord, else the straight line between its ends (default 0.1). The measure is the distance of the parabola's middle control point from the chord, twice as far as the arc itself departs: a side as round as a half circle has about 1
  simpleDomainMinReverseBulge: number from 0 to 2 - simplified domain: a side that curves out of the domain by at least this fraction of its chord becomes a reversed parabola, else the straight line (default 0.01); such a parabola is pulled towards its chord if it passes behind the normal at one of its own ends, and with implicitReversedOverlap "quarters" also if it has a zone node in the domain (patch.info's simplifiedDomain.repairs)
  simpleDomainMinEllipse: number from 0 to 10 - simplified domain: a hole becomes an ellipse instead of a circle if the major axis of the ellipse that fits its samples best differs from the diameter of its circle by more than this fraction (default 0.05; 0: every hole; 10: none in effect)
  arcLengthSampling: true or false - curved domain: the samples of a side of the boundary evenly by arc length (default true), or by the parameter of its curve
  uniformHoleSampling: true or false - curved domain with holes: the holes sampled evenly in the parameter of their curves, whatever arcLengthSampling is, with as many samples on every side of a hole (default false). With the implicit local parameters the s of a hole is then the angle around it itself (around an ellipse: its eccentric anomaly); without, that angle is mapped piecewise linearly between the samples, which leaves a faint crease in the patch on the ray through each
  holePlacement: "projected", "scaled" or "fitted" - curved domain with holes: the holes where they project onto the patch of the perimeter (libcdgbs's own default), that shrunk about their centres by holeScale, or each shifted and scaled by a fit that brings the distances in the domain between the hole and the other loops, and across the hole, near those measured in space (the default here)
  holeScale: number from 0.05 to 1 - for "scaled" (default 0.7)
  holeFit: object - for "fitted", any of: iterations (integer, 0 to 10000: the most steps, default 100; 0 leaves the holes as the fit starts from them, at half their size), damping (number, 1e-9 to 1e6: what the solve starts with, default 0.001), stepTolerance and costTolerance (numbers from 0 to 1: done when a step is shorter, or lowers the cost by a smaller fraction; defaults 1e-9 and 1e-13), relative (true or false: residuals relative to the distances, default true), rotate (true or false: the holes may turn as well, default false), diameterStride (integer, 0 to 1000: the size of a hole is held by the distances across it from every n-th of its samples, default 5; 0: none)
  meshMinAngle: number from 0 to 33 - curved domain: the smallest angle of the triangles of its mesh, in degrees (default 25; 0: no bound). The samples of the boundary stay as they are, so triangles at the boundary may be worse
  meshAreaFactor: number from 0.05 to 20 - curved domain: the largest area of a triangle of its mesh, as a multiple of the equilateral triangle whose edge is the edge length of the boundary (default 1; above the interior is coarser than the boundary, below finer)
  localParameters: "harmonic" or "implicit" - curved domain: the local parameters solved for on the mesh (default), or in closed form from the distances to the curves of the simplified domain, which is then used whatever simpleDomain says; see patch.info's implicitParameters
  implicitDistance: "euclidean", "algebraic" or "radial" - for "implicit": how the distance from a parabolic side is measured (default "radial"). A reversed parabola (one that bulges out of the domain, see simpleDomainMinReverseBulge) has a distance of its own with "algebraic" and "radial": the implicit equation over the length of its gradient
  implicitReversedDistance: "capped" or "straightened" - for "implicit": which distance a reversed parabola has. "capped" (default): the one of the note on such parabolas, the implicit equation of the arc over its gradient with caps beyond the ends (the next five settings); it follows the Euclidean distance from the arc and has its ridge in the hollow of the arc, where the s of neighbouring sides can stall or turn back. "straightened": the distance from a straight side in a picture in which the arc is straight; no ridge, and beyond its reach the distance from the chord (the next five settings are then not read); for arcs whose ends make up to about 45 degrees with their chord
  implicitReversedReach: number from 0.05 to 10 - with "straightened": how far from the arc it still matters, as a fraction of the length of its control polygon (default 0.75; never taken as less than about 2.3 times the height of the arc, or the picture would fold); small: the arc is felt next to itself only; large: the ridge comes back
  implicitReversedContinuation: "tangent" or "faded" - with "straightened": how the arc goes on beyond its ends in the picture. "tangent" (default): into its tangent at the end; it bends the other way before it gets there, and the iso-lines of the distance on the outer side of the arc ripple. "faded": its curvature goes to 0 without changing its sign and it ends up straight, a few degrees off the tangent; no ripples
  implicitReversedCap: "blend" or "sinus" - for "implicit": that distance beyond an end of a reversed parabola: blended into the distance from the end, as beyond the ends of the other sides (default), or the caps of the note on such parabolas (about 0.54 of that distance on the tangent beyond the end)
  implicitReversedOverlap: "normals" or "quarters" - for "implicit": that distance where the caps of the two ends of a reversed parabola overlap: one blend by the distances past the two normals (default), or the rule of the note, by quarters, which jumps along a normal beyond its crossing with the tangent of the other end (a zone node) - with it a reversed parabola that has a zone node in the domain is pulled towards its chord, whatever the local parameters are
  implicitReversedSeam: "band" or "power" - for "implicit": how that distance is made of q, the implicit equation of the parabola over the length of its gradient, and delta, how far the point is beyond the strip between the two ends of the arc. The note has sqrt(q^2 + delta^2), whose second derivative jumps where delta sets in. "band" (default): that, blended into q in a band next to the strip - no jump, and the note's distance beyond the band. "power": (q^p + delta^p)^(1/p) with implicitDeltaPower
  implicitSeamBand: number from 1 to 90 - with "band": the angle of the band in degrees (default 6; a wide band does what a power does, see implicitDeltaPower)
  implicitDeltaPower: 2, 4, 6 or 8 - with "power": p (default 4; 2 is the note's distance; a higher one removes the jump but makes the distance less sensitive everywhere, which can stall the s of neighbouring sides); another value counts as the nearest of these, an odd one as the even one above
  implicitSmoothLines: true or false - for "implicit": the distance from a straight side. true (default): the distance from its line, blended into the distance from its end beyond the end, twice continuously differentiable. false: the Euclidean distance from the segment, with which the curvature of the patch jumps along the perpendiculars through the ends of the side
  implicitPullback: number from 0 to 10 - for "implicit", on sides with an h-width below 1: how much nearer the sides beyond the two neighbours count with the distance from the side (default 2; 0: not at all); not the drawback of the blend functions
  implicitFarSides: "pullback" or "m8" - for "implicit": which sides the pullback (implicitPullback) takes as far from a side. "pullback" (default): all but the side and its two neighbours. "m8": all but the side and the two sides on either side of it - those more than two places away around the perimeter, as in "M8" of the note on elliptic holes; none in a perimeter of five sides or fewer. The two differ in this alone
  implicitHoleDistance: "euclidean", "algebraic", "algebraicGradient" or "radial" - for "implicit": how the distance from a hole (a circle or an ellipse) is measured. "euclidean": from its nearest point. "algebraic": its implicit equation, scaled to about 1 at unit distance. "algebraicGradient": that equation over the length of its gradient. "radial" (default): the simple radial distance - from the osculating circle of the ellipse where the hyperbola through the point that has its foci meets it; in closed form, within a few percent of the Euclidean one. For a circle "euclidean" and "radial" are the distance from the circle
  implicitHoleWeight: "partner" or "square" - for "implicit": what a hole counts for in h, with d its distance. "partner" (default): 1 / (d (d + r)), r = implicitHolePartner times the radius of the hole (of an ellipse its mean radius), and h of the hole 1 - its share: h of the hole starts linearly at its edge. "square": 1 / d^2, and h of the hole the square root of 1 - its share (the former form)
  implicitHolePartner: number from 0 to 10 - for implicitHoleWeight "partner": r as a multiple of the radius of the hole (default 1); smaller: h of the hole starts more level (0: 1 / d^2 without the root), larger: more steeply
  implicitCutFade: number from 0 to 1 - for "implicit": the h-widths taken up gradually, so that h does not jump when a width drops just below 1 (where the neighbour is cut, the piece cut off counts as a side of its own, and the pullback sets in): both come in smoothly over the widths from 1 down to 1 - implicitCutFade, and widths below that are as without (default 0: off)
  implicitCornerAngles: true or false - for "implicit": in h, a corner of the perimeter counts by the angle under which the point sees the corner's two sides (the angle between the gradients of their distances at the point), so that a side seen from beyond its end or from across the domain has less of a share than one that faces the point; h on the boundary, and s, are as without; h has in effect one continuous derivative less, which implicitLineOrder and implicitParabolaOrder higher by one make up for (default false)
  implicitLineOrder, implicitParabolaOrder, implicitCutFadeOrder: whole numbers from 1 to 6 - for "implicit": the smoothness orders of the three blends (defaults 2, 2, 1): at the end of a straight side with implicitSmoothLines, at the end of a parabola with the algebraic or the radial distance, and of implicitCutFade. A blend of order k uses the step polynomial of degree 2k + 1 and is k times continuously differentiable where it starts and ends; a higher order is smoother there and steeper in between
  implicitCalibrationOrder: a whole number from 2 to 6 - for implicitS "calibrated": how many times continuously differentiable the factor c is as a function of the confocal parameter, and with it s where the distances are as smooth (default 2); it sets the natural spline through the samples of log c (cubic for 2, quintic for 3 and 4, of degree 7 for 5 and 6) and the order of the levelling of the confocal parameter beyond the ends of the side; other values count as the nearer of the two
  implicitS: "blended", "foot", "confocal", "confocalBezier", "confocalShepard" or "calibrated" ("calibrated": the blended s with one distance scaled by a factor along the side - a function of the confocal parameter of the point - that makes it the side's parameter on the side; on the parabolas that bulge into the domain, see implicitParameters.sideCalibrations of patch.info) - for "implicit": s of a side of the perimeter as the distance from the previous side over the sum of those from the previous and the next (default), or that mixed with the parameter of the point of the side nearest to the point, so that on the side s is the parameter of its curve; or ("confocal") with the parameter of the point where a parabolic side is met by the parabola through the point that shares its focus and axis and opens the other way - one expression, with no root to choose, and next to the side the foot point's parameter; or ("confocalBezier") the blended s corrected only on the sides where it runs badly: for every side the blended s is measured on the side itself against the side's own parameter (its deviation, see implicitDeviationThreshold), and a side above the threshold gets s = (1 - w) blended + w tau with w = 2 blended (1 - blended) and tau the confocal parameter, not clamped - 0 and 1 on the two neighbours exactly, the blended s near them, half way to the confocal parameter in the middle; the other sides keep the blended s; "confocalShepard" (the first form of the confocal s, section 4.2 of that note): s = (tau d^-p + d_next^-p) / (d_previous^-p + d^-p + d_next^-p), p = implicitShepardPower: 0 on the previous side, the confocal parameter tau of "confocalBezier" (as it is) on the side and 1 on the next side, by the distances from the three sides - on the side itself s is its parameter exactly; only on the sides whose deviation is above implicitDeviationThreshold, as for "confocalBezier" (the others keep the blended s); s is clamped to [0, 1] where tau is beyond it; implicitArcLength takes tau by arc length
  implicitDeviationThreshold: number from 0 to 1 - for implicitS "confocalBezier" or "confocalShepard": the sides whose deviation is above this take the confocal form (default 0.2; 0: every side whose blended s deviates at all; 1: none). patch.info gives the deviations (implicitParameters.sideDeviations)
  implicitFootSoftness: number from 0 to 2 - for implicitS "foot" or "confocal": how softly the foot parameter is kept within the side beyond the normals at its ends (default 0.5; 0: clamped)
  implicitArcLength: true or false - for implicitS "foot", "confocal" or "confocalShepard": the parameter along a parabolic side by arc length, so that s runs evenly along the side (default false: the parabola's own parameter, slow around its apex and fast along its legs)
  implicitBlendPower: number from 0.25 to 4 - for implicitS "foot" or "confocal": the exponent k of the weight P^k / (P^k + d^(2k)) of the parameter along the side against the blended s, P being the product of the distances from the two neighbours and d the distance from the side (default 1)
  implicitShepardPower: number from 0.5 to 8 - for implicitS "confocalShepard": the exponent p of the weights d^-p of the three sides (default 2); larger: the value of the nearest side holds farther and gives way more abruptly; above 1 the lines of constant s leave the side at right angles, with 1 the neighbours turn them
  implicitReparameterization: "none", "parabola", "arcLength" or "ribbon" - for "implicit": the s of every side of the perimeter, whatever implicitS is, put through a function of one variable, s -> g(s), g a cubic spline per side fitted so that on the side itself s is the parameter of the side's own curve ("parabola"), its arc length ("arcLength") or the parameter of the boundary curve of the ribbon ("ribbon": what the harmonic s has there); 0 and 1 on the two neighbours stay; a side whose s does not rise all along it, or whose fit is not within 0.02 of the parameter wanted, keeps its s (patch.info: implicitParameters.sideSplines) (default "none")
  simpleDomainFit: "parameter" or "distance" - simplified domain: the parabola of a side fitted to its samples at parameters given in advance (default), or to the shape of the side, which keeps it on a side that turns far (a U)
  simpleDomainArcSamples: true or false - simplified domain: the samples of a parabolic side at equal arc lengths along it (default false: at uniform parameters of the parabola)
  simpleDomainShape: object or null - simplified domain: its lines, parabolas, circles and ellipses set by hand in place of the fitted ones, in the form of patch.info's simplifiedDomain: sides, a list in the order of the sides of the perimeter of {type: "line", points: [[x, y], [x, y]]} or {type: "parabola", points: [[x, y], [x, y], [x, y]]} (the control points; every side ends exactly where the next begins; the middle one of a parabola on the domain's side of the chord), and holes, a list of {center: [x, y], radius} if the patch has holes - a circle; or an ellipse: {center, radius, otherRadius, axisAngle} with its two semi-axes and the angle, in radians, of the axis of radius from the x axis of the domain (otherRadius 0, or equal to radius: the circle). They must bound a domain, or it is an error. They stay as given while the patch is edited, and are dropped when the sides change (mergeSmoothCorners). null (default): fitted
  hWidths: "off", "automatic", "knotSpans" or "manual" - curved domain: how far a side's h reaches along its neighbours. "knotSpans": towards each neighbour, the neighbour's knot span at the shared corner - its first span of non-zero length from there: the ribbon at the corner of a side merged of several, the first or last span of another B-spline side, all of a Bezier side (libcdgbs's restrict_params)
  hWidthAngle: number, 15 to 90 - for "automatic": the turning angle in degrees (default 30)
  hWidthRatio: number, 0.25 to 3 - for "automatic": the length ratio (default 2)
  hWidthValues: list of [previous, next] - for "manual": two numbers from 0.05 to 1 per side. Without it, a change to "manual" starts from the widths in effect (patch.info's hWidths): the automatic ones, or those of the knot spans
  deformParameters: true or false - curved domain: deform the local parameters (default false)
  deformValue: number from -0.25 to 1 - how: 0.5 changes nothing, 0 is the library's own value; below 0.5 h leaves the middle of a side slower (at -0.25 at a quarter of its speed), above faster
  deformPerSide: true or false - use deformValues instead of the one value
  deformValues: list of numbers from -0.25 to 1 - one per side; 0.5 leaves a side as it is (a closed side, a hole without corners, is deformed in h alone, the same all around it)
  baseRefinedMu: true or false - GBS blends: base-refined weights instead of the corner-based ones (default true)
  displacement: true or false - GBS blends: displacement evaluation (default false)
  depth: integer, 4 to 10 - the types with a template: the depth of the template
  templateType: "auto", "bezier" or "bspline" - the kind of template
  interior: "smoothing", "elevation", "gbsGuide" or "biharmonicGuide" - how its interior control points are computed
  smoothingOrder: 1, 2 or 3 - the smoothing that sets the interior control points (not "elevation"): harmonic, biharmonic or triharmonic
  smoothingAt: "maxima", "vertices", "domainFit" or "nodes" - the layout that smoothing works in: the interior vertices at the maxima of their blending functions, all at their places in the template, the control net of the domain in the basis of the template patch, or the nodes of the basis functions
  smoothingOperator: "meanValue" or "thinPlate" - what sets the interior control points in that layout: the mean value Laplacian (to the power smoothingOrder) or the thin-plate spline through the exterior control points
  guideSmoothNet: true or false - "gbsGuide", "biharmonicGuide": weigh the smoothness of the control net against the distance from the guide, instead of the distance from the smoothing's control points
  guideSmoothness: number, above 0 - the weight of that smoothness (about 1: a net as regular as the smoothing's)
  resetInterior: true - forget the interior control points placed by hand
  constraintForm: "exact" or "approximate" - how constrained ribbons are represented
  ng1Tolerance: number, above 0 up to 90 - "approximate": the angle allowed, in degrees (default 0.1)
  ng1Refinements: integer, 0 to 6 - "approximate": how often the knots may be refined
  ng1KeepEndDerivatives: true or false - "approximate": keep the derivatives at the ends of the second row
Example: {"type": "biharmonic", "resolution": 40}
Example: {"deformParameters": true, "deformPerSide": true, "deformValues": [0.5, 0.2]})",
      [this](const af::Json& args, const af::Arrays&) {
        requirePatch();
        // Read everything first: a bad request must change nothing.  The settings as the
        // arguments make them of the settings there are -- read twice: before the file is read
        // again (which replaces the patch, and loses what was edited), so that an argument that
        // is wrong by itself is refused while nothing has happened yet; and afterwards, for
        // the patch as it then is.
        const auto read = [&]() {
          patch::Settings next = settings_;
          if (args.contains("type")) {
            // (Another type starts with its own domain and parameterization; the type there is keeps them.)
            const patch::PatchType type = parse<patch::PatchType>(args["type"], kTypeNames, "patch type");
            if (type != next.type) next = withType(type);
          }
          if (args.contains("domain")) next.domain = parse<patch::DomainType>(args["domain"], kDomainNames, "domain");
          if (args.contains("parameterization"))
            next.parameterization = parse<patch::ParamType>(args["parameterization"], kParamNames, "parameterization");
          // What the evaluation would refuse by the settings alone is refused here, before anything is done.
          {
            const auto has = [](const auto& list, auto value) { return std::find(list.begin(), list.end(), value) != list.end(); };
            if (!has(offeredTypes(), next.type)) throw af::Error("the model cannot be shown as this patch type");
            if (!patch::overCurvedDomain(next.type) && !(has(patch::domains(next.type), next.domain) &&
                                                         has(patch::parameterizations(next.type), next.parameterization)))
              throw af::Error("this domain or parameterization is not valid for the patch type");
          }
          next.resolution = args.value("resolution", next.resolution);
          if (next.resolution < 1 || next.resolution > 1000) throw af::Error("the resolution must be between 1 and 1000");
          next.baseRefinedMu = args.value("baseRefinedMu", next.baseRefinedMu);
          next.displacement = args.value("displacement", next.displacement);
          if (args.contains("domainShape")) {
            const auto shape = parse<patch::Settings::DomainShape>(args["domainShape"], kDomainShapeNames, "shape of the domain");
            // (Curves set by hand were for the domain as it was: fitted again, unless given anew.)
            if (shape != next.domainShape) next.simpleDomainShape.reset();
            next.domainShape = shape;
          }
          next.simpleDomain = args.value("simpleDomain", next.simpleDomain);
          next.simpleDomainMinBulge = std::clamp(args.value("simpleDomainMinBulge", next.simpleDomainMinBulge), 0.0, kMaxMinBulge);
          next.simpleDomainMinReverseBulge =
              std::clamp(args.value("simpleDomainMinReverseBulge", next.simpleDomainMinReverseBulge), 0.0, kMaxMinBulge);
          next.simpleDomainMinEllipse =
              std::clamp(args.value("simpleDomainMinEllipse", next.simpleDomainMinEllipse), 0.0, patch::Settings::kMaxMinEllipse);
          next.arcLengthSampling = args.value("arcLengthSampling", next.arcLengthSampling);
          next.uniformHoleSampling = args.value("uniformHoleSampling", next.uniformHoleSampling);
          if (args.contains("holePlacement"))
            next.holePlacement =
                parse<patch::Settings::HolePlacement>(args["holePlacement"], kHolePlacementNames, "placement of the holes");
          next.holeScale = std::clamp(args.value("holeScale", next.holeScale), kMinHoleScale, 1.0);
          if (args.contains("holeFit")) {
            const af::Json& fit = args["holeFit"];
            if (!fit.is_object()) throw af::Error("holeFit is an object");
            static const char* const kKeys[] = {"iterations",    "damping",  "stepTolerance", "costTolerance",
                                                "relative",      "rotate",   "diameterStride"};
            for (const auto& item : fit.items())
              if (std::find_if(std::begin(kKeys), std::end(kKeys), [&](const char* key) { return item.key() == key; }) ==
                  std::end(kKeys))
                throw af::Error("holeFit has no '" + item.key() + "'");
            patch::Settings::HoleFit& f = next.holeFit;
            f.iterations = std::clamp(fit.value("iterations", f.iterations), 0, kMaxFitIterations);
            f.damping = std::clamp(fit.value("damping", f.damping), kMinFitDamping, kMaxFitDamping);
            f.stepTolerance = std::clamp(fit.value("stepTolerance", f.stepTolerance), kMinFitTolerance, kMaxFitTolerance);
            f.costTolerance = std::clamp(fit.value("costTolerance", f.costTolerance), kMinFitTolerance, kMaxFitTolerance);
            f.relative = fit.value("relative", f.relative);
            f.rotate = fit.value("rotate", f.rotate);
            f.diameterStride = std::clamp(fit.value("diameterStride", f.diameterStride), 0, kMaxFitStride);
          }
          next.meshMinAngle = std::clamp(args.value("meshMinAngle", next.meshMinAngle), 0.0, kMaxMeshAngle);
          next.meshAreaFactor = std::clamp(args.value("meshAreaFactor", next.meshAreaFactor), kMinMeshArea, kMaxMeshArea);
          if (args.contains("localParameters"))
            next.localParameters = parse<patch::Settings::LocalParameters>(args["localParameters"], kLocalParameterNames,
                                                                           "kind of local parameters");
          if (args.contains("implicitDistance"))
            next.implicitDistance = parse<patch::Settings::ImplicitDistance>(args["implicitDistance"], kImplicitDistanceNames,
                                                                             "distance");
          if (args.contains("implicitReversedDistance"))
            next.implicitReversedDistance = parse<patch::Settings::ImplicitReversedDistance>(
                args["implicitReversedDistance"], kReversedDistanceNames, "distance of a reversed parabola");
          next.implicitReversedReach = std::clamp(args.value("implicitReversedReach", next.implicitReversedReach),
                                                  patch::Settings::kMinReversedReach, patch::Settings::kMaxReversedReach);
          if (args.contains("implicitReversedContinuation"))
            next.implicitReversedContinuation = parse<patch::Settings::ImplicitReversedContinuation>(
                args["implicitReversedContinuation"], kReversedContinuationNames, "continuation of a reversed parabola");
          if (args.contains("implicitReversedCap"))
            next.implicitReversedCap = parse<patch::Settings::ImplicitReversedCap>(args["implicitReversedCap"], kReversedCapNames,
                                                                                   "cap of a reversed parabola");
          if (args.contains("implicitReversedSeam"))
            next.implicitReversedSeam = parse<patch::Settings::ImplicitReversedSeam>(args["implicitReversedSeam"], kReversedSeamNames,
                                                                                     "seam of the distance of a reversed parabola");
          next.implicitSeamBand = std::clamp(args.value("implicitSeamBand", next.implicitSeamBand), patch::Settings::kMinSeamBand,
                                             patch::Settings::kMaxSeamBand);
          if (args.contains("implicitReversedOverlap"))
            next.implicitReversedOverlap = parse<patch::Settings::ImplicitReversedOverlap>(
                args["implicitReversedOverlap"], kReversedOverlapNames, "overlap of the caps of a reversed parabola");
          {
            // (2, 4, 6 or 8: another value counts as the nearest of them, an odd one as the even one above.)
            const int power = std::clamp(args.value("implicitDeltaPower", next.implicitDeltaPower), patch::Settings::kMinDeltaPower,
                                         patch::Settings::kMaxDeltaPower);
            next.implicitDeltaPower = power + power % 2;
          }
          next.implicitSmoothLines = args.value("implicitSmoothLines", next.implicitSmoothLines);
          next.implicitPullback =
              std::clamp(args.value("implicitPullback", next.implicitPullback), kMinImplicitPullback, kMaxImplicitPullback);
          if (args.contains("implicitFarSides"))
            next.implicitFarSides = parse<patch::Settings::ImplicitFarSides>(args["implicitFarSides"], kFarSidesNames, "choice of the far sides");
          if (args.contains("implicitHoleDistance"))
            next.implicitHoleDistance =
                parse<patch::Settings::ImplicitHoleDistance>(args["implicitHoleDistance"], kHoleDistanceNames, "distance from a hole");
          if (args.contains("implicitHoleWeight"))
            next.implicitHoleWeight = parse<patch::Settings::ImplicitHoleWeight>(args["implicitHoleWeight"], kHoleWeightNames, "weight of a hole");
          next.implicitHolePartner = std::clamp(args.value("implicitHolePartner", next.implicitHolePartner), 0.0, patch::Settings::kMaxHolePartner);
          if (args.contains("implicitS"))
            next.implicitS = parse<patch::Settings::ImplicitS>(args["implicitS"], kImplicitSNames, "s parameter");
          next.implicitCutFade = std::clamp(args.value("implicitCutFade", next.implicitCutFade), 0.0, 1.0);
          next.implicitCornerAngles = args.value("implicitCornerAngles", next.implicitCornerAngles);
          next.implicitLineOrder = std::clamp(args.value("implicitLineOrder", next.implicitLineOrder), 1, patch::Settings::kMaxBlendOrder);
          next.implicitParabolaOrder =
              std::clamp(args.value("implicitParabolaOrder", next.implicitParabolaOrder), 1, patch::Settings::kMaxBlendOrder);
          next.implicitCutFadeOrder =
              std::clamp(args.value("implicitCutFadeOrder", next.implicitCutFadeOrder), 1, patch::Settings::kMaxBlendOrder);
          next.implicitCalibrationOrder =
              std::clamp(args.value("implicitCalibrationOrder", next.implicitCalibrationOrder), 2, patch::Settings::kMaxCalibrationOrder);
          next.implicitFootSoftness =
              std::clamp(args.value("implicitFootSoftness", next.implicitFootSoftness), kMinFootSoftness, kMaxFootSoftness);
          next.implicitArcLength = args.value("implicitArcLength", next.implicitArcLength);
          next.implicitBlendPower =
              std::clamp(args.value("implicitBlendPower", next.implicitBlendPower), kMinBlendPower, kMaxBlendPower);
          if (args.contains("implicitReparameterization"))
            next.implicitReparameterization = parse<patch::Settings::ImplicitReparameterization>(
                args["implicitReparameterization"], kReparameterizationNames, "re-parameterization of s");
          next.implicitShepardPower =
              std::clamp(args.value("implicitShepardPower", next.implicitShepardPower), kMinShepardPower, kMaxShepardPower);
          next.implicitDeviationThreshold = std::clamp(args.value("implicitDeviationThreshold", next.implicitDeviationThreshold), 0.0, 1.0);
          if (args.contains("simpleDomainFit"))
            next.simpleDomainFit =
                parse<patch::Settings::ParabolaFit>(args["simpleDomainFit"], kParabolaFitNames, "fit of the parabolas");
          next.simpleDomainArcSamples = args.value("simpleDomainArcSamples", next.simpleDomainArcSamples);
          if (args.contains("simpleDomainShape")) {
            // The curves of the simplified domain set by hand, as patch.info gives them
            // (simplifiedDomain: what it has besides sides and holes is not read); null: fitted again.
            const af::Json& given = args["simpleDomainShape"];
            if (given.is_null()) {
              next.simpleDomainShape.reset();
            } else {
              const char* const kForm = "simpleDomainShape is null or an object with sides (and holes, if the patch has any), as patch.info's simplifiedDomain has them";
              if (!given.is_object() || !given.contains("sides") || !given["sides"].is_array()) throw af::Error(kForm);
              const auto point = [&](const af::Json& value) {
                if (!value.is_array() || value.size() != 2 || !value[0].is_number() || !value[1].is_number()) throw af::Error(kForm);
                return af::Vec2(value[0].get<double>(), value[1].get<double>());
              };
              patch::Settings::SimpleDomainShape shape;
              for (const af::Json& side : given["sides"]) {
                if (!side.is_object() || !side.contains("points") || !side["points"].is_array()) throw af::Error(kForm);
                const af::Json& points = side["points"];
                const std::string type = side.value("type", std::string(points.size() == 3 ? "parabola" : "line"));
                if ((type != "line" && type != "parabola") || (type == "parabola" && points.size() != 3) ||
                    (type == "line" && points.size() != 2 && points.size() != 3))
                  throw af::Error("simpleDomainShape: a side is a \"line\" with its two ends or a \"parabola\" with three control points");
                auto& copy = shape.sides.emplace_back();
                copy.parabola = type == "parabola";
                copy.points[0] = point(points[0]);
                copy.points[2] = point(points[points.size() - 1]);
                copy.points[1] = copy.parabola ? point(points[1]) : af::Vec2((copy.points[0] + copy.points[2]) / 2);
              }
              if (given.contains("holes")) {
                if (!given["holes"].is_array()) throw af::Error(kForm);
                for (const af::Json& hole : given["holes"]) {
                  if (!hole.is_object() || !hole.contains("center") || !hole.contains("radius") || !hole["radius"].is_number() ||
                      (hole.contains("otherRadius") && !hole["otherRadius"].is_number()) ||
                      (hole.contains("axisAngle") && !hole["axisAngle"].is_number()))
                    throw af::Error("simpleDomainShape: a hole has a center, [x, y], and a radius; an ellipse an otherRadius and an axisAngle as well");
                  shape.holes.push_back({point(hole["center"]), hole["radius"].get<double>(), hole.value("otherRadius", 0.0), hole.value("axisAngle", 0.0)});
                }
              }
              next.simpleDomainShape = std::move(shape);
            }
          }
          next.deformParameters = args.value("deformParameters", next.deformParameters);
          next.deformValue = std::clamp(args.value("deformValue", next.deformValue), kMinDeformValue, kMaxDeformValue);
          next.deformPerSide = args.value("deformPerSide", next.deformPerSide);
          if (args.contains("deformValues")) {
            next.deformValues = args["deformValues"].get<std::vector<double>>();
            for (double& value : next.deformValues) value = std::clamp(value, kMinDeformValue, kMaxDeformValue);
          }
          if (args.contains("hWidths")) next.hWidths = parse<patch::HWidths>(args["hWidths"], kHWidthNames, "h-width mode");
          next.hWidthAngle = std::clamp(args.value("hWidthAngle", next.hWidthAngle), kMinHWidthAngle, kMaxHWidthAngle);
          next.hWidthRatio = std::clamp(args.value("hWidthRatio", next.hWidthRatio), kMinHWidthRatio, kMaxHWidthRatio);
          if (args.contains("hWidthValues")) {
            next.hWidthValues = args["hWidthValues"].get<std::vector<std::array<double, 2>>>();
            for (auto& widths : next.hWidthValues)
              for (double& w : widths) w = std::clamp(w, kMinHWidth, kMaxHWidth);
          } else if (next.hWidths == patch::HWidths::Manual && settings_.hWidths != patch::HWidths::Manual && evaluation_) {
            // Manual widths start from the ones in effect, as in the panel.
            next.hWidthValues = evaluation_->hWidths;
          }
          next.patchDepth = args.value("depth", next.patchDepth);
          if (next.patchDepth < kMinPatchDepth || next.patchDepth > kMaxScriptedDepth)
            throw af::Error("depth must be 4 ... 10");
          if (args.contains("templateType"))
            next.templateType = parse<patch::Settings::TemplateType>(args["templateType"], kTemplateTypeNames, "template type");
          if (args.contains("interior"))
            next.templateInterior = parse<patch::Settings::TemplateInterior>(args["interior"], kInteriorNames, "interior");
          next.templateSmoothingOrder = args.value("smoothingOrder", next.templateSmoothingOrder);
          if (next.templateSmoothingOrder < 1 || next.templateSmoothingOrder > 3)
            throw af::Error("smoothingOrder must be 1, 2 or 3");
          if (args.contains("smoothingOperator"))
            next.templateOperator = parse<patch::Settings::TemplateOperator>(args["smoothingOperator"], kSmoothingOperatorNames,
                                                                             "smoothing operator");
          next.templateGuideSmoothNet = args.value("guideSmoothNet", next.templateGuideSmoothNet);
          next.templateGuideSmoothness = args.value("guideSmoothness", next.templateGuideSmoothness);
          if (!(next.templateGuideSmoothness > 0 && next.templateGuideSmoothness <= 1e6))
            throw af::Error("guideSmoothness must be above 0 (and at most 1e6)");
          if (args.contains("smoothingAt"))
            next.templateWeights = patch::Settings::TemplateWeights(
                parse<int>(args["smoothingAt"], kSmoothingAtNames, "layout of the smoothing weights"));
          if (args.contains("constraintForm"))
            next.constraintForm =
                parse<patch::Settings::ConstraintForm>(args["constraintForm"], kFormNames, "form of constrained ribbons");
          next.ng1Tolerance = args.value("ng1Tolerance", next.ng1Tolerance);
          next.ng1Refinements = args.value("ng1Refinements", next.ng1Refinements);
          if (patch::overCurvedDomain(next.type)) {
            if (!(next.ng1Tolerance > 0 && next.ng1Tolerance <= 90))
              throw af::Error("the tolerance of the approximate constrained ribbons must be in (0, 90] degrees");
            if (next.ng1Refinements < 0 || next.ng1Refinements > 6)
              throw af::Error("the knots of an approximate constrained ribbon can be refined 0 to 6 times");
          }
          next.ng1KeepEndDerivatives = args.value("ng1KeepEndDerivatives", next.ng1KeepEndDerivatives);
          return next;
        };
        if ((args.contains("compatibleTwists") && !args["compatibleTwists"].is_boolean()) ||
            (args.contains("compatibleDerivatives") && !args["compatibleDerivatives"].is_boolean()))
          throw af::Error("compatibleTwists and compatibleDerivatives are true or false");
        if (args.contains("resetInterior") && !args["resetInterior"].is_boolean()) throw af::Error("resetInterior is true or false");
        (void)read();
        // How the file is read comes first of what is done: it replaces the patch.
        if (args.contains("mergeSmoothCorners") || args.contains("mergeAngle") || args.contains("mergeContinuity")) {
          const bool merge = args.value("mergeSmoothCorners", mergeSmoothCorners_);
          const double angle = args.value("mergeAngle", mergeAngle_);
          if (!(angle >= 0.0 && angle <= patch::kMaxMergeAngle)) throw af::Error("mergeAngle is a number from 0 to 45");
          int continuity = mergeContinuity_;  // 0, 1 or 2
          if (args.contains("mergeContinuity")) {
            if (!args["mergeContinuity"].is_string()) throw af::Error("mergeContinuity is \"c0\", \"c1\" or \"c2\"");
            const std::string word = args["mergeContinuity"].get<std::string>();
            if (word != "c0" && word != "c1" && word != "c2") throw af::Error("mergeContinuity is \"c0\", \"c1\" or \"c2\"");
            continuity = word[1] - '0';
          }
          if (merge != mergeSmoothCorners_ || angle != mergeAngle_ || continuity != mergeContinuity_) {
            if (!lastFile_) throw af::Error("there is no file to read again");
            if (!setMergeSmoothCorners(merge, angle, continuity, false)) throw af::Error(error_);
          }
        }
        if (args.contains("compatibleTwists") || args.contains("compatibleDerivatives")) {
          const bool twists = args.value("compatibleTwists", compatibleTwists_);
          const bool derivatives = args.value("compatibleDerivatives", compatibleDerivatives_);
          if (twists != compatibleTwists_ || derivatives != compatibleDerivatives_) {
            if (!lastFile_) throw af::Error("there is no file to read again");
            if (!setCompatibleCorners(twists, derivatives, false)) throw af::Error(error_);
          }
        }
        patch::Settings next = read();
        // (All or nothing: the placed points come back if the rest fails.)
        const auto placed = model_.templatePoints;
        if (args.value("resetInterior", false)) model_.templatePoints.clear();
        if (!setSettings(next)) {
          model_.templatePoints = placed;
          throw af::Error(error_);
        }
        fitDomain_ = true;
        requestRedraw();
        return af::Reply{};
      });

  af::commands().add(
      "patch.show",
      R"(Switch what is drawn. Only what is given changes.
Arguments (all optional):
  controlNets: "none", "boundary" or "full" - the control points and nets of the patch: hidden, the boundary control polygons only, or all rows; the nets below are shown or not on their own
  ribbonNets: true or false - the inner rows of the control nets alone, as "full" and "boundary" set them
  templateNet: true or false - the control net of a patch with a template
  ribbonSurfaces: true or false - the ribbons as surface strips
  ribbonLength: number, above 0 up to 1 - how far those strips reach
  boundaryCurves: true or false
  inputRibbons: true or false - the ribbons as given of the sides that are blended from a constrained ribbon
  controlVectors: true or false - the control vectors of constrained ribbons
  tangentPlanes: true or false - the planes those vectors are confined to
  pinnedEnds: 0, 1 or 2 - how many control vectors stay put at each end of a side when one is dragged
  spatchNet: true or false - the S-patch net of a biharmonic S-patch
  transparent: true or false - the surface is transparent (its opacity then: style.set {surfaceOpacity}, below 1)
  template3d, template2d: true or false - the medial template on the surface, and in the domain
  axis3d, axis2d, previous3d, previous2d, base3d, base2d, maxima3d, maxima2d, domainFit3d, domainFit2d, nodes3d, nodes2d: true or false - to compare it with, each on its own and whether the template is shown or not: the parametric medial axis, the template of the previous depth, the base template of depth 2, the template with its interior vertices at the maxima of their blending functions, the template with its vertices where the control net of the domain has them, the template with its vertices at the nodes of their basis functions
  templateDepth: integer, 2 to 8 - the depth of the template shown (a patch with a template: while templateOfPatch is false)
  templateOfPatch: true or false - a patch with a template: show the template it is built on, whatever templateDepth is
  templateAxis, templatePrevious, templateBase, templateMaxima, templateDomainFit, templateNodes: true or false - short for both of axis3d and axis2d, and so on
  templateOverlay: "none", "mat", "previousDepth", "base", "maxima", "domainFit" or "nodes" - short for exactly one of those six in both views, or none of them
  domainWindow: true or false - the Domain window
  domainWireframe: true or false - the mesh of the domain
  domainEdit: true or false - the handles of the simplified domain in the Domain window ("Edit" there), which Shift-drag moves; patch.info's domainEdit tells where they are
  domainIsolines, surfaceIsolines: true or false - where iso-lines are drawn (patch.inspect chooses them)
  distanceSectors: true or false - with implicit local parameters, in the Domain window: the sectors of the plane in which the distance from the selected side's curve (patch.inspect's side) is formed in one way each, in colours, and the lines between them; patch.info's beyondDomain tells which there are
  outsideIsolines: true or false - with implicit local parameters, in the Domain window: the iso-lines of the distances that are shown (patch.inspect's distance and viewDistance) carried on out of the domain, with the levels continued in the same steps
  outsideMargin: number, 0.05 to 4 - how far around the domain those two reach, as a share of the domain's larger extent (0.5 by default)
  messages: true or false - the Messages window
  tab: "patch", "domain", "parameters", "ribbons", "inspect" or "view" - the tab of the sidebar ("domain", "parameters" and "ribbons" exist for the patches over the curved domain)
Example: {"controlNets": "boundary", "ribbonSurfaces": true, "ribbonLength": 0.5, "tab": "view"})",
      [this](const af::Json& args, const af::Arrays&) {
        requirePatch();
        const int depth = args.value("templateDepth", templateDepth_);
        const bool ofPatch = args.value("templateOfPatch", templateOfPatch_);
        const double length = args.value("ribbonLength", ribbonLength_);
        if (depth < kMinShownDepth || depth > kMaxShownDepth) throw af::Error("templateDepth must be 2 ... 8");
        // One of them by name, then each for both views, then each as given.
        auto on3d = overlays3d_, on2d = overlays2d_;
        if (args.contains("templateOverlay")) {
          const int one = parse<int>(args["templateOverlay"], kOverlayNames, "template overlay");
          on3d = on2d = {one == 1, one == 2, one == 3, one == 4, one == 5, one == 6};
        }
        const auto read = [&args](const char* both, const char* in3d, const char* in2d, bool& value3d, bool& value2d) {
          if (args.contains(both)) value3d = value2d = args[both].get<bool>();
          value3d = args.value(in3d, value3d);
          value2d = args.value(in2d, value2d);
        };
        read("templateAxis", "axis3d", "axis2d", on3d.medialAxis, on2d.medialAxis);
        read("templatePrevious", "previous3d", "previous2d", on3d.previousDepth, on2d.previousDepth);
        read("templateBase", "base3d", "base2d", on3d.base, on2d.base);
        read("templateMaxima", "maxima3d", "maxima2d", on3d.atMaxima, on2d.atMaxima);
        read("templateDomainFit", "domainFit3d", "domainFit2d", on3d.atDomainFit, on2d.atDomainFit);
        read("templateNodes", "nodes3d", "nodes2d", on3d.atNodes, on2d.atNodes);
        if (!(length > 0 && length <= 1)) throw af::Error("ribbonLength must be in (0, 1]");
        const bool vectors = args.value("controlVectors", showVectors_);
        // (freeCorners is the former name of pinnedEnds 0, as against 1.)
        const int pinned = args.contains("pinnedEnds") ? pinnedEndsOf(args["pinnedEnds"])
                           : args.contains("freeCorners") ? (args["freeCorners"].get<bool>() ? 0 : 1)
                           : pinnedEnds_;
        const bool planes = args.value("tangentPlanes", showPlanes_);
        const bool inputRibbons = args.value("inputRibbons", showInputRibbons_);
        const bool messages = args.value("messages", messages_.shown);
        const bool derivedNet = args.value("spatchNet", showDerivedNet_);
        applyTransparency();
        const bool transparent = args.value("transparent", transparent_);
        const std::optional<Tab> tabWanted =
            args.contains("tab") ? std::optional<Tab>(parse<Tab>(args["tab"], kTabNames, "tab")) : std::nullopt;
        // How much of the control nets: by the one choice of the View tab, or
        // (as before it) by the inner rows alone.
        bool nets = args.value("ribbonNets", showRibbonNets_);
        int level = controlNetLevel();
        const bool levelGiven = args.contains("controlNets");
        if (levelGiven) {
          level = parse<int>(args["controlNets"], kControlNetNames, "choice of control nets");
          if (level > 0) nets = level == 2;
        }
        const bool templateNet = args.value("templateNet", showTemplateNet_);
        // Something of the control structure switched on while all of it is
        // off by the style: see wakeControlStructure().
        const auto on = [&args](const char* key) { return args.contains(key) && args[key].get<bool>(); };
        const bool wake = !style.handles && ((levelGiven && level > 0) || on("templateNet") || on("spatchNet") ||
                                             on("controlVectors") || on("inputRibbons"));
        const bool modelNetsBefore = showModelNets_;
        const bool modelNets = levelGiven ? level > 0 : wake ? false : showModelNets_;
        const bool surfaces = args.value("ribbonSurfaces", showRibbonSurfaces_);
        const bool curves = args.value("boundaryCurves", showCurves_);
        const bool template3d = args.value("template3d", showSurfaceTemplate_);
        const bool template2d = args.value("template2d", showDomainTemplate_);
        const bool domain = args.value("domainWindow", showDomain_);
        const bool domainMesh = args.value("domainWireframe", showDomainMesh_);
        const bool domainEdit = args.value("domainEdit", editDomain_);
        const bool domainIso = args.value("domainIsolines", showDomainIso_);
        const bool surfaceIso = args.value("surfaceIsolines", showSurfaceIso_);
        const bool sectors = args.value("distanceSectors", showSectors_);
        const bool outsideIso = args.value("outsideIsolines", showOutsideIso_);
        const double outsideMargin = args.value("outsideMargin", outsideMargin_);
        if (!(outsideMargin >= kMinOutsideMargin && outsideMargin <= kMaxOutsideMargin))
          throw af::Error("outsideMargin is a number from 0.05 to 4");

        // Everything has been read: nothing below fails but the evaluation
        // that a template asked for may need, and then all of it is undone.
        const auto all = [this] {
          return std::tie(showRibbonNets_, showRibbonSurfaces_, ribbonLength_, showCurves_, showSurfaceTemplate_,
                          showDomainTemplate_, templateDepth_, templateOfPatch_, overlays3d_, overlays2d_, showDomain_, showDomainMesh_,
                          showDomainIso_, showSurfaceIso_, showVectors_, pinnedEnds_, showPlanes_,
                          showInputRibbons_, messages_.shown);
        };
        const auto before = std::make_tuple(showRibbonNets_, showRibbonSurfaces_, ribbonLength_, showCurves_,
                                            showSurfaceTemplate_, showDomainTemplate_, templateDepth_,
                                            templateOfPatch_, overlays3d_, overlays2d_, showDomain_, showDomainMesh_, showDomainIso_,
                                            showSurfaceIso_, showVectors_, pinnedEnds_, showPlanes_,
                                            showInputRibbons_, messages_.shown);
        const auto selectedVector = selectedControlVector();
        all() = std::make_tuple(nets, surfaces, length, curves, template3d, template2d, depth, ofPatch, on3d, on2d, domain,
                                domainMesh, domainIso, surfaceIso, vectors, pinned, planes, inputRibbons, messages);

        setTemplateSettings(settings_);
        showModelNets_ = modelNets;
        const bool netsChanged = nets != std::get<0>(before) || modelNets != modelNetsBefore;
        if (settings_ != shown_) {
          if (!modelChanged(patch::Change::Everything)) {
            all() = before;
            showModelNets_ = modelNetsBefore;
            setTemplateSettings(settings_);
            controls_->innerRows = showRibbonNets_;
            controls_->modelNets = showModelNets_;
            controls_->refresh(settings_.type);
            throw af::Error(error_);
          }
        } else {
          // Which nets are drawn is not a matter of the patch: nothing is evaluated for it
          // (as the "Control nets" choice of the View tab, setControlNetLevel()).
          if (netsChanged) {
            controls_->innerRows = showRibbonNets_;
            controls_->modelNets = showModelNets_;
            controls_->refresh(settings_.type);
            showConstrainedNets();
            editor.clear();  // the handles are different ones now
            showFields();    // ... so no control point is selected any more
          }
          showRibbons();
        }
        editDomain_ = domainEdit;
        if (sectors != showSectors_ || outsideIso != showOutsideIso_ || outsideMargin != outsideMargin_) {
          showSectors_ = sectors;
          showOutsideIso_ = outsideIso;
          outsideMargin_ = outsideMargin;
          showFields();
          fitDomain_ = true;
        }
        if (tabWanted) wantedTab_ = tabWanted;
        if (wake || (levelGiven && level > 0)) style.handles = true;
        if (templateNet != showTemplateNet_) {
          showTemplateNet_ = templateNet;
          showTemplateNet();
        }
        showDerivedNet_ = derivedNet;
        transparent_ = transparent;
        applyTransparency();
        controls_->setDerivedNet(evaluation_.get(), showDerivedNet_);
        showInputRibbons();
        showControlVectors(selectedVector);
        requestRedraw();
        return af::Reply{};
      });

  af::commands().add(
      "patch.inspect",
      R"(Choose the iso-lines to draw, on the surface and in the domain. Only what is given changes.
Arguments (all optional):
  side: integer - the selected side, counted from 0 over all loops
  h, s, sideBlend: true, false, or a list of "selected", "previous", "next", "all" - the sides whose distance parameter, side parameter and blend function are shown
  distance: the same - with implicit local parameters (see patch.set's localParameters): the sides whose distance field is shown, the distance from the side's line or parabola, or from a hole's circle or ellipse, measured as implicitDistance and, for a hole, implicitHoleDistance say
  viewDistance, viewWeight: the same - with implicit local parameters: the distances and the weights that the h of the selected side is formed from; here "selected", "previous" and "next" choose among the curves of that side's view (see patch.field): the side itself, the previous and the next side - where an h-width has cut one in two, its piece next to the selected side, the neighbour in the formula; "all": every curve, the far pieces and the holes included
  controlBlend: true or false - the blend function of the selected control point
  deficiency: true or false - the deficiency of the sum of the blends
  levels: object - the iso-line levels of "h", "s", "blend", "deficiency", "distance" (both kinds of distance) and "weight": each a number of lines (0 to 30) or a list of values
  height: "none", "h", "s", "sideBlend", "controlBlend", "deficiency", "distance", "viewDistance" or "viewWeight" - the field the domain is lifted by (a level surface)
Example: {"side": 1, "h": true, "s": ["selected", "next"], "levels": {"h": 12, "s": [0.25, 0.5, 0.75]}})",
      [this](const af::Json& args, const af::Arrays&) {
        requirePatch();
        Inspector next = inspector_;  // all or nothing
        next.side = args.value("side", next.side);
        if (next.side < 0 || next.side >= sideCount(*evaluation_)) throw af::Error("the patch has no such side");
        if (args.contains("h")) next.h = parseScope(args["h"]);
        if (args.contains("s")) next.s = parseScope(args["s"]);
        if (args.contains("sideBlend")) next.sideBlend = parseScope(args["sideBlend"]);
        if (args.contains("distance")) next.distance = parseScope(args["distance"]);
        if (args.contains("viewDistance")) next.viewDistance = parseScope(args["viewDistance"]);
        if (args.contains("viewWeight")) next.viewWeight = parseScope(args["viewWeight"]);
        next.controlBlend = args.value("controlBlend", next.controlBlend);
        next.deficiency = args.value("deficiency", next.deficiency);
        if (args.contains("levels")) {
          for (const auto& [key, value] : args["levels"].items()) {
            if (key == "h") next.hLevels = parseLevelSpec(value);
            else if (key == "s") next.sLevels = parseLevelSpec(value);
            else if (key == "blend") next.blendLevels = parseLevelSpec(value);
            else if (key == "deficiency") next.deficiencyLevels = parseLevelSpec(value);
            else if (key == "distance") next.distanceLevels = parseLevelSpec(value);
            else if (key == "weight") next.weightLevels = parseLevelSpec(value);
            else throw af::Error("unknown level setting '" + key + "' (h, s, blend, deficiency, distance, weight)");
          }
        }
        if (args.contains("height")) {
          if (args["height"] == "none") next.height.reset();
          else next.height = parse<FieldType>(args["height"], kFieldNames, "field");
        }
        inspector_ = next;
        syncLevelText();
        inspectorChanged();
        return af::Reply{};
      });

  af::commands().add(
      "patch.net",
      R"(Get the control net of a patch with a template. The types templateGBS and hybridGBS have one; it is an error for the others.
Returns:
  firstHandle: integer - the handle of the first interior control point in the object "control points"
  vertices: list of integers - the points that can be placed: point vertices[k] is handle firstHandle + k (patch.move places it)
Returns arrays:
  points: N x 3 numbers - the control points
  edges: M x 2 integers - the points each edge joins, counted from 0
  classes: N integers - 0 corner, 1 outer, 2 interior, 3 middle
  interior: N integers - 1 for a point that can be placed, else 0
  placed: N integers - 1 for a point placed by hand, else 0
  places: N x 3 integers - side, row and column of each point in the template)",
      [this](const af::Json&, const af::Arrays&) {
        requirePatch();
        if (!evaluation_->templateNet) throw af::Error("this patch type has no template");
        const patch::Evaluation::TemplateNet& net = *evaluation_->templateNet;
        std::vector<double> points;
        std::vector<std::int32_t> edges, classes, places, interior(net.interior.begin(), net.interior.end()),
            placed(net.placed.begin(), net.placed.end());
        for (const af::Vec3& p : net.points) points.insert(points.end(), {p.x(), p.y(), p.z()});
        for (const auto& edge : net.edges) edges.insert(edges.end(), {std::int32_t(edge[0]), std::int32_t(edge[1])});
        for (patch::NetClass c : net.classes) classes.push_back(std::int32_t(c));
        for (const auto& place : net.places) places.insert(places.end(), place.begin(), place.end());
        af::Reply reply;
        reply.arrays.add<double>("points", points, {net.points.size(), 3});
        reply.arrays.add<std::int32_t>("edges", edges, {net.edges.size(), 2});
        reply.arrays.add<std::int32_t>("classes", classes);
        reply.arrays.add<std::int32_t>("interior", interior);
        reply.arrays.add<std::int32_t>("placed", placed);
        reply.arrays.add<std::int32_t>("places", places, {net.places.size(), 3});
        reply.result["firstHandle"] = controls_->firstTemplateHandle();
        reply.result["vertices"] = af::Json::array();
        for (std::size_t k = 0; controls_->templateVertex(controls_->firstTemplateHandle() + k); ++k)
          reply.result["vertices"].push_back(*controls_->templateVertex(controls_->firstTemplateHandle() + k));
        return reply;
      });

  af::commands().add(
      "patch.move",
      R"(Move a control point of the patch and evaluate it. If the point cannot go there, or the patch cannot be evaluated then, it is an error and nothing has changed.
Arguments:
  handle: integer - which handle of the object "control points", counted from 0 as in object.handles: a control point, an interior point of a template net (patch.net) or the tip of a control vector (patch.constraints)
  position: [x, y, z] - where it goes
Example: {"handle": 0, "position": [0, 0, 10]})",
      [this](const af::Json& args, const af::Arrays&) {
        requirePatch();
        const std::int64_t handle = args.at("handle").get<std::int64_t>();
        const std::vector<double> p = args.at("position").get<std::vector<double>>();
        if (p.size() != 3) throw af::Error("position must be three numbers");
        if (handle < 0 || std::size_t(handle) >= controls_->handleCount())
          throw af::Error("the patch has no such handle");
        const patch::PatchModel before = model_;
        controls_->takeChange();  // (nothing pending)
        controls_->moveHandle(std::size_t(handle), {p[0], p[1], p[2]});
        const auto moved = controls_->takeChange();
        const bool ok = moved && evaluate(moved->constraintsOnly ? patch::Change::Interior : patch::Change::Everything);
        if (!ok) {
          const std::string why = moved ? error_ : "the handle cannot be moved there";
          model_ = before;
          controls_->refresh(settings_.type);
          afterFailedInterior();
          showEvaluation();  // the handles of the patch on screen, where they were
          throw af::Error(why);
        }
        refineAfterDrag_ = false;
        requestRedraw();
        return af::Reply{};
      });

  af::commands().add(
      "patch.multipliers",
      R"(Get or set the ribbon multipliers of a patch over the curved domain. The multiplier m of a side scales its cross-derivative and nothing else: it is the constrained ribbon with the constant functions alpha = m and beta = 0 (patch.constrain), which keeps the degree and the knots of the ribbon and moves its second control row to boundary + m * (second row - boundary). The boundary and the tangent planes along it stay. Setting a multiplier replaces the alpha and beta a side has; 1 is the ribbon as given. Sides whose ribbons have more than two rows cannot be constrained and have no multiplier. Without arguments nothing is changed. If the patch cannot be evaluated with the new multipliers it is an error and nothing has changed.
Arguments (none; or all; or values; or side and value):
  all: positive number - the multiplier of every side that can be constrained
  values: list with one entry per side, over all loops in their order - a positive number, or null to leave the side as it is
  side: integer - one side, counted from 0 over all loops ...
  value: positive number - ... and its multiplier
Returns:
  multipliers: list with one entry per side - its multiplier; null for a side that is scaled otherwise or sheared (patch.constraints has its alpha and beta), or cannot be constrained
Example: {"side": 2, "value": 1.5})",
      [this](const af::Json& args, const af::Arrays&) {
        requirePatch();
        if (!isCurvedDomain() || !evaluation_)
          throw af::Error("only the patches over the curved domain have ribbon multipliers");
        const std::size_t sides = evaluation_->constraints.size();
        const bool all = args.contains("all"), list = args.contains("values"),
                   one = args.contains("side") || args.contains("value");
        if (all || list || one) {
          if (int(all) + int(list) + int(one) != 1) throw af::Error("give either all, or values, or side and value");
          std::vector<std::optional<double>> values(sides);
          if (all) {
            const double m = args["all"].get<double>();
            std::size_t set = 0;
            for (std::size_t i = 0; i < sides; ++i)
              if (evaluation_->constraints[i].unavailable.empty()) {
                values[i] = m;
                ++set;
              }
            if (set == 0) throw af::Error("no side of the patch can be constrained: the ribbons need exactly two rows");
          } else if (list) {
            if (!args["values"].is_array() || args["values"].size() != sides)
              throw af::Error("values must have one entry per side: " + std::to_string(sides));
            for (std::size_t i = 0; i < sides; ++i)
              if (!args["values"][i].is_null()) values[i] = args["values"][i].get<double>();
          } else {
            if (!args.contains("side") || !args.contains("value")) throw af::Error("side and value go together");
            const std::int64_t side = args["side"].get<std::int64_t>();
            if (side < 0 || std::size_t(side) >= sides) throw af::Error("the patch has no such side");
            values[std::size_t(side)] = args["value"].get<double>();
          }
          if (!constrain([&] { patch::setMultipliers(model_, *evaluation_, values); })) throw af::Error(error_);
          if (all) {
            // (The sliders that set all sides show what the sides have.)
            constantAlpha_ = args["all"].get<double>();
            constantBeta_ = 0.0;
          }
          placementNote_.clear();
          requestRedraw();
        }
        af::Reply reply;
        af::Json multipliers = af::Json::array();
        for (const patch::Evaluation::Constraint& c : evaluation_->constraints) {
          const std::optional<double> m = patch::multiplier(c);
          multipliers.push_back(m ? af::Json(*m) : af::Json(nullptr));
        }
        reply.result = {{"multipliers", std::move(multipliers)}};
        return reply;
      });

  af::commands().add(
      "patch.recent",
      R"(Get the recent files (File > Recent; twenty at most). Optionally open one, take one off the list, or empty the list.
Arguments:
  open: integer, optional - open that file of the list again, counted from 0
  remove: integer, optional - take that file off the list, counted from 0
  clear: true or false, optional - empty the list
Returns:
  files: a list, most recent first, with for each file its name, sample (true for a bundled sample) and bytes (its size)
Example: {"open": 0})",
      [this](const af::Json& args, const af::Arrays&) {
        if (args.contains("open")) {
          const std::int64_t index = args["open"].get<std::int64_t>();
          if (index < 0 || std::size_t(index) >= recent_.entries().size()) throw af::Error("there is no such recent file");
          const af::RecentFiles::Entry entry = recent_.entries()[std::size_t(index)];  // (opening reorders the list)
          if (entry.sample) load(sample(entry.name), true);
          else load(af::File{entry.name, entry.data});
        } else if (args.contains("remove")) {
          const std::int64_t index = args["remove"].get<std::int64_t>();
          if (index < 0 || std::size_t(index) >= recent_.entries().size()) throw af::Error("there is no such recent file");
          recent_.remove(std::size_t(index));
        } else if (args.value("clear", false)) {
          recent_.clear();
        }
        af::Reply reply;
        reply.result["files"] = af::Json::array();
        for (const af::RecentFiles::Entry& entry : recent_.entries())
          reply.result["files"].push_back({{"name", entry.name}, {"sample", entry.sample}, {"bytes", entry.data.size()}});
        requestRedraw();
        return reply;
      });

  af::commands().add(
      "patch.export",
      R"(Get the patch that is shown, or its domain, as the text of a file (File > Export). An error if there is no patch or the format cannot hold it; nothing changes.
Arguments:
  format: "mgbs", "gbs", "ngbs" or "dom" - mgbs: the ribbons the patch is blended with, every loop (a side with a constrained ribbon as the ribbon that was built for it, of raised degree in the exact form; a closed side in its periodic form); gbs: the same for a patch without holes; ngbs: the ribbons as given, each with the scalar functions alpha and beta of its constraint and, as its two h-splits, its h-widths in use towards the previous and the next side (patch.info's hWidths; 0 0 would stand for automatic), the header with whether the h-widths are the automatic ones, their angle and their ratio (no closed sides: read the file without mergeSmoothCorners for those); dom: the curves of the simplified domain, or the sides of a polygonal one - a line "sides holes", per side its degree (1 or 2) and the x y of its ends or its three Bezier control points, per hole the number of its foci (1: a circle, 2: an ellipse), their x y and the sum of the distances from them (the radius; twice the major semi-axis)
  save: true or false, optional - also hand the file to the user: a download in the browser, a file in the current directory on the desktop (default false)
Returns:
  name: string - the name of the file: that of the patch file with "_out" and the extension, for dom with ".dom"
  text: string - its contents
  saved: true or false - whether it was handed to the user
Example: {"format": "mgbs"})",
      [this](const af::Json& args, const af::Arrays&) {
        if (!args.contains("format") || !args["format"].is_string()) throw af::Error("format must be \"mgbs\", \"gbs\", \"ngbs\" or \"dom\"");
        const Exported file = exported(args["format"].get<std::string>());
        bool saved = false;
        if (args.value("save", false)) {
          saved = af::platform::saveFile(file.name, file.text);
          say(saved ? "Wrote " + file.name + "." : "Could not write " + file.name + ".");
          requestRedraw();
        }
        af::Reply reply;
        reply.result = {{"name", file.name}, {"text", file.text}, {"saved", saved}};
        return reply;
      });

  af::commands().add(
      "patch.messages",
      R"(Get the list of the Messages window. Optionally empty it.
Arguments:
  clear: true or false, optional - empty the list first
Returns:
  messages: a list with, for each message, time (seconds since the applet started), text and count (how many times in a row)
  notes: string - the notes on the patch as it is now (patch.info's warning)
Example: {"clear": true})",
      [this](const af::Json& args, const af::Arrays&) {
        if (args.value("clear", false)) messages_.clear();
        af::Reply reply;
        reply.result["messages"] = af::Json::array();
        for (const MessageLog::Message& message : messages_.messages())
          reply.result["messages"].push_back({{"time", message.time}, {"text", message.text}, {"count", message.count}});
        reply.result["notes"] = hasPatch_ && evaluation_ ? evaluation_->warning : std::string();
        requestRedraw();
        return reply;
      });

  af::commands().add(
      "patch.constraints",
      R"(Get the constrained ribbons of a patch over the curved domain. For every side: the scalar functions alpha (scaling) and beta (shearing) of its cross-derivative, and the control vectors that show them.
Returns:
  form: "exact" or "approximate"
  sides: a list with one object per side, described below
  firstHandle: integer - the handle of the first control vector's tip in the object "control points" (they are shown with patch.show {"controlVectors": true})
  handles: list of [side, vector] - handles[k] is handle firstHandle + k
A side has: loop, side (where it is in the patch) and ribbons (its running number among the sides of the model, as a list of one); unavailable (why it cannot be constrained, or empty); given and constrained (true or false: it came with scalar functions; it is scaled or sheared now); alpha, beta ([min, max] of the functions); degree, knots, alphaCoefficients, betaCoefficients, periodic (the functions as B-splines); crossDegree, ribbonDegree, ribbonColumns (the ribbon the patch is blended from); built, exact, withinTolerance, endDerivativesKept (true or false), maxAngle, meanAngle (degrees) and refinements (how the constrained ribbon came out); vectors: a list with s, base, tip, alpha, beta, corner and fromEnd for each control vector.)",
      [this](const af::Json&, const af::Arrays&) {
        requirePatch();
        af::Reply reply;
        reply.result = constraintsJson();
        return reply;
      });

  af::commands().add(
      "patch.constrain",
      R"(Edit the constrained ribbons, in one of eight ways. For patches over the curved domain whose ribbons have exactly two rows. If the patch cannot be evaluated with the result, it is an error and nothing has changed.
Arguments (one of vector, side, constant, place, elevate, refine, scalars, reset):
  vector: [side, index] - move a control vector, with tip; it stays in its tangent plane
  tip: [x, y, z] - where the tip of that vector goes
  side: integer - set the scalars of this side at a parameter, with s, alpha and beta
  s: number from 0 to 1 - the parameter along the side
  alpha, beta: numbers - the scaling and the shearing there
  constant: [alpha, beta] - the same scaling and shearing everywhere, on all sides
  place: "alphaBeta" or "alpha" - the initial placement of the ribbons, setting both functions or alpha only
  elevate: integer - raise the degree of the functions of this side (more freedom, the same functions)
  refine: integer - halve their knot spans likewise
  scalars: list with one entry per side, over all loops in their order - the functions of every side at once, as patch.constraints gives them: an object with degree, knots, alphaCoefficients and betaCoefficients (what else it has is not read), or null for the ribbon as given; what the sides had is lost. The functions must be B-splines over [0, 1] with clamped knots - of a closed side periodic, as that side has them -, of degree 7 at most and 64 coefficients at most
  reset: true - back to the ribbons as given
  pinnedEnds: 0, 1 or 2, optional - what an edit or the placement leaves alone at the ends of a side: nothing, the vectors at the corners, those and the twists (default: as set in the Ribbons tab)
Returns: what patch.constraints returns, after the edit; for place also
  placement: a list with one object per side: placed, samples, extended, fitError, meanAlpha, minAlpha, maxAlpha, note
Example: {"constant": [1.5, 0]}
Example: {"side": 0, "s": 0.5, "alpha": 2, "beta": 0.1, "pinnedEnds": 1}
Example: {"reset": true})",
      [this](const af::Json& args, const af::Arrays&) {
        requirePatch();
        if (evaluation_->constraints.empty()) throw af::Error("this patch type has no constrained ribbons");
        const char* const actions[] = {"vector", "side", "constant", "place", "elevate", "refine", "scalars", "reset"};
        const auto given = std::count_if(std::begin(actions), std::end(actions),
                                         [&](const char* action) { return args.contains(action); });
        if (given != 1)
          throw af::Error("give one of vector (with tip), side (with s, alpha, beta), constant, place, elevate, "
                          "refine, scalars or reset");
        // Read everything first: a bad request must change nothing.
        const bool placing = args.contains("place");
        const int pinned = args.contains("pinnedEnds") ? pinnedEndsOf(args["pinnedEnds"])
                           : args.contains("freeCorners") ? (args["freeCorners"].get<bool>() ? 0 : 1)
                           : placing ? placePinnedEnds_ : pinnedEnds_;
        const auto numbers = [&](const char* key, std::size_t count) {
          const std::vector<double> values = args.at(key).get<std::vector<double>>();
          if (values.size() != count)
            throw af::Error(std::string(key) + " must be " + std::to_string(count) + " numbers");
          return values;
        };
        const auto sideOf = [&](const char* key) {
          const std::int64_t side = args.at(key).get<std::int64_t>();
          if (side < 0 || std::size_t(side) >= evaluation_->constraints.size())
            throw af::Error("the patch has no such side");
          return int(side);
        };
        af::Json placement;
        bool ok = true;
        if (args.contains("vector")) {
          const std::vector<std::int64_t> vector = args["vector"].get<std::vector<std::int64_t>>();
          if (vector.size() != 2 || vector[0] < 0 || vector[1] < 0) throw af::Error("vector must be [side, index]");
          const std::vector<double> tip = numbers("tip", 3);
          ok = constrain([&] {
            patch::moveControlVector(model_, *evaluation_, int(std::min<std::int64_t>(vector[0], 1 << 20)),
                                     std::size_t(vector[1]), {tip[0], tip[1], tip[2]}, pinned);
          });
        } else if (args.contains("side")) {
          const int side = sideOf("side");
          const double at = args.at("s").get<double>(), alpha = args.at("alpha").get<double>(),
                       beta = args.at("beta").get<double>();
          ok = constrain([&] { patch::setControlValues(model_, *evaluation_, side, at, alpha, beta, pinned); });
        } else if (args.contains("constant")) {
          const std::vector<double> values = numbers("constant", 2);
          ok = constrain([&] { patch::setConstantScalars(model_, *evaluation_, values[0], values[1]); });
          if (ok) {
            constantAlpha_ = values[0];
            constantBeta_ = values[1];
            placementNote_.clear();
          }
        } else if (args.contains("place")) {
          const bool alphaOnly = parse<int>(args["place"], kPlacementNames, "placement") == 1;
          const auto report = placeRibbons(alphaOnly, pinned);
          ok = report.has_value();
          placement = af::Json::array();
          for (const patch::Placement& p : report.value_or(std::vector<patch::Placement>()))
            placement.push_back({{"placed", p.placed},     {"samples", p.samples},     {"extended", p.extended},
                                 {"fitError", p.fitError}, {"meanAlpha", p.meanAlpha}, {"minAlpha", p.minAlpha},
                                 {"maxAlpha", p.maxAlpha}, {"note", p.note}});
        } else if (args.contains("elevate")) {
          const int side = sideOf("elevate");
          ok = constrain([&] { patch::elevateScalars(model_, *evaluation_, side); });
        } else if (args.contains("refine")) {
          const int side = sideOf("refine");
          ok = constrain([&] { patch::refineScalars(model_, *evaluation_, side); });
        } else if (args.contains("scalars")) {
          const af::Json& list = args["scalars"];
          const char* const kForm = "scalars is a list with, per side, null or an object with degree, knots, alphaCoefficients and betaCoefficients";
          if (!list.is_array()) throw af::Error(kForm);
          if (list.size() != evaluation_->constraints.size())
            throw af::Error("scalars must have one entry per side: " + std::to_string(evaluation_->constraints.size()));
          std::vector<patch::Scalars> scalars(list.size());
          for (std::size_t side = 0; side < list.size(); ++side) {
            const af::Json& entry = list[side];
            if (entry.is_null()) continue;
            const auto listOf = [&](const char* key) {
              if (!entry.contains(key) || !entry[key].is_array()) throw af::Error(kForm);
              for (const af::Json& number : entry[key])
                if (!number.is_number()) throw af::Error(kForm);
              return entry[key].get<std::vector<double>>();
            };
            if (!entry.is_object() || !entry.contains("degree") || !entry["degree"].is_number_integer()) throw af::Error(kForm);
            const std::int64_t degree = entry["degree"].get<std::int64_t>();
            if (degree < 0 || degree > 100) throw af::Error("side " + std::to_string(side) + ": the scalar functions have no such degree");
            patch::Scalars& s = scalars[side];
            s.degree = int(degree);
            s.knots = listOf("knots");
            s.alpha = listOf("alphaCoefficients");
            s.beta = listOf("betaCoefficients");
            if (s.alpha.empty()) throw af::Error("side " + std::to_string(side) + ": the scalar functions have no coefficients (null stands for the ribbon as given)");
            // (Closed or not is the side's to say.)
            s.periodic = evaluation_->constraints[side].scalars.periodic;
          }
          ok = constrain([&] { patch::setScalars(model_, *evaluation_, scalars); });
          if (ok) placementNote_.clear();
        } else {
          if (!args["reset"].get<bool>()) throw af::Error("reset must be true");
          ok = resetConstraints();
        }
        if (!ok) throw af::Error(error_);
        requestRedraw();
        af::Reply reply;
        reply.result = constraintsJson();
        if (!placement.is_null()) reply.result["placement"] = std::move(placement);
        return reply;
      });

  af::commands().add(
      "patch.examine",
      R"(Pick a point of the patch and examine it (Pick & Examine). Returns its local parameters and blends; without a point, the state as it is.
Arguments (all optional; at most one of vertex, triangle, domain, clear):
  on: true or false - switch picking with the mouse on or off
  snap: true or false - picks snap to the nearest vertex
  vertex: integer - pick a vertex of the mesh "patch", counted from 0
  triangle: integer - pick a point inside this triangle, with weights
  weights: [a, b, c] - its weights on the corners of the triangle (not negative, not all zero)
  domain: [u, v] - pick the point at this position of the domain
  clear: true - drop the picked point
Returns:
  on, snap, picked: true or false
  vertex: integer or nothing - the vertex, if the point is one (this and what follows only for a picked point)
  triangle: integer - the triangle it is in
  weights: [a, b, c] - its weights there
  domain: [u, v] - its position in the domain
  position: [x, y, z] - on the surface
  sides: a list with, per side, s and h (its local parameters), blend and blendNormalized (the side's blend sum with the weights mu, and its share of all sides), plain and plainNormalized (the same without the weights), distance (with implicit local parameters: from the side's curve in the simplified domain); nothing where the patch type has none
  view: object or nothing - with implicit local parameters, what the h of the selected side (patch.inspect's side) is formed from: side, and curves, a list with, per curve of the side's view, loop, side, from, to (see patch.field), distance and weight
  blendTotal, plainTotal: numbers or nothing - the sums over the sides
  deficiency: number or nothing - of the blend sum
  controlBlend: number or nothing - the blend of the selected control point
Example: {"on": true, "vertex": 30}
Example: {"domain": [0.2, 0.1]})",
      [this](const af::Json& args, const af::Arrays&) {
        requirePatch();
        const patch::Evaluation& e = *evaluation_;
        const auto& triangles = e.surface.triangles;
        const bool on = args.value("on", examine_);
        const bool snap = args.value("snap", snapPick_);
        const bool clear = args.value("clear", false);
        const int given = int(args.contains("vertex")) + int(args.contains("triangle")) + int(args.contains("domain"));
        if (given > 1 || (given == 1 && clear))
          throw af::Error("give one of vertex, triangle (with weights), domain or clear");
        std::optional<af::MeshPoint> at;
        if (args.contains("vertex")) {
          const std::int64_t vertex = args["vertex"].get<std::int64_t>();
          for (std::size_t t = 0; t < triangles.size() && !at; ++t)
            for (int i = 0; i < 3 && !at; ++i)
              if (std::int64_t(triangles[t][std::size_t(i)]) == vertex) at = af::MeshPoint{t, af::Vec3::Unit(i)};
          if (!at) throw af::Error("the patch has no such vertex");
        } else if (args.contains("triangle")) {
          const std::int64_t triangle = args["triangle"].get<std::int64_t>();
          if (triangle < 0 || std::size_t(triangle) >= triangles.size()) throw af::Error("the patch has no such triangle");
          const std::vector<double> w = args.at("weights").get<std::vector<double>>();
          if (w.size() != 3) throw af::Error("weights must be three numbers");
          const af::Vec3 weights{w[0], w[1], w[2]};
          if (!weights.allFinite() || weights.minCoeff() < 0.0 || !(weights.sum() > 0.0))
            throw af::Error("weights must be non-negative and not all zero");
          at = af::MeshPoint{std::size_t(triangle), weights / weights.sum()};
        } else if (args.contains("domain")) {
          const std::vector<double> uv = args["domain"].get<std::vector<double>>();
          if (uv.size() != 2) throw af::Error("domain must be two numbers");
          at = af::locate({uv[0], uv[1]}, e.domain, triangles);
          if (!at) throw af::Error("that position is outside the domain");
        }
        examine_ = on;
        snapPick_ = snap;
        if (at) setPick(*at);
        else {
          if (clear) pick_.reset();
          refreshExamination();
        }
        af::Reply reply;
        reply.result = examinationJson();
        return reply;
      });

  af::commands().add(
      "patch.field",
      R"(Get a field of the patch as numbers per vertex. An error if the patch type has no such field.
Arguments:
  field: "h", "s", "sideBlend", "controlBlend" or "deficiency" - the distance and the side parameter of a side, its blend function, the blend function of the selected control point, the deficiency of the blend sum; with implicit local parameters also "distance", "viewDistance" or "viewWeight" - the distance from the side's curve in the simplified domain, and the distance from, or the weight of, one of the curves that the side's h is formed from
  side: integer, optional - the side, counted from 0 (default: the selected one, see patch.inspect)
  curve: integer, optional - for "viewDistance" and "viewWeight": which curve of the side's view, counted from 0 (default 0, the side itself)
Returns:
  curves: list - for "viewDistance" and "viewWeight": the side's view, the curves its h is formed from, in the order of the formula: each with loop (0: a side of the perimeter or a piece of it; k: hole k), side, and from and to (the piece, in the parameter of its side; neighbours are cut at the side's h-widths). h = 1 - (the weights of curves 0 and 1); for a hole 1 - the weight of the hole, and with implicitHoleWeight "square" the square root of that
Returns arrays:
  values: N numbers - one per vertex of the mesh "patch"
  domain: N x 2 numbers - the vertices in the domain of the patch
Example: {"field": "h", "side": 0})",
      [this](const af::Json& args, const af::Arrays&) {
        requirePatch();
        const patch::Evaluation& e = *evaluation_;
        const FieldType type = parse<FieldType>(args.at("field"), kFieldNames, "field");
        const int side = args.value("side", inspector_.side);
        if (side < 0 || side >= sideCount(e)) throw af::Error("the patch has no such side");
        if (!e.has(fieldKind(type))) throw af::Error("this patch type has no such field");
        const SideRef ref = sideRef(e, side);
        patch::FieldId id{fieldKind(type), ref.loop, ref.side, 0, 0};
        if (type == FieldType::ControlBlend) {
          const std::optional<patch::Handle> selected = selectedControlPoint();
          if (!selected || (selected->kind != patch::Handle::Control && selected->kind != patch::Handle::Net))
            throw af::Error("no control point is selected");
          id = {id.kind, selected->loop, selected->side, selected->row, selected->column};
        }
        af::Reply reply;
        if (type == FieldType::ViewDistance || type == FieldType::ViewWeight) {
          id.column = args.value("curve", 0);
          reply.result["curves"] = af::Json::array();
          for (const patch::Evaluation::ImplicitEntry& entry : e.implicitView(ref.loop, ref.side))
            reply.result["curves"].push_back(
                {{"loop", entry.loop}, {"side", entry.side}, {"from", entry.from}, {"to", entry.to}});
        }
        reply.arrays.add<double>("values", e.field(id));
        std::vector<double> domain;
        domain.reserve(2 * e.domain.size());
        for (const af::Vec2& p : e.domain) domain.insert(domain.end(), {p.x(), p.y()});
        reply.arrays.add<double>("domain", domain, {e.domain.size(), 2});
        return reply;
      });
}

}  // namespace ms
