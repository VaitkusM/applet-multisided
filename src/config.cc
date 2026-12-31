// The configuration of the applet as a file, and the camera views kept under names.
//
// A configuration is a JSON object.  Its sections are, as far as there is a script command
// that sets the thing, the arguments of that command — "settings" those of patch.set, "show"
// of patch.show, "inspect" of patch.inspect, "style" of style.set, "camera" of camera.set —
// so that applying a file is running those commands, with their checks, and a script can
// apply a section by itself.  What belongs to one patch — numbers per side, the scalar
// functions of constrained ribbons, curves of the domain set by hand — is apart, in
// "perPatch", and is applied to a patch with as many sides only.
//
// A file stays usable when the applet changes: options that were renamed are read by their
// new names (config_format.hh), and one that this version does not know, or not with its
// value, is left out by itself, with a note (applyConfig()).
#include "multisided.hh"

#include "build_info.hh"
#include "config_format.hh"

#include <set>

namespace ms {

namespace {

constexpr int kConfigVersion = configformat::kVersion;
constexpr const char* kSections[] = {"settings", "perPatch", "show",   "inspect",      "examine",
                                     "style",    "look",     "camera", "domainCamera", "views"};
constexpr const char* kViewsKey = "views";  // of af::platform::remember

af::Json toJson(const af::Vec3& v) { return af::Json{v.x(), v.y(), v.z()}; }
af::Json toJson(const af::Vec2& v) { return af::Json{v.x(), v.y()}; }

// Three finite numbers.
af::Vec3 toVec3(const af::Json& value, const std::string& what) {
  if (!value.is_array() || value.size() != 3 || !value[0].is_number() || !value[1].is_number() || !value[2].is_number())
    throw af::Error(what + " must be three numbers");
  const af::Vec3 v(value[0].get<double>(), value[1].get<double>(), value[2].get<double>());
  if (!v.allFinite()) throw af::Error(what + " must be three finite numbers");
  return v;
}

// A colour: three numbers, taken into [0, 1].
af::Vec3 toColor(const af::Json& value, const std::string& what) {
  return toVec3(value, what).cwiseMax(0.0).cwiseMin(1.0);
}

double toNumber(const af::Json& value, const std::string& what) {
  if (!value.is_number() || !std::isfinite(value.get<double>())) throw af::Error(what + " must be a number");
  return value.get<double>();
}

af::Json scopeJson(const SideScope& scope) {
  af::Json list = af::Json::array();
  if (scope.selected) list.push_back("selected");
  if (scope.previous) list.push_back("previous");
  if (scope.next) list.push_back("next");
  if (scope.all) list.push_back("all");
  return list;
}

// As patch.inspect takes them: the values of the list if it holds any, else the count.
af::Json levelsJson(const Levels& levels) {
  const std::vector<double> values = parseLevels(levels.list);
  return values.empty() ? af::Json(levels.count) : af::Json(values);
}

// Whether a camera has the content of `box` in its picture, in a view of that aspect: its
// bounding sphere reaches into the view volume, and is not a mere dot in it.
bool sees(const af::Camera& camera, const af::Box3& box, double aspect) {
  if (box.empty()) return true;  // (nothing to miss)
  const double radius = std::max(0.5 * (box.max - box.min).norm(), 1e-12);
  const af::Vec3 to = box.center() - camera.eye();
  const double depth = to.dot(camera.forward());
  const double aside = (to - depth * camera.forward()).norm();
  if (!camera.orthographic && depth < -radius) return false;  // behind the eye
  const double reach = camera.orthographic ? camera.distance : std::max(depth, 0.0);
  const double half = reach * std::tan(0.5 * camera.fovY) * std::max(1.0, aspect);  // of the picture, there
  return aside <= half + radius && half <= 1000.0 * radius;
}

}  // namespace

// --- Cameras ---------------------------------------------------------------------------------

af::Json Multisided::cameraJson(const af::Camera& camera) {
  return {{"target", toJson(camera.target)},
          {"direction", toJson(camera.forward())},
          {"up", toJson(camera.up())},
          {"distance", camera.distance},
          {"orthographic", camera.orthographic}};
}

void Multisided::setCamera(af::Camera& camera, const af::Json& from) {
  if (!from.is_object()) throw af::Error("a camera is an object with target, direction, up, distance and orthographic");
  for (const auto& item : from.items())
    if (item.key() != "target" && item.key() != "direction" && item.key() != "up" && item.key() != "distance" &&
        item.key() != "orthographic")
      throw af::Error("unknown camera option '" + item.key() + "'");
  af::Camera next = camera;  // all or nothing
  if (from.contains("target")) next.target = toVec3(from["target"], "the target of a camera");
  if (from.contains("direction")) {
    const af::Vec3 direction = toVec3(from["direction"], "the direction of a camera");
    if (direction.norm() == 0) throw af::Error("the direction of a camera must not be zero");
    next.lookAlong(direction, from.contains("up") ? toVec3(from["up"], "the up direction of a camera") : next.up());
  }
  if (from.contains("distance")) {
    next.distance = toNumber(from["distance"], "the distance of a camera");
    if (!(next.distance > 0)) throw af::Error("the distance of a camera must be positive");
  }
  if (from.contains("orthographic")) {
    if (!from["orthographic"].is_boolean()) throw af::Error("orthographic is true or false");
    next.orthographic = from["orthographic"].get<bool>();
  }
  camera = next;
}

void Multisided::holdCamera(const af::Json& camera) {
  // (A view is fitted over the two frames after the fit was asked for.)
  if (fitAge_ >= 3) return;
  heldCamera_ = camera;
  heldFrames_ = 3 - fitAge_;
}

// --- Camera views ------------------------------------------------------------------------------

std::size_t Multisided::saveView(std::string name) {
  // (Without the blanks around it, and no longer than the box it is typed in.)
  const auto blank = [](char c) { return c == ' ' || c == '\t' || c == '\n' || c == '\r'; };
  while (!name.empty() && blank(name.back())) name.pop_back();
  while (!name.empty() && blank(name.front())) name.erase(name.begin());
  if (name.size() >= viewName_.size()) name.resize(viewName_.size() - 1);
  const auto find = [this](const std::string& wanted) {
    return std::size_t(std::find_if(views_.begin(), views_.end(), [&](const SavedView& v) { return v.name == wanted; }) -
                       views_.begin());
  };
  if (name.empty())
    for (std::size_t n = 1; name.empty(); ++n)
      if (const std::string candidate = "View " + std::to_string(n); find(candidate) == views_.size()) name = candidate;
  const std::size_t index = find(name);
  if (index == views_.size()) {
    if (views_.size() >= kMaxViews)
      throw af::Error("there are " + std::to_string(kMaxViews) + " camera views already: remove one first");
    views_.push_back({name, {}});
  }
  views_[index].camera = cameraJson(view.camera);
  storeViews();
  return index;
}

void Multisided::restoreView(std::size_t index) {
  if (index >= views_.size()) return;
  setCamera(view.camera, views_[index].camera);
  holdCamera(views_[index].camera);
  requestRedraw();
}

void Multisided::removeView(std::size_t index) {
  if (index >= views_.size()) return;
  views_.erase(views_.begin() + std::ptrdiff_t(index));
  storeViews();
}

std::size_t Multisided::viewIndex(const af::Json& which) const {
  if (which.is_number_integer()) {
    const std::int64_t index = which.get<std::int64_t>();
    if (index < 0 || std::size_t(index) >= views_.size()) throw af::Error("there is no such camera view");
    return std::size_t(index);
  }
  if (!which.is_string()) throw af::Error("a camera view is given by its name or by its number in the list");
  const std::string name = which.get<std::string>();
  for (std::size_t i = 0; i < views_.size(); ++i)
    if (views_[i].name == name) return i;
  throw af::Error("there is no camera view called '" + name + "'");
}

af::Json Multisided::viewsJson() const {
  af::Json list = af::Json::array();
  for (const SavedView& saved : views_) {
    af::Json entry = saved.camera;
    entry["name"] = saved.name;
    list.push_back(std::move(entry));
  }
  return list;
}

void Multisided::storeViews() const {
  if (views_.empty()) af::platform::forget(kViewsKey);
  else af::platform::remember(kViewsKey, viewsJson().dump());
}

void Multisided::recallViews() {
  const std::optional<std::string> text = af::platform::recall(kViewsKey);
  if (!text) return;
  // (What is kept may be of another version, or not ours at all: what cannot be read is left out.)
  const af::Json list = af::Json::parse(*text, nullptr, false);
  if (!list.is_array()) return;
  for (const af::Json& entry : list) {
    if (views_.size() >= kMaxViews) break;
    if (!entry.is_object() || !entry.contains("name") || !entry["name"].is_string()) continue;
    af::Json camera = entry;
    camera.erase("name");
    try {
      af::Camera probe;
      setCamera(probe, camera);
    } catch (const af::Error&) {
      continue;
    }
    views_.push_back({entry["name"].get<std::string>(), std::move(camera)});
  }
}

// The list in the View tab: a name and "Save" for the camera as it is; per view its name, which
// goes back to it, and a button that takes it off the list.
void Multisided::viewsSection() {
  ImGui::PushID("camera views");
  const float button = ImGui::CalcTextSize("Save").x + 2 * ImGui::GetStyle().FramePadding.x;
  ImGui::SetNextItemWidth(std::max(40.0f, ImGui::GetContentRegionAvail().x - button - ImGui::GetStyle().ItemSpacing.x));
  const bool entered =
      ImGui::InputTextWithHint("##name", "name of this view", viewName_.data(), viewName_.size(), ImGuiInputTextFlags_EnterReturnsTrue);
  ImGui::SameLine();
  if (ImGui::Button("Save") || entered) {
    try {
      const std::size_t index = saveView(viewName_.data());
      say("Saved the camera view \"" + views_[index].name + "\".");
      viewName_.fill('\0');
    } catch (const af::Error& e) {
      say(e.what());
    }
  }
  ImGui::SetItemTooltip("Keep the camera of the main view as it is, under this name (none: \"View N\");\n"
                        "a view of that name is replaced. The list is kept on this computer between\n"
                        "sessions, and goes with a saved configuration (File menu).");
  std::optional<std::size_t> removed;  // after the loop
  for (std::size_t i = 0; i < views_.size(); ++i) {
    ImGui::PushID(int(i));
    if (ImGui::SmallButton("x")) removed = i;
    ImGui::SetItemTooltip("Remove from this list");
    ImGui::SameLine();
    if (ImGui::Selectable(views_[i].name.c_str())) restoreView(i);
    ImGui::SetItemTooltip("Put the camera where it was when this view was saved");
    ImGui::PopID();
  }
  if (views_.empty()) ImGui::TextDisabled("(no views saved)");
  if (removed) removeView(*removed);
  ImGui::PopID();
}

// --- The configuration ---------------------------------------------------------------------------

af::Json Multisided::configJson() const {
  af::Json c = af::Json::object();
  c["applet"] = "multisided";
  c["config"] = kConfigVersion;
  c["build"] = {{"commit", kBuildCommit}, {"date", kBuildDate}};

  // How things are drawn: the display options of the framework, and the applet's own.  (The
  // opacity of the surface is the applet's: "transparent" under "show", "opacity" here.)
  c["style"] = af::commands().call("style.get").result;
  c["style"].erase("surfaceOpacity");
  {
    af::Json& look = c["look"];
    look["background"] = toJson(config.background);
    look["opacity"] = style.surfaceOpacity < 1.0 ? style.surfaceOpacity : opacity_;
    look["curveWidth"] = look_.curveWidth;
    look["templateWidth"] = look_.templateWidth;
    look["isoWidth"] = look_.isoWidth;
    look["ribbonOpacity"] = look_.ribbonOpacity;
    const auto colors = [](const auto& list) {
      af::Json out = af::Json::array();
      for (const af::Vec3& color : list) out.push_back(toJson(color));
      return out;
    };
    look["ribbonColors"] = colors(look_.ribbonColors);
    look["classColors"] = colors(look_.classColors);
    look["fieldColors"] = colors(look_.fieldColors);
  }
  c["camera"] = cameraJson(view.camera);
  c["views"] = viewsJson();
  if (!hasPatch_ || !evaluation_) return c;

  c["file"] = fileName_;
  c["sides"] = sideCount(*evaluation_);
  const patch::Settings& s = settings_;

  // What patch.set takes, but for what is per side (below) and what is an action (resetInterior).
  {
    af::Json& t = c["settings"];
    t["type"] = kTypeNames[std::size_t(s.type)].key;
    t["domain"] = kDomainNames[std::size_t(s.domain)].key;
    t["parameterization"] = kParamNames[std::size_t(s.parameterization)].key;
    t["resolution"] = s.resolution;
    t["mergeSmoothCorners"] = mergeSmoothCorners_;
    t["mergeAngle"] = mergeAngle_;
    t["mergeContinuity"] = mergeContinuity_ == 0 ? "c0" : mergeContinuity_ == 1 ? "c1" : "c2";
    t["compatibleTwists"] = compatibleTwists_;
    t["compatibleDerivatives"] = compatibleDerivatives_;
    t["domainShape"] = kDomainShapeNames[std::size_t(s.domainShape)].key;
    t["simpleDomain"] = s.simpleDomain;
    t["simpleDomainMinBulge"] = s.simpleDomainMinBulge;
    t["simpleDomainMinReverseBulge"] = s.simpleDomainMinReverseBulge;
    t["simpleDomainMinEllipse"] = s.simpleDomainMinEllipse;
    t["simpleDomainFit"] = kParabolaFitNames[std::size_t(s.simpleDomainFit)].key;
    t["simpleDomainArcSamples"] = s.simpleDomainArcSamples;
    // (Fitted: curves set by hand are per patch, and take the place of this.)
    t["simpleDomainShape"] = nullptr;
    t["arcLengthSampling"] = s.arcLengthSampling;
    t["uniformHoleSampling"] = s.uniformHoleSampling;
    t["holePlacement"] = kHolePlacementNames[std::size_t(s.holePlacement)].key;
    t["holeScale"] = s.holeScale;
    t["holeFit"] = {{"iterations", s.holeFit.iterations},       {"damping", s.holeFit.damping},
                    {"stepTolerance", s.holeFit.stepTolerance}, {"costTolerance", s.holeFit.costTolerance},
                    {"relative", s.holeFit.relative},           {"rotate", s.holeFit.rotate},
                    {"diameterStride", s.holeFit.diameterStride}};
    t["meshMinAngle"] = s.meshMinAngle;
    t["meshAreaFactor"] = s.meshAreaFactor;
    t["localParameters"] = kLocalParameterNames[std::size_t(s.localParameters)].key;
    t["implicitDistance"] = kImplicitDistanceNames[std::size_t(s.implicitDistance)].key;
    t["implicitReversedDistance"] = kReversedDistanceNames[std::size_t(s.implicitReversedDistance)].key;
    t["implicitReversedReach"] = s.implicitReversedReach;
    t["implicitReversedContinuation"] = kReversedContinuationNames[std::size_t(s.implicitReversedContinuation)].key;
    t["implicitReversedCap"] = kReversedCapNames[std::size_t(s.implicitReversedCap)].key;
    t["implicitReversedOverlap"] = kReversedOverlapNames[std::size_t(s.implicitReversedOverlap)].key;
    t["implicitReversedSeam"] = kReversedSeamNames[std::size_t(s.implicitReversedSeam)].key;
    t["implicitSeamBand"] = s.implicitSeamBand;
    t["implicitDeltaPower"] = s.implicitDeltaPower;
    t["implicitSmoothLines"] = s.implicitSmoothLines;
    t["implicitPullback"] = s.implicitPullback;
    t["implicitFarSides"] = kFarSidesNames[std::size_t(s.implicitFarSides)].key;
    t["implicitHoleDistance"] = kHoleDistanceNames[std::size_t(s.implicitHoleDistance)].key;
    t["implicitHoleWeight"] = kHoleWeightNames[std::size_t(s.implicitHoleWeight)].key;
    t["implicitHolePartner"] = s.implicitHolePartner;
    t["implicitCutFade"] = s.implicitCutFade;
    t["implicitCornerAngles"] = s.implicitCornerAngles;
    t["implicitLineOrder"] = s.implicitLineOrder;
    t["implicitParabolaOrder"] = s.implicitParabolaOrder;
    t["implicitCutFadeOrder"] = s.implicitCutFadeOrder;
    t["implicitCalibrationOrder"] = s.implicitCalibrationOrder;
    t["implicitS"] = kImplicitSNames[std::size_t(s.implicitS)].key;
    t["implicitDeviationThreshold"] = s.implicitDeviationThreshold;
    t["implicitFootSoftness"] = s.implicitFootSoftness;
    t["implicitArcLength"] = s.implicitArcLength;
    t["implicitBlendPower"] = s.implicitBlendPower;
    t["implicitShepardPower"] = s.implicitShepardPower;
    t["implicitReparameterization"] = kReparameterizationNames[std::size_t(s.implicitReparameterization)].key;
    t["hWidths"] = kHWidthNames[std::size_t(s.hWidths)].key;
    t["hWidthAngle"] = s.hWidthAngle;
    t["hWidthRatio"] = s.hWidthRatio;
    t["deformParameters"] = s.deformParameters;
    t["deformValue"] = s.deformValue;
    t["deformPerSide"] = s.deformPerSide;
    t["baseRefinedMu"] = s.baseRefinedMu;
    t["displacement"] = s.displacement;
    t["depth"] = s.patchDepth;
    t["templateType"] = kTemplateTypeNames[std::size_t(s.templateType)].key;
    t["interior"] = kInteriorNames[std::size_t(s.templateInterior)].key;
    t["smoothingOrder"] = s.templateSmoothingOrder;
    t["smoothingAt"] = kSmoothingAtNames[std::size_t(s.templateWeights)].key;
    t["smoothingOperator"] = kSmoothingOperatorNames[std::size_t(s.templateOperator)].key;
    t["guideSmoothNet"] = s.templateGuideSmoothNet;
    t["guideSmoothness"] = s.templateGuideSmoothness;
    t["constraintForm"] = kFormNames[std::size_t(s.constraintForm)].key;
    t["ng1Tolerance"] = s.ng1Tolerance;
    t["ng1Refinements"] = s.ng1Refinements;
    t["ng1KeepEndDerivatives"] = s.ng1KeepEndDerivatives;
  }

  // What belongs to this patch: settings that are numbers per side or curves of its domain
  // (in the form of patch.set, as far as they are in use), and the scalar functions of its
  // constrained ribbons (in the form of patch.constrain's scalars).
  {
    af::Json& p = c["perPatch"];
    p["sides"] = sideCount(*evaluation_);
    af::Json& t = p["settings"] = af::Json::object();
    if (s.hWidths == patch::HWidths::Manual) t["hWidthValues"] = s.hWidthValues;
    if (s.deformPerSide) t["deformValues"] = s.deformValues;
    if (s.simpleDomainShape) {
      af::Json sides = af::Json::array(), holes = af::Json::array();
      for (const auto& side : s.simpleDomainShape->sides) {
        af::Json points = af::Json::array();
        for (std::size_t k = 0; k < 3; ++k)
          if (side.parabola || k != 1) points.push_back(toJson(side.points[k]));
        sides.push_back({{"type", side.parabola ? "parabola" : "line"}, {"points", points}});
      }
      for (const auto& hole : s.simpleDomainShape->holes)
        holes.push_back({{"center", toJson(hole.center)},
                         {"radius", hole.radius},
                         {"otherRadius", hole.otherRadius},
                         {"axisAngle", hole.axisAngle}});
      t["simpleDomainShape"] = {{"sides", sides}, {"holes", holes}};
    }
    if (!evaluation_->constraints.empty()) {
      af::Json list = af::Json::array();
      for (const patch::Evaluation::Constraint& constraint : evaluation_->constraints) {
        const patch::Scalars& scalars = constraint.scalars;
        if (!constraint.given || !constraint.unavailable.empty() || scalars.empty()) list.push_back(nullptr);
        else
          list.push_back({{"degree", scalars.degree},
                          {"knots", scalars.knots},
                          {"alphaCoefficients", scalars.alpha},
                          {"betaCoefficients", scalars.beta}});
      }
      p["constraints"] = std::move(list);
    }
  }

  // What patch.show takes (each overlay of the template per view, not by its short forms).
  {
    af::Json& w = c["show"];
    w["controlNets"] = kControlNetNames[std::size_t(controlNetLevel())].key;
    w["ribbonNets"] = showRibbonNets_;
    w["templateNet"] = showTemplateNet_;
    w["spatchNet"] = showDerivedNet_;
    w["ribbonSurfaces"] = showRibbonSurfaces_;
    w["ribbonLength"] = ribbonLength_;
    w["boundaryCurves"] = showCurves_;
    w["inputRibbons"] = showInputRibbons_;
    w["controlVectors"] = showVectors_;
    w["tangentPlanes"] = showPlanes_;
    w["pinnedEnds"] = pinnedEnds_;
    w["transparent"] = style.surfaceOpacity < 1.0;
    w["template3d"] = showSurfaceTemplate_;
    w["template2d"] = showDomainTemplate_;
    w["axis3d"] = overlays3d_.medialAxis;
    w["axis2d"] = overlays2d_.medialAxis;
    w["previous3d"] = overlays3d_.previousDepth;
    w["previous2d"] = overlays2d_.previousDepth;
    w["base3d"] = overlays3d_.base;
    w["base2d"] = overlays2d_.base;
    w["maxima3d"] = overlays3d_.atMaxima;
    w["maxima2d"] = overlays2d_.atMaxima;
    w["domainFit3d"] = overlays3d_.atDomainFit;
    w["domainFit2d"] = overlays2d_.atDomainFit;
    w["nodes3d"] = overlays3d_.atNodes;
    w["nodes2d"] = overlays2d_.atNodes;
    w["templateDepth"] = templateDepth_;
    w["templateOfPatch"] = templateOfPatch_;
    w["domainWindow"] = showDomain_;
    w["domainWireframe"] = showDomainMesh_;
    w["domainEdit"] = editDomain_;
    w["domainIsolines"] = showDomainIso_;
    w["surfaceIsolines"] = showSurfaceIso_;
    w["distanceSectors"] = showSectors_;
    w["outsideIsolines"] = showOutsideIso_;
    w["outsideMargin"] = outsideMargin_;
    w["messages"] = messages_.shown;
    if (openTab_) w["tab"] = kTabNames[std::size_t(*openTab_)].key;
  }

  // What patch.inspect takes.
  {
    af::Json& i = c["inspect"];
    i["side"] = inspector_.side;
    i["h"] = scopeJson(inspector_.h);
    i["s"] = scopeJson(inspector_.s);
    i["sideBlend"] = scopeJson(inspector_.sideBlend);
    i["distance"] = scopeJson(inspector_.distance);
    i["viewDistance"] = scopeJson(inspector_.viewDistance);
    i["viewWeight"] = scopeJson(inspector_.viewWeight);
    i["controlBlend"] = inspector_.controlBlend;
    i["deficiency"] = inspector_.deficiency;
    i["levels"] = {{"h", levelsJson(inspector_.hLevels)},
                   {"s", levelsJson(inspector_.sLevels)},
                   {"blend", levelsJson(inspector_.blendLevels)},
                   {"deficiency", levelsJson(inspector_.deficiencyLevels)},
                   {"distance", levelsJson(inspector_.distanceLevels)},
                   {"weight", levelsJson(inspector_.weightLevels)}};
    i["height"] = inspector_.height ? kFieldNames[std::size_t(*inspector_.height)].key : "none";
  }

  // What patch.examine takes: the mode, and the picked point by its place in the domain.
  {
    af::Json& x = c["examine"];
    x["on"] = examine_;
    x["snap"] = snapPick_;
    if (examined_) x["domain"] = toJson(examined_->domain);
  }

  c["domainCamera"] = cameraJson(domainView_.camera);
  return c;
}

Multisided::Exported Multisided::exportedConfig() const {
  std::string stem = hasPatch_ ? fileName_.substr(fileName_.find_last_of("/\\") + 1) : std::string();
  if (const std::size_t dot = stem.rfind('.'); dot != std::string::npos && dot > 0) stem.resize(dot);
  if (stem.empty()) stem = "multisided";
  return {stem + "_config.json", configJson().dump(2) + "\n"};
}

af::Json Multisided::applyConfig(const af::Json& given, const std::vector<std::string>& sections, bool check) {
  // Whether it is one at all is settled before anything is done.
  if (!given.is_object() || !given.contains("applet") || given["applet"] != "multisided")
    throw af::Error("this is not a configuration of this applet (it has no \"applet\": \"multisided\")");
  if (!given.contains("config") || !given["config"].is_number_integer() || given["config"].get<std::int64_t>() < 1)
    throw af::Error("the configuration does not say which format it has (\"config\": 1)");
  if (given["config"].get<std::int64_t>() > kConfigVersion)
    throw af::Error("the configuration was written by a newer version of the applet (format " +
                    std::to_string(given["config"].get<std::int64_t>()) + "; this one reads " + std::to_string(kConfigVersion) +
                    ")");
  for (const std::string& name : sections)
    if (std::find_if(std::begin(kSections), std::end(kSections), [&](const char* section) { return name == section; }) ==
        std::end(kSections))
      throw af::Error("a configuration has no section '" + name +
                      "' (settings, perPatch, show, inspect, examine, style, look, camera, domainCamera, views)");
  // A file of an older format: by the names of this one (config_format.hh).
  af::Json cfg = given;
  const std::vector<configformat::Removed> removed = configformat::migrate(cfg, int(given["config"].get<std::int64_t>()));
  for (const char* section : kSections)
    if (cfg.contains(section) && (std::string(section) == "views" ? !cfg[section].is_array() : !cfg[section].is_object()))
      throw af::Error(std::string("the section \"") + section + "\" of the configuration must be " +
                      (std::string(section) == "views" ? "a list" : "an object"));

  const auto wanted = [&](const std::string& section) {
    return cfg.contains(section) && (sections.empty() || std::find(sections.begin(), sections.end(), section) != sections.end());
  };
  af::Json skipped = af::Json::array();
  std::vector<std::string> touched;  // sections that were tried, in order
  // What is left out: a section, or (named) one option of it.
  const auto skip = [&](const std::string& section, const std::string& reason, const std::string& option = {}) {
    af::Json entry = {{"section", section}, {"reason", reason}};
    if (!option.empty()) entry["option"] = option;
    skipped.push_back(std::move(entry));
  };
  // A section that this version does not have (the head of the file apart).
  if (sections.empty())
    for (const auto& item : cfg.items()) {
      static constexpr const char* kHead[] = {"applet", "config", "build", "file", "sides"};
      const auto is = [&](const char* name) { return item.key() == name; };
      if (std::none_of(std::begin(kHead), std::end(kHead), is) && std::none_of(std::begin(kSections), std::end(kSections), is))
        skip(item.key(), "unknown section");
    }
  for (const configformat::Removed& gone : removed) {
    // ("settings" of "settings", "perPatch" and "settings.x" of "perPatch.settings")
    const std::size_t dot = gone.in.find('.');
    const std::string section = gone.in.empty() ? gone.option : gone.in.substr(0, dot);
    const std::string within = dot == std::string::npos ? std::string() : gone.in.substr(dot + 1) + ".";
    const bool asked = sections.empty() || std::find(sections.begin(), sections.end(), section) != sections.end();
    if (asked) skip(section, "this version of the applet no longer has it", gone.in.empty() ? std::string() : within + gone.option);
  }
  // Run a command for a section; a failure is that part of the section skipped.
  const auto run = [&](const std::string& section, const char* command, const af::Json& args) {
    if (check) return true;
    try {
      af::commands().call(command, args);
      return true;
    } catch (const std::exception& e) {
      skip(section, e.what());
      return false;
    }
  };
  // What a command says against its arguments, without doing anything (checkOnly_).
  const auto refused = [this](const char* command, const af::Json& args) -> std::optional<std::string> {
    struct Only {
      bool& flag;
      explicit Only(bool& f) : flag(f) { flag = true; }
      ~Only() { flag = false; }
    } only(checkOnly_);
    try {
      af::commands().call(command, args);
      return std::nullopt;
    } catch (const std::exception& e) {
      return std::string(e.what());
    }
  };
  // The arguments among `args` that a command takes: names that are not in `known` (if it has
  // any) and what the command refuses are left out, each with its reason, so that one option
  // that this version does not know, or not with that value, costs that option alone.  An
  // argument is tried with those taken before it — `first` ahead of the others, which are read
  // by them — and an object among `nested` member by member.  Nothing if the command cannot
  // be run at all.
  const auto select = [&](const std::string& section, const char* command, af::Json args, const std::set<std::string>& known,
                          std::initializer_list<const char*> first = {},
                          std::initializer_list<const char*> nested = {}) -> std::optional<af::Json> {
    if (!known.empty())
      for (auto it = args.begin(); it != args.end();) {
        if (known.count(it.key()) == 0) {
          skip(section, "unknown option", it.key());
          it = args.erase(it);
        } else {
          ++it;
        }
      }
    if (!refused(command, args)) return args;
    // (Refused whatever it is given - there is no patch: not a matter of one option.)
    if (const auto why = refused(command, af::Json::object())) {
      skip(section, *why);
      return std::nullopt;
    }
    std::vector<std::string> order;
    for (const char* key : first)
      if (args.contains(key)) order.push_back(key);
    for (const auto& item : args.items())
      if (std::find(order.begin(), order.end(), item.key()) == order.end()) order.push_back(item.key());
    af::Json taken = af::Json::object();
    for (const std::string& key : order) {
      af::Json trial = taken;
      trial[key] = args[key];
      const auto why = refused(command, trial);
      if (!why) {
        taken = std::move(trial);
        continue;
      }
      const bool inParts = args[key].is_object() && !args[key].empty() &&
                           std::find_if(nested.begin(), nested.end(), [&](const char* name) { return key == name; }) != nested.end();
      af::Json part = af::Json::object();
      std::vector<std::pair<std::string, std::string>> notes;
      if (inParts)
        for (const auto& member : args[key].items()) {
          trial = taken;
          trial[key] = part;
          trial[key][member.key()] = member.value();
          if (const auto whyNot = refused(command, trial)) notes.emplace_back(key + "." + member.key(), *whyNot);
          else part[member.key()] = member.value();
        }
      if (part.empty()) {
        skip(section, *why, key);  // (as a whole)
      } else {
        taken[key] = std::move(part);
        for (const auto& [name, reason] : notes) skip(section, reason, name);
      }
    }
    return taken;
  };
  const auto sidesNow = [this] { return hasPatch_ && evaluation_ ? sideCount(*evaluation_) : -1; };
  const char* const kNoPatch = "no patch is loaded";

  // The options this version has, by what it writes itself: the names of a section of the
  // configuration as it is, and what the command takes besides.
  const af::Json now = configJson();
  const auto namesOf = [&now](const char* section, std::initializer_list<const char*> besides = {}) {
    std::set<std::string> names;
    if (!now.contains(section)) return names;  // (no patch: not told apart)
    for (const auto& item : now[section].items()) names.insert(item.key());
    for (const char* name : besides) names.insert(name);
    return names;
  };
  const std::set<std::string> settingNames = namesOf("settings", {"hWidthValues", "deformValues", "resetInterior"});

  // The applet's own colours and sizes: each read, then all that could be are set.
  if (wanted("look")) {
    touched.push_back("look");
    Look look = look_;
    af::Vec3 background = config.background;
    double opacity = opacity_;
    const auto width = [](const af::Json& value, const std::string& what) {
      return std::clamp(float(toNumber(value, what)), af::limits::kMinLineWidth, af::limits::kMaxLineWidth);
    };
    const auto colors = [](const af::Json& value, const std::string& what, auto& into) {
      if (!value.is_array() || value.size() > into.size())
        throw af::Error(what + " must be a list of at most " + std::to_string(into.size()) + " colours");
      auto read = into;  // (all of the list, or none of it)
      for (std::size_t i = 0; i < value.size(); ++i) read[i] = toColor(value[i], "a colour of " + what);
      into = read;
    };
    for (const auto& [key, value] : cfg["look"].items()) {
      try {
        if (key == "background") background = toColor(value, "background");
        else if (key == "opacity") opacity = std::clamp(toNumber(value, "opacity"), 0.0, 1.0);
        else if (key == "curveWidth") look.curveWidth = width(value, "curveWidth");
        else if (key == "templateWidth") look.templateWidth = width(value, "templateWidth");
        else if (key == "isoWidth") look.isoWidth = width(value, "isoWidth");
        else if (key == "ribbonOpacity") look.ribbonOpacity = std::clamp(toNumber(value, "ribbonOpacity"), 0.0, 1.0);
        else if (key == "ribbonColors") colors(value, "ribbonColors", look.ribbonColors);
        else if (key == "classColors") colors(value, "classColors", look.classColors);
        else if (key == "fieldColors") colors(value, "fieldColors", look.fieldColors);
        else throw af::Error("unknown option");
      } catch (const std::exception& e) {
        skip("look", e.what(), key);
      }
    }
    if (!check) {
      look_ = look;
      config.background = background;
      backgroundBefore_.reset();  // (H goes to white from this one)
      // (The opacity the surface has while it is transparent; "transparent" is under "show".)
      applyTransparency();
      opacity_ = opacity;
      applyTransparency();
    }
  }

  if (wanted("settings")) {
    touched.push_back("settings");
    if (const auto args = select("settings", "patch.set", cfg["settings"], settingNames, {"type"}, {"holeFit"}); args && !args->empty())
      run("settings", "patch.set", *args);
  }

  // What is per side goes to a patch of as many sides: after the settings, which may read
  // the file again with its smooth corners merged otherwise.
  if (wanted("perPatch")) {
    touched.push_back("perPatch");
    const af::Json& p = cfg["perPatch"];
    const std::int64_t madeFor = p.contains("sides") && p["sides"].is_number_integer() ? p["sides"].get<std::int64_t>() : -1;
    if (!hasPatch_) {
      skip("perPatch", kNoPatch);
    } else if (madeFor < 0) {
      skip("perPatch", "it does not say how many sides its patch has (\"sides\")");
    } else if (madeFor != sidesNow()) {
      skip("perPatch", "it was made for a patch of " + std::to_string(madeFor) + " sides; this one has " +
                           std::to_string(sidesNow()));
    } else if ((p.contains("settings") && !p["settings"].is_object()) ||
               (p.contains("constraints") && !p["constraints"].is_array())) {
      skip("perPatch", "its settings must be an object and its constraints a list");
    } else {
      for (const auto& item : p.items())
        if (item.key() != "sides" && item.key() != "settings" && item.key() != "constraints") skip("perPatch", "unknown option", item.key());
      if (p.contains("settings") && !p["settings"].empty())
        if (const auto args = select("perPatch", "patch.set", p["settings"], settingNames); args && !args->empty())
          run("perPatch", "patch.set", *args);
      if (p.contains("constraints")) {
        // (Nothing to do where no side has functions and none is to get any.)
        const af::Json& list = p["constraints"];
        const bool gives = std::any_of(list.begin(), list.end(), [](const af::Json& entry) { return !entry.is_null(); });
        const bool has = evaluation_ && std::any_of(evaluation_->constraints.begin(), evaluation_->constraints.end(),
                                                    [](const auto& constraint) { return constraint.given; });
        if (gives || has) run("perPatch", "patch.constrain", {{"scalars", list}});
      }
    }
  }

  if (wanted("show")) {
    touched.push_back("show");
    const std::set<std::string> names =
        namesOf("show", {"tab", "freeCorners", "templateAxis", "templatePrevious", "templateBase", "templateMaxima",
                         "templateDomainFit", "templateNodes", "templateOverlay"});
    if (const auto args = select("show", "patch.show", cfg["show"], names); args && !args->empty()) run("show", "patch.show", *args);
  }

  if (wanted("inspect")) {
    touched.push_back("inspect");
    af::Json args = cfg["inspect"];
    // (The selected side of another patch: the rest still applies.)
    if (hasPatch_ && args.contains("side") && args["side"].is_number_integer() &&
        (args["side"].get<std::int64_t>() < 0 || args["side"].get<std::int64_t>() >= sidesNow())) {
      skip("inspect", "the patch has no side " + std::to_string(args["side"].get<std::int64_t>()) + " to select", "side");
      args.erase("side");
    }
    if (const auto taken = select("inspect", "patch.inspect", args, namesOf("inspect"), {}, {"levels"}); taken && !taken->empty())
      run("inspect", "patch.inspect", *taken);
  }

  if (wanted("examine")) {
    touched.push_back("examine");
    // (A point that this domain does not have is left out like any option: the mode still applies.)
    static const std::set<std::string> kNames = {"on", "snap", "domain", "vertex", "triangle", "weights", "clear"};
    if (auto args = select("examine", "patch.examine", cfg["examine"], kNames)) {
      // Without a point in it, the configuration is of the state without one.
      if (!args->contains("domain") && !args->contains("vertex") && !args->contains("triangle")) (*args)["clear"] = true;
      run("examine", "patch.examine", *args);
    }
  }

  // The display options have no check of their own: all at once, or else one by one.
  if (wanted("style")) {
    touched.push_back("style");
    af::Json args = cfg["style"];
    const af::Json has = af::commands().call("style.get").result;
    for (auto it = args.begin(); it != args.end();) {
      if (!has.contains(it.key())) {
        skip("style", "unknown option", it.key());
        it = args.erase(it);
      } else {
        ++it;
      }
    }
    if (!check && !args.empty()) {
      bool whole = true;
      try {
        af::commands().call("style.set", args);
      } catch (const std::exception&) {
        whole = false;
      }
      if (!whole)
        for (const auto& item : args.items()) {
          try {
            af::commands().call("style.set", {{item.key(), item.value()}});
          } catch (const std::exception& e) {
            skip("style", e.what(), item.key());
          }
        }
    }
  }

  // The cameras last: what came before may have asked for a view to be fitted.
  if (wanted("camera")) {
    touched.push_back("camera");
    try {
      af::Camera next = view.camera;
      setCamera(next, cfg["camera"]);
      if (!sees(next, scene.bounds(), view.aspect())) throw af::Error("it does not look at what is shown here");
      if (!check) {
        view.camera = next;
        holdCamera(cameraJson(next));
      }
    } catch (const std::exception& e) {
      skip("camera", e.what());
    }
  }
  if (wanted("domainCamera")) {
    touched.push_back("domainCamera");
    try {
      if (!hasPatch_) throw af::Error(kNoPatch);
      af::Camera next = domainView_.camera;
      setCamera(next, cfg["domainCamera"]);
      if (!sees(next, domainScene_.bounds(), domainView_.aspect())) throw af::Error("it does not look at the domain shown here");
      if (!check) {
        domainView_.camera = next;
        fitDomain_ = false;
      }
    } catch (const std::exception& e) {
      skip("domainCamera", e.what());
    }
  }

  // The camera views of the file join the list: one of a name there is takes its place.
  // One that cannot be read is left out by itself.
  if (wanted("views")) {
    touched.push_back("views");
    std::vector<SavedView> views = views_;
    std::size_t left = 0, index = 0;
    for (const af::Json& entry : cfg["views"]) {
      const std::string label = "#" + std::to_string(index++);
      try {
        if (!entry.is_object() || !entry.contains("name") || !entry["name"].is_string() ||
            entry["name"].get<std::string>().empty())
          throw af::Error("a camera view is an object with a name and a camera");
        af::Json camera = entry;
        camera.erase("name");
        af::Camera probe;
        setCamera(probe, camera);
        // (In full: a view that leaves something as it is would not be one view.)
        for (const char* key : {"target", "direction", "up", "distance", "orthographic"})
          if (!camera.contains(key)) throw af::Error(std::string("a camera view needs its ") + key);
        std::string name = entry["name"].get<std::string>();
        if (name.size() >= viewName_.size()) name.resize(viewName_.size() - 1);
        const auto at = std::find_if(views.begin(), views.end(), [&](const SavedView& v) { return v.name == name; });
        if (at != views.end()) at->camera = std::move(camera);
        else if (views.size() < kMaxViews) views.push_back({name, std::move(camera)});
        else ++left;
      } catch (const std::exception& e) {
        skip("views", e.what(), label);
      }
    }
    if (left > 0)
      skip("views", std::to_string(left) + " of its camera views were left out: the list holds " + std::to_string(kMaxViews));
    if (!check) {
      views_ = std::move(views);
      storeViews();
    }
  }

  af::Json applied = af::Json::array();
  for (const std::string& section : touched)
    if (std::none_of(skipped.begin(), skipped.end(), [&](const af::Json& entry) { return entry["section"] == section; }))
      applied.push_back(section);
  requestRedraw();
  return {{"applied", applied}, {"skipped", skipped}};
}

void Multisided::applyConfigFile(const af::File& file) {
  const af::Json config = af::Json::parse(file.data, nullptr, false);
  if (config.is_discarded()) throw af::Error("it is not a JSON file");
  const af::Json report = applyConfig(config);
  std::string message = "Applied the configuration " + file.name;
  if (report["skipped"].empty()) {
    message += ".";
  } else {
    message += ", but not all of it:";
    for (const af::Json& entry : report["skipped"])
      message += "\n" + entry["section"].get<std::string>() +
                 (entry.contains("option") ? "." + entry["option"].get<std::string>() : std::string()) + ": " +
                 entry["reason"].get<std::string>();
  }
  say(message);
}

// --- Script commands ---------------------------------------------------------------------------

void Multisided::addConfigCommands() {
  af::commands().add(
      "patch.config",
      R"(Get the configuration of the applet - how it is set, as against the patch it shows - and optionally apply one (File > Save configuration, Load configuration). A configuration is an object of sections, most of them the arguments of the command that sets the thing, so that a section can also be passed to that command by itself:
  settings - what patch.set takes: the type of the patch and how it is computed (not what is per side, below)
  perPatch - what belongs to one patch: sides (how many sides it has), settings (of patch.set's: hWidthValues, deformValues, simpleDomainShape, as far as they are in use) and constraints (patch.constrain's scalars: the functions alpha and beta of the constrained ribbons, with them the ribbon multipliers); applied to a patch with as many sides only
  show, inspect - what patch.show and patch.inspect take
  examine - patch.examine's on and snap, and the picked point as domain
  style - what style.set takes, but for the opacity of the surface
  look - the applet's own colours and sizes: background ([r, g, b]), opacity (of the surface while it is transparent), curveWidth, templateWidth, isoWidth (pixels), ribbonOpacity, ribbonColors (16 colours, by side), classColors (4: corner, outer, interior, middle), fieldColors (8, in the order of patch.inspect's height)
  camera - what camera.set takes: the main view
  domainCamera - the same for the Domain window
  views - the camera views kept under names (patch.views)
beside applet ("multisided"), config (the format: 1), build (as patch.info's), and file and sides (of the patch it was taken from). Without a patch there are style, look, camera and views only. The control points of the patch are not part of it: they are the patch (patch.export).
Applying one: its sections one after the other - look, settings, perPatch, show, inspect, examine, style, camera, domainCamera, views. An option that this version of the applet does not know, or not with that value, is left out by itself and the rest of its section still applies (of levels and holeFit likewise each member); so is a camera view that cannot be read. If the patch cannot be shown with what remains of settings, or of perPatch's settings or constraints, that is left out as a whole, as a camera is that does not look at what is shown. All that is left out is reported. A configuration of an older format (config) is read by the names its options have now. The settings may read the file of the patch again (patch.set's mergeSmoothCorners): what was edited is then lost. The camera views join the list, one of a name there is in its place. An error, with nothing changed, if it is not a configuration of this applet at all, or of a newer format than this version reads.
Arguments (all optional):
  apply: object - a configuration, or some sections of one with its applet and config
  sections: list of strings - with apply: the sections to apply (default: all it has)
  check: true or false - with apply: change nothing, only report what would be left out as far as the names and the values of the options tell (not the values of style, nor whether the patch can be shown with the settings; default false)
  save: true or false - also hand the configuration to the user as a file: a download in the browser, a file in the current directory on the desktop (default false)
Returns:
  config: object - the configuration (after apply: as it is then)
  name: string - the name of its file: that of the patch file with "_config.json"
  text: string - its contents
  saved: true or false - whether it was handed to the user
  applied: list of strings - with apply: the sections that were applied in full
  skipped: list - with apply: what was not applied, each with section, reason and, if it is one option of the section and not all of it, option (its name; "levels.h" for a member; "#2" for a camera view by its place in the list)
Example: {"save": true}
Example: {"apply": {"applet": "multisided", "config": 1, "settings": {"resolution": 40}}, "sections": ["settings"]})",
      [this](const af::Json& args, const af::Arrays&) {
        // Read everything first: a bad request must change nothing.
        for (const auto& item : args.items())
          if (item.key() != "apply" && item.key() != "sections" && item.key() != "check" && item.key() != "save")
            throw af::Error("unknown argument '" + item.key() + "' (apply, sections, check, save)");
        if (args.contains("save") && !args["save"].is_boolean()) throw af::Error("save is true or false");
        if (args.contains("check") && !args["check"].is_boolean()) throw af::Error("check is true or false");
        if (args.contains("check") && !args.contains("apply")) throw af::Error("check goes with apply");
        std::vector<std::string> sections;
        if (args.contains("sections")) {
          if (!args.contains("apply")) throw af::Error("sections goes with apply");
          if (!args["sections"].is_array()) throw af::Error("sections is a list of section names");
          for (const af::Json& name : args["sections"]) {
            if (!name.is_string()) throw af::Error("sections is a list of section names");
            sections.push_back(name.get<std::string>());
          }
          if (sections.empty()) throw af::Error("sections names no section");
        }
        af::Reply reply;
        if (args.contains("apply")) {
          const af::Json report = applyConfig(args["apply"], sections, args.value("check", false));
          reply.result["applied"] = report["applied"];
          reply.result["skipped"] = report["skipped"];
        }
        const Exported file = exportedConfig();
        bool saved = false;
        if (args.value("save", false)) {
          saved = af::platform::saveFile(file.name, file.text);
          say(saved ? "Wrote " + file.name + "." : "Could not write " + file.name + ".");
        }
        reply.result["config"] = af::Json::parse(file.text);
        reply.result["name"] = file.name;
        reply.result["text"] = file.text;
        reply.result["saved"] = saved;
        requestRedraw();
        return reply;
      });

  af::commands().add(
      "patch.views",
      R"(Get the camera views kept under names (View tab, Camera views): cameras of the main view to go back to. Optionally keep the camera as it is, go back to a view, take one off the list, or empty the list. The list is kept on this computer between sessions, and goes with the configuration (patch.config).
Arguments (at most one):
  save: string - keep the camera as it is under this name; a view of that name is replaced; "": under the next free "View N"
  restore: string or integer - put the camera where that view has it: by name, or by its number in the list, counted from 0
  remove: string or integer - take that view off the list
  clear: true or false - empty the list
Returns:
  views: a list with, for each view, its name and its camera as camera.get gives one: target, direction, up, distance, orthographic
  index: integer - with save or restore: where in the list that view is
Example: {"save": "from the front"}
Example: {"restore": 0})",
      [this](const af::Json& args, const af::Arrays&) {
        static constexpr const char* kActions[] = {"save", "restore", "remove", "clear"};
        for (const auto& item : args.items())
          if (std::find_if(std::begin(kActions), std::end(kActions), [&](const char* action) { return item.key() == action; }) ==
              std::end(kActions))
            throw af::Error("unknown argument '" + item.key() + "' (save, restore, remove, clear)");
        if (args.size() > 1) throw af::Error("give at most one of save, restore, remove and clear");
        af::Reply reply;
        if (args.contains("save")) {
          if (!args["save"].is_string()) throw af::Error("save is the name of the view");
          reply.result["index"] = saveView(args["save"].get<std::string>());
        } else if (args.contains("restore")) {
          const std::size_t index = viewIndex(args["restore"]);
          restoreView(index);
          reply.result["index"] = index;
        } else if (args.contains("remove")) {
          removeView(viewIndex(args["remove"]));
        } else if (args.contains("clear")) {
          if (!args["clear"].is_boolean()) throw af::Error("clear is true or false");
          if (args["clear"].get<bool>()) {
            views_.clear();
            storeViews();
          }
        }
        reply.result["views"] = viewsJson();
        requestRedraw();
        return reply;
      });
}

}  // namespace ms
