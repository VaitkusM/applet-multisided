// applet-multisided — view, edit and inspect one ribbon-based multi-sided
// surface patch.
//
// The patch itself (file formats, control-point editing, evaluation through
// the transfinite and libcdgbs libraries) lives in patchcore/; rendering,
// picking and the standard display modes come from applet-framework.  This
// file is the glue: it keeps a patch::PatchModel, re-evaluates it when the
// user changes something, and shows the result twice — the surface in the
// main view and its parametric domain in a second view — with the iso-lines
// of its local parameters and blend functions drawn on both.
//
//   look.hh      colours and sizes; drawing of points and lines in colour groups
//   controls.hh  the control points as draggable scene object
//   inspect.hh   which fields are shown as iso-lines, and at which levels
//   examine.hh   the values of the fields at one point of the patch
#include <af/af.hh>

#include <patch/evaluator.hh>

#include "controls.hh"
#include "examine.hh"
#include "inspect.hh"

#include <algorithm>
#include <array>
#include <cfloat>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <optional>
#include <string>
#include <tuple>
#include <utility>

namespace {

// --- Names --------------------------------------------------------------------------
// Each table is indexed by its enum: `label` is shown in the interface, `key`
// is the name used by the script commands.

struct Name {
  const char* label;
  const char* key;
};
constexpr std::array kTypeNames{
    Name{"Side-based", "sideBased"},
    Name{"Generalized Coons", "generalizedCoons"},
    Name{"Midpoint", "midpoint"},
    Name{"Generalized Bezier", "generalizedBezier"},
    Name{"Curved-domain GBS", "curvedDomainGBS"},
    Name{"Template GBS", "templateGBS"},
    Name{"Hybrid GBS", "hybridGBS"},
};
// Indexed by patch::Settings::TemplateType and TemplateInterior.
constexpr std::array kTemplateTypeNames{
    Name{"Auto", "auto"},
    Name{"Bezier", "bezier"},
    Name{"B-spline", "bspline"},
};
constexpr std::array kInteriorNames{
    Name{"Smoothing", "smoothing"},
    Name{"Depth elevation", "elevation"},
    Name{"GBS guide", "gbsGuide"},
    Name{"Biharmonic guide", "biharmonicGuide"},
};
constexpr int kMinPatchDepth = 4, kMaxPatchDepth = 8;  // of a template patch, in the interface
// ... and from scripts, which may go as deep as patchcore does (slow, and crowded on screen).
constexpr int kMaxScriptedDepth = 10;
constexpr int kMinShownDepth = 2, kMaxShownDepth = 8;  // of the medial template shown for a patch without one
constexpr int kMinResolution = 4, kMaxResolution = 80;  // of the interface
constexpr std::array kDomainNames{
    Name{"Regular polygon", "regular"},
    Name{"Circular (arc lengths)", "circular"},
    Name{"Angular (lengths and angles)", "angular"},
};
constexpr std::array kParamNames{
    Name{"Bilinear", "bilinear"},
    Name{"Barycentric (Wachspress)", "barycentric"},
    Name{"Mean value", "meanValue"},
    Name{"Interconnected", "interconnected"},
    Name{"Parallel", "parallel"},
    Name{"Constrained barycentric", "constrainedBarycentric"},
};
constexpr std::array kHWidthNames{
    Name{"Off", "off"},
    Name{"Automatic", "automatic"},
    Name{"Manual", "manual"},
};
// Indexed by patch::Settings::TemplateOverlay.
constexpr std::array kOverlayNames{
    Name{"None", "none"},
    Name{"Parametric MAT", "mat"},
    Name{"Previous depth", "previousDepth"},
    Name{"Base (depth 2)", "base"},
};
// Indexed by patch::Settings::ConstraintForm.
constexpr std::array kFormNames{
    Name{"Exact (G1)", "exact"},
    Name{"Approximate (NG1)", "approximate"},
};
// What the initial placement of the ribbons sets; indexed by "alpha only".
constexpr std::array kPlacementNames{
    Name{"alpha, beta", "alphaBeta"},
    Name{"alpha only", "alpha"},
};
// Indexed by FieldType.
constexpr std::array kFieldNames{
    Name{"h-lines", "h"},
    Name{"s-lines", "s"},
    Name{"Side blends", "sideBlend"},
    Name{"Selected CP blend", "controlBlend"},
    Name{"Weight deficiency", "deficiency"},
};

template <class E, std::size_t N>
E parse(const af::Json& value, const std::array<Name, N>& names, const char* what) {
  const std::string key = value.get<std::string>();
  for (std::size_t i = 0; i < N; ++i)
    if (key == names[i].key) return E(i);
  throw af::Error(std::string("unknown ") + what + " '" + key + "'");
}

// --- Constants ----------------------------------------------------------------------

constexpr const char* kPatchFiles = ".lop,.gbp,.mgbs,.gbs,.ngbs,.cgb,.mlp";
constexpr const char* kOtherFiles = ".obj,.ply,.stl,.off,.bzr";
constexpr const char* kSamples[] = {
    "cagd86.gbp",   "cagd86.lop", "pocket6sided.lop", "Pocket6.gbp",      "patch-1.mgbs",
    "DoubleVB.gbs", "Pocket.cgb", "pd-pocket.mgbs",   "VShape_hole.mgbs", "threeloops.mlp",
    "VShape.ngbs",
};

// While a boundary control point is dragged, the whole patch is rebuilt on
// every mouse move: do that at a mesh density that keeps the drag fluid.
constexpr int kDragResolution = 12;

// Points per boundary curve as drawn; vertices along and across a ribbon surface.
constexpr int kCurveSamples = 96;
constexpr int kRibbonAlong = 48, kRibbonAcross = 6;

// Limits of the h-width controls.
constexpr double kMinHWidth = 0.05, kMaxHWidth = 1.0;
constexpr double kMinHWidthAngle = 15.0, kMaxHWidthAngle = 90.0;
constexpr double kMinHWidthRatio = 0.25, kMaxHWidthRatio = 3.0;
constexpr int kMaxIsolines = 30;

// Limits of the controls of the constrained ribbons.
constexpr double kMinAlpha = 0.1, kMaxAlpha = 3.0;        // constant scaling of all sides
constexpr double kMinBeta = -0.5, kMaxBeta = 0.5;         // constant shearing of all sides
constexpr double kMinNg1Tolerance = 0.001, kMaxNg1Tolerance = 5.0;  // degrees
constexpr int kMaxNg1Refinements = 6;

const af::Vec3 kDomainBackground{0.13, 0.14, 0.17};
const af::Vec3 kDomainColor{1.0, 1.0, 1.0};
const af::Vec3 kNeutralColor{0.85, 0.85, 0.85};  // sides of a patch whose colours mean something else
const af::Vec3 kSideColor{1.0, 0.45, 0.7};       // the selected side, in the domain
// The parametric medial axis under the template: dark, on the light surface
// and on the white domain.
const af::Vec3 kSurfaceAxisColor{0.2, 0.2, 0.2};
const af::Vec3 kDomainAxisColor{0.2, 0.2, 0.2};
const af::Vec3 kPickColor{1.0, 0.0, 0.0};        // the point picked to examine

constexpr const char* kHelp =
    "The sidebar: four tabs - Patch (type, resolution, blending), Ribbons "
    "(constrained ribbons, for patches over the curved domain), Inspect "
    "(iso-lines, Pick & Examine) and View (what is drawn, shading, sizes and "
    "colours). The selected control point or control vector is shown under "
    "them, whatever tab is open.\n\n"
    "Views: drag rotates, right-drag pans, the wheel zooms - in the main view "
    "and in the Domain window alike.\n\n"
    "Editing: Shift-click a control point, then Shift-drag one of the arrows "
    "to move it along an axis, or Ctrl-drag (Cmd-drag on macOS) to move it in "
    "the screen plane. Shift-click empty space to deselect. On touch screens "
    "turn on \"Tap selects\" (View tab).\n\n"
    "Inspecting: tick what to see as iso-lines, on the surface and in the "
    "Domain window: the distance parameter h and the side parameter s of the "
    "selected side, of its neighbours (-1, +1) or of all sides, the blend "
    "functions and the deficiency of their sum. Lines of the selected side "
    "are drawn in the full colour, those of other sides lighter. The levels "
    "are evenly spaced, or the values you list.\n\n"
    "Template GBS and Hybrid GBS: patches over the curved domain with interior "
    "control points, which belong to the medial-axis template of the domain "
    "(\"Template depth\" in the Patch tab). The Template patch has its own "
    "control net and approximates the ribbons; the Hybrid patch keeps the "
    "ribbons and interpolates them. The interior control points are computed "
    "(Interior) until you drag one: it then stays where you put it, shown in "
    "white, and the others follow. \"Reset interior points\" forgets that.\n\n"
    "Constrained ribbons (patches over the curved domain, ribbons with two "
    "rows): a ribbon only fixes the tangent plane along its side. Within that "
    "plane the cross-derivative can be scaled (alpha) and sheared (beta) along "
    "the side, which changes the patch but not its G1 connection to the "
    "neighbouring surface. Switch on \"Control vectors\": each arrow is the "
    "cross-derivative at one place of a side, from the boundary to the second "
    "control row, on a translucent piece of the tangent plane it is confined "
    "to. Shift-click its tip and drag it like a control point; it "
    "stays in that plane. \"Initial placement\" sets alpha and beta of "
    "all sides from the h-isolines of the domain; the two sliders set them "
    "constant; \"+d\" and \"+k\" in the list of sides give a side more control "
    "vectors (a higher degree, more knots). "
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
    "Files: curve loops (.lop), Generalized Bezier nets (.gbp), ribbon files "
    "(.mgbs .gbs .ngbs .cgb .mlp); meshes (.obj .ply .stl .off) and Bezier surfaces "
    "(.bzr) are shown as in a plain viewer. Drop a file onto the page or use "
    "File > Open.";

// What the applet is made of and on what terms; the notices themselves are in
// licenses.txt, which the build writes from LICENSES/ and publishes beside
// the page.
constexpr const char* kAbout =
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
    "transfinite and libgeom by Peter Salvi (MIT); libcdgbs by Marton Vaitkus "
    "(MIT according to its README); OpenMesh (BSD 3-Clause); Eigen (MPL 2.0); "
    "Triangle (Shewchuk's licence, see above).\n\n"
    "The licence notices: the file licenses.txt beside this page, or the "
    "folder LICENSES of the repository.";

}  // namespace

class Multisided : public af::App {
public:
  Multisided() : af::App({.title = "Multi-sided patches"}) {}

private:
  // --- The patch -----------------------------------------------------------------------

  std::string fileName_;
  bool hasPatch_ = false;  // false: nothing, or a plain mesh / Bezier surface is shown
  patch::PatchModel model_;
  patch::Settings settings_;
  patch::Evaluator evaluator_;
  std::shared_ptr<const patch::Evaluation> evaluation_;
  patch::Settings shown_;  // the settings evaluation_ was made with
  std::string error_;      // why the last evaluation failed

  // A drag showed a quick approximation; evaluate properly when it ends.
  bool refineAfterDrag_ = false;
  // The inner rows of the sides were generated from the boundary curves
  // (see setSettings); they are generated anew whenever the curved-domain
  // type is chosen again, so that they follow edits of the curves.
  bool generatedRibbons_ = false;

  // --- What is shown -------------------------------------------------------------------

  Look look_;  // colours and sizes

  // On the surface, in the main view.
  std::shared_ptr<af::MeshObject> surface_;
  std::shared_ptr<GroupedLinesObject> curves_;  // the boundary curve of every side
  std::shared_ptr<GroupedLinesObject> surfaceTemplate_, surfaceIso_;
  std::shared_ptr<GroupedLinesObject> surfaceOverlay_, domainOverlay_;  // see templateOverlay_
  std::shared_ptr<ControlsObject> controls_;
  std::shared_ptr<RibbonsObject> ribbons_;
  std::shared_ptr<TangentPlanesObject> planes_;  // of the control vectors
  std::shared_ptr<GroupedLinesObject> constrainedNets_;  // control nets of the constrained ribbons

  // The parametric domain, in its own scene and view.
  bool showDomain_ = true;
  bool fitDomain_ = true;
  af::Scene domainScene_;
  af::View domainView_;
  af::Style domainStyle_;
  std::shared_ptr<af::MeshObject> domainMesh_;
  std::shared_ptr<GroupedLinesObject> outline_, domainTemplate_, domainIso_;
  std::shared_ptr<af::LinesObject> sideMark_;

  // What the "Show" section switches.
  bool showRibbonNets_ = true;       // the inner rows of the control nets
  bool showRibbonSurfaces_ = false;
  double ribbonLength_ = 1.0;        // of the ribbon surfaces; see Evaluation::ribbonSurfaces()
  bool showCurves_ = true;           // boundary curves
  bool showSurfaceTemplate_ = false, showDomainTemplate_ = false;
  int templateDepth_ = 4;
  // What is drawn under the template, fainter, to compare it with.
  patch::Settings::TemplateOverlay templateOverlay_ = patch::Settings::TemplateOverlay::None;
  bool showDomainMesh_ = false;      // the triangles of the domain, as wireframe
  bool showDomainIso_ = true;        // the iso-lines in the domain
  bool showSurfaceIso_ = true;       // the iso-lines on the surface

  // The inspector: which fields are drawn as iso-lines.
  Inspector inspector_;
  bool lifted_ = false;                          // the domain is a height field right now
  std::array<int, kFieldTypes> isoSegments_{};   // segments drawn per field type
  std::optional<std::pair<double, double>> deficiencyRange_;  // min and max of the shown weight deficiency
  std::string inspectNote_;                      // what could not be shown, and why
  // Text of the level lists as edited (Inspector::Levels::list holds the same).
  std::array<std::array<char, 128>, 4> levelText_{};
  // The control point whose blend is shown, to notice when the selection changes.
  std::optional<patch::Handle> lastControlPoint_;

  // "Pick & Examine": the values at a point of the patch picked with a click.
  bool examine_ = false;                // the mode: clicks pick, the window is shown
  bool snapPick_ = false;               // examine the nearest mesh vertex instead of the point itself
  std::optional<af::MeshPoint> pick_;   // the picked point, as picked
  af::Vec2 pickDomain_ = af::Vec2::Zero();  // where it is in the domain, to find it again in another mesh
  std::pair<bool, int> pickKind_{};     // domainKind() of the patch it was picked in
  std::optional<Examined> examined_;    // what is shown for it
  std::shared_ptr<af::PointsObject> surfaceMark_, domainMark_;  // the point in the two views
  enum class PickTarget { None, Surface, Domain };
  PickTarget pressed_ = PickTarget::None;  // where the left button went down, for a click to pick
  bool domainHovered_ = false;             // the pointer is over the domain view, this frame

  // Constrained ribbons (see patch::PatchModel::constraints).
  bool showVectors_ = false;      // the control vectors are drawn and can be dragged
  bool freeCorners_ = false;      // ... those at the corners of the sides too
  bool showPlanes_ = true;        // with them, the tangent planes they are confined to
  // The control nets of the ribbons the patch is blended from, where they
  // are other ones than the given (drawn fainter than those).
  bool showConstrainedNets_ = true;
  // The control vector whose plane is emphasized, to notice when the selection changes.
  std::optional<std::pair<int, std::size_t>> lastControlVector_;
  bool placeAlphaOnly_ = false;   // the initial placement sets alpha only
  double constantAlpha_ = 1.0, constantBeta_ = 0.0;  // of the two sliders that set all sides
  std::string placementNote_;     // what the last initial placement did
  // The constraints of the last successful evaluation, to go back to if an
  // edit of them cannot be evaluated.
  std::vector<patch::Scalars> goodConstraints_;
  std::uint64_t goodStructure_ = 0;

  bool showHelp_ = false;
  bool showAbout_ = false;

  // The "Messages" window: what the libraries and the applet had to say —
  // notes on the patch (a tolerance that is not met, constraints left out,
  // ...), errors, and what was loaded.
  struct Message {
    double time;       // seconds since the applet started
    std::string text;
    int count;         // how often in a row
  };
  static constexpr std::size_t kMaxMessages = 300;
  std::vector<Message> messages_;
  bool showMessages_ = false;
  bool scrollMessages_ = false;  // a message was added: show the end of the list
  std::string loggedNotes_;      // the notes of the patch as last written to the list

  // Add a message to the list, line by line.
  void log(const std::string& text) {
    std::size_t from = 0;
    while (from <= text.size()) {
      const std::size_t end = std::min(text.find('\n', from), text.size());
      const std::string line = text.substr(from, end - from);
      from = end + 1;
      if (line.empty()) continue;
      if (!messages_.empty() && messages_.back().text == line) {
        ++messages_.back().count;
        messages_.back().time = ImGui::GetTime();
      } else {
        messages_.push_back({ImGui::GetTime(), line, 1});
      }
    }
    if (messages_.size() > kMaxMessages)
      messages_.erase(messages_.begin(), messages_.end() - std::ptrdiff_t(kMaxMessages));
    scrollMessages_ = true;
  }

  // Tell the user something: for a few seconds in the main view, and for
  // good in the list of messages.
  void say(const std::string& message) {
    status(message);
    log(message);
  }

  // The notes of the evaluation on screen go to the list when they change
  // (not with every step of a drag that leaves them as they are).
  void logNotes() {
    const std::string& notes = evaluation_->warning;
    if (notes == loggedNotes_) return;
    if (!notes.empty()) log(notes);
    else log("The patch has no notes any more.");
    loggedNotes_ = notes;
  }

  bool isTransfinite() const {
    return settings_.type == patch::PatchType::SideBased || settings_.type == patch::PatchType::GeneralizedCoons ||
           settings_.type == patch::PatchType::Midpoint;
  }
  // Over libcdgbs's curved domain: the curved-domain GBS patch and the two
  // patches with a template.
  bool isCurvedDomain() const { return patch::overCurvedDomain(settings_.type); }
  bool hasTemplateNet() const { return patch::hasTemplateNet(settings_.type); }

  // The control vector selected for editing, if one is: {side, index in the side}.
  std::optional<std::pair<int, std::size_t>> selectedControlVector() const {
    if (!controls_ || editor.selectedObject() != controls_) return std::nullopt;
    return controls_->controlVector(editor.selectedHandle());
  }

  // The control point selected for editing, if one is.
  std::optional<patch::Handle> selectedControlPoint() const {
    if (!controls_ || editor.selectedObject() != controls_) return std::nullopt;
    const auto& handles = controls_->patchHandles();
    if (editor.selectedHandle() >= handles.size()) return std::nullopt;
    return handles[editor.selectedHandle()];
  }

  // --- Loading ---------------------------------------------------------------------------

  // Show a file.  Throws af::Error, changing nothing, if it cannot be shown.
  void load(const af::File& file) {
    const std::string format = af::formatOf(file.name);
    try {
      if (patch::isPatchFormat(format)) {
        showPatch(patch::load(file.data, format), file.name);
      } else if (format == "bzr") {
        showObject(std::make_shared<af::SurfaceObject>(file.name, af::readBZR(file.data)), file.name);
      } else if (af::isMeshFormat(format)) {
        showObject(std::make_shared<af::MeshObject>(file.name, af::readMesh(file.data, format)), file.name);
      } else {
        throw af::Error("unsupported file type");
      }
    } catch (const std::exception& e) {
      throw af::Error("Could not open " + file.name + ": " + e.what());
    }
  }

  // load() for the interface: a failure is shown instead of thrown.
  void open(const af::File& file) {
    try {
      load(file);
    } catch (const af::Error& e) {
      say(e.what());
    }
  }

  // The bundled sample of that name.  Throws af::Error if there is none.
  static af::File sample(const std::string& name) {
    auto file = af::platform::readData(AF_DATA_DIR, name);
    if (!file) throw af::Error("no such sample: " + name);
    return std::move(*file);
  }

  // A bundled sample, for the interface: a failure (also to find it) is shown.
  void openSample(const std::string& name) {
    try {
      load(sample(name));
    } catch (const af::Error& e) {
      say(e.what());
    }
  }

  // Show something that is not a patch, with the standard display options only.
  void showObject(std::shared_ptr<af::Object> object, const std::string& name) {
    hasPatch_ = false;
    fileName_ = name;
    evaluation_.reset();
    pick_.reset();
    examined_.reset();
    scene.clear();
    domainScene_.clear();
    editor.clear();
    scene.objects.push_back(std::move(object));
    fitView();
    say("Loaded " + name);
  }

  // The settings a freshly loaded model starts with: the library's defaults,
  // and the template if the user has it switched on.
  patch::Settings initialSettings(const patch::PatchModel& model) const {
    patch::Settings settings = patch::defaults(model);
    setTemplateSettings(settings);
    return settings;
  }

  void showPatch(patch::PatchModel model, const std::string& name) {
    // Evaluate before replacing anything, so that a file that cannot be
    // evaluated leaves the current patch in place.
    const patch::Settings settings = initialSettings(model);
    auto evaluation = evaluator_.evaluate(model, settings);

    model_ = std::move(model);
    settings_ = shown_ = settings;
    evaluation_ = std::move(evaluation);
    fileName_ = name;
    hasPatch_ = true;
    inspector_.side = 0;
    refineAfterDrag_ = false;
    generatedRibbons_ = false;
    editor.clear();
    pick_.reset();  // a point of the previous patch
    constantAlpha_ = 1.0;
    constantBeta_ = 0.0;
    placementNote_.clear();
    rememberConstraints();

    const auto sideColor = [this](int group) { return look_.color(patch::Grouping::Ribbon, group, kNeutralColor); };
    const auto classColor = [this](int group) { return look_.color(patch::Grouping::Class, group, kNeutralColor); };
    // Iso-line groups: two per field type, the selected side's and the others'.
    const auto isoColor = [this](int group) { return look_.fieldColor(group / 2, group % 2 == 0); };
    // Under the template: the classes in duller colours, the medial axis
    // (no class) in a colour that stands out from the view's background.
    const auto overlayColor = [this](const af::Vec3& axisColor) {
      return [this, axisColor](int group) {
        return group < 0 ? axisColor : look_.faint(look_.color(patch::Grouping::Class, group, kNeutralColor));
      };
    };

    scene.clear();
    surface_ = scene.add<af::MeshObject>("patch");
    curves_ = scene.add<GroupedLinesObject>("boundary curves", sideColor);
    surfaceIso_ = scene.add<GroupedLinesObject>("iso-lines", isoColor);
    surfaceOverlay_ = scene.add<GroupedLinesObject>("template overlay", overlayColor(kSurfaceAxisColor));  // before the template: under it
    surfaceTemplate_ = scene.add<GroupedLinesObject>("medial template", classColor);
    controls_ = scene.add<ControlsObject>(model_, look_);
    constrainedNets_ = scene.add<GroupedLinesObject>("constrained ribbon nets", [this](int group) {
      return Look::faint(look_.color(patch::Grouping::Ribbon, group, kNeutralColor));
    });
    surfaceMark_ = scene.add<af::PointsObject>("picked point");
    planes_ = scene.add<TangentPlanesObject>(look_);  // translucent, like the ribbons: at the end
    ribbons_ = scene.add<RibbonsObject>(look_);

    domainScene_.clear();
    domainMesh_ = domainScene_.add<af::MeshObject>("domain");
    outline_ = domainScene_.add<GroupedLinesObject>("outline", sideColor);
    sideMark_ = domainScene_.add<af::LinesObject>("side");
    sideMark_->color = kSideColor;
    sideMark_->width = 6.0f;
    domainIso_ = domainScene_.add<GroupedLinesObject>("iso-lines", isoColor);
    domainOverlay_ = domainScene_.add<GroupedLinesObject>("template overlay", overlayColor(kDomainAxisColor));
    domainTemplate_ = domainScene_.add<GroupedLinesObject>("medial template", classColor);
    domainMark_ = domainScene_.add<af::PointsObject>("picked point");
    surfaceMark_->color = domainMark_->color = kPickColor;
    surfaceMark_->visible = domainMark_->visible = false;

    controls_->innerRows = showRibbonNets_;
    controls_->refresh(settings_.type);
    showEvaluation();
    fitView();
    fitDomain_ = true;
    say("Loaded " + name);
    loggedNotes_.clear();
    logNotes();
  }

  // --- Evaluation --------------------------------------------------------------------------

  // Re-evaluate the model.  On failure the last good patch stays on screen,
  // the settings go back to the ones it was made with, the reason is shown
  // (and kept in error_), and false is returned.
  bool evaluate(patch::Change change, bool quick = false) {
    patch::Settings settings = settings_;
    if (quick) settings.resolution = std::min(settings.resolution, kDragResolution);
    try {
      evaluation_ = evaluator_.evaluate(model_, settings, change);
    } catch (const af::Error& e) {
      error_ = e.what();
      say(error_);
      settings_ = shown_;
      return false;
    }
    shown_ = settings_;
    rememberConstraints();
    showEvaluation();
    logNotes();
    return true;
  }

  void rememberConstraints() {
    goodConstraints_ = model_.constraints;
    goodStructure_ = model_.constraintStructure;
  }

  // The constraints of the ribbons were edited: show the patch with them.
  // An interior change, and all there is to do — the domain does not depend
  // on the constraints.  If they cannot be evaluated, the model goes back to
  // the ones of the patch on screen; returns whether they could.
  bool constraintsEdited() {
    if (evaluate(patch::Change::Interior)) return true;
    model_.constraints = goodConstraints_;
    model_.constraintStructure = goodStructure_;
    // (A tip that was dragged goes back to where its vector still ends.)
    showControlVectors(selectedControlVector());
    return false;
  }

  // Edit the constraints with `edit` (one of the functions of
  // patch/evaluator.hh, which throw af::Error) and show the result.  On
  // failure nothing has changed, error_ says why, and false is returned.
  template <class Edit>
  bool constrain(Edit&& edit) {
    try {
      edit();
    } catch (const af::Error& e) {
      error_ = e.what();
      say(error_);
      return false;
    }
    return constraintsEdited();
  }

  // The initial placement of the ribbons (patch::Evaluator::placeRibbons):
  // what it found for every side, or nothing if it failed (error_ says why).
  std::optional<std::vector<patch::Placement>> placeRibbons(bool alphaOnly) {
    std::vector<patch::Placement> report;
    if (!constrain([&] { report = evaluator_.placeRibbons(model_, settings_, alphaOnly); })) return std::nullopt;
    std::size_t placed = 0;
    std::string notes;
    for (std::size_t side = 0; side < report.size(); ++side) {
      placed += report[side].placed;
      char line[200];
      if (report[side].placed)
        std::snprintf(line, sizeof line, "\nSide %zu: alpha %.3f (%.3f .. %.3f), fit error %.2g", side,
                      report[side].meanAlpha, report[side].minAlpha, report[side].maxAlpha, report[side].fitError);
      else std::snprintf(line, sizeof line, "\nSide %zu: not placed - %s", side, report[side].note.c_str());
      notes += line;
    }
    // In short beside the button, in full among the messages.
    placementNote_ = "Placed " + std::to_string(placed) + " of " + std::to_string(report.size()) + " sides.";
    log("Initial placement: " + placementNote_ + notes);
    return report;
  }

  // Back to the ribbons as given: alpha = 1, beta = 0 on every side.
  // Returns false, changing nothing, if that cannot be evaluated.
  bool resetConstraints() {
    model_.constraints.clear();
    model_.constraintStructure = 0;
    if (!constraintsEdited()) return false;
    constantAlpha_ = 1.0;
    constantBeta_ = 0.0;
    placementNote_.clear();
    return true;
  }

  // The model was changed other than by dragging a handle, or what counts as
  // a handle changed.
  bool modelChanged(patch::Change change) {
    // The handles first: showing the evaluation reads their positions, and
    // those of the model as it was may be gone (the central point of a
    // Midpoint patch that is automatic again).
    editor.clear();  // they may be different ones now
    controls_->innerRows = showRibbonNets_;
    controls_->refresh(settings_.type);
    const bool ok = evaluate(change);
    if (!ok) controls_->refresh(settings_.type);  // the settings are back to those of the patch on screen
    return ok;
  }

  // The model was edited (a handle, a ribbon length).  While the mouse is
  // down the patch follows as cheaply as possible: an interior change is
  // quick to evaluate, a boundary change rebuilds everything and is therefore
  // shown coarsely.  The final state is always evaluated in full, because a
  // quick interior update of a curved-domain patch keeps the previous domain.
  void edited(patch::Change change, bool constraintsOnly = false) {
    if (constraintsOnly) {
      constraintsEdited();
      return;
    }
    if (ImGui::IsMouseDown(ImGuiMouseButton_Left)) {
      evaluate(change, change != patch::Change::Interior);
      refineAfterDrag_ = true;
    } else {
      evaluate(patch::Change::Everything);
    }
  }

  // Show the patch with other settings.  Returns false, changing nothing, if
  // the model cannot be evaluated with them (error_ says why).
  bool setSettings(const patch::Settings& next) {
    patch::PatchModel previous;
    bool generated = false;
    if (patch::overCurvedDomain(next.type) && !patch::overCurvedDomain(settings_.type)) {
      // A curve loop gets the ribbons that the transfinite types use for it,
      // from the curves as they are now.
      const auto available = patch::availableTypes(model_);
      const bool hasRibbons = std::find(available.begin(), available.end(), next.type) != available.end();
      if (!hasRibbons || generatedRibbons_) {
        previous = model_;
        try {
          patch::generateRibbons(model_);
        } catch (const af::Error& e) {
          error_ = e.what();
          say(error_);
          return false;
        }
        generated = true;
      }
    }
    const bool hadGenerated = generatedRibbons_;
    generatedRibbons_ = generatedRibbons_ || generated;
    settings_ = next;
    if (modelChanged(patch::Change::Everything)) return true;
    if (generated) {
      model_ = std::move(previous);
      generatedRibbons_ = hadGenerated;
      controls_->refresh(settings_.type);
    }
    return false;
  }

  // Every type the model can be shown as; a curve loop can also become a
  // patch over the curved domain, with ribbons generated from its curves
  // (see setSettings()).
  std::vector<patch::PatchType> offeredTypes() const {
    std::vector<patch::PatchType> types = patch::availableTypes(model_);
    const bool curveLoop = model_.loops.size() == 1 && !model_.net;
    if (curveLoop && std::find(types.begin(), types.end(), patch::PatchType::CurvedDomainGBS) == types.end())
      types.insert(types.end(), {patch::PatchType::CurvedDomainGBS, patch::PatchType::TemplateGBS,
                                 patch::PatchType::HybridGBS});
    return types;
  }

  // `settings_` with another patch type and the library's default domain and
  // parameterization for it.
  patch::Settings withType(patch::PatchType type) const {
    patch::Settings next = settings_;
    next.type = type;
    if (!patch::overCurvedDomain(type)) {
      next.domain = patch::domains(type).front();
      next.parameterization = patch::parameterizations(type).front();
    }
    // A Hybrid GBS patch starts at a depth that has room for the rows of the
    // ribbons (a curve loop gets ribbons of two rows, which any depth has).
    if (type == patch::PatchType::HybridGBS && settings_.type != type)
      next.patchDepth = std::clamp(std::max(next.patchDepth, patch::hybridDepth(model_)), kMinPatchDepth, kMaxPatchDepth);
    return next;
  }

  // The template depth to evaluate with: the chosen one while a template is
  // shown somewhere, none otherwise (building it takes time).
  int wantedTemplateDepth() const { return showSurfaceTemplate_ || showDomainTemplate_ ? templateDepth_ : 0; }
  // The template, and what goes with it, as the interface has them.
  void setTemplateSettings(patch::Settings& settings) const {
    settings.templateDepth = wantedTemplateDepth();
    settings.templateOverlay = templateOverlay_;
  }

  // --- From the evaluation to the scenes ---------------------------------------------------------

  // Domain points as 3D points in the plane z = 0.
  static std::vector<af::Vec3> flat(const std::vector<af::Vec2>& points) {
    std::vector<af::Vec3> out;
    out.reserve(points.size());
    for (const af::Vec2& p : points) out.emplace_back(p.x(), p.y(), 0.0);
    return out;
  }

  // Bring the scenes up to date with evaluation_.
  void showEvaluation() {
    const patch::Evaluation& e = *evaluation_;
    // Moving the vertices of an unchanged triangulation is much cheaper than
    // replacing the mesh, and is what happens on every step of a drag.
    // The control net of a patch with a template; all of it where it is
    // what controls the patch.
    const auto selectedVector = selectedControlVector();  // (its handle comes after those of the net)
    if (controls_->setTemplateNet(evaluation_, shown_.type == patch::PatchType::TemplateGBS) &&
        controls_->templateVertex(editor.selectedHandle()))
      editor.clear();  // the selected control point of the net is no more
    showControlVectors(selectedVector);
    showConstrainedNets();
    const bool sameMesh = e.surface.triangles == surface_->mesh().triangles;
    if (sameMesh) surface_->setPoints(e.surface.points);
    else surface_->setMesh(e.surface);
    // The point picked to examine stays the same point of the mesh while the
    // mesh stays; in another mesh over the same kind of domain it is found
    // again by its position there (it is given up if that is now outside);
    // in another kind of domain its coordinates mean nothing.
    if (pick_) {
      if (domainKind(shown_) != pickKind_) pick_.reset();
      else if (!sameMesh) pick_ = af::locate(pickDomain_, e.domain, e.surface.triangles, 1e-6);
    }
    inspector_.side = std::clamp(inspector_.side, 0, std::max(sideCount(e) - 1, 0));

    // Sides in their ribbon colours, on the patch and around the domain.
    // Where the sides share their control points (a GB net) the colours mean
    // something else, and the sides stay neutral.
    const bool bySide = patch::grouping(shown_.type) == patch::Grouping::Ribbon;
    curves_->markers.clear();
    try {
      const auto curves = patch::boundaryCurves(model_, kCurveSamples);
      // Only loop 0 belongs to the types that are not curved-domain patches.
      const std::size_t count = isCurvedDomain() ? curves.size() : std::min(curves.size(), model_.loops[0].size());
      for (std::size_t i = 0; i < count; ++i) curves_->markers.addPolyline(bySide ? int(i) : -1, curves[i]);
    } catch (const af::Error&) {
      // No curves for a model that cannot be evaluated either.
    }
    outline_->markers.clear();
    for (std::size_t i = 0; i < e.outline.size(); ++i)
      outline_->markers.addPolyline(bySide ? int(i) : -1, flat(e.outline[i]));

    // The medial template in its class colours.
    surfaceTemplate_->markers.clear();
    domainTemplate_->markers.clear();
    if (const auto& t = e.medialTemplate) {
      const std::vector<af::Vec3> segments = flat(t->domainSegments);
      for (std::size_t i = 0; i < t->segmentClasses.size(); ++i) {
        const int group = int(t->segmentClasses[i]);
        surfaceTemplate_->markers.addSegment(group, t->surfaceSegments[2 * i], t->surfaceSegments[2 * i + 1]);
        domainTemplate_->markers.addSegment(group, segments[2 * i], segments[2 * i + 1]);
      }
      const std::vector<af::Vec3> vertices = flat(t->domainVertices);
      for (std::size_t i = 0; i < t->vertexClasses.size(); ++i) {
        surfaceTemplate_->markers.addPoint(int(t->vertexClasses[i]), t->surfaceVertices[i]);
        domainTemplate_->markers.addPoint(int(t->vertexClasses[i]), vertices[i]);
      }
    }
    // What is shown under it: another template in its classes, or the
    // medial axis, which has none.
    surfaceOverlay_->markers.clear();
    domainOverlay_->markers.clear();
    if (const auto& t = e.templateOverlay) {
      const bool axis = shown_.templateOverlay == patch::Settings::TemplateOverlay::MedialAxis;
      const std::vector<af::Vec3> segments = flat(t->domainSegments);
      for (std::size_t i = 0; i < t->segmentClasses.size(); ++i) {
        const int group = axis ? -1 : int(t->segmentClasses[i]);
        surfaceOverlay_->markers.addSegment(group, t->surfaceSegments[2 * i], t->surfaceSegments[2 * i + 1]);
        domainOverlay_->markers.addSegment(group, segments[2 * i], segments[2 * i + 1]);
      }
    }
    showRibbons();
    showFields();
  }

  // The control nets of the constrained ribbons: of every side that is
  // blended with another ribbon than the one the model gives.
  void showConstrainedNets() {
    MarkerGroups& markers = constrainedNets_->markers;
    markers.clear();
    for (const patch::Evaluation::Constraint& c : evaluation_->constraints) {
      // (A closed side repeats its first columns at the end: once is enough,
      // and the rows close on themselves.)
      const bool closed = c.scalars.periodic;
      const std::size_t count = c.net[0].size() - (closed ? std::min(c.net[0].size(), std::size_t(c.degree)) : 0);
      for (std::size_t column = 0; column < count && !c.net[0].empty(); ++column) {
        const std::size_t next = column + 1 < count ? column + 1 : 0;
        for (const std::vector<af::Vec3>& row : c.net) {
          markers.addPoint(c.ribbon, row[column]);
          if (next != 0 || (closed && count > 2)) markers.addSegment(c.ribbon, row[column], row[next]);
        }
        markers.addSegment(c.ribbon, c.net[0][column], c.net[1][column]);
      }
    }
    requestRedraw();
  }

  // The control vectors of the constrained ribbons, if they are switched on.
  // `selected`: the one that was selected before the handles changed, if any.
  void showControlVectors(const std::optional<std::pair<int, std::size_t>>& selected) {
    controls_->setControlVectors(evaluation_, showVectors_, freeCorners_);
    if (selected && selectedControlVector() != selected) editor.clear();  // it is no more, or another one now
    showTangentPlanes();
  }

  // The tangent planes of the control vectors, if both are switched on; that
  // of the selected vector stands out.
  void showTangentPlanes() {
    lastControlVector_ = selectedControlVector();
    planes_->set(showVectors_ && showPlanes_ ? evaluation_.get() : nullptr, lastControlVector_);
    requestRedraw();
  }

  // The ribbon surfaces, if they are switched on and the patch has ribbons.
  void showRibbons() {
    std::vector<af::TriMesh> ribbons;
    if (showRibbonSurfaces_ && evaluation_) {
      try {
        ribbons = evaluation_->ribbonSurfaces(ribbonLength_, kRibbonAlong, kRibbonAcross);
      } catch (const af::Error& e) {
        say(e.what());
      }
    }
    ribbons_->set(std::move(ribbons));
    requestRedraw();
  }

  // Draw what the inspector asks for: the iso-lines of every ticked field, on
  // the surface and in the domain, and the domain itself — flat, or lifted to
  // the height of one of the fields.
  void showFields() {
    deficiencyRange_.reset();
    if (!evaluation_) return;
    const patch::Evaluation& e = *evaluation_;
    inspectNote_.clear();
    if (inspector_.controlBlend && e.has(patch::FieldId::ControlBlend) && !selectedControlPoint())
      inspectNote_ = "Shift-click a control point to see its blend function.";

    // The values of every requested field.
    struct Shown {
      Inspector::Request request;
      std::vector<double> values;
    };
    std::vector<Shown> fields;
    for (const Inspector::Request& request : inspector_.requests(e, selectedControlPoint())) {
      try {
        fields.push_back({request, e.field(request.id)});
        if (request.type == FieldType::Deficiency && !fields.back().values.empty()) {
          const auto [lo, hi] = std::minmax_element(fields.back().values.begin(), fields.back().values.end());
          deficiencyRange_ = {*lo, *hi};
        }
      } catch (const af::Error& error) {
        inspectNote_ = error.what();
      }
    }

    // The domain: same triangles as the surface.  As a "level surface" one
    // field's value becomes the height, scaled to half the domain's size.
    std::vector<af::Vec3> domain = flat(e.domain);
    lifted_ = false;
    if (inspector_.height) {
      // The selected side's field of that type if it is shown, else the first.
      const Shown* height = nullptr;
      for (const Shown& f : fields)
        if (f.request.type == *inspector_.height && (!height || (f.request.emphasized && !height->request.emphasized)))
          height = &f;
      if (height && !height->values.empty()) {
        const auto [lo, hi] = std::minmax_element(height->values.begin(), height->values.end());
        af::Box3 box;
        for (const af::Vec3& p : domain) box.extend(p);
        const double scale = 0.5 * box.diagonal() / (*hi > *lo ? *hi - *lo : 1.0);
        for (std::size_t i = 0; i < domain.size(); ++i) domain[i].z() = scale * (height->values[i] - *lo);
        lifted_ = true;
      }
    }

    // Iso-lines are found once per field and placed on both embeddings.
    surfaceIso_->markers.clear();
    domainIso_->markers.clear();
    isoSegments_.fill(0);
    for (const Shown& f : fields) {
      const std::vector<double> levels = inspector_.levelsFor(f.request.type, f.values);
      const std::vector<af::EdgePoint> ends = af::isolines(e.surface.triangles, f.values, levels);
      const std::vector<af::Vec3> onSurface = af::positions(ends, e.surface.points);
      const std::vector<af::Vec3> onDomain = af::positions(ends, domain);
      const int group = 2 * int(f.request.type) + (f.request.emphasized ? 0 : 1);
      for (std::size_t i = 0; i + 1 < ends.size(); i += 2) {
        surfaceIso_->markers.addSegment(group, onSurface[i], onSurface[i + 1]);
        domainIso_->markers.addSegment(group, onDomain[i], onDomain[i + 1]);
      }
      isoSegments_[std::size_t(f.request.type)] += int(ends.size() / 2);
    }

    if (e.surface.triangles == domainMesh_->mesh().triangles) domainMesh_->setPoints(std::move(domain));
    else domainMesh_->setMesh({std::move(domain), e.surface.triangles});

    // Mark the selected side while something is shown for it.
    sideMark_->clear();
    const bool perSide = inspector_.h.any() || inspector_.s.any() || inspector_.sideBlend.any();
    if (perSide && inspector_.side < int(e.outline.size()))
      sideMark_->addPolyline(flat(e.outline[std::size_t(inspector_.side)]));
    refreshExamination();  // (the picked point sits on the domain as it is drawn now)
    requestRedraw();
  }

  // --- Pick & Examine -------------------------------------------------------------------------------

  // What tells whether positions in the domain still mean the same after a
  // re-evaluation: all curved domains are one kind, the polygonal ones differ
  // by their type.
  static std::pair<bool, int> domainKind(const patch::Settings& settings) {
    const bool curved = patch::overCurvedDomain(settings.type);
    return {curved, curved ? 0 : int(settings.domain)};
  }

  // Examine `at`, a point of the mesh of evaluation_.
  void setPick(const af::MeshPoint& at) {
    pick_ = at;
    pickKind_ = domainKind(shown_);
    refreshExamination();
  }

  // Bring the examined values and the marks of the picked point up to date
  // with pick_, the evaluation, the selection and the domain as it is drawn.
  void refreshExamination() {
    examined_.reset();
    if (hasPatch_ && evaluation_ && pick_) {
      try {
        const patch::Evaluation& e = *evaluation_;
        examined_ = examine(e, snapPick_ ? snapped(*pick_) : *pick_, selectedControlPoint());
        pickDomain_ = af::interpolate<af::Vec2>(*pick_, e.surface.triangles, e.domain);
      } catch (const af::Error&) {
        pick_.reset();  // not a point of this mesh
        examined_.reset();
      }
    }
    if (!surfaceMark_ || !domainMark_) return;
    std::vector<af::Vec3> onSurface, inDomain;
    if (examined_) {
      onSurface.push_back(examined_->position);
      // In the domain as it is drawn: flat, or lifted to a level surface.
      const af::TriMesh& domain = domainMesh_->mesh();
      inDomain.push_back(af::interpolate<af::Vec3>(examined_->at, domain.triangles, domain.points));
    }
    surfaceMark_->setPoints(std::move(onSurface));
    domainMark_->setPoints(std::move(inDomain));
    requestRedraw();
  }

  // A plain click — the left button released where it went down, no modifier
  // held — on the surface or in the domain view picks the point there.  Drags
  // are left to the views, clicks with Shift or Ctrl to the editing.
  void examineInput() {
    if (!examine_ || !hasPatch_ || !evaluation_) {
      pressed_ = PickTarget::None;
      return;
    }
    const ImGuiIO& io = ImGui::GetIO();
    if (ImGui::IsMouseClicked(ImGuiMouseButton_Left)) {
      const bool plain = !(io.KeyShift || io.KeyCtrl || io.KeySuper || io.KeyAlt);
      const bool overSurface = !io.WantCaptureMouse && view.rect.contains(io.MousePos.x, io.MousePos.y);
      pressed_ = !plain ? PickTarget::None
                 : domainHovered_ ? PickTarget::Domain
                 : overSurface ? PickTarget::Surface
                 : PickTarget::None;
    }
    if (!ImGui::IsMouseReleased(ImGuiMouseButton_Left)) return;
    const PickTarget target = std::exchange(pressed_, PickTarget::None);
    // (Zero until the pointer has moved further than a click may.)
    const ImVec2 dragged = ImGui::GetMouseDragDelta(ImGuiMouseButton_Left);
    if (target == PickTarget::None || dragged.x != 0.0f || dragged.y != 0.0f) return;

    // Both meshes have the triangles of the patch, so a point of either is a
    // point of the patch.
    const af::Vec2 mouse{io.MousePos.x, io.MousePos.y};
    const af::View& in = target == PickTarget::Surface ? view : domainView_;
    const af::TriMesh& mesh = target == PickTarget::Surface ? evaluation_->surface : domainMesh_->mesh();
    const af::Ray ray = in.ray(mouse);
    try {
      if (const auto hit = af::intersect(ray.origin, ray.direction, mesh.points, mesh.triangles)) setPick(*hit);
      else say("No point of the patch there");
    } catch (const af::Error& e) {
      say(e.what());
    }
  }

  // The window of the mode: the values at the picked point.
  void examineWindow() {
    // At the top left of the main view: the window grows to the right and
    // downwards with what it shows.
    ImGui::SetNextWindowPos({view.rect.x + 12.0f, view.rect.y + 12.0f}, ImGuiCond_FirstUseEver);
    if (ImGui::Begin("Pick & Examine", &examine_, ImGuiWindowFlags_AlwaysAutoResize)) {
      if (ImGui::Checkbox("Snap to mesh vertex", &snapPick_)) refreshExamination();
      ImGui::SetItemTooltip("Show the values computed at the nearest vertex of the mesh,\n"
                            "instead of interpolating them inside the picked triangle");
      ImGui::SameLine();
      ImGui::BeginDisabled(!pick_);
      if (ImGui::Button("Clear")) {
        pick_.reset();
        refreshExamination();
      }
      ImGui::EndDisabled();
      if (examined_) examinedValues(*examined_);
      else ImGui::TextDisabled("Click a point of the patch, in the main view\nor in the Domain window.");
    }
    ImGui::End();
  }

  void examinedValues(const Examined& x) {
    const patch::Evaluation& e = *evaluation_;
    const char* number = "%.6g";
    ImGui::Text("Domain (u,v) = (%.6g, %.6g)", x.domain.x(), x.domain.y());
    ImGui::Text("Surface (x,y,z) = (%.6g, %.6g, %.6g)", x.position.x(), x.position.y(), x.position.z());
    if (x.at.triangle < e.surface.triangles.size()) {
      const auto& t = e.surface.triangles[x.at.triangle];
      ImGui::Text("Vertices of picked face: (%u, %u, %u)", unsigned(t[0]), unsigned(t[1]), unsigned(t[2]));
      if (x.vertex) {
        ImGui::SameLine();
        ImGui::Text("- at vertex %u", unsigned(*x.vertex));
      }
    }

    // One row per side.  Where the blends carry the weights mu: the side's
    // sum without and with them, the latter also as a share of its total.
    const bool mu = !x.sides.empty() && x.sides.front().plain.has_value();
    const double blendTotal = x.blendTotal();
    const auto cell = [number](std::optional<double> value) {
      ImGui::TableNextColumn();
      if (value) ImGui::Text(number, *value);
      else ImGui::TextDisabled("-");
    };
    const ImGuiTableFlags flags = ImGuiTableFlags_SizingFixedFit | ImGuiTableFlags_RowBg | ImGuiTableFlags_BordersInnerV;
    if (ImGui::BeginTable("sides", mu ? 6 : 4, flags)) {
      ImGui::TableSetupColumn("side");
      ImGui::TableSetupColumn("s");
      ImGui::TableSetupColumn("h");
      if (mu) {
        ImGui::TableSetupColumn("no mu");
        ImGui::TableSetupColumn("with mu");
        ImGui::TableSetupColumn("with mu, norm.");
      } else {
        ImGui::TableSetupColumn("blend");
      }
      ImGui::TableHeadersRow();
      double blendShares = 0;
      for (std::size_t i = 0; i < x.sides.size(); ++i) {
        const Examined::Side& side = x.sides[i];
        ImGui::TableNextRow();
        ImGui::TableNextColumn();
        ImGui::Text("%d", int(i));
        cell(side.s);
        cell(side.h);
        if (mu) {
          const auto blendShare = Examined::share(side.blend, blendTotal);
          blendShares += blendShare.value_or(0.0);
          cell(side.plain);
          cell(side.blend);
          cell(blendShare);
        } else {
          cell(side.blend);
        }
      }
      ImGui::TableNextRow();
      ImGui::TableNextColumn();
      ImGui::TextUnformatted("sum");
      ImGui::TableNextColumn();
      ImGui::TableNextColumn();
      if (mu) {
        cell(x.plainTotal());
        cell(blendTotal);
        cell(blendTotal > 0.0 ? std::optional<double>(blendShares) : std::nullopt);
      } else {
        cell(blendTotal);
      }
      ImGui::EndTable();
    }
    if (mu) {
      ImGui::TextDisabled("(?) the columns");
      ImGui::SetItemTooltip(
          "no mu, with mu: the sum of the blend functions of the side's control\n"
          "points, without and with the weights mu that share the control points\n"
          "near a corner between the two sides meeting there.\n"
          "with mu, norm.: the sum with mu divided by its sum over all sides.");
    }
    if (const std::optional<double> deficiency = x.deficiency()) ImGui::Text("Weight deficiency: %.6g", *deficiency);
    if (x.controlBlend) {
      // A curved-domain patch divides by the sum of all blends.
      const auto normalized = Examined::share(x.controlBlend, blendTotal);
      if (settings_.type == patch::PatchType::CurvedDomainGBS && normalized)
        ImGui::Text("Selected CP blend: %.6g (normalized %.6g)", *x.controlBlend, *normalized);
      else ImGui::Text("Selected CP blend: %.6g", *x.controlBlend);
    } else if (e.has(patch::FieldId::ControlBlend)) {
      ImGui::TextDisabled("Shift-click a control point to see its blend here.");
    }
  }

  // The examination as a script sees it.
  af::Json examinationJson() const {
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
                            {"blend", side.blend},
                            {"blendNormalized", orNull(Examined::share(side.blend, blendTotal))},
                            {"plain", orNull(side.plain)},
                            {"plainNormalized", orNull(Examined::share(side.plain, plainTotal))}});
    r["blendTotal"] = blendTotal;
    r["plainTotal"] = orNull(plainTotal);
    r["deficiency"] = orNull(x.deficiency());
    r["controlBlend"] = orNull(x.controlBlend);
    return r;
  }

  // The constrained ribbons as a script sees them.
  af::Json constraintsJson() const {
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
                    {"ribbonDegree", c.degree},
                    {"ribbonColumns", c.columns}};
      side["vectors"] = af::Json::array();
      for (const patch::Evaluation::ControlVector& v : c.vectors)
        side["vectors"].push_back({{"s", v.s},         {"base", vec(v.base)}, {"tip", vec(v.tip)},
                                   {"alpha", v.alpha}, {"beta", v.beta},      {"corner", v.corner}});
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

  // After the inspector changed: redraw the fields; refit the domain view if
  // it went flat or became a height field (its view is kept otherwise).
  void inspectorChanged() {
    const bool wasLifted = lifted_;
    showFields();
    if (lifted_ != wasLifted) fitDomain_ = true;
  }

  // --- Hooks -----------------------------------------------------------------------------------

  void setup() override {
    domainView_.camera.orthographic = true;
    domainView_.camera.lookAlong({0, 0, -1}, {0, 1, 0});
    addCommands();
    if (af::platform::startupFiles().empty()) openSample(kSamples[0]);
  }

  // Throws if the file cannot be shown; the framework reports the message.
  void onFile(af::File file) override { load(file); }

  void onEdit(af::Object& object, std::size_t) override {
    if (&object != controls_.get()) return;
    if (const auto moved = controls_->takeChange()) edited(moved->change, moved->constraintsOnly);
  }

  void gui() override {
    update();
    menuBar();
    if (showHelp_) {
      ImGui::SetNextWindowSize({480, 0}, ImGuiCond_FirstUseEver);
      if (ImGui::Begin("Help", &showHelp_)) ImGui::TextWrapped("%s", kHelp);
      ImGui::End();
    }
    if (showAbout_) {
      ImGui::SetNextWindowSize({460, 0}, ImGuiCond_FirstUseEver);
      if (ImGui::Begin("About", &showAbout_)) ImGui::TextWrapped("%s", kAbout);
      ImGui::End();
    }
    if (beginSidebar("Patch")) {
      sidebar();
      endSidebar();
    }
    if (showMessages_) messagesWindow();
    domainHovered_ = false;
    if (hasPatch_ && showDomain_) domainWindow();
    examineInput();  // after the windows: it needs to know what the pointer is over
    if (hasPatch_ && examine_) examineWindow();
  }

  // Once per frame, before the interface is built.
  void update() {
    if (!hasPatch_) return;
    // A drag has ended: replace the quick approximation by the real thing.
    if (refineAfterDrag_ && !ImGui::IsMouseDown(ImGuiMouseButton_Left)) {
      refineAfterDrag_ = false;
      evaluate(patch::Change::Everything);
    }
    // The blend of the selected control point follows the selection: its
    // iso-lines if they are shown (which also brings the examined values up
    // to date), else just its value at the picked point.
    if (const std::optional<patch::Handle> selected = selectedControlPoint(); selected != lastControlPoint_) {
      lastControlPoint_ = selected;
      if (inspector_.controlBlend) showFields();
      else refreshExamination();
    }

    // The plane of the selected control vector follows the selection.
    if (selectedControlVector() != lastControlVector_) showTangentPlanes();
    planes_->visible = style.handles;  // with the vectors, which are part of the control structure
    constrainedNets_->visible = style.handles && showConstrainedNets_;
    constrainedNets_->width = 0.8f * style.netWidth / std::max(style.curveScale, 1e-6f);
    constrainedNets_->pointSize = 0.7f * style.pointSize;
    // A control vector dragged with the mouse stays under the pointer.
    controls_->dragView = ImGui::IsMouseDown(ImGuiMouseButton_Left) ? &view : nullptr;

    // Visibility and look can change at any time: apply them to the objects.
    curves_->visible = showCurves_;
    curves_->width = look_.curveWidth;
    outline_->width = 2.5f;
    surfaceTemplate_->visible = showSurfaceTemplate_;
    domainTemplate_->visible = showDomainTemplate_;
    surfaceOverlay_->visible = showSurfaceTemplate_;
    domainOverlay_->visible = showDomainTemplate_;
    surfaceOverlay_->width = domainOverlay_->width = 0.6f * look_.templateWidth;
    for (const auto& t : {surfaceTemplate_, domainTemplate_}) {
      t->width = look_.templateWidth;
      t->pointSize = 0.75f * style.pointSize;
    }
    surfaceIso_->width = domainIso_->width = look_.isoWidth;
    domainIso_->visible = showDomainIso_;
    surfaceIso_->visible = showSurfaceIso_;
    ribbons_->visible = showRibbonSurfaces_;
    // The picked point, a little larger than the control points.
    for (const auto& mark : {surfaceMark_, domainMark_}) {
      mark->visible = examine_ && examined_.has_value();
      mark->size = std::max(10.0f, 1.5f * style.pointSize);
    }

    // The domain: plain, with its triangles if wanted, and lines drawn the
    // same way as in the main view.
    domainStyle_ = af::Style{};
    domainStyle_.color = kDomainColor;
    domainStyle_.wireframe = showDomainMesh_;
    domainStyle_.solidMarkers = style.solidMarkers;
    domainStyle_.curveScale = style.curveScale;
  }

  // --- Interface ---------------------------------------------------------------------------------

  void menuBar() {
    if (!ImGui::BeginMainMenuBar()) return;
    if (ImGui::BeginMenu("File")) {
      const bool dialog = af::platform::hasFileDialog();
      if (ImGui::MenuItem("Open...", nullptr, false, dialog))
        af::platform::openFile(std::string(kPatchFiles) + "," + kOtherFiles, [this](af::File file) { open(file); });
      if (!dialog) ImGui::TextDisabled("(drop files onto the window)");
      if (ImGui::BeginMenu("Samples")) {
        for (const char* sample : kSamples)
          if (ImGui::MenuItem(sample)) openSample(sample);
        ImGui::EndMenu();
      }
      ImGui::Separator();
      // The picture is taken when this frame is complete.
      if (ImGui::MenuItem("Save picture")) capture([](std::string png) { af::platform::saveFile("patch.png", png); });
      ImGui::EndMenu();
    }
    if (ImGui::BeginMenu("View")) {
      if (ImGui::MenuItem("Fit")) {
        fitView();
        fitDomain_ = true;
      }
      ImGui::MenuItem("Orthographic", nullptr, &view.camera.orthographic);
      ImGui::MenuItem("Domain window", nullptr, &showDomain_, hasPatch_);
      ImGui::MenuItem("Messages", nullptr, &showMessages_);
      ImGui::EndMenu();
    }
    if (ImGui::MenuItem("Help")) showHelp_ = !showHelp_;
    if (ImGui::MenuItem("About")) showAbout_ = !showAbout_;
    ImGui::EndMainMenuBar();
  }

  // The list of messages, the notes of the patch on screen above it.
  void messagesWindow() {
    const ImGuiViewport* viewport = ImGui::GetMainViewport();
    const float width = std::clamp(0.45f * viewport->WorkSize.x, 320.0f, 640.0f), height = 300.0f;
    ImGui::SetNextWindowSize({width, height}, ImGuiCond_FirstUseEver);
    ImGui::SetNextWindowPos({view.rect.x + 12.0f, viewport->WorkPos.y + viewport->WorkSize.y - height - 40.0f},
                            ImGuiCond_FirstUseEver);
    if (ImGui::Begin("Messages", &showMessages_)) {
      if (ImGui::Button("Clear")) messages_.clear();
      ImGui::SameLine();
      const bool notes = hasPatch_ && evaluation_ && !evaluation_->warning.empty();
      ImGui::TextDisabled(notes ? "Notes on the patch as it is now:" : "No notes on the patch as it is now.");
      if (notes) {
        ImGui::PushStyleColor(ImGuiCol_Text, ImVec4(1.0f, 0.78f, 0.3f, 1.0f));
        ImGui::TextWrapped("%s", evaluation_->warning.c_str());
        ImGui::PopStyleColor();
      }
      ImGui::Separator();
      if (ImGui::BeginChild("list")) {
        for (const Message& message : messages_) {
          const int seconds = int(message.time);
          ImGui::TextDisabled("%02d:%02d", seconds / 60, seconds % 60);
          ImGui::SameLine();
          if (message.count > 1) ImGui::TextWrapped("%s  (x%d)", message.text.c_str(), message.count);
          else ImGui::TextWrapped("%s", message.text.c_str());
        }
        if (std::exchange(scrollMessages_, false)) ImGui::SetScrollHereY(1.0f);
      }
      ImGui::EndChild();
    }
    ImGui::End();
  }

  // A combo box over the entries of `choices`, labelled from `names`.
  template <class E, std::size_t N>
  static bool combo(const char* label, E& value, const std::vector<E>& choices, const std::array<Name, N>& names) {
    bool changed = false;
    if (ImGui::BeginCombo(label, names[std::size_t(value)].label)) {
      for (E choice : choices)
        if (ImGui::Selectable(names[std::size_t(choice)].label, choice == value) && choice != value) {
          value = choice;
          changed = true;
        }
      ImGui::EndCombo();
    }
    return changed;
  }

  static bool slider(const char* label, double& value, double min, double max, const char* format = "%.2f") {
    return ImGui::SliderScalar(label, ImGuiDataType_Double, &value, &min, &max, format, ImGuiSliderFlags_AlwaysClamp);
  }

  // The template of a Template GBS or Hybrid GBS patch.
  void templateControls() {
    bool changed = ImGui::SliderInt("Template depth", &settings_.patchDepth, kMinPatchDepth, kMaxPatchDepth,
                                    "%d", ImGuiSliderFlags_AlwaysClamp);
    ImGui::SetItemTooltip("Depth of the template the patch is built on;\n4 is the lowest with interior control points");
    using Settings = patch::Settings;
    changed |= combo("Template type", settings_.templateType,
                     {Settings::TemplateType::Auto, Settings::TemplateType::Bezier, Settings::TemplateType::BSpline},
                     kTemplateTypeNames);
    ImGui::SetItemTooltip("Auto: Bezier if the domain has no holes and every ribbon\nis a single Bezier span, B-spline otherwise");
    changed |= combo("Interior", settings_.templateInterior,
                     {Settings::TemplateInterior::Smoothing, Settings::TemplateInterior::Elevation,
                      Settings::TemplateInterior::GuideGBS, Settings::TemplateInterior::GuideBiharmonic},
                     kInteriorNames);
    ImGui::SetItemTooltip("How the interior control points that were not placed by hand are set:\n"
                          "by smoothing the control net, by depth elevation (Bezier type only),\n"
                          "or by a fit to the GBS or the biharmonic surface of the ribbons");
    if (changed) evaluate(patch::Change::Everything);
    // Interior control points dragged by the user stay where they were put.
    ImGui::BeginDisabled(model_.templatePoints.empty());
    if (ImGui::Button("Reset interior points")) {
      auto placed = std::exchange(model_.templatePoints, {});
      if (!evaluate(patch::Change::Interior)) model_.templatePoints = std::move(placed);  // still those of the patch on screen
    }
    ImGui::EndDisabled();
    ImGui::SetItemTooltip("Forget where interior control points were dragged to:\nall of them are computed again");
  }

  // The sidebar, from top to bottom:
  //  - what is shown, and whether the libraries have notes on it;
  //  - the controls, sorted into tabs by what one is doing — choosing the
  //    patch, constraining its ribbons, inspecting its construction, setting
  //    up the view — so that none of them needs much scrolling;
  //  - the selected control point or vector, which stays in sight whatever
  //    tab is open.
  enum class Tab { Patch, Ribbons, Inspect, View };
  static constexpr std::array kTabNames{
      Name{"Patch", "patch"},
      Name{"Ribbons", "ribbons"},
      Name{"Inspect", "inspect"},
      Name{"View", "view"},
  };
  std::optional<Tab> wantedTab_;  // to be opened with the next frame (a script asked for it)
  std::optional<Tab> openTab_;    // the one that is open
  int settleFrames_ = 0;          // frames still to be drawn although nothing happens

  // One tab of the sidebar with `contents`, scrolling by itself if it must.
  template <class Contents>
  void tab(Tab which, Contents&& contents) {
    const ImGuiTabItemFlags flags = wantedTab_ == which ? ImGuiTabItemFlags_SetSelected : ImGuiTabItemFlags_None;
    if (wantedTab_ == which) {
      wantedTab_.reset();
      settleFrames_ = 2;  // Dear ImGui shows the tab with the frame after this one
    }
    if (!ImGui::BeginTabItem(kTabNames[std::size_t(which)].label, nullptr, flags)) return;
    // A tab that has just been opened needs a frame or two more to settle
    // (tables size their columns by what the frame before contained).
    if (openTab_ != which) settleFrames_ = 2;
    openTab_ = which;
    if (ImGui::BeginChild("contents")) contents();
    ImGui::EndChild();
    ImGui::EndTabItem();
  }

  void sidebar() {
    if (hasPatch_) patchHeader();
    // Room for the selection below the tabs: its three rows at most.
    const float footer = hasPatch_ ? 3.0f * ImGui::GetFrameHeightWithSpacing() + 2.0f * ImGui::GetStyle().ItemSpacing.y + 2.0f
                                   : 0.0f;
    if (ImGui::BeginChild("tabs", {0.0f, -footer})) {
      if (ImGui::BeginTabBar("sections")) {
        if (hasPatch_) {
          tab(Tab::Patch, [this] { patchSection(); });
          // (Only the patches over the curved domain have ribbons to constrain.)
          if (isCurvedDomain()) tab(Tab::Ribbons, [this] { constraintSection(); });
          else if (wantedTab_ == Tab::Ribbons) wantedTab_.reset();
          tab(Tab::Inspect, [this] { inspectSection(); });
        } else {
          wantedTab_.reset();
        }
        tab(Tab::View, [this] {
          if (hasPatch_) showSection();
          displaySection();
          if (hasPatch_) {
            ImGui::SeparatorText("Editing");
            ImGui::Checkbox("Tap selects", &editor.clickSelects);
            ImGui::SetItemTooltip("Select and drag with a plain click or tap, without holding Shift");
          }
          appearanceSection();
        });
        ImGui::EndTabBar();
      }
    }
    ImGui::EndChild();
    if (hasPatch_) editingSection();
    if (settleFrames_ > 0) {
      --settleFrames_;
      requestRedraw();
    }
  }

  // What is shown: the file, the size of the patch, and whether there are
  // notes on it (which are among the messages).
  void patchHeader() {
    const patch::Evaluation& e = *evaluation_;
    ImGui::TextUnformatted(fileName_.c_str());
    ImGui::TextDisabled("%d sides, %zu triangles, %.0f ms", sideCount(e), e.surface.triangles.size(), 1e3 * e.seconds);
    if (!e.warning.empty()) {
      const auto notes = 1 + std::count(e.warning.begin(), e.warning.end(), '\n');
      const std::string label = std::to_string(notes) + (notes == 1 ? " note" : " notes") + " - see Messages";
      ImGui::PushStyleColor(ImGuiCol_Text, ImVec4(1.0f, 0.78f, 0.3f, 1.0f));
      if (ImGui::Selectable(label.c_str(), false)) showMessages_ = true;
      ImGui::PopStyleColor();
      ImGui::SetItemTooltip("%s", e.warning.c_str());
    }
  }

  void patchSection() {
    ImGui::PushID("patch");

    patch::PatchType type = settings_.type;
    if (combo("Type", type, offeredTypes(), kTypeNames)) {
      setSettings(withType(type));
      fitDomain_ = true;
    }

    if (!isCurvedDomain()) {
      if (combo("Domain", settings_.domain, patch::domains(settings_.type), kDomainNames)) {
        fitDomain_ = true;
        evaluate(patch::Change::Everything);
      }
      if (combo("Parameters", settings_.parameterization, patch::parameterizations(settings_.type), kParamNames))
        evaluate(patch::Change::Everything);
    }
    // (Clamped: a number typed into the slider must not ask for a mesh that takes minutes.)
    if (ImGui::SliderInt("Resolution", &settings_.resolution, kMinResolution, kMaxResolution, "%d",
                         ImGuiSliderFlags_AlwaysClamp))
      evaluate(patch::Change::Everything);

    if (hasTemplateNet()) {
      ImGui::SeparatorText("Template");
      templateControls();
    }
    if (isCurvedDomain()) {
      ImGui::SeparatorText("Blending");
      bool changed = false;
      // The blends of the ribbons, which the template patch does not use (it
      // has its own exterior control points, fitted to the ribbons).
      if (settings_.type != patch::PatchType::TemplateGBS) {
        // The mu weights of the blends: the library's corner-based ones or
        // the base-refined variant.
        int mu = settings_.baseRefinedMu ? 1 : 0;
        changed |= ImGui::Combo("Mu weights", &mu, "Corner\0Base-refined\0");
        settings_.baseRefinedMu = mu == 1;
        changed |= ImGui::Checkbox("Displacement eval.", &settings_.displacement);
      }
      changed |= ImGui::Checkbox("Merge smooth corners", &settings_.mergeSmoothCorners);
      if (changed) evaluate(patch::Change::Everything);
      hWidthControls();
    }

    if (isTransfinite()) {
      ImGui::SeparatorText("Ribbon lengths");
      ImGui::SetItemTooltip("Length of each side's cross-tangent");
      std::vector<patch::Side>& sides = model_.loops[0];
      for (std::size_t i = 0; i < sides.size(); ++i) {
        const std::string label = "Side " + std::to_string(i);
        if (slider(label.c_str(), sides[i].multiplier, 0.0, 3.0)) edited(patch::Change::Interior);
      }
      if (settings_.type == patch::PatchType::Midpoint) {
        // The central point is automatic until the user takes it over; it
        // then becomes a control point that can be dragged.
        bool custom = model_.midpoint.has_value();
        if (ImGui::Checkbox("Edit the central point", &custom)) {
          const std::optional<af::Vec3> before = model_.midpoint;
          model_.midpoint = custom ? evaluation_->midpoint : std::nullopt;
          if (!modelChanged(patch::Change::Everything)) {  // as it was, then
            model_.midpoint = before;
            controls_->refresh(settings_.type);
          }
        }
      }
    }
    ImGui::PopID();
  }

  // Constrained ribbons: the scalar functions alpha and beta of the sides,
  // which scale and shear the cross-derivatives within the tangent planes
  // that the ribbons give.
  void constraintSection() {
    ImGui::PushID("constraints");
    // (Kept alive here: what follows may evaluate the patch anew.)
    const std::shared_ptr<const patch::Evaluation> shown = evaluation_;
    const patch::Evaluation& e = *shown;
    const bool any = std::any_of(e.constraints.begin(), e.constraints.end(),
                                 [](const patch::Evaluation::Constraint& c) { return c.unavailable.empty(); });
    if (!any) {
      ImGui::TextWrapped("The ribbons of this patch have more than two rows; a constrained ribbon has exactly two.");
      ImGui::PopID();
      return;
    }

    ImGui::SeparatorText("Show");
    const auto selected = selectedControlVector();
    bool vectors = ImGui::Checkbox("Control vectors", &showVectors_);
    ImGui::SetItemTooltip("The cross-derivative of every side at the places where its scaling and shearing\n"
                          "are controlled, drawn from the boundary to the second control row.\n"
                          "Shift-click a tip and drag it: it stays in the tangent plane of the ribbon.\n"
                          "(They are shown with the control points and nets.)");
    if (showVectors_) {
      ImGui::SameLine();
      vectors |= ImGui::Checkbox("Free corners", &freeCorners_);
      ImGui::SetItemTooltip("Let the vectors at the corners of the sides be moved, too");
      if (ImGui::Checkbox("Tangent planes", &showPlanes_)) showTangentPlanes();
      ImGui::SetItemTooltip("Around every control vector, a piece of the plane it is confined to:\n"
                            "the tangent plane that the ribbon gives along its side.\n"
                            "The plane of the selected vector is drawn larger.");
    }
    if (vectors) {
      if (showVectors_) style.handles = true;  // they are drawn with the control points
      showControlVectors(selected);
    }
    // Alive only while a side has a ribbon of its own: alpha and beta other
    // than 1 and 0.  (Always there, so that nothing moves when that changes.)
    ImGui::BeginDisabled(std::none_of(e.constraints.begin(), e.constraints.end(),
                                      [](const patch::Evaluation::Constraint& c) { return !c.net[0].empty(); }));
    ImGui::Checkbox("Constrained nets", &showConstrainedNets_);
    ImGui::EndDisabled();
    ImGui::SetItemTooltip("The control nets of the scaled and sheared ribbons, which the patch is blended from,\n"
                          "drawn fainter than the nets of the ribbons as given.\n"
                          "(In the exact form they have a higher degree, and so more points.)\n"
                          "Available once a side is scaled or sheared.");

    ImGui::SeparatorText("Constrained ribbon");
    using Settings = patch::Settings;
    bool changed = combo("Form", settings_.constraintForm,
                         {Settings::ConstraintForm::ExactG1, Settings::ConstraintForm::ApproxNG1}, kFormNames);
    ImGui::SetItemTooltip("How a scaled and sheared ribbon is represented.\n"
                          "Exact: degree raised (6 for cubics), the tangent plane kept exactly.\n"
                          "Approximate: degree and knots kept, least-squares fit; the tangent plane\n"
                          "is off by the small angle listed under Sides.");
    if (settings_.constraintForm == Settings::ConstraintForm::ApproxNG1) {
      changed |= ImGui::SliderScalar("Tolerance", ImGuiDataType_Double, &settings_.ng1Tolerance, &kMinNg1Tolerance,
                                     &kMaxNg1Tolerance, "%.3f deg",
                                     ImGuiSliderFlags_AlwaysClamp | ImGuiSliderFlags_Logarithmic);
      ImGui::SetItemTooltip("Largest allowed angle between the tangent planes of the approximate ribbon\n"
                            "and of the given one; a side beyond it is reported");
      changed |= ImGui::SliderInt("Refinements", &settings_.ng1Refinements, 0, kMaxNg1Refinements, "%d",
                                  ImGuiSliderFlags_AlwaysClamp);
      ImGui::SetItemTooltip("How often the knot spans of a ribbon may be halved to meet the tolerance;\n"
                            "0 keeps the knots of the given ribbon");
    }
    if (changed) evaluate(patch::Change::Everything);

    ImGui::SeparatorText("Scaling and shearing");
    if (ImGui::Button("Initial placement")) placeRibbons(placeAlphaOnly_);
    ImGui::SetItemTooltip("Set the scaling and shearing of every side from the domain: the second control row\n"
                          "of a ribbon is put where the patch has its h = 1 / cross-degree isoline");
    ImGui::SameLine();
    int sets = placeAlphaOnly_ ? 1 : 0;
    ImGui::SetNextItemWidth(-FLT_MIN);
    if (ImGui::Combo("##sets", &sets, "alpha, beta\0alpha only\0")) placeAlphaOnly_ = sets == 1;
    ImGui::SetItemTooltip("What the initial placement sets: scaling and shearing,\nor the scaling only (the shearing stays as it is)");
    if (!placementNote_.empty()) ImGui::TextWrapped("%s", placementNote_.c_str());

    // Constant functions on all sides; a click without a change does nothing.
    const double alphaBefore = constantAlpha_, betaBefore = constantBeta_;
    bool constant = slider("alpha (all)", constantAlpha_, kMinAlpha, kMaxAlpha);
    ImGui::SetItemTooltip("Scale the cross-derivatives of all sides by this factor\n(replaces what the sides have)");
    constant |= slider("beta (all)", constantBeta_, kMinBeta, kMaxBeta, "%.3f");
    ImGui::SetItemTooltip("Shear the cross-derivatives of all sides: this multiple of the derivative\n"
                          "along the boundary is added (replaces what the sides have)");
    if (constant && (constantAlpha_ != alphaBefore || constantBeta_ != betaBefore)) {
      placementNote_.clear();
      if (!constrain([&] { patch::setConstantScalars(model_, *evaluation_, constantAlpha_, constantBeta_); })) {
        constantAlpha_ = alphaBefore;
        constantBeta_ = betaBefore;
      }
    }

    const bool constrained = std::any_of(model_.constraints.begin(), model_.constraints.end(),
                                         [](const patch::Scalars& scalars) { return !scalars.empty(); });
    ImGui::BeginDisabled(!constrained);
    const bool reset = ImGui::Button("Reset");
    ImGui::EndDisabled();
    ImGui::SetItemTooltip("Back to the ribbons as given: alpha = 1 and beta = 0 on every side");
    if (reset) {
      resetConstraints();
      ImGui::PopID();
      return;
    }

    // One row per side: the ranges of its functions and the buttons that
    // give them more freedom; the rest is in the tooltip of the row.
    int elevate = -1, refine = -1;
    ImGui::SeparatorText("Sides");
    {
      const bool approximate = shown_.constraintForm == Settings::ConstraintForm::ApproxNG1;
      double worstAngle = 0;
      int worstSide = -1;
      if (ImGui::BeginTable("sides", 4, ImGuiTableFlags_SizingFixedFit | ImGuiTableFlags_RowBg)) {
        ImGui::TableSetupColumn("side");
        ImGui::TableSetupColumn("alpha");
        ImGui::TableSetupColumn("beta");
        ImGui::TableSetupColumn("add");
        ImGui::TableHeadersRow();
        for (std::size_t side = 0; side < e.constraints.size(); ++side) {
          const patch::Evaluation::Constraint& c = e.constraints[side];
          ImGui::PushID(int(side));
          ImGui::TableNextRow();
          ImGui::TableNextColumn();
          ImGui::AlignTextToFramePadding();
          const af::Vec3 color = look_.color(patch::Grouping::Ribbon, c.ribbon, kNeutralColor);
          ImGui::TextColored({float(color.x()), float(color.y()), float(color.z()), 1.0f}, "%zu", side);
          if (!c.unavailable.empty()) {
            ImGui::TableNextColumn();
            ImGui::TextDisabled("-");
            ImGui::SetItemTooltip("Cannot be constrained: %s", c.unavailable.c_str());
            ImGui::PopID();
            continue;
          }
          std::string details = "alpha and beta: degree " + std::to_string(c.scalars.degree) + ", " +
                                std::to_string(c.vectors.size()) + " control vectors\nthe ribbon: degree " +
                                std::to_string(c.degree) + ", " + std::to_string(c.columns) + " control points per row";
          if (!c.built) details += "\nThe constrained ribbon could not be built: the side has its given ribbon.";
          if (!c.exact) {
            char angle[160];
            std::snprintf(angle, sizeof angle, "\ntangent plane off by up to %.4f deg (mean %.4f), %d refinement%s%s",
                          c.maxAngle, c.meanAngle, c.refinements, c.refinements == 1 ? "" : "s",
                          c.withinTolerance ? "" : "\nThe tolerance is not met.");
            details += angle;
            if (c.maxAngle >= worstAngle) {
              worstAngle = c.maxAngle;
              worstSide = int(side);
            }
          }
          ImGui::SetItemTooltip("%s", details.c_str());
          const auto range = [&](const std::array<double, 2>& r) {
            ImGui::TableNextColumn();
            if (r[1] - r[0] < 5e-3) ImGui::Text("%.2f", 0.5 * (r[0] + r[1]));
            else ImGui::Text("%.2f..%.2f", r[0], r[1]);
            ImGui::SetItemTooltip("%s", details.c_str());
          };
          range(c.alphaRange);
          range(c.betaRange);
          ImGui::TableNextColumn();
          if (ImGui::SmallButton("+d")) elevate = int(side);
          ImGui::SetItemTooltip("Raise the degree of alpha and beta by one:\nmore control vectors, the same functions");
          ImGui::SameLine();
          if (ImGui::SmallButton("+k")) refine = int(side);
          ImGui::SetItemTooltip("Halve every knot span of alpha and beta:\nmore control vectors, the same functions");
          ImGui::PopID();
        }
        ImGui::EndTable();
      }
      // The measured deviation of the approximate ribbons, at its worst.
      if (approximate && worstSide >= 0)
        ImGui::Text("Max. angle %.4f deg (side %d)", worstAngle, worstSide);
      if (approximate && worstSide >= 0)
        ImGui::SetItemTooltip("The largest angle between the tangent planes of an approximate ribbon\nand of the ribbon as given");
      else if (approximate) ImGui::TextDisabled("No side is constrained: nothing approximated");
    }
    ImGui::PopID();
    if (elevate >= 0) constrain([&] { patch::elevateScalars(model_, *evaluation_, elevate); });
    if (refine >= 0) constrain([&] { patch::refineScalars(model_, *evaluation_, refine); });
  }

  // The windows that limit a side's distance parameter h on its neighbours:
  // off, computed by the library, or set per side by hand.
  void hWidthControls() {
    const patch::HWidths before = settings_.hWidths;
    static const std::vector<patch::HWidths> kModes{patch::HWidths::Off, patch::HWidths::Automatic,
                                                    patch::HWidths::Manual};
    bool changed = combo("h-widths", settings_.hWidths, kModes, kHWidthNames);
    ImGui::SetItemTooltip("How far a side's distance parameter h reaches along its two neighbouring sides,\n"
                          "as a fraction of the neighbour (1 = all of it)");
    // Manual widths start from the ones in effect.
    if (changed && settings_.hWidths == patch::HWidths::Manual && before != patch::HWidths::Manual)
      settings_.hWidthValues = evaluation_->hWidths;

    if (settings_.hWidths == patch::HWidths::Automatic) {
      changed |= slider("Turning angle", settings_.hWidthAngle, kMinHWidthAngle, kMaxHWidthAngle, "%.0f deg");
      ImGui::SetItemTooltip("A neighbour is cut off where it has turned by this angle");
      changed |= slider("Length ratio", settings_.hWidthRatio, kMinHWidthRatio, kMaxHWidthRatio);
      ImGui::SetItemTooltip("... or where it is this many times as long as the side");
    } else if (settings_.hWidths == patch::HWidths::Manual) {
      // One row per side: the width towards the previous and towards the next side.
      // Sides without a value of their own (the number of sides can change,
      // e.g. with "Merge smooth corners") take the width in effect.
      for (std::size_t i = settings_.hWidthValues.size(); i < evaluation_->hWidths.size(); ++i)
        settings_.hWidthValues.push_back(evaluation_->hWidths[i]);
      settings_.hWidthValues.resize(evaluation_->hWidths.size());
      ImGui::TextDisabled("Per side: towards previous / next side");
      for (std::size_t i = 0; i < settings_.hWidthValues.size(); ++i) {
        const std::string label = "Side " + std::to_string(i);
        static constexpr double kMin = kMinHWidth, kMax = kMaxHWidth;
        changed |= ImGui::SliderScalarN(label.c_str(), ImGuiDataType_Double, settings_.hWidthValues[i].data(), 2, &kMin,
                                        &kMax, "%.2f", ImGuiSliderFlags_AlwaysClamp);
      }
      if (ImGui::Button("Set to automatic values")) {
        // What the library computes with the current angle and ratio.
        patch::Settings automatic = settings_;
        automatic.hWidths = patch::HWidths::Automatic;
        try {
          settings_.hWidthValues = patch::Evaluator().evaluate(model_, automatic)->hWidths;
          changed = true;
        } catch (const af::Error& e) {
          say(e.what());
        }
      }
    }
    if (changed) evaluate(patch::Change::Everything);
  }

  // What is drawn besides the surface.
  void showSection() {
    ImGui::SeparatorText("Show");
    ImGui::PushID("show");
    ImGui::Checkbox("Control points and nets", &style.handles);

    // Inner rows exist unless the type works from the boundary curves alone.
    ImGui::BeginDisabled(isTransfinite());
    if (ImGui::Checkbox("Ribbon nets", &showRibbonNets_)) {
      controls_->innerRows = showRibbonNets_;
      controls_->refresh(settings_.type);
      editor.clear();  // the handles are different ones now
      showFields();    // ... so no control point is selected any more
    }
    ImGui::SetItemTooltip("The inner rows of the control nets");
    ImGui::EndDisabled();

    // A Generalized Bezier net has no ribbons of its own.
    const bool hasRibbons = settings_.type != patch::PatchType::GeneralizedBezier;
    ImGui::BeginDisabled(!hasRibbons);
    bool ribbons = ImGui::Checkbox("Ribbon surfaces", &showRibbonSurfaces_);
    if (showRibbonSurfaces_ && hasRibbons) ribbons |= slider("Ribbon length", ribbonLength_, 0.05, 1.0);
    if (ribbons) showRibbons();
    ImGui::EndDisabled();

    ImGui::Checkbox("Boundary curves", &showCurves_);

    // The medial template belongs to the curved domain.
    ImGui::BeginDisabled(!isCurvedDomain());
    const auto templatesBefore =
        std::make_tuple(showSurfaceTemplate_, showDomainTemplate_, templateDepth_, templateOverlay_);
    ImGui::TextUnformatted("Medial template:");
    ImGui::SameLine();
    bool templates = ImGui::Checkbox("3D", &showSurfaceTemplate_);
    ImGui::SetItemTooltip("On the surface");
    ImGui::SameLine();
    templates |= ImGui::Checkbox("2D", &showDomainTemplate_);
    ImGui::SetItemTooltip("In the domain");
    if (wantedTemplateDepth() > 0) {
      // (A patch with a template shows its own, of the depth chosen above.)
      if (!hasTemplateNet())
        templates |= ImGui::SliderInt("Template depth", &templateDepth_, kMinShownDepth, kMaxShownDepth, "%d",
                                      ImGuiSliderFlags_AlwaysClamp);
      int overlay = int(templateOverlay_);
      if (ImGui::BeginCombo("Overlay", kOverlayNames[std::size_t(overlay)].label)) {
        for (int i = 0; i < int(kOverlayNames.size()); ++i)
          if (ImGui::Selectable(kOverlayNames[std::size_t(i)].label, i == overlay) && i != overlay) {
            templateOverlay_ = patch::Settings::TemplateOverlay(i);
            templates = true;
          }
        ImGui::EndCombo();
      }
      ImGui::SetItemTooltip("Drawn fainter under the template: the parametric medial axis as traced,\n"
                            "the template of the depth before, or the depth-2 template that all refine.\n"
                            "(A template of depth 2 has no previous depth and is its own base.)");
    }
    ImGui::EndDisabled();
    if (templates) {
      setTemplateSettings(settings_);
      // A template that cannot be built: the switches go back to what is shown.
      if (isCurvedDomain() && !evaluate(patch::Change::Everything)) {
        std::tie(showSurfaceTemplate_, showDomainTemplate_, templateDepth_, templateOverlay_) = templatesBefore;
        setTemplateSettings(settings_);
      }
    }

    ImGui::Checkbox("Domain window", &showDomain_);
    ImGui::SameLine();
    ImGui::Checkbox("Messages", &showMessages_);
    ImGui::PopID();
  }

  // One row of the scope table: a per-side field for the selected side, its
  // neighbours, or all sides.
  static bool scopeRow(const char* label, SideScope& scope) {
    bool changed = false;
    ImGui::PushID(label);
    ImGui::TableNextRow();
    ImGui::TableNextColumn();
    ImGui::AlignTextToFramePadding();
    ImGui::TextUnformatted(label);
    for (bool* flag : {&scope.selected, &scope.previous, &scope.next, &scope.all}) {
      ImGui::TableNextColumn();
      ImGui::PushID(flag);
      changed |= ImGui::Checkbox("##on", flag);
      ImGui::PopID();
    }
    ImGui::PopID();
    return changed;
  }

  // Count and explicit list of the iso-line levels of one field type.
  bool levelControls(const char* label, Levels& levels, std::array<char, 128>& text) {
    ImGui::PushID(label);
    bool changed = ImGui::SliderInt(label, &levels.count, 0, kMaxIsolines);
    if (ImGui::InputTextWithHint("##list", "or values, e.g. 0.1 0.25 0.5", text.data(), text.size())) {
      levels.list = text.data();
      changed = true;
    }
    if (!levels.list.empty() && parseLevels(levels.list).empty()) ImGui::TextDisabled("(no numbers in the list)");
    ImGui::PopID();
    return changed;
  }

  void inspectSection() {
    ImGui::PushID("inspect");
    const patch::Evaluation& e = *evaluation_;
    bool changed = false;

    ImGui::Checkbox("Pick & Examine", &examine_);
    ImGui::SetItemTooltip("Click a point of the surface or of the domain\nto see the values of the fields there");

    ImGui::SeparatorText("Iso-lines");
    ImGui::TextUnformatted("Drawn in:");
    ImGui::SameLine();
    ImGui::Checkbox("3D", &showSurfaceIso_);
    ImGui::SetItemTooltip("On the surface");
    ImGui::SameLine();
    ImGui::Checkbox("2D", &showDomainIso_);
    ImGui::SetItemTooltip("In the Domain window (also switched there)");

    const int sides = sideCount(e);
    changed |= ImGui::SliderInt("Side", &inspector_.side, 0, std::max(sides - 1, 0));

    // Per-side fields: which sides, relative to the selected one.
    if (ImGui::BeginTable("scopes", 5, ImGuiTableFlags_SizingFixedFit)) {
      ImGui::TableSetupColumn("");
      ImGui::TableSetupColumn("side");
      ImGui::TableSetupColumn("-1");
      ImGui::TableSetupColumn("+1");
      ImGui::TableSetupColumn("all");
      ImGui::TableHeadersRow();
      if (e.has(patch::FieldId::H)) changed |= scopeRow(kFieldNames[int(FieldType::H)].label, inspector_.h);
      if (e.has(patch::FieldId::S)) changed |= scopeRow(kFieldNames[int(FieldType::S)].label, inspector_.s);
      if (e.has(patch::FieldId::SideBlend))
        changed |= scopeRow(kFieldNames[int(FieldType::SideBlend)].label, inspector_.sideBlend);
      ImGui::EndTable();
    }
    if (e.has(patch::FieldId::ControlBlend))
      changed |= ImGui::Checkbox(kFieldNames[int(FieldType::ControlBlend)].label, &inspector_.controlBlend);
    if (e.has(patch::FieldId::Deficiency))
      changed |= ImGui::Checkbox(kFieldNames[int(FieldType::Deficiency)].label, &inspector_.deficiency);
    // Its extremes over the vertices of the mesh (known while it is shown).
    if (deficiencyRange_) {
      ImGui::Indent();
      ImGui::Text("min %.3g, max %.3g", deficiencyRange_->first, deficiencyRange_->second);
      ImGui::Unindent();
    }
    if (!inspectNote_.empty()) ImGui::TextWrapped("%s", inspectNote_.c_str());

    if (ImGui::TreeNode("Iso-line levels")) {
      changed |= levelControls("h", inspector_.hLevels, levelText_[0]);
      changed |= levelControls("s", inspector_.sLevels, levelText_[1]);
      changed |= levelControls("Blends", inspector_.blendLevels, levelText_[2]);
      changed |= levelControls("Deficiency", inspector_.deficiencyLevels, levelText_[3]);
      ImGui::TreePop();
    }

    // The level surface: one of the shown fields as height over the domain.
    const char* current = inspector_.height ? kFieldNames[std::size_t(*inspector_.height)].label : "None (flat)";
    if (ImGui::BeginCombo("Level surf.", current)) {
      if (ImGui::Selectable("None (flat)", !inspector_.height)) {
        inspector_.height.reset();
        changed = true;
      }
      for (int i = 0; i < kFieldTypes; ++i) {
        const FieldType type = FieldType(i);
        if (!inspector_.shows(type) || !e.has(fieldKind(type))) continue;
        if (ImGui::Selectable(kFieldNames[std::size_t(i)].label, inspector_.height == type)) {
          inspector_.height = type;
          changed = true;
        }
      }
      ImGui::EndCombo();
    }
    ImGui::SetItemTooltip("Lift the domain to the height of one of the shown fields (a level surface)");
    ImGui::PopID();
    if (changed) inspectorChanged();
  }

  void displaySection() {
    ImGui::SeparatorText("Surface");
    af::panels::display(style);
  }

  // Sizes and colours of everything that is not the surface's shading.
  void appearanceSection() {
    ImGui::SeparatorText("Appearance");
    ImGui::PushID("appearance");
    af::panels::markers(style);
    af::panels::opacity("Surface opacity", style.surfaceOpacity);
    af::panels::color("Surface", style.color);
    ImGui::SameLine();
    af::panels::color("Background", config.background);
    if (hasPatch_) {
      const auto width = [](const char* label, float& value) {
        ImGui::SliderFloat(label, &value, af::limits::kMinLineWidth, af::limits::kMaxLineWidth, "%.1f px",
                           ImGuiSliderFlags_AlwaysClamp);
      };
      width("Boundary width", look_.curveWidth);
      width("Template width", look_.templateWidth);
      width("Iso-line width", look_.isoWidth);
      af::panels::opacity("Ribbon opacity", look_.ribbonOpacity);

      ImGui::TextUnformatted("Iso-line colours");
      af::panels::color("h", look_.fieldColors[int(FieldType::H)]);
      ImGui::SameLine();
      af::panels::color("s", look_.fieldColors[int(FieldType::S)]);
      ImGui::SameLine();
      // Blends of sides and of control points share one colour in the interface.
      if (af::panels::color("blends", look_.fieldColors[int(FieldType::SideBlend)]))
        look_.fieldColors[int(FieldType::ControlBlend)] = look_.fieldColors[int(FieldType::SideBlend)];
      ImGui::SameLine();
      af::panels::color("deficiency", look_.fieldColors[int(FieldType::Deficiency)]);

      // One swatch per side of the model, in the order of the sides.
      ImGui::TextUnformatted("Side colours");
      int sides = 0;
      for (const auto& loop : model_.loops) sides += int(loop.size());
      sides = std::min(sides, int(look_.ribbonColors.size()));
      for (int i = 0; i < sides; ++i) {
        if (i % 8 != 0) ImGui::SameLine();
        const std::string label = "##side" + std::to_string(i);
        af::panels::color(label.c_str(), look_.ribbonColors[std::size_t(i)]);
        ImGui::SetItemTooltip("Side %d", i);
      }
      ImGui::TextUnformatted("Net colours (GB net, medial template)");
      static constexpr const char* kClassLabels[] = {"Corner", "Outer", "Interior", "Middle"};
      for (std::size_t i = 0; i < look_.classColors.size(); ++i) {
        if (i % 2 != 0) ImGui::SameLine(0.5f * ImGui::GetContentRegionAvail().x);
        af::panels::color(kClassLabels[i], look_.classColors[i]);
      }
      if (ImGui::Button("Reset colours")) look_.reset();
    }
    ImGui::PopID();
  }

  // The selection, under the tabs.
  void editingSection() {
    ImGui::Separator();
    ImGui::PushID("editing");
    if (const std::optional<patch::Handle> selected = selectedControlPoint()) {
      const patch::Handle& h = *selected;
      if (h.kind == patch::Handle::Center) ImGui::TextUnformatted("Central control point");
      else if (h.kind == patch::Handle::Midpoint) ImGui::TextUnformatted("Central point of the patch");
      else if (model_.loops.size() > 1) ImGui::Text("Loop %d, side %d, row %d, point %d", h.loop, h.side, h.row, h.column);
      else ImGui::Text("Side %d, row %d, point %d", h.side, h.row, h.column);
      af::Vec3 p = patch::position(model_, h);
      if (ImGui::InputScalarN("Position", ImGuiDataType_Double, p.data(), 3, nullptr, nullptr, "%.5g")) {
        controls_->moveHandle(editor.selectedHandle(), p);
        if (const auto moved = controls_->takeChange()) edited(moved->change, moved->constraintsOnly);
      }
    } else if (const auto vertex = editor.selectedObject() == controls_ ? controls_->templateVertex(editor.selectedHandle())
                                                                        : std::nullopt;
               vertex && evaluation_->templateNet && *vertex < evaluation_->templateNet->points.size()) {
      // An interior control point of the template net.
      const patch::Evaluation::TemplateNet& net = *evaluation_->templateNet;
      const std::array<int, 3>& place = net.places[*vertex];
      ImGui::Text("Template: side %d, row %d, point %d", place[0], place[1], place[2]);
      ImGui::TextDisabled(net.placed[*vertex] ? "Placed by hand" : "Computed; drag it to place it");
      af::Vec3 p = net.points[*vertex];
      if (ImGui::InputScalarN("Position", ImGuiDataType_Double, p.data(), 3, nullptr, nullptr, "%.5g")) {
        controls_->moveHandle(editor.selectedHandle(), p);
        if (const auto moved = controls_->takeChange()) edited(moved->change, moved->constraintsOnly);
      }
    } else if (const auto vector = selectedControlVector();
               vector && std::size_t(vector->first) < evaluation_->constraints.size() &&
               vector->second < evaluation_->constraints[std::size_t(vector->first)].vectors.size()) {
      // A control vector of a constrained ribbon: its tip, or its components.
      const patch::Evaluation::ControlVector v =
          evaluation_->constraints[std::size_t(vector->first)].vectors[vector->second];
      ImGui::Text("Control vector: side %d, s = %.3f", vector->first, v.s);
      af::Vec3 p = v.tip;
      if (ImGui::InputScalarN("Tip", ImGuiDataType_Double, p.data(), 3, nullptr, nullptr, "%.5g")) {
        // (Not through the handle: a typed position goes to the nearest
        // point of the tangent plane, however the patch is looked at.)
        constrain([&] {
          patch::moveControlVector(model_, *evaluation_, vector->first, vector->second, p, !freeCorners_);
        });
      } else {
        std::array<double, 2> values{v.alpha, v.beta};
        if (ImGui::InputScalarN("alpha, beta", ImGuiDataType_Double, values.data(), 2, nullptr, nullptr, "%.5g"))
          constrain([&] {
            patch::setControlValues(model_, *evaluation_, vector->first, v.s, values[0], values[1], !freeCorners_);
          });
        ImGui::SetItemTooltip("The scaling and the shearing of the cross-derivative there");
      }
    } else {
      ImGui::TextDisabled(showVectors_ ? "Shift-click a control point or the tip\nof a control vector to edit it."
                                       : "Shift-click a control point to edit it.");
    }
    ImGui::PopID();
  }

  // The parametric domain in a window of its own.
  void domainWindow() {
    const ImGuiViewport* viewport = ImGui::GetMainViewport();
    const float size = std::clamp(0.36f * std::min(viewport->WorkSize.x, viewport->WorkSize.y), 220.0f, 460.0f);
    ImGui::SetNextWindowSize({size, size + 2.5f * ImGui::GetFrameHeight()}, ImGuiCond_FirstUseEver);
    ImGui::SetNextWindowPos({viewport->WorkPos.x + viewport->WorkSize.x - size - 12.0f, viewport->WorkPos.y + 12.0f},
                            ImGuiCond_FirstUseEver);
    if (ImGui::Begin("Domain", &showDomain_)) {
      // What the domain view shows besides the domain itself.
      ImGui::Checkbox("Wireframe", &showDomainMesh_);
      ImGui::SetItemTooltip("The triangles of the domain mesh");
      ImGui::SameLine();
      ImGui::Checkbox("Iso-lines", &showDomainIso_);
      ImGui::SetItemTooltip("The iso-lines chosen under Inspect, in the domain");
      domainHovered_ = viewWidget(domainView_, kDomainBackground, [this](af::Renderer& renderer) {
        domainScene_.draw(renderer, domainView_, domainStyle_);
      });
      if (fitDomain_) {  // after viewWidget(): the view's rectangle is known
        setDomainCamera();
        fitDomain_ = false;
      }
      // Number the sides at the middle of their outline.
      ImDrawList* drawList = ImGui::GetWindowDrawList();
      const bool marked = !sideMark_->bounds().empty();
      for (std::size_t i = 0; i < evaluation_->outline.size(); ++i) {
        const auto& side = evaluation_->outline[i];
        if (side.empty()) continue;
        const af::Vec2& middle = side[side.size() / 2];
        const af::Vec3 pixel = domainView_.project({middle.x(), middle.y(), 0.0});
        const std::string label = std::to_string(i);
        // Light on a dark rim, to be read on the white domain and beside it.
        const ImVec2 at{float(pixel.x()) + 4.0f, float(pixel.y()) + 2.0f};
        for (const ImVec2 offset : {ImVec2{-1, 0}, ImVec2{1, 0}, ImVec2{0, -1}, ImVec2{0, 1}})
          drawList->AddText({at.x + offset.x, at.y + offset.y}, IM_COL32(20, 20, 20, 255), label.c_str());
        drawList->AddText(at,
                          marked && int(i) == inspector_.side ? IM_COL32(255, 130, 190, 255)
                                                              : IM_COL32(240, 240, 240, 255),
                          label.c_str());
      }
    }
    ImGui::End();
  }

  // Look straight down at the flat domain, or from an angle at a level surface.
  void setDomainCamera() {
    af::Camera& camera = domainView_.camera;
    camera.orthographic = !lifted_;
    // Steeper than any field surface rises (its height is half the domain's
    // size), so that the view never looks along it.
    if (lifted_) camera.lookAlong({0.3, 0.4, -0.87}, {0, 0, 1});
    else camera.lookAlong({0, 0, -1}, {0, 1, 0});
    domainView_.fit(domainScene_.bounds());
  }

  // --- Script commands ---------------------------------------------------------------------------

  void requirePatch() const {
    if (!hasPatch_) throw af::Error("no patch is loaded");
  }

  // A side scope from a script: true / false for the selected side only, or a
  // list of "selected", "previous", "next", "all".
  static SideScope parseScope(const af::Json& value) {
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

  // Levels from a script: a number of evenly spaced lines, or a list of values.
  static Levels parseLevelSpec(const af::Json& value) {
    Levels levels;
    if (value.is_array()) {
      for (const af::Json& v : value) levels.list += std::to_string(v.get<double>()) + " ";
    } else {
      levels.count = std::clamp(value.get<int>(), 0, kMaxIsolines);
    }
    return levels;
  }

  // Show the list of a level setting in its text box.
  void syncLevelText() {
    const Levels* all[] = {&inspector_.hLevels, &inspector_.sLevels, &inspector_.blendLevels,
                           &inspector_.deficiencyLevels};
    for (std::size_t i = 0; i < 4; ++i) {
      levelText_[i].fill('\0');
      std::strncpy(levelText_[i].data(), all[i]->list.c_str(), levelText_[i].size() - 1);
    }
  }

  // The applet's own script commands, on top of the framework's.
  void addCommands() {
    af::commands().add("patch.sample", "Load a bundled sample: {name}.", [this](const af::Json& args, const af::Arrays&) {
      load(sample(args.at("name").get<std::string>()));
      requestRedraw();
      return af::Reply{};
    });

    af::commands().add(
        "patch.info",
        "Get {file, type, domain, parameterization, resolution, types, sides, vertices, triangles, handles, hWidths, "
        "depth, templateType, interior, netPoints, interiorPoints, placedPoints (the types with a template), "
        "constrainedSides, deficiency: [min, max] | null, "
        "isolines, seconds, warning}.",
        [this](const af::Json&, const af::Arrays&) {
          requirePatch();
          af::Reply reply;
          af::Json& r = reply.result;
          r["file"] = fileName_;
          r["type"] = kTypeNames[std::size_t(settings_.type)].key;
          r["domain"] = kDomainNames[std::size_t(settings_.domain)].key;
          r["parameterization"] = kParamNames[std::size_t(settings_.parameterization)].key;
          r["resolution"] = settings_.resolution;
          r["types"] = af::Json::array();
          for (patch::PatchType type : offeredTypes()) r["types"].push_back(kTypeNames[std::size_t(type)].key);
          r["sides"] = sideCount(*evaluation_);
          r["vertices"] = evaluation_->surface.points.size();
          r["triangles"] = evaluation_->surface.triangles.size();
          r["handles"] = controls_->patchHandles().size();
          r["hWidths"] = evaluation_->hWidths;
          // A patch with a template: its settings and the size of its control net.
          if (const auto& net = evaluation_->templateNet) {
            r["depth"] = settings_.patchDepth;
            r["templateType"] = kTemplateTypeNames[std::size_t(settings_.templateType)].key;
            r["interior"] = kInteriorNames[std::size_t(settings_.templateInterior)].key;
            r["netPoints"] = net->points.size();
            r["interiorPoints"] = std::count(net->interior.begin(), net->interior.end(), char(1));
            r["placedPoints"] = std::count(net->placed.begin(), net->placed.end(), char(1));
          }
          // Sides whose ribbon is scaled or sheared (see patch.constraints).
          r["constrainedSides"] = std::count_if(evaluation_->constraints.begin(), evaluation_->constraints.end(),
                                                [](const auto& c) { return c.constrained; });
          // [min, max] of the weight deficiency while it is shown, else null.
          r["deficiency"] = deficiencyRange_ ? af::Json{deficiencyRange_->first, deficiencyRange_->second} : af::Json();
          // Iso-line segments drawn at the moment, per kind of field.
          for (int i = 0; i < kFieldTypes; ++i) r["isolines"][kFieldNames[std::size_t(i)].key] = isoSegments_[std::size_t(i)];
          r["seconds"] = evaluation_->seconds;
          r["warning"] = evaluation_->warning;
          return reply;
        });

    af::commands().add(
        "patch.set",
        "Set any of {type, domain, parameterization, resolution, baseRefinedMu, displacement, mergeSmoothCorners, "
        "hWidths: off|automatic|manual, hWidthAngle, hWidthRatio, hWidthValues: [[previous, next], ...]}; for the "
        "types with a template also {depth: 4 ... 10, templateType: auto|bezier|bspline, interior: smoothing|"
        "elevation|gbsGuide|biharmonicGuide, resetInterior: true (forget the interior control points placed by "
        "hand)}; for constrained ribbons {constraintForm: exact|approximate, ng1Tolerance: degrees, "
        "ng1Refinements: 0 ... 6}.",
        [this](const af::Json& args, const af::Arrays&) {
          requirePatch();
          // Read everything first: a bad request must change nothing.
          patch::Settings next = settings_;
          if (args.contains("type")) next = withType(parse<patch::PatchType>(args["type"], kTypeNames, "patch type"));
          if (args.contains("domain")) next.domain = parse<patch::DomainType>(args["domain"], kDomainNames, "domain");
          if (args.contains("parameterization"))
            next.parameterization = parse<patch::ParamType>(args["parameterization"], kParamNames, "parameterization");
          next.resolution = args.value("resolution", next.resolution);
          next.baseRefinedMu = args.value("baseRefinedMu", next.baseRefinedMu);
          next.displacement = args.value("displacement", next.displacement);
          next.mergeSmoothCorners = args.value("mergeSmoothCorners", next.mergeSmoothCorners);
          if (args.contains("hWidths")) next.hWidths = parse<patch::HWidths>(args["hWidths"], kHWidthNames, "h-width mode");
          next.hWidthAngle = std::clamp(args.value("hWidthAngle", next.hWidthAngle), kMinHWidthAngle, kMaxHWidthAngle);
          next.hWidthRatio = std::clamp(args.value("hWidthRatio", next.hWidthRatio), kMinHWidthRatio, kMaxHWidthRatio);
          if (args.contains("hWidthValues")) {
            next.hWidthValues = args["hWidthValues"].get<std::vector<std::array<double, 2>>>();
            for (auto& widths : next.hWidthValues)
              for (double& w : widths) w = std::clamp(w, kMinHWidth, kMaxHWidth);
          }
          next.patchDepth = args.value("depth", next.patchDepth);
          if (next.patchDepth < kMinPatchDepth || next.patchDepth > kMaxScriptedDepth)
            throw af::Error("depth must be 4 ... 10");
          if (args.contains("templateType"))
            next.templateType = parse<patch::Settings::TemplateType>(args["templateType"], kTemplateTypeNames, "template type");
          if (args.contains("interior"))
            next.templateInterior = parse<patch::Settings::TemplateInterior>(args["interior"], kInteriorNames, "interior");
          if (args.contains("constraintForm"))
            next.constraintForm =
                parse<patch::Settings::ConstraintForm>(args["constraintForm"], kFormNames, "form of constrained ribbons");
          next.ng1Tolerance = args.value("ng1Tolerance", next.ng1Tolerance);
          next.ng1Refinements = args.value("ng1Refinements", next.ng1Refinements);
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
        "Switch what is drawn: any of {ribbonNets, ribbonSurfaces, ribbonLength, boundaryCurves, template3d, template2d, "
        "templateDepth, templateOverlay: none|mat|previousDepth|base, domainWindow, domainWireframe, domainIsolines, "
        "surfaceIsolines, "
        "controlVectors, freeCorners, tangentPlanes, constrainedNets (the control vectors of constrained ribbons; "
        "those at the corners as handles; the planes the vectors are confined to; the control nets of the "
        "constrained ribbons), messages (the Messages window), tab: patch|ribbons|inspect|view (of the sidebar)}.",
        [this](const af::Json& args, const af::Arrays&) {
          requirePatch();
          const int depth = args.value("templateDepth", templateDepth_);
          const double length = args.value("ribbonLength", ribbonLength_);
          if (depth < kMinShownDepth || depth > kMaxShownDepth) throw af::Error("templateDepth must be 2 ... 8");
          const auto overlay = args.contains("templateOverlay")
                                   ? parse<patch::Settings::TemplateOverlay>(args["templateOverlay"], kOverlayNames,
                                                                             "template overlay")
                                   : templateOverlay_;
          if (!(length > 0 && length <= 1)) throw af::Error("ribbonLength must be in (0, 1]");
          const bool vectors = args.value("controlVectors", showVectors_);
          const bool corners = args.value("freeCorners", freeCorners_);
          const bool planes = args.value("tangentPlanes", showPlanes_);
          const bool constrainedNets = args.value("constrainedNets", showConstrainedNets_);
          const bool messages = args.value("messages", showMessages_);
          const std::optional<Tab> tabWanted =
              args.contains("tab") ? std::optional<Tab>(parse<Tab>(args["tab"], kTabNames, "tab")) : std::nullopt;
          const bool nets = args.value("ribbonNets", showRibbonNets_);
          const bool surfaces = args.value("ribbonSurfaces", showRibbonSurfaces_);
          const bool curves = args.value("boundaryCurves", showCurves_);
          const bool template3d = args.value("template3d", showSurfaceTemplate_);
          const bool template2d = args.value("template2d", showDomainTemplate_);
          const bool domain = args.value("domainWindow", showDomain_);
          const bool domainMesh = args.value("domainWireframe", showDomainMesh_);
          const bool domainIso = args.value("domainIsolines", showDomainIso_);
          const bool surfaceIso = args.value("surfaceIsolines", showSurfaceIso_);

          // Everything has been read: nothing below fails but the evaluation
          // that a template asked for may need, and then all of it is undone.
          const auto all = [this] {
            return std::tie(showRibbonNets_, showRibbonSurfaces_, ribbonLength_, showCurves_, showSurfaceTemplate_,
                            showDomainTemplate_, templateDepth_, templateOverlay_, showDomain_, showDomainMesh_,
                            showDomainIso_, showSurfaceIso_, showVectors_, freeCorners_, showPlanes_,
                            showConstrainedNets_, showMessages_);
          };
          const auto before = std::make_tuple(showRibbonNets_, showRibbonSurfaces_, ribbonLength_, showCurves_,
                                              showSurfaceTemplate_, showDomainTemplate_, templateDepth_,
                                              templateOverlay_, showDomain_, showDomainMesh_, showDomainIso_,
                                              showSurfaceIso_, showVectors_, freeCorners_, showPlanes_,
                                              showConstrainedNets_, showMessages_);
          const auto selectedVector = selectedControlVector();
          all() = std::make_tuple(nets, surfaces, length, curves, template3d, template2d, depth, overlay, domain,
                                  domainMesh, domainIso, surfaceIso, vectors, corners, planes, constrainedNets, messages);

          setTemplateSettings(settings_);
          const bool netsChanged = nets != std::get<0>(before);
          if (netsChanged || settings_ != shown_) {
            if (!modelChanged(patch::Change::Everything)) {
              all() = before;
              setTemplateSettings(settings_);
              controls_->innerRows = showRibbonNets_;
              controls_->refresh(settings_.type);
              throw af::Error(error_);
            }
          } else {
            showRibbons();
          }
          if (tabWanted) wantedTab_ = tabWanted;
          showControlVectors(selectedVector);
          requestRedraw();
          return af::Reply{};
        });

    af::commands().add(
        "patch.inspect",
        "Choose the iso-lines: {side, h, s, sideBlend: true | [selected, previous, next, all], controlBlend, "
        "deficiency: bool, levels: {h, s, blend, deficiency: count | [values]}, height: none|h|s|sideBlend|"
        "controlBlend|deficiency}.",
        [this](const af::Json& args, const af::Arrays&) {
          requirePatch();
          Inspector next = inspector_;  // all or nothing
          next.side = args.value("side", next.side);
          if (next.side < 0 || next.side >= sideCount(*evaluation_)) throw af::Error("the patch has no such side");
          if (args.contains("h")) next.h = parseScope(args["h"]);
          if (args.contains("s")) next.s = parseScope(args["s"]);
          if (args.contains("sideBlend")) next.sideBlend = parseScope(args["sideBlend"]);
          next.controlBlend = args.value("controlBlend", next.controlBlend);
          next.deficiency = args.value("deficiency", next.deficiency);
          if (args.contains("levels")) {
            for (const auto& [key, value] : args["levels"].items()) {
              if (key == "h") next.hLevels = parseLevelSpec(value);
              else if (key == "s") next.sLevels = parseLevelSpec(value);
              else if (key == "blend") next.blendLevels = parseLevelSpec(value);
              else if (key == "deficiency") next.deficiencyLevels = parseLevelSpec(value);
              else throw af::Error("unknown level setting '" + key + "' (h, s, blend, deficiency)");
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
        "Get the control net of a patch with a template: arrays points (N x 3), edges (M x 2), classes (0 corner, "
        "1 outer, 2 interior, 3 middle), interior and placed (0 / 1 per point), places (N x 3: side, row, column); "
        "result {firstHandle, vertices}: the interior point vertices[k] is handle firstHandle + k of object "
        "\"control points\" (object.moveHandle places it).",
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
        "Move a handle of object \"control points\": {handle: index, position: [x, y, z]} - a control point, an "
        "interior control point of the template net (patch.net) or the tip of a control vector "
        "(patch.constraints). As object.moveHandle, but the patch is evaluated in full at once, and if the handle "
        "cannot be moved there or the patch cannot be evaluated, nothing has changed and the command fails.",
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
            showEvaluation();  // the handles of the patch on screen, where they were
            throw af::Error(why);
          }
          refineAfterDrag_ = false;
          requestRedraw();
          return af::Reply{};
        });

    af::commands().add(
        "patch.messages",
        "Get the list of the Messages window: {messages: [{time (seconds since start), text, count (times in a row)}], "
        "notes (those on the patch as it is now, as in patch.info's warning)}; {clear: true} empties the list.",
        [this](const af::Json& args, const af::Arrays&) {
          if (args.value("clear", false)) messages_.clear();
          af::Reply reply;
          reply.result["messages"] = af::Json::array();
          for (const Message& message : messages_)
            reply.result["messages"].push_back({{"time", message.time}, {"text", message.text}, {"count", message.count}});
          reply.result["notes"] = hasPatch_ && evaluation_ ? evaluation_->warning : std::string();
          requestRedraw();
          return reply;
        });

    af::commands().add(
        "patch.constraints",
        "Get the constrained ribbons: {form, sides: [{loop, side, ribbon, unavailable (why the side cannot be "
        "constrained, or \"\"), given, constrained, alpha: [min, max], beta: [min, max], degree, knots, "
        "alphaCoefficients, betaCoefficients, periodic (the scalar functions), crossDegree, built, exact, maxAngle, "
        "meanAngle, refinements, withinTolerance, ribbonDegree, ribbonColumns, vectors: [{s, base, tip, alpha, beta, "
        "corner}]}], firstHandle, handles: [[side, vector], ...]}: handles[k] is handle firstHandle + k of object "
        "\"control points\" (shown with patch.show {controlVectors: true}; object.moveHandle moves its tip).",
        [this](const af::Json&, const af::Arrays&) {
          requirePatch();
          af::Reply reply;
          reply.result = constraintsJson();
          return reply;
        });

    af::commands().add(
        "patch.constrain",
        "Edit the constrained ribbons with one of: {vector: [side, index], tip: [x, y, z]} (move a control vector; "
        "it stays in the tangent plane), {side, s, alpha, beta} (the values of the scalars at s), {constant: [alpha, "
        "beta]} (on all sides), {place: alphaBeta|alpha} (initial placement), {elevate: side}, {refine: side} (more "
        "freedom, the same functions), {reset: true}. freeCorners: also move the ends of the sides (default: as "
        "shown). Returns what patch.constraints returns, and for place also placement: [{placed, samples, extended, "
        "fitError, meanAlpha, minAlpha, maxAlpha, note}].",
        [this](const af::Json& args, const af::Arrays&) {
          requirePatch();
          if (evaluation_->constraints.empty()) throw af::Error("this patch type has no constrained ribbons");
          const char* const actions[] = {"vector", "side", "constant", "place", "elevate", "refine", "reset"};
          const auto given = std::count_if(std::begin(actions), std::end(actions),
                                           [&](const char* action) { return args.contains(action); });
          if (given != 1)
            throw af::Error("give one of vector (with tip), side (with s, alpha, beta), constant, place, elevate, "
                            "refine or reset");
          // Read everything first: a bad request must change nothing.
          const bool pin = !args.value("freeCorners", freeCorners_);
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
                                       std::size_t(vector[1]), {tip[0], tip[1], tip[2]}, pin);
            });
          } else if (args.contains("side")) {
            const int side = sideOf("side");
            const double at = args.at("s").get<double>(), alpha = args.at("alpha").get<double>(),
                         beta = args.at("beta").get<double>();
            ok = constrain([&] { patch::setControlValues(model_, *evaluation_, side, at, alpha, beta, pin); });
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
            const auto report = placeRibbons(alphaOnly);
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
        "Pick & Examine. Set any of {on: bool, snap: bool} and pick a point with one of {vertex: index}, "
        "{triangle: index, weights: [a, b, c]}, {domain: [u, v]}, or {clear: true}; returns {on, snap, picked} and "
        "for a picked point {vertex | null, triangle, weights, domain, position, sides: [{s, h, blend, "
        "blendNormalized, plain, plainNormalized}], blendTotal, plainTotal, deficiency, controlBlend}. plain is the "
        "side's blend sum without the weights mu, blend the one with them; null where the patch type has none.",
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
        "Get a field: {field: h|s|sideBlend|controlBlend|deficiency, side?}; returns array values (one per vertex of "
        "mesh \"patch\"). side defaults to the selected side; controlBlend is that of the selected control point.",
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
            if (!selected || selected->kind != patch::Handle::Control) throw af::Error("no control point is selected");
            id = {id.kind, selected->loop, selected->side, selected->row, selected->column};
          }
          af::Reply reply;
          reply.arrays.add<double>("values", e.field(id));
          return reply;
        });
  }
};

AF_MAIN(Multisided)
