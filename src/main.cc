// applet-multisided — view, edit and inspect one ribbon-based multi-sided
// surface patch.
//
// The patch itself (file formats, control-point editing, evaluation through
// the transfinite and libcdgbs libraries) lives in patchcore/; rendering,
// picking and the standard display modes come from applet-framework.  This
// file is the glue: it keeps a patch::PatchModel, re-evaluates it when the
// user changes something, and shows the result twice — the surface in the
// main view and its parametric domain in a second view — with an optional
// scalar field (local parameters, blend functions) drawn on both.
#include <af/af.hh>

#include <patch/evaluator.hh>

#include "controls.hh"

#include <algorithm>
#include <array>
#include <cmath>
#include <optional>
#include <string>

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
};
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

// What the inspector shows: nothing, or one of the patch's scalar fields.
enum class Inspect { None, S, H, SideBlend, ControlBlend, Deficiency };
constexpr std::array kInspectNames{
    Name{"None", "none"},
    Name{"Side parameter s", "s"},
    Name{"Distance parameter h", "h"},
    Name{"Blend of a side", "sideBlend"},
    Name{"Blend of the selected control point", "controlBlend"},
    Name{"Deficiency (1 - sum of blends)", "deficiency"},
};
constexpr patch::FieldId::Kind fieldKind(Inspect inspect) {
  return patch::FieldId::Kind(int(inspect) - 1);  // the enums run in parallel after None
}

template <class E, std::size_t N>
E parse(const af::Json& value, const std::array<Name, N>& names, const char* what) {
  const std::string key = value.get<std::string>();
  for (std::size_t i = 0; i < N; ++i)
    if (key == names[i].key) return E(i);
  throw af::Error(std::string("unknown ") + what + " '" + key + "'");
}

// --- Constants ----------------------------------------------------------------------

constexpr const char* kPatchFiles = ".lop,.gbp,.mgbs,.gbs,.cgb,.mlp";
constexpr const char* kOtherFiles = ".obj,.ply,.stl,.off,.bzr";
constexpr const char* kSamples[] = {
    "cagd86.gbp",   "cagd86.lop", "pocket6sided.lop", "Pocket6.gbp",      "patch-1.mgbs",
    "DoubleVB.gbs", "Pocket.cgb", "pd-pocket.mgbs",   "VShape_hole.mgbs", "threeloops.mlp",
};

// While a boundary control point is dragged, the whole patch is rebuilt on
// every mouse move: do that at a mesh density that keeps the drag fluid.
constexpr int kDragResolution = 12;

// Points per boundary curve as drawn.
constexpr int kCurveSamples = 96;

const af::Vec3 kDomainBackground{0.13, 0.14, 0.17};
const af::Vec3 kSideColor{1.0, 0.45, 0.7};      // the side being inspected

constexpr const char* kHelp =
    "Views: drag rotates, right-drag pans, the wheel zooms - in the main view "
    "and in the Domain window alike.\n\n"
    "Editing: Shift-click a control point, then Shift-drag one of the arrows "
    "to move it along an axis, or Ctrl-drag (Cmd-drag on macOS) to move it in "
    "the screen plane. Shift-click empty space to deselect. On touch screens "
    "turn on \"Tap selects\".\n\n"
    "Colours: every side has its own colour for its control points, control "
    "net and boundary curve. In a Generalized Bezier net and in the medial "
    "template, where the sides share points, the colour tells the role: "
    "corner blocks red, the outer two rows green, the interior yellow, the "
    "middle row blue. Sizes and colours can be changed under Appearance.\n\n"
    "Files: curve loops (.lop), Generalized Bezier nets (.gbp), ribbon files "
    "(.mgbs .gbs .cgb .mlp); meshes (.obj .ply .stl .off) and Bezier surfaces "
    "(.bzr) are shown as in a plain viewer. Drop a file onto the page or use "
    "File > Open.";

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

  af::Style fieldStyle_;  // `style` with the inspected field in place of its shading
  std::shared_ptr<af::MeshObject> surface_;
  Look look_;  // colours and sizes of the control structure
  std::shared_ptr<ControlsObject> controls_;
  std::shared_ptr<GroupedLinesObject> curves_;  // the boundary curve of every side
  std::shared_ptr<GroupedLinesObject> surfaceTemplate_;

  // The parametric domain, in its own scene and view.
  bool showDomain_ = true;
  bool fitDomain_ = true;
  af::Scene domainScene_;
  af::View domainView_;
  af::Style domainStyle_;
  std::shared_ptr<af::MeshObject> domainMesh_;
  std::shared_ptr<GroupedLinesObject> outline_, domainTemplate_;
  std::shared_ptr<af::LinesObject> sideMark_;

  // The inspector.
  Inspect inspect_ = Inspect::None;
  int side_ = 0;                // of the evaluated patch's loop 0
  int isolines_ = 12;
  bool levelSurface_ = false;   // lift the domain by the field's value
  bool fieldOnSurface_ = true;  // colour the 3D surface by the field as well
  bool fieldShown_ = false;     // the scenes carry the inspected field
  std::string inspectNote_;     // why no field is shown, if so
  af::Range fieldRange_;
  // The control point whose blend is shown, to notice when the selection changes.
  std::pair<const af::Object*, std::size_t> lastSelection_{nullptr, 0};

  bool showHelp_ = false;

  bool isTransfinite() const {
    return settings_.type == patch::PatchType::SideBased || settings_.type == patch::PatchType::GeneralizedCoons ||
           settings_.type == patch::PatchType::Midpoint;
  }
  bool isCurvedDomain() const { return settings_.type == patch::PatchType::CurvedDomainGBS; }
  bool inspecting() const { return hasPatch_ && inspect_ != Inspect::None; }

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
      status(e.what());
    }
  }

  // The bundled sample of that name.  Throws af::Error if there is none.
  static af::File sample(const std::string& name) {
    auto file = af::platform::readData(AF_DATA_DIR, name);
    if (!file) throw af::Error("no such sample: " + name);
    return std::move(*file);
  }

  // Show something that is not a patch, with the standard display options only.
  void showObject(std::shared_ptr<af::Object> object, const std::string& name) {
    hasPatch_ = false;
    fileName_ = name;
    evaluation_.reset();
    scene.clear();
    domainScene_.clear();
    editor.clear();
    scene.objects.push_back(std::move(object));
    fitView();
    status("Loaded " + name);
  }

  void showPatch(patch::PatchModel model, const std::string& name) {
    // Evaluate before replacing anything, so that a file that cannot be
    // evaluated leaves the current patch in place.
    const patch::Settings settings = patch::defaults(model);
    auto evaluation = evaluator_.evaluate(model, settings);

    model_ = std::move(model);
    settings_ = shown_ = settings;
    evaluation_ = std::move(evaluation);
    fileName_ = name;
    hasPatch_ = true;
    side_ = 0;
    refineAfterDrag_ = false;
    generatedRibbons_ = false;
    editor.clear();

    scene.clear();
    surface_ = scene.add<af::MeshObject>("patch");
    curves_ = scene.add<GroupedLinesObject>("boundary curves", look_);
    surfaceTemplate_ = scene.add<GroupedLinesObject>("medial template", look_);
    surfaceTemplate_->grouping = patch::Grouping::Class;
    controls_ = scene.add<ControlsObject>(model_, look_);

    domainScene_.clear();
    domainMesh_ = domainScene_.add<af::MeshObject>("domain");
    outline_ = domainScene_.add<GroupedLinesObject>("outline", look_);
    sideMark_ = domainScene_.add<af::LinesObject>("side");
    sideMark_->color = kSideColor;
    sideMark_->width = 6.0f;
    domainTemplate_ = domainScene_.add<GroupedLinesObject>("medial template", look_);
    domainTemplate_->grouping = patch::Grouping::Class;

    controls_->refresh(settings_.type);
    showEvaluation();
    fitView();
    fitDomain_ = true;
    status("Loaded " + name);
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
      status(error_);
      settings_ = shown_;
      return false;
    }
    shown_ = settings_;
    showEvaluation();
    return true;
  }

  // The model was changed other than by dragging a handle.
  bool modelChanged(patch::Change change) {
    const bool ok = evaluate(change);
    controls_->refresh(settings_.type);
    editor.clear();  // the handles may be different ones now
    return ok;
  }

  // The model was edited (a handle, a ribbon length).  While the mouse is
  // down the patch follows as cheaply as possible: an interior change is
  // quick to evaluate, a boundary change rebuilds everything and is therefore
  // shown coarsely.  The final state is always evaluated in full, because a
  // quick interior update of a curved-domain patch keeps the previous domain.
  void edited(patch::Change change) {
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
    if (next.type == patch::PatchType::CurvedDomainGBS && settings_.type != next.type) {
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
          status(error_);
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

  // `settings_` with another patch type and the library's default domain and
  // parameterization for it.
  patch::Settings withType(patch::PatchType type) const {
    patch::Settings next = settings_;
    next.type = type;
    if (type != patch::PatchType::CurvedDomainGBS) {
      next.domain = patch::domains(type).front();
      next.parameterization = patch::parameterizations(type).front();
    }
    return next;
  }

  // Bring the scenes up to date with evaluation_.
  void showEvaluation() {
    const patch::Evaluation& e = *evaluation_;
    // Moving the vertices of an unchanged triangulation is much cheaper than
    // replacing the mesh, and is what happens on every step of a drag.
    if (e.surface.triangles == surface_->mesh().triangles) surface_->setPoints(e.surface.points);
    else surface_->setMesh(e.surface);
    side_ = std::clamp(side_, 0, std::max(e.sides() - 1, 0));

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
      outline_->markers.addPolyline(bySide ? int(i) : -1, lift(e.outline[i]));

    // The medial template in its class colours.
    surfaceTemplate_->markers.clear();
    domainTemplate_->markers.clear();
    if (const auto& t = e.medialTemplate) {
      const std::vector<af::Vec3> flat = lift(t->domainSegments);
      for (std::size_t i = 0; i < t->segmentClasses.size(); ++i) {
        const int group = int(t->segmentClasses[i]);
        surfaceTemplate_->markers.addSegment(group, t->surfaceSegments[2 * i], t->surfaceSegments[2 * i + 1]);
        domainTemplate_->markers.addSegment(group, flat[2 * i], flat[2 * i + 1]);
      }
      const std::vector<af::Vec3> flatVertices = lift(t->domainVertices);
      for (std::size_t i = 0; i < t->vertexClasses.size(); ++i) {
        surfaceTemplate_->markers.addPoint(int(t->vertexClasses[i]), t->surfaceVertices[i]);
        domainTemplate_->markers.addPoint(int(t->vertexClasses[i]), flatVertices[i]);
      }
    }
    showField();
  }

  // Domain points as 3D points in the plane z = 0.
  static std::vector<af::Vec3> lift(const std::vector<af::Vec2>& points) {
    std::vector<af::Vec3> out;
    out.reserve(points.size());
    for (const af::Vec2& p : points) out.emplace_back(p.x(), p.y(), 0.0);
    return out;
  }

  // The field the inspector asks for, or nothing with a note saying why.
  std::vector<double> inspectedField() {
    inspectNote_.clear();
    if (!inspecting()) return {};
    const patch::Evaluation& e = *evaluation_;
    patch::FieldId id{fieldKind(inspect_), 0, side_, 0, 0};
    if (!e.has(id.kind)) {
      inspectNote_ = "This patch type has no such field.";
      return {};
    }
    if (inspect_ == Inspect::ControlBlend) {
      // The control point is the one selected for editing.
      const bool selected = editor.selectedObject() == controls_;
      const patch::Handle* handle = selected ? &controls_->patchHandles()[editor.selectedHandle()] : nullptr;
      if (!handle || handle->kind != patch::Handle::Control) {
        inspectNote_ = "Shift-click a control point to see its blend function.";
        return {};
      }
      id = {id.kind, handle->loop, handle->side, handle->row, handle->column};
    }
    try {
      return e.field(id);
    } catch (const af::Error& error) {
      inspectNote_ = error.what();
      return {};
    }
  }

  // Put the inspected field onto the surface and the domain, and rebuild the
  // domain mesh (flat, or lifted by the field).
  void showField() {
    if (!evaluation_) return;
    const patch::Evaluation& e = *evaluation_;
    const std::vector<double> values = inspectedField();

    fieldRange_ = {};
    if (!values.empty()) {
      const auto [lo, hi] = std::minmax_element(values.begin(), values.end());
      fieldRange_ = {*lo, *hi};
    }

    // The domain mesh: same triangles as the surface.  As a "level surface"
    // the field's value becomes the height, scaled to half the domain's size.
    af::TriMesh domain;
    domain.triangles = e.surface.triangles;
    domain.points = lift(e.domain);
    if (levelSurface_ && !values.empty()) {
      const double span = fieldRange_.max - fieldRange_.min;
      const double height = 0.5 * domain.bounds().diagonal() / (span > 0 ? span : 1.0);
      for (std::size_t i = 0; i < values.size(); ++i) domain.points[i].z() = height * (values[i] - fieldRange_.min);
    }
    if (domain.triangles == domainMesh_->mesh().triangles) domainMesh_->setPoints(std::move(domain.points));
    else domainMesh_->setMesh(std::move(domain));

    fieldShown_ = !values.empty();
    if (!values.empty()) {
      surface_->setField("inspect", values);
      domainMesh_->setField("inspect", values);
    }

    // Mark the side that the field belongs to.
    sideMark_->clear();
    const bool perSide = inspect_ == Inspect::S || inspect_ == Inspect::H || inspect_ == Inspect::SideBlend;
    if (inspecting() && perSide && side_ < int(e.outline.size()))
      sideMark_->addPolyline(lift(e.outline[std::size_t(side_)]));

    // The field through a colour map with iso-lines; without a field, the
    // domain shows its tessellation.
    domainStyle_ = af::Style{};
    domainStyle_.solidMarkers = style.solidMarkers;
    domainStyle_.curveScale = style.curveScale;
    domainStyle_.color = {0.55, 0.6, 0.7};
    domainStyle_.wireframe = values.empty();
    if (!values.empty()) fieldStyle(domainStyle_);
    requestRedraw();
  }

  void fieldStyle(af::Style& s) const {
    s.shading = af::Shading::Field;
    s.field = "inspect";
    s.colormap = af::Colormap::Viridis;
    s.rangeMode = af::RangeMode::Manual;
    s.range = fieldRange_;
    s.isolines = isolines_;
  }

  // --- Hooks -----------------------------------------------------------------------------------

  void setup() override {
    domainView_.camera.orthographic = true;
    domainView_.camera.lookAlong({0, 0, -1}, {0, 1, 0});
    addCommands();
    if (af::platform::startupFiles().empty()) open(sample(kSamples[0]));
  }

  // Throws if the file cannot be shown; the framework reports the message.
  void onFile(af::File file) override { load(file); }

  void onEdit(af::Object& object, std::size_t) override {
    if (&object != controls_.get()) return;
    if (const auto change = controls_->takeChange()) edited(*change);
  }

  // The surface shows the inspected field, or what the display options say.
  const af::Style& sceneStyle() const override {
    return inspecting() && fieldOnSurface_ && fieldShown_ ? fieldStyle_ : style;
  }

  void gui() override {
    update();
    menuBar();
    if (showHelp_) {
      ImGui::SetNextWindowSize({480, 0}, ImGuiCond_FirstUseEver);
      if (ImGui::Begin("Help", &showHelp_)) ImGui::TextWrapped("%s", kHelp);
      ImGui::End();
    }
    if (beginSidebar("Patch")) {
      if (hasPatch_) {
        patchSection();
        inspectSection();
      }
      displaySection();
      if (hasPatch_) editingSection();
      appearanceSection();
      endSidebar();
    }
    if (hasPatch_ && showDomain_) domainWindow();
  }

  // Once per frame, before the interface is built.
  void update() {
    if (!hasPatch_) return;
    // A drag has ended: replace the quick approximation by the real thing.
    if (refineAfterDrag_ && !ImGui::IsMouseDown(ImGuiMouseButton_Left)) {
      refineAfterDrag_ = false;
      evaluate(patch::Change::Everything);
    }
    // The blend of the selected control point follows the selection.
    if (inspect_ == Inspect::ControlBlend) {
      const auto selection = std::pair<const af::Object*, std::size_t>(editor.selectedObject().get(), editor.selectedHandle());
      if (selection != lastSelection_) showField();
      lastSelection_ = selection;
    }
    fieldStyle_ = style;
    fieldStyle(fieldStyle_);

    // The look can change at any time (Appearance): apply it to the objects.
    curves_->visible = look_.boundaryCurves;
    curves_->width = look_.curveWidth;
    outline_->width = 2.5f;
    for (const auto& t : {surfaceTemplate_, domainTemplate_}) {
      t->width = look_.templateWidth;
      t->pointSize = 0.75f * style.pointSize;
    }
    // The domain view draws its lines the same way as the main view.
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
          if (ImGui::MenuItem(sample)) open(this->sample(sample));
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
      ImGui::EndMenu();
    }
    if (ImGui::MenuItem("Help")) showHelp_ = !showHelp_;
    ImGui::EndMainMenuBar();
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

  void patchSection() {
    ImGui::TextUnformatted(fileName_.c_str());
    const patch::Evaluation& e = *evaluation_;
    ImGui::TextDisabled("%d sides, %zu triangles, %.0f ms", e.sides(), e.surface.triangles.size(), 1e3 * e.seconds);
    if (!e.warning.empty()) ImGui::TextWrapped("%s", e.warning.c_str());

    // Every type the model can be shown as; a curve loop can also become a
    // curved-domain patch, with ribbons generated from its curves.
    std::vector<patch::PatchType> types = patch::availableTypes(model_);
    const bool curveLoop = model_.loops.size() == 1 && !model_.net;
    if (curveLoop && std::find(types.begin(), types.end(), patch::PatchType::CurvedDomainGBS) == types.end())
      types.push_back(patch::PatchType::CurvedDomainGBS);
    patch::PatchType type = settings_.type;
    if (combo("Type", type, types, kTypeNames)) {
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
    if (ImGui::SliderInt("Resolution", &settings_.resolution, 4, 80)) evaluate(patch::Change::Everything);

    if (isCurvedDomain()) {
      bool changed = ImGui::Checkbox("Limit h near long sides", &settings_.useHWidths);
      ImGui::SetItemTooltip("Restrict a side's distance parameter to a window of long or strongly turning neighbours");
      changed |= ImGui::Checkbox("Base-refined corner weights", &settings_.baseRefinedMu);
      changed |= ImGui::Checkbox("Displacement patch", &settings_.displacement);
      changed |= ImGui::Checkbox("Merge smooth corners", &settings_.mergeSmoothCorners);
      // Depth 1 on the slider means "no template": the smallest template has depth 2.
      int depth = std::max(settings_.templateDepth, 1);
      if (ImGui::SliderInt("Medial template", &depth, 1, 8, depth < 2 ? "off" : "depth %d")) {
        settings_.templateDepth = depth < 2 ? 0 : depth;
        changed = true;
      }
      if (changed) evaluate(patch::Change::Everything);
    }

    if (isTransfinite()) {
      if (ImGui::TreeNode("Ribbons")) {
        ImGui::TextDisabled("Length of each side's cross-tangent");
        std::vector<patch::Side>& sides = model_.loops[0];
        for (std::size_t i = 0; i < sides.size(); ++i) {
          const std::string label = "Side " + std::to_string(i);
          static constexpr double kMin = 0.0, kMax = 3.0;
          if (ImGui::SliderScalar(label.c_str(), ImGuiDataType_Double, &sides[i].multiplier, &kMin, &kMax, "%.2f"))
            edited(patch::Change::Interior);
        }
        ImGui::TreePop();
      }
      if (settings_.type == patch::PatchType::Midpoint) {
        // The central point is automatic until the user takes it over; it
        // then becomes a control point that can be dragged.
        bool custom = model_.midpoint.has_value();
        if (ImGui::Checkbox("Edit the central point", &custom)) {
          model_.midpoint = custom ? evaluation_->midpoint : std::nullopt;
          modelChanged(patch::Change::Everything);
        }
      }
    }
  }

  void inspectSection() {
    ImGui::SeparatorText("Inspect");
    ImGui::PushID("inspect");  // "Field" and "Iso-lines" also label widgets of the display panel
    bool changed = false;
    if (ImGui::BeginCombo("Field", kInspectNames[std::size_t(inspect_)].label)) {
      for (std::size_t i = 0; i < kInspectNames.size(); ++i) {
        const bool available = i == 0 || evaluation_->has(fieldKind(Inspect(i)));
        if (ImGui::Selectable(kInspectNames[i].label, inspect_ == Inspect(i),
                              available ? 0 : ImGuiSelectableFlags_Disabled)) {
          inspect_ = Inspect(i);
          changed = true;
        }
      }
      ImGui::EndCombo();
    }
    if (inspect_ != Inspect::None) {
      const bool perSide = inspect_ == Inspect::S || inspect_ == Inspect::H || inspect_ == Inspect::SideBlend;
      if (perSide) changed |= ImGui::SliderInt("Side", &side_, 0, std::max(evaluation_->sides() - 1, 0));
      changed |= ImGui::SliderInt("Iso-lines", &isolines_, 0, 40);
      if (ImGui::Checkbox("Level surface", &levelSurface_)) changed = fitDomain_ = true;
      ImGui::SetItemTooltip("Show the field as a height over the domain");
      ImGui::SameLine();
      ImGui::Checkbox("On the surface", &fieldOnSurface_);
      if (!inspectNote_.empty()) ImGui::TextWrapped("%s", inspectNote_.c_str());
      else ImGui::TextDisabled("range %.4g ... %.4g", fieldRange_.min, fieldRange_.max);
    }
    ImGui::Checkbox("Domain window", &showDomain_);
    ImGui::PopID();
    if (changed) {
      // The view of the domain is kept, unless it goes flat or becomes a height field.
      const bool wasLifted = levelSurface_ && fieldShown_;
      showField();
      if (wasLifted != (levelSurface_ && fieldShown_)) fitDomain_ = true;
    }
  }

  void displaySection() {
    ImGui::SeparatorText("Display");
    if (inspecting() && fieldOnSurface_) ImGui::TextDisabled("(the surface shows the inspected field)");
    af::panels::display(style);
  }

  // Sizes and colours of everything that is not the surface's shading.
  void appearanceSection() {
    if (!ImGui::CollapsingHeader("Appearance")) return;
    ImGui::PushID("appearance");
    af::panels::markers(style);
    af::panels::opacity("Surface opacity", style.surfaceOpacity);
    af::panels::color("Surface", style.color);
    ImGui::SameLine();
    af::panels::color("Background", config.background);
    if (hasPatch_) {
      ImGui::Checkbox("Boundary curves", &look_.boundaryCurves);
      ImGui::SliderFloat("Boundary width", &look_.curveWidth, af::limits::kMinLineWidth, af::limits::kMaxLineWidth,
                         "%.1f px", ImGuiSliderFlags_AlwaysClamp);
      ImGui::SliderFloat("Template width", &look_.templateWidth, af::limits::kMinLineWidth,
                         af::limits::kMaxLineWidth, "%.1f px", ImGuiSliderFlags_AlwaysClamp);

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

  void editingSection() {
    ImGui::SeparatorText("Editing");
    ImGui::Checkbox("Tap selects", &editor.clickSelects);
    ImGui::SetItemTooltip("Select and drag with a plain click or tap, without holding Shift");
    if (editor.selectedObject() == controls_) {
      const std::size_t index = editor.selectedHandle();
      const patch::Handle& h = controls_->patchHandles()[index];
      if (h.kind == patch::Handle::Center) ImGui::TextUnformatted("Central control point");
      else if (h.kind == patch::Handle::Midpoint) ImGui::TextUnformatted("Central point of the patch");
      else if (model_.loops.size() > 1) ImGui::Text("Loop %d, side %d, row %d, point %d", h.loop, h.side, h.row, h.column);
      else ImGui::Text("Side %d, row %d, point %d", h.side, h.row, h.column);
      af::Vec3 p = patch::position(model_, h);
      if (ImGui::InputScalarN("Position", ImGuiDataType_Double, p.data(), 3, nullptr, nullptr, "%.5g")) {
        controls_->moveHandle(index, p);
        if (const auto change = controls_->takeChange()) edited(*change);
      }
    } else {
      ImGui::TextDisabled("Shift-click a control point.");
    }
  }

  // The parametric domain in a window of its own.
  void domainWindow() {
    const ImGuiViewport* viewport = ImGui::GetMainViewport();
    const float size = std::clamp(0.36f * std::min(viewport->WorkSize.x, viewport->WorkSize.y), 220.0f, 460.0f);
    ImGui::SetNextWindowSize({size, size + ImGui::GetFrameHeight()}, ImGuiCond_FirstUseEver);
    ImGui::SetNextWindowPos({viewport->WorkPos.x + viewport->WorkSize.x - size - 12.0f, viewport->WorkPos.y + 12.0f},
                            ImGuiCond_FirstUseEver);
    if (ImGui::Begin("Domain", &showDomain_)) {
      viewWidget(domainView_, kDomainBackground,
                 [this](af::Renderer& renderer) { domainScene_.draw(renderer, domainView_, domainStyle_); });
      if (fitDomain_) {  // after viewWidget(): the view's rectangle is known
        setDomainCamera();
        fitDomain_ = false;
      }
      // Number the sides of the outer loop at the middle of their outline.
      ImDrawList* drawList = ImGui::GetWindowDrawList();
      for (int i = 0; i < evaluation_->sides(); ++i) {
        const auto& side = evaluation_->outline[std::size_t(i)];
        if (side.empty()) continue;
        const af::Vec2& middle = side[side.size() / 2];
        const af::Vec3 pixel = domainView_.project({middle.x(), middle.y(), 0.0});
        const std::string label = std::to_string(i);
        drawList->AddText({float(pixel.x()) + 4.0f, float(pixel.y()) + 2.0f},
                          inspecting() && i == side_ ? IM_COL32(255, 130, 190, 255) : IM_COL32(230, 230, 230, 255),
                          label.c_str());
      }
    }
    ImGui::End();
  }

  // Look straight down at the flat domain, or from an angle at a level surface.
  void setDomainCamera() {
    af::Camera& camera = domainView_.camera;
    const bool lifted = levelSurface_ && inspecting() && fieldShown_;
    camera.orthographic = !lifted;
    // Steeper than any field surface rises (its height is half the domain's
    // size), so that the view never looks along it.
    if (lifted) camera.lookAlong({0.3, 0.4, -0.87}, {0, 0, 1});
    else camera.lookAlong({0, 0, -1}, {0, 1, 0});
    domainView_.fit(domainScene_.bounds());
  }

  // --- Script commands ---------------------------------------------------------------------------

  void requirePatch() const {
    if (!hasPatch_) throw af::Error("no patch is loaded");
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
        "Get {file, type, domain, parameterization, resolution, types, sides, vertices, triangles, handles, seconds, warning}.",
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
          for (patch::PatchType type : patch::availableTypes(model_)) r["types"].push_back(kTypeNames[std::size_t(type)].key);
          r["sides"] = evaluation_->sides();
          r["vertices"] = evaluation_->surface.points.size();
          r["triangles"] = evaluation_->surface.triangles.size();
          r["handles"] = controls_->patchHandles().size();
          r["seconds"] = evaluation_->seconds;
          r["warning"] = evaluation_->warning;
          return reply;
        });

    af::commands().add(
        "patch.set",
        "Set any of {type, domain, parameterization, resolution, templateDepth, useHWidths, baseRefinedMu, displacement, "
        "mergeSmoothCorners}.",
        [this](const af::Json& args, const af::Arrays&) {
          requirePatch();
          // Read everything first: a bad request must change nothing.
          patch::Settings next = settings_;
          if (args.contains("type")) next = withType(parse<patch::PatchType>(args["type"], kTypeNames, "patch type"));
          if (args.contains("domain")) next.domain = parse<patch::DomainType>(args["domain"], kDomainNames, "domain");
          if (args.contains("parameterization"))
            next.parameterization = parse<patch::ParamType>(args["parameterization"], kParamNames, "parameterization");
          next.resolution = args.value("resolution", next.resolution);
          next.templateDepth = args.value("templateDepth", next.templateDepth);
          next.useHWidths = args.value("useHWidths", next.useHWidths);
          next.baseRefinedMu = args.value("baseRefinedMu", next.baseRefinedMu);
          next.displacement = args.value("displacement", next.displacement);
          next.mergeSmoothCorners = args.value("mergeSmoothCorners", next.mergeSmoothCorners);
          if (!setSettings(next)) throw af::Error(error_);
          fitDomain_ = true;
          requestRedraw();
          return af::Reply{};
        });

    af::commands().add(
        "patch.inspect",
        "Show a field: {field: none|s|h|sideBlend|controlBlend|deficiency, side, isolines, levelSurface, onSurface}.",
        [this](const af::Json& args, const af::Arrays&) {
          requirePatch();
          const Inspect field = args.contains("field") ? parse<Inspect>(args["field"], kInspectNames, "field") : inspect_;
          const int side = args.value("side", side_);
          if (side < 0 || side >= evaluation_->sides()) throw af::Error("the patch has no such side");
          const int isolines = args.value("isolines", isolines_);
          const bool wasLifted = levelSurface_ && fieldShown_;
          inspect_ = field;
          side_ = side;
          isolines_ = std::max(isolines, 0);
          levelSurface_ = args.value("levelSurface", levelSurface_);
          fieldOnSurface_ = args.value("onSurface", fieldOnSurface_);
          showField();
          if (wasLifted != (levelSurface_ && fieldShown_)) fitDomain_ = true;
          return af::Reply{};
        });

    af::commands().add("patch.field", "Get the inspected field: array values (one per vertex of mesh \"patch\").",
                       [this](const af::Json&, const af::Arrays&) {
                         requirePatch();
                         af::Reply reply;
                         reply.arrays.add<double>("values", inspectedField());
                         return reply;
                       });
  }
};

AF_MAIN(Multisided)
