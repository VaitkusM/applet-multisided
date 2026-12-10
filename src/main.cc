// applet-multisided — placeholder applet.
//
// Loads a bundled sample (or a dropped patch file), evaluates it with
// patchcore and shows the patch with the framework's display panel.  It
// proves that the whole stack — framework, patchcore, transfinite, libcdgbs,
// OpenMesh, Triangle — links and runs in the browser; the real user interface
// will replace it.
#include <af/af.hh>

#include <patch/evaluator.hh>

#include <array>

namespace {

struct TypeLabel {
  patch::PatchType type;
  const char* label;
};
constexpr std::array kTypes{
    TypeLabel{patch::PatchType::SideBased, "Side-based"},
    TypeLabel{patch::PatchType::GeneralizedCoons, "Generalized Coons"},
    TypeLabel{patch::PatchType::Midpoint, "Midpoint"},
    TypeLabel{patch::PatchType::GeneralizedBezier, "Generalized Bezier"},
    TypeLabel{patch::PatchType::CurvedDomainGBS, "Curved-domain GBS"},
};

}  // namespace

class Multisided : public af::App {
  patch::PatchModel model_;
  patch::Settings settings_;
  patch::Evaluator evaluator_;

  // Evaluates the model as settings_ say and replaces the scene.
  void evaluate() {
    try {
      const auto evaluation = evaluator_.evaluate(model_, settings_);
      scene.clear();
      scene.add<af::MeshObject>("patch", evaluation->surface);
      const auto net = scene.add<af::LinesObject>("control net");
      net->addSegments(patch::controlNet(model_, settings_.type));
      status(std::to_string(evaluation->surface.triangles.size()) + " triangles in " +
             std::to_string(int(1e3 * evaluation->seconds)) + " ms");
    } catch (const af::Error& e) {
      status(e.what());
    }
  }

  void show(const af::File& file) {
    try {
      model_ = patch::load(file.data, af::formatOf(file.name));
      settings_ = patch::defaults(model_);
      evaluate();
      fitView();
    } catch (const af::Error& e) {
      status(file.name + ": " + e.what());
    }
  }

  void setup() override {
    if (const auto sample = af::platform::readData(AF_DATA_DIR, "cagd86.gbp")) show(*sample);
  }

  void onFile(af::File file) override { show(file); }

  void gui() override {
    if (!beginSidebar("Multi-sided patch")) return;
    ImGui::TextWrapped("Drop a .lop, .gbp, .mgbs, .gbs, .cgb or .mlp file onto the view.");
    ImGui::SeparatorText("Patch type");
    for (patch::PatchType type : patch::availableTypes(model_)) {
      const TypeLabel& entry = kTypes[std::size_t(type)];
      if (ImGui::RadioButton(entry.label, settings_.type == type) && settings_.type != type) {
        settings_.type = type;
        if (type != patch::PatchType::CurvedDomainGBS) {
          settings_.domain = patch::domains(type).front();
          settings_.parameterization = patch::parameterizations(type).front();
        }
        evaluate();
      }
    }
    ImGui::SeparatorText("Display");
    af::panels::display(style);
    endSidebar();
  }
};

AF_MAIN(Multisided)
