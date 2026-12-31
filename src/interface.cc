// The interface of the applet: the menu bar, the sidebar with its tabs and the
// selection under them, the Domain and Pick & Examine windows.
#include "multisided.hh"

#include "build_info.hh"

namespace ms {

void Multisided::examineWindow() {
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

void Multisided::examinedValues(const Examined& x) {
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
  const bool distances = !x.sides.empty() && x.sides.front().distance.has_value();
  const double blendTotal = x.blendTotal();
  const auto cell = [number](std::optional<double> value) {
    ImGui::TableNextColumn();
    if (value) ImGui::Text(number, *value);
    else ImGui::TextDisabled("-");
  };
  const ImGuiTableFlags flags = ImGuiTableFlags_SizingFixedFit | ImGuiTableFlags_RowBg | ImGuiTableFlags_BordersInnerV;
  if (ImGui::BeginTable("sides", (mu ? 6 : x.hasBlends ? 4 : 3) + (distances ? 1 : 0), flags)) {
    ImGui::TableSetupColumn("side");
    ImGui::TableSetupColumn("s");
    ImGui::TableSetupColumn("h");
    if (distances) ImGui::TableSetupColumn("d");
    if (mu) {
      ImGui::TableSetupColumn("no mu");
      ImGui::TableSetupColumn("with mu");
      ImGui::TableSetupColumn("with mu, norm.");
    } else if (x.hasBlends) {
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
      if (distances) cell(side.distance);
      if (mu) {
        const auto blendShare = Examined::share(side.blend, blendTotal);
        blendShares += blendShare.value_or(0.0);
        cell(side.plain);
        cell(side.blend);
        cell(blendShare);
      } else if (x.hasBlends) {
        cell(side.blend);
      }
    }
    // (No sums where there is nothing to sum: s and h only.)
    if (!mu && !x.hasBlends) {
      ImGui::EndTable();
    } else {
    ImGui::TableNextRow();
    ImGui::TableNextColumn();
    ImGui::TextUnformatted("sum");
    ImGui::TableNextColumn();
    ImGui::TableNextColumn();
    if (distances) ImGui::TableNextColumn();
    if (mu) {
      cell(x.plainTotal());
      cell(blendTotal);
      cell(blendTotal > 0.0 ? std::optional<double>(blendShares) : std::nullopt);
    } else {
      cell(blendTotal);
    }
    ImGui::EndTable();
    }
  }
  if (mu) {
    ImGui::TextDisabled("(?) the columns");
    ImGui::SetItemTooltip(
        "no mu, with mu: the sum of the blend functions of the side's control\n"
        "points, without and with the weights mu that share the control points\n"
        "near a corner between the two sides meeting there.\n"
        "with mu, norm.: the sum with mu divided by its sum over all sides.");
  }
  // Implicit local parameters: what the h of the selected side is formed from.
  if (!x.view.empty()) {
    ImGui::Text("h of side %d is formed from", runningIndex(e, {x.viewLoop, x.viewSide}));
    ImGui::SameLine();
    ImGui::TextDisabled("(?)");
    ImGui::SetItemTooltip(
        "The curves of the simplified domain as the h of the side selected in the\n"
        "Inspect tab takes them: its neighbours cut in two at its h-widths, the\n"
        "far sides nearer by the pullback.\n"
        "d: the distance from the curve.\n"
        "w: the weight of the curve as a share of all weights - of a piece of the\n"
        "perimeter 1 / (d of the curve before it * its d), of a hole 1 / (d (d + r))\n"
        "or 1 / d^2 (Hole weight).\n"
        "h = 1 - (w of the first two rows); of a hole 1 - w of the hole (with the\n"
        "weight 1 / d^2: the square root of that).\n"
        "(Before the deformation of the parameters, if there is one.)");
    if (ImGui::BeginTable("view", 3, flags)) {
      ImGui::TableSetupColumn("curve");
      ImGui::TableSetupColumn("d");
      ImGui::TableSetupColumn("w");
      ImGui::TableHeadersRow();
      for (const Examined::Curve& curve : x.view) {
        ImGui::TableNextRow();
        ImGui::TableNextColumn();
        if (curve.entry.loop > 0) ImGui::Text("hole %d", curve.entry.loop);
        else if (curve.entry.from > 0.0 || curve.entry.to < 1.0)
          ImGui::Text("side %d [%.3g, %.3g]", curve.entry.side, curve.entry.from, curve.entry.to);
        else ImGui::Text("side %d", curve.entry.side);
        cell(curve.distance);
        cell(curve.weight);
      }
      ImGui::EndTable();
    }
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

void Multisided::openDialog() {
  af::platform::openFile(std::string(kPatchFiles) + "," + kOtherFiles + "," + kConfigFiles, [this](af::File file) { open(file); });
}

void Multisided::onKey(ImGuiKey key) {
  const ImGuiIO& io = ImGui::GetIO();
  if (io.KeyCtrl || io.KeySuper) {
    if (key == ImGuiKey_O && !io.KeyShift && !io.KeyAlt) {
      if (af::platform::hasFileDialog()) openDialog();
      else status("No file dialog here: drop a file onto the window");
    }
    return;
  }
  if (io.KeyAlt) return;
  if (io.KeyShift && (key == ImGuiKey_LeftArrow || key == ImGuiKey_RightArrow)) {
    if (!hasPatch_ || !evaluation_) return;
    const int sides = sideCount(*evaluation_);
    if (sides < 1) return;
    inspector_.side = (inspector_.side + (key == ImGuiKey_RightArrow ? 1 : sides - 1)) % sides;
    inspectorChanged();
    status("Side " + std::to_string(inspector_.side));
    return;
  }
  const auto field = [this](const char* name) {
    style.shading = af::Shading::Field;
    style.field = name;
  };
  const auto lookAlong = [this](const af::Vec3& direction, const af::Vec3& up) {
    view.camera.lookAlong(direction, up);
    fitMainView();
  };
  const double sign = io.KeyShift ? -1.0 : 1.0;  // Shift + X / Y / Z: from the other side
  const bool stepped = style.shading == af::Shading::Field && style.banding != af::Banding::Continuous;
  applyTransparency();
  switch (key) {
    case ImGuiKey_P: style.shading = af::Shading::Plain; break;
    case ImGuiKey_M: field("mean"); break;
    case ImGuiKey_G: field("gauss"); break;
    case ImGuiKey_Q: {
      // The colours of the field: as the colour map has them, quantized, striped.
      static constexpr const char* kBandings[] = {"Continuous colour map", "Quantized colour map", "Striped colour map"};
      style.banding = af::Banding((int(style.banding) + 1) % 3);
      status(kBandings[int(style.banding)]);
      break;
    }
    case ImGuiKey_L: style.shading = af::Shading::Slicing; break;
    case ImGuiKey_I: style.shading = af::Shading::Isophotes; break;
    case ImGuiKey_E: style.shading = af::Shading::Environment; break;
    case ImGuiKey_S: style.solid = !style.solid; break;
    case ImGuiKey_W: style.wireframe = !style.wireframe; break;
    case ImGuiKey_O: view.camera.orthographic = !view.camera.orthographic; break;
    case ImGuiKey_X: lookAlong({sign, 0, 0}, {0, 1, 0}); break;
    case ImGuiKey_Y: lookAlong({0, sign, 0}, {0, 0, 1}); break;
    case ImGuiKey_Z: lookAlong({0, 0, sign}, {1, 0, 0}); break;
    case ImGuiKey_F:
      fitMainView();
      fitDomain_ = true;
      break;
    case ImGuiKey_C:
      // The control nets: hidden, the boundary control polygons, full.
      if (hasPatch_) {
        static constexpr const char* kLevels[] = {"Control nets hidden", "Boundary control polygons", "Full control nets"};
        const int levels = patch::fromBoundaryCurves(settings_.type) ? 2 : 3;
        const int next = (controlNetLevel() + 1) % levels;
        setControlNetLevel(next);
        status(kLevels[next]);
      } else {
        style.handles = !style.handles;
      }
      break;
    case ImGuiKey_T:
      transparent_ = !transparent_;
      status(transparent_ ? "Transparent surface" : "Opaque surface");
      break;
    case ImGuiKey_H:
      if (backgroundBefore_ && config.background == af::Vec3(1.0, 1.0, 1.0)) {
        config.background = *std::exchange(backgroundBefore_, std::nullopt);
      } else {
        backgroundBefore_ = config.background;
        config.background = af::Vec3(1.0, 1.0, 1.0);
      }
      break;
    case ImGuiKey_Slash:
      if (io.KeyShift) showHelp_ = !showHelp_;
      break;
    // + and - change the opacity while the surface is transparent; else the number of
    // steps of a quantized or striped field, or the density of the slices.  The main-row
    // keys act like the keypad.
    case ImGuiKey_KeypadAdd:
    case ImGuiKey_Equal:
      if (transparent_) opacity_ = std::clamp(opacity_ - 0.1, 0.0, 1.0);
      else if (stepped) style.bands = std::min(style.bands * 2, af::limits::kMaxBands);
      else style.slicingScale *= 2;
      break;
    case ImGuiKey_KeypadSubtract:
    case ImGuiKey_Minus:
      if (transparent_) opacity_ = std::clamp(opacity_ + 0.1, 0.0, 1.0);
      else if (stepped) style.bands = std::max(style.bands / 2, af::limits::kMinBands);
      else style.slicingScale /= 2;
      break;
    case ImGuiKey_KeypadMultiply:
    case ImGuiKey_8: style.slicingDirection = view.camera.forward(); break;
    default: return;
  }
  applyTransparency();
  requestRedraw();
}

// A group of controls under a header that folds.  (The header has an ID of its own
// kind: a control under it may have the same label -- "Holes", "Control vectors".)
static bool section(const char* label, bool open = true) {
  ImGui::PushID("section");
  const bool unfolded = ImGui::CollapsingHeader(label, open ? ImGuiTreeNodeFlags_DefaultOpen : ImGuiTreeNodeFlags_None);
  ImGui::PopID();
  return unfolded;
}

void Multisided::menuBar() {
  if (!ImGui::BeginMainMenuBar()) return;
  if (ImGui::BeginMenu("File")) {
    const bool dialog = af::platform::hasFileDialog();
    if (ImGui::MenuItem("Open...", "Ctrl+O", false, dialog)) openDialog();
    if (!dialog) ImGui::TextDisabled("(drop files onto the window)");
    if (ImGui::BeginMenu("Samples")) {
      for (const char* sample : kSamples)
        if (ImGui::MenuItem(sample)) openSample(sample);
      ImGui::EndMenu();
    }
    // The files opened lately, here and in earlier sessions (af/recent.hh).
    if (ImGui::BeginMenu("Recent", !recent_.entries().empty())) {
      std::optional<af::RecentFiles::Entry> chosen;  // opened after the loop: opening reorders the list
      std::optional<std::size_t> removed;            // likewise
      for (std::size_t i = 0; i < recent_.entries().size(); ++i) {
        const af::RecentFiles::Entry& entry = recent_.entries()[i];
        ImGui::PushID(int(i));
        // (A button does not close the menu: several can be removed in a row.)
        if (ImGui::SmallButton("x")) removed = i;
        ImGui::SetItemTooltip("Remove from this list");
        ImGui::SameLine();
        if (ImGui::MenuItem(entry.name.c_str(), entry.sample ? "sample" : nullptr)) chosen = entry;
        ImGui::PopID();
      }
      if (removed) recent_.remove(*removed);
      ImGui::Separator();
      if (ImGui::MenuItem("Clear this list")) recent_.clear();
      ImGui::SetItemTooltip("The list, with the files in it, is kept on this computer between sessions:\n"
                            "in the browser's storage for this page, or in a configuration folder on the desktop.");
      ImGui::EndMenu();
      if (chosen) openRecent(*chosen);
    }
    if (ImGui::BeginMenu("Export", hasPatch_)) {
      // (Made while the menu is open, to know what can be written and why not: a few kilobytes.)
      struct Kind {
        const char *format, *label, *what;
      };
      static constexpr Kind kKinds[] = {
          {"mgbs", "Ribbons (.mgbs)", "The ribbons the patch is blended with, every loop: a constrained side as the ribbon built for it."},
          {"gbs", "Ribbons (.gbs)", "The same for a patch without holes, in the format of one loop."},
          {"ngbs", "Ribbons and constraints (.ngbs)",
           "The ribbons as given, each with the scalar functions alpha and beta of its constraint:\n"
           "what was changed with multipliers and control vectors, as changes."},
          {"dom", "Domain (.dom)",
           "The curves of the simplified domain: per side its degree and control points,\n"
           "per hole its focus or foci and the sum of the distances from them."}};
      for (const Kind& kind : kKinds) {
        std::string problem;
        Exported file;
        try {
          file = exported(kind.format);
        } catch (const af::Error& e) {
          problem = e.what();
        }
        if (ImGui::MenuItem(kind.label, nullptr, false, problem.empty())) {
          if (af::platform::saveFile(file.name, file.text)) say("Wrote " + file.name + ".");
          else say("Could not write " + file.name + ".");
        }
        if (ImGui::IsItemHovered(ImGuiHoveredFlags_AllowWhenDisabled | ImGuiHoveredFlags_ForTooltip))
          ImGui::SetTooltip("%s%s%s", kind.what, problem.empty() ? "" : "\n\nNot now: ", problem.c_str());
      }
      ImGui::EndMenu();
    }
    // How the applet is set, as a file to go back to (config.cc).
    if (ImGui::MenuItem("Save configuration")) {
      const Exported file = exportedConfig();
      if (af::platform::saveFile(file.name, file.text)) say("Wrote " + file.name + ".");
      else say("Could not write " + file.name + ".");
    }
    ImGui::SetItemTooltip("How the applet is set, as a .json file: the settings of the patch (type, domain,\n"
                          "parameters, ...), what belongs to this patch (h-widths and deformations per side,\n"
                          "constrained ribbons, a domain edited by hand), what is shown and inspected,\n"
                          "the display options, colours and sizes, the cameras and the camera views.\n"
                          "Not the control points: those are the patch (Export).");
    if (ImGui::MenuItem("Load configuration...", nullptr, false, dialog))
      af::platform::openFile(kConfigFiles, [this](af::File file) { open(file); });
    ImGui::SetItemTooltip("Apply a configuration saved here to what is shown (or drop the file onto the window).\n"
                          "What does not fit this patch, or is not known to this version of the applet,\n"
                          "is left out and listed in the Messages window; the rest applies.");
    ImGui::Separator();
    // The picture is that of a later frame: this one still has the menu on it,
    // and in the next the window that was active is not yet so again.
    if (ImGui::MenuItem("Save picture")) {
      pictureFrames_ = 2;
      requestRedraw();
    }
    ImGui::EndMenu();
  }
  if (ImGui::BeginMenu("View")) {
    if (ImGui::MenuItem("Fit", "F")) {
      fitMainView();
      fitDomain_ = true;
    }
    ImGui::MenuItem("Orthographic", "O", &view.camera.orthographic);
    // The cameras kept under names (the View tab has the list to edit).
    if (ImGui::BeginMenu("Camera views")) {
      if (ImGui::MenuItem("Save this view")) {
        try {
          say("Saved the camera view \"" + views_[saveView("")].name + "\".");
        } catch (const af::Error& e) {
          say(e.what());
        }
      }
      if (!views_.empty()) ImGui::Separator();
      for (std::size_t i = 0; i < views_.size(); ++i) {
        ImGui::PushID(int(i));
        if (ImGui::MenuItem(views_[i].name.c_str())) restoreView(i);
        ImGui::PopID();
      }
      ImGui::EndMenu();
    }
    ImGui::MenuItem("Domain window", nullptr, &showDomain_, hasPatch_);
    ImGui::MenuItem("Messages", nullptr, &messages_.shown);
    ImGui::EndMenu();
  }
  if (ImGui::MenuItem("Help")) showHelp_ = !showHelp_;
  if (ImGui::MenuItem("About")) showAbout_ = !showAbout_;
  // The commit this was built from and its date and time, at the right end of the bar (where there is room).
  {
    const std::string build = kBuildDate[0] ? std::string(kBuildCommit) + "  " + kBuildDate : std::string(kBuildCommit);
    const float width = ImGui::CalcTextSize(build.c_str()).x, pad = ImGui::GetStyle().ItemSpacing.x;
    const float at = ImGui::GetWindowWidth() - width - 2 * pad;
    if (at > ImGui::GetCursorPosX() + pad) {
      ImGui::SameLine(at);
      ImGui::TextDisabled("%s", build.c_str());
      ImGui::SetItemTooltip("The commit this applet was built from, and the date and time of that commit\n"
                            "(in the time zone it was made in).\n"
                            "(A \"+\" after it: built with changes that were not committed.)");
    }
  }
  ImGui::EndMainMenuBar();
}

void Multisided::templateControls() {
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
  // The smoothing, which the fits to a guide start from as well.
  if (settings_.templateInterior != Settings::TemplateInterior::Elevation) {
    const bool thinPlate = settings_.templateOperator == Settings::TemplateOperator::ThinPlate;
    changed |= combo("Operator", settings_.templateOperator,
                     {Settings::TemplateOperator::MeanValue, Settings::TemplateOperator::ThinPlate},
                     kSmoothingOperatorNames);
    ImGui::SetItemTooltip("What sets the interior control points from rows 0 and 1, in the layout below.\n"
                          "Mean value Laplacian (the default): a power of the Laplacian of the control net\n"
                          "vanishes at them; it needs every vertex inside the polygon of its neighbours in\n"
                          "the layout. Thin-plate spline: the spline of the layout through the control points\n"
                          "of rows 0 and 1, read off at the interior vertices; of the second order, and at\n"
                          "home in any layout.");
    // (The thin-plate spline has its own order.)
    ImGui::BeginDisabled(thinPlate);
    int order = thinPlate ? 1 : settings_.templateSmoothingOrder - 1;
    if (ImGui::BeginCombo("Smoothing", kSmoothingOrderNames[std::size_t(order)].label)) {
      for (int k = 0; k < int(kSmoothingOrderNames.size()); ++k)
        if (ImGui::Selectable(kSmoothingOrderNames[std::size_t(k)].label, k == order) && k != order) {
          settings_.templateSmoothingOrder = k + 1;
          changed = true;
        }
      ImGui::EndCombo();
    }
    ImGui::EndDisabled();
    ImGui::SetItemTooltip("The order of the mean value Laplacian's smoothing: the Laplacian of the net\n"
                          "(harmonic), its square (biharmonic) or its cube (triharmonic, the default)\n"
                          "vanishes at the interior control points; rows 0 and 1 are fixed");
    const int at = int(settings_.templateWeights);
    if (ImGui::BeginCombo("Weights at", kSmoothingAtNames[std::size_t(at)].label)) {
      for (int k = 0; k < int(kSmoothingAtNames.size()); ++k)
        if (ImGui::Selectable(kSmoothingAtNames[std::size_t(k)].label, k == at) && k != at) {
          settings_.templateWeights = Settings::TemplateWeights(k);
          changed = true;
        }
      ImGui::EndCombo();
    }
    ImGui::SetItemTooltip("The layout of the template's vertices in the domain that the operator works in;\n"
                          "the control net takes after it.\n"
                          "Blend maxima (the default): every interior vertex at the maximum of its blending\n"
                          "function. Template vertices: all at their places in the template.\n"
                          "Fit to domain with template basis: the control net of the domain itself - rows 0\n"
                          "and 1 fitted to the sides of the domain and its derivative with respect to h, as\n"
                          "the exterior control points are fitted to the ribbons, the interior fitted so that\n"
                          "the patch is the identity map of the domain.\n"
                          "Basis nodes: every vertex at the node of its basis function - along its side the\n"
                          "Greville abscissa of its column, across h = 1 / depth for row 1.\n"
                          "(Inspect tab, Medial template: the layouts can be shown.)");
    // The fits to a guide.
    if (settings_.templateInterior != Settings::TemplateInterior::Smoothing) {
      changed |= ImGui::Checkbox("Smooth net", &settings_.templateGuideSmoothNet);
      ImGui::SetItemTooltip("What the fit weighs against the distance from the guide surface.\n"
                            "Off: how far the interior control points move from where the smoothing above put\n"
                            "them. On: the Laplacian of the control net (mean value weights in the layout\n"
                            "above) - a tidier net, and no dependence on the smoothing.");
      if (settings_.templateGuideSmoothNet) {
        ImGui::SliderScalar("Smoothness", ImGuiDataType_Double, &settings_.templateGuideSmoothness, &kMinGuideSmoothness,
                            &kMaxGuideSmoothness, "%.2f", ImGuiSliderFlags_Logarithmic | ImGuiSliderFlags_AlwaysClamp);
        changed |= ImGui::IsItemDeactivatedAfterEdit();
        ImGui::SetItemTooltip("Weight of the smoothness of the net against the distance from the guide:\n"
                              "small values follow the guide closely, large ones give a more regular net.\n"
                              "(Applied when the slider is let go.)");
      }
    }
  }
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

// The tabs of the sidebar as a strip that wraps: with all their names in full they
// are wider than the sidebar (a tab bar of Dear ImGui would cut the names short and
// scroll).  A click opens a tab; the open one is lit.
void Multisided::tabStrip(const std::vector<Tab>& offered) {
  const ImGuiStyle& style = ImGui::GetStyle();
  const float gap = 2.0f, right = ImGui::GetCursorPosX() + ImGui::GetContentRegionAvail().x;
  ImGui::PushStyleVar(ImGuiStyleVar_ItemSpacing, ImVec2(gap, gap));
  float next = ImGui::GetCursorPosX();  // where the next tab starts, if it goes on this row
  for (std::size_t i = 0; i < offered.size(); ++i) {
    const Tab which = offered[i];
    const char* label = kTabNames[std::size_t(which)].label;
    const float width = ImGui::CalcTextSize(label).x + 2.0f * style.FramePadding.x;
    if (i > 0 && next + width <= right) ImGui::SameLine(next);
    const bool open = openTab_ == which;
    ImGui::PushStyleColor(ImGuiCol_Button, ImGui::GetStyleColorVec4(open ? ImGuiCol_TabSelected : ImGuiCol_FrameBg));
    ImGui::PushStyleColor(ImGuiCol_ButtonHovered, ImGui::GetStyleColorVec4(open ? ImGuiCol_TabSelected : ImGuiCol_TabHovered));
    ImGui::PushStyleColor(ImGuiCol_ButtonActive, ImGui::GetStyleColorVec4(ImGuiCol_TabSelected));
    if (ImGui::Button(label) && !open) {
      openTab_ = which;
      // A tab that has just been opened needs a frame or two more to settle
      // (tables size their columns by what the frame before contained).
      settleFrames_ = 2;
    }
    ImGui::PopStyleColor(3);
    ImGui::SameLine(0.0f, gap);
    next = ImGui::GetCursorPosX();
    ImGui::NewLine();
  }
  ImGui::PopStyleVar();
  ImGui::Separator();
}

void Multisided::sidebar() {
  if (hasPatch_) patchHeader();
  // Room for the selection below the tabs: its three rows at most.
  const float footer = hasPatch_ ? 3.0f * ImGui::GetFrameHeightWithSpacing() + 2.0f * ImGui::GetStyle().ItemSpacing.y + 2.0f
                                 : 0.0f;
  if (ImGui::BeginChild("tabs", {0.0f, -footer})) {
    // The tabs on offer.  (Only the patches over the curved domain have a domain to generate,
    // local parameters of its sides to choose and ribbons to constrain.)
    std::vector<Tab> offered;
    if (hasPatch_) {
      offered.push_back(Tab::Patch);
      if (isCurvedDomain()) offered.insert(offered.end(), {Tab::Domain, Tab::Parameters, Tab::Ribbons});
      offered.push_back(Tab::Inspect);
    }
    offered.push_back(Tab::View);
    const auto has = [&offered](Tab which) { return std::find(offered.begin(), offered.end(), which) != offered.end(); };
    if (wantedTab_ && has(*wantedTab_) && openTab_ != wantedTab_) {
      openTab_ = wantedTab_;
      settleFrames_ = 2;
    }
    wantedTab_.reset();
    if (!openTab_ || !has(*openTab_)) {
      openTab_ = offered.front();
      settleFrames_ = 2;
    }
    tabStrip(offered);
    // (Every tab scrolls by itself, if it must, and keeps its place.)
    ImGui::PushID(int(*openTab_));
    if (ImGui::BeginChild("contents")) {
      switch (*openTab_) {
        case Tab::Patch: patchTab(); break;
        case Tab::Domain: domainTab(); break;
        case Tab::Parameters: parametersTab(); break;
        case Tab::Ribbons: ribbonsTab(); break;
        case Tab::Inspect: inspectTab(); break;
        case Tab::View:
          if (hasPatch_ && section("Control structure")) controlStructureSection();
          if (hasPatch_ && section("Show")) showSection();
          if (section("Surface")) displaySection();
          if (section("Appearance", false)) appearanceSection();
          if (section("Camera views", false)) viewsSection();
          break;
      }
    }
    ImGui::EndChild();
    ImGui::PopID();
  }
  ImGui::EndChild();
  if (hasPatch_) selectionPanel();
  if (settleFrames_ > 0) {
    --settleFrames_;
    requestRedraw();
  }
}

void Multisided::patchHeader() {
  const patch::Evaluation& e = *evaluation_;
  ImGui::TextUnformatted(fileName_.c_str());
  ImGui::TextDisabled("%d sides, %zu triangles, %.0f ms", sideCount(e), e.surface.triangles.size(), 1e3 * e.seconds);
  if (!e.warning.empty()) {
    const auto notes = 1 + std::count(e.warning.begin(), e.warning.end(), '\n');
    const std::string label = std::to_string(notes) + (notes == 1 ? " note" : " notes") + " - see Messages";
    ImGui::PushStyleColor(ImGuiCol_Text, kNoteColor);
    if (ImGui::Selectable(label.c_str(), false)) messages_.shown = true;
    ImGui::PopStyleColor();
    ImGui::SetItemTooltip("%s", e.warning.c_str());
  }
}

void Multisided::patchTab() {
  ImGui::PushID("patch");

  // The types on offer, under the headings of their categories.
  patch::PatchType type = settings_.type;
  if (ImGui::BeginCombo("Type", kTypeNames[std::size_t(type)].label, ImGuiComboFlags_HeightLargest)) {
    const std::vector<patch::PatchType> offered = offeredTypes();
    for (std::size_t category = 0; category < kTypeCategories.size(); ++category) {
      bool headed = false;
      for (patch::PatchType choice : offered) {
        if (typeCategory(choice) != category) continue;
        if (!headed) ImGui::SeparatorText(kTypeCategories[category].label);
        headed = true;
        if (ImGui::Selectable(kTypeNames[std::size_t(choice)].label, choice == settings_.type)) type = choice;
        ImGui::SetItemTooltip("%s", kTypeNotes[std::size_t(choice)]);
      }
    }
    ImGui::EndCombo();
  }
  if (type != settings_.type) {
    setSettings(withType(type));
    fitDomain_ = true;
  }
  ImGui::SameLine();
  ImGui::TextDisabled("(?)");
  ImGui::SetItemTooltip("%s\n\n%s", kTypeCategories[typeCategory(settings_.type)].label,
                        kTypeNotes[std::size_t(settings_.type)]);

  if (!isCurvedDomain()) {
    if (combo("Domain", settings_.domain, patch::domains(settings_.type), kDomainNames)) {
      fitDomain_ = true;
      evaluate(patch::Change::Everything);
    }
    // (Where a type has one parameterization only there is nothing to choose.)
    if (patch::parameterizations(settings_.type).size() > 1 &&
        combo("Parameters", settings_.parameterization, patch::parameterizations(settings_.type), kParamNames))
      evaluate(patch::Change::Everything);
  }
  // (Clamped: a number typed into the slider must not ask for a mesh that takes minutes.)
  if (ImGui::SliderInt("Resolution", &settings_.resolution, kMinResolution, kMaxResolution, "%d",
                       ImGuiSliderFlags_AlwaysClamp))
    evaluate(patch::Change::Everything);

  if (hasTemplateNet() && section("Template")) templateControls();
  // The blends of the ribbons, which the template patch does not use (it
  // has its own exterior control points, fitted to the ribbons), and the
  // biharmonic surface neither (it is not blended at all).
  if (isCurvedDomain() && settings_.type != patch::PatchType::TemplateGBS &&
      settings_.type != patch::PatchType::CurvedDomainBiharmonic && section("Blending")) {
    bool changed = false;
    // The mu weights of the blends: the library's corner-based ones or
    // the base-refined variant.
    int mu = settings_.baseRefinedMu ? 1 : 0;
    changed |= ImGui::Combo("Mu weights", &mu, "Corner\0Base-refined\0");
    settings_.baseRefinedMu = mu == 1;
    changed |= ImGui::Checkbox("Displacement eval.", &settings_.displacement);
    if (changed) evaluate(patch::Change::Everything);
  }

  // The S-patch the net is turned into.
  if (evaluation_ && evaluation_->derivedNet && section("S-patch")) {
    ImGui::TextDisabled("depth %d, %d control points", evaluation_->derivedNet->depth,
                        int(evaluation_->derivedNet->points.size()));
    if (ImGui::Checkbox("S-patch net", &showDerivedNet_)) {
      controls_->setDerivedNet(evaluation_.get(), showDerivedNet_);
      requestRedraw();
    }
    ImGui::SetItemTooltip("The control net of the S-patch, fainter: red and green the points that the first two\n"
                          "rows of the net fix (the boundary curves and the panels beside them), yellow those\n"
                          "placed by the biharmonic masks. It follows the control points; it is not edited.");
  }

  // The cross-tangents the transfinite library gives the boundary curves.
  if (patch::hasCrossTangents(settings_.type)) {
    const bool open = section("Ribbon lengths");
    ImGui::SetItemTooltip("Length of each side's cross-tangent");
    if (!open) {
      ImGui::PopID();
      return;
    }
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

void Multisided::ribbonsTab() {
  // (First: a change there reads the file again, and the rest is of the patch read.)
  inputControls();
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
  using Settings = patch::Settings;
  multiplierControls();

  // What the buttons below ask for is done at the end: until then the tab is of the patch that `e` is.
  bool reset = false;
  int elevate = -1, refine = -1;
  if (section("Scaling and shearing")) {
    if (ImGui::Button("Initial placement")) placeRibbons(placeAlphaOnly_, placePinnedEnds_);
    ImGui::SetItemTooltip("Set the scaling and shearing of every side from the domain: the second control row\n"
                          "of a ribbon is put where the patch has its h = 1 / cross-degree isoline");
    ImGui::SameLine();
    int sets = placeAlphaOnly_ ? 1 : 0;
    ImGui::SetNextItemWidth(-FLT_MIN);
    if (ImGui::Combo("##sets", &sets, "alpha, beta\0alpha only\0")) placeAlphaOnly_ = sets == 1;
    ImGui::SetItemTooltip("What the initial placement sets: scaling and shearing,\nor the scaling only (the shearing stays as it is)");
    ImGui::SetNextItemWidth(ImGui::GetContentRegionAvail().x * 0.55f);
    ImGui::Combo("Placement keeps", &placePinnedEnds_, "nothing\0corners\0corners and twists\0");
    ImGui::SetItemTooltip("What the initial placement leaves as it is at the ends of a side: nothing;\n"
                          "the vectors at the corners; or those and the twists at the corners.\n"
                          "A side that has no freedom left with that is not placed (use +d or +k).");
    // (The note goes when alpha or beta is set otherwise -- but not while a slider is held: the
    // rows below, the slider among them, would jump up under the mouse.)
    if (placementNoteDone_ && !ImGui::IsMouseDown(ImGuiMouseButton_Left)) {
      placementNote_.clear();
      placementNoteDone_ = false;
    }
    if (!placementNote_.empty()) ImGui::TextWrapped("%s", placementNote_.c_str());

    // Constant functions on all sides; a click without a change does nothing.
    const double alphaBefore = constantAlpha_, betaBefore = constantBeta_;
    bool constant = slider("alpha (all)", constantAlpha_, kMinAlpha, kMaxAlpha);
    ImGui::SetItemTooltip("Scale the cross-derivatives of all sides by this factor\n(replaces what the sides have)");
    constant |= slider("beta (all)", constantBeta_, kMinBeta, kMaxBeta, "%.3f");
    ImGui::SetItemTooltip("Shear the cross-derivatives of all sides: this multiple of the derivative\n"
                          "along the boundary is added (replaces what the sides have)");
    if (constant && (constantAlpha_ != alphaBefore || constantBeta_ != betaBefore)) {
      placementNoteDone_ = true;
      if (!constrain([&] { patch::setConstantScalars(model_, *evaluation_, constantAlpha_, constantBeta_); })) {
        constantAlpha_ = alphaBefore;
        constantBeta_ = betaBefore;
      }
    }

    const bool constrained = std::any_of(model_.constraints.begin(), model_.constraints.end(),
                                         [](const patch::Scalars& scalars) { return !scalars.empty(); });
    ImGui::BeginDisabled(!constrained);
    reset = ImGui::Button("Reset");
    ImGui::EndDisabled();
    ImGui::SetItemTooltip("Back to the ribbons as given: alpha = 1 and beta = 0 on every side");

    // One row per side: the ranges of its functions and the buttons that
    // give them more freedom; the rest is in the tooltip of the row.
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
            if (shown_.ng1KeepEndDerivatives)
              details += c.endDerivativesKept ? "\nend derivatives kept" : "\nend derivatives not kept (the fit without them is better, or too few control points)";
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
  }

  if (section("Control vectors")) {
    const auto selected = selectedControlVector();
    bool vectors = ImGui::Checkbox("Control vectors", &showVectors_);
    ImGui::SetItemTooltip("The cross-derivative of every side at the places where its scaling and shearing\n"
                          "are controlled, drawn from the boundary to the second control row.\n"
                          "Shift-click a tip and drag it: it stays in the tangent plane of the ribbon.\n"
                          "(They are shown whether the control nets are or not.)");
    if (showVectors_) {
      if (ImGui::Checkbox("Tangent planes", &showPlanes_)) showTangentPlanes();
      ImGui::SetItemTooltip("Around every control vector, a piece of the plane it is confined to:\n"
                            "the tangent plane that the ribbon gives along its side.\n"
                            "The plane of the selected vector is drawn larger.");
    }
    ImGui::SetNextItemWidth(ImGui::GetContentRegionAvail().x * 0.55f);
    vectors |= ImGui::Combo("Pinned ends", &pinnedEnds_, "none\0corners\0corners and twists\0");
    ImGui::SetItemTooltip("What the edits of the control vectors leave alone at the ends of a side:\n"
                          "nothing; the vectors at the corners (the cross-derivatives of the corners);\n"
                          "or those and their neighbours, which keeps the twists at the corners too.\n"
                          "Pinned vectors are drawn but cannot be dragged. A side of few vectors (four,\n"
                          "for cubic functions) has none left with the twists pinned: use +d or +k.");
    if (vectors) {
      if (showVectors_) wakeControlStructure();
      showControlVectors(selected);
    }
    // The nets on screen are those of the ribbons the patch is blended from:
    // of a scaled or sheared side, the constrained ribbon.  The ribbon such a
    // side was given is an extra.  (The checkbox is alive only while there is
    // such a side, but always there, so that nothing moves when that changes.)
    ImGui::BeginDisabled(std::none_of(e.constraints.begin(), e.constraints.end(),
                                      [](const patch::Evaluation::Constraint& c) { return !c.net[0].empty(); }));
    if (ImGui::Checkbox("Input ribbons", &showInputRibbons_)) {
      if (showInputRibbons_) wakeControlStructure();
      showInputRibbons();
    }
    ImGui::EndDisabled();
    ImGui::SetItemTooltip("The control nets drawn are those of the ribbons the patch is blended from: for a\n"
                          "scaled or sheared side the constrained ribbon, which the control vectors edit.\n"
                          "(In the exact form it has a higher degree, and so more points.)\n"
                          "This also shows the ribbons such sides were given, fainter, and lets their\n"
                          "control points be dragged. Available once a side is scaled or sheared.");
  }

  if (section("Constrained ribbon form", false)) {
    bool changed = combo("Form", settings_.constraintForm,
                         {Settings::ConstraintForm::ExactG1, Settings::ConstraintForm::ApproxNG1}, kFormNames);
    ImGui::SetItemTooltip("How a scaled and sheared ribbon is represented.\n"
                          "Exact: degree raised (6 for cubics), the tangent plane kept exactly.\n"
                          "(Not for a plain multiplier, i.e. one number alpha and no beta: such a\n"
                          "side keeps the degree and knots of its ribbon in either form.)\n"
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
      changed |= ImGui::Checkbox("Keep end derivatives", &settings_.ng1KeepEndDerivatives);
      ImGui::SetItemTooltip("The second row also keeps the end derivatives of the exact one: the twists\n"
                            "at the corners of the patch. This leaves the fit less freedom near the ends,\n"
                            "so allow some refinements with it. Where the tolerance is still missed and\n"
                            "the fit without them is better, that fit is used (see the list of sides).");
    }
    if (changed) evaluate(patch::Change::Everything);
  }
  ImGui::PopID();
  if (reset) resetConstraints();
  else if (elevate >= 0) constrain([&] { patch::elevateScalars(model_, *evaluation_, elevate); });
  else if (refine >= 0) constrain([&] { patch::refineScalars(model_, *evaluation_, refine); });
}

void Multisided::multiplierControls() {
  // (Kept alive here: an edit below evaluates the patch anew.)
  const std::shared_ptr<const patch::Evaluation> shown = evaluation_;
  const std::vector<patch::Evaluation::Constraint>& sides = shown->constraints;
  ImGui::PushID("multipliers");
  const bool open = section("Ribbon multipliers");
  ImGui::SetItemTooltip("The simplest scaling of a side: its cross-derivative times one number, i.e. the\n"
                        "constant functions alpha = multiplier, beta = 0. The ribbon keeps its degree and\n"
                        "knots; its second control row moves to boundary + multiplier * (row - boundary).\n"
                        "Setting a multiplier replaces the alpha and beta a side has. 1 is the ribbon as given.");
  if (!open) {
    ImGui::PopID();
    return;
  }
  std::vector<std::optional<double>> wanted(sides.size());
  bool edited = false;
  {
    // One number for all sides: \"alpha (all)\" without shear.
    double all = constantAlpha_;
    if (slider("All sides", all, kMinAlpha, kMaxAlpha) && all != constantAlpha_) {
      for (std::size_t i = 0; i < sides.size(); ++i)
        if (sides[i].unavailable.empty()) wanted[i] = all;
      if (constrain([&] { patch::setMultipliers(model_, *evaluation_, wanted); })) {
        constantAlpha_ = all;
        constantBeta_ = 0.0;
        placementNoteDone_ = true;
      }
      edited = true;
    }
    ImGui::SetItemTooltip("Give every side this multiplier (replaces what the sides have);\n"
                          "the same as \"alpha (all)\" with \"beta (all)\" at 0");
  }
  bool any = false;
  for (std::size_t i = 0; i < sides.size(); ++i) {
    // (After an edit the rest is not drawn in this frame, but keeps its room: a panel that
    // is scrolled would jump if its content were shorter for a frame.)
    if (edited) {
      ImGui::Dummy(ImVec2(0, ImGui::GetFrameHeight()));
      continue;
    }
    const patch::Evaluation::Constraint& c = sides[i];
    const std::optional<double> m = patch::multiplier(c);
    const bool available = c.unavailable.empty();
    // A side that is scaled otherwise, or sheared, has no one number: the
    // slider stands at the middle of its alpha and says so.
    double value = m ? *m : available ? 0.5 * (c.alphaRange[0] + c.alphaRange[1]) : 1.0;
    const double before = value;
    const std::string label = "Side " + std::to_string(i);
    ImGui::BeginDisabled(!available);
    const bool moved = slider(label.c_str(), value, kMinAlpha, kMaxAlpha, m || !available ? "%.2f" : "varies");
    ImGui::EndDisabled();
    if (!available)
      ImGui::SetItemTooltip("This side cannot be scaled: %s", c.unavailable.c_str());
    else if (!m)
      ImGui::SetItemTooltip("alpha of this side varies from %.2f to %.2f, or it is sheared:\n"
                            "moving the slider replaces that by one multiplier",
                            c.alphaRange[0], c.alphaRange[1]);
    if (moved && value != before) {
      wanted[i] = value;
      if (constrain([&] { patch::setMultipliers(model_, *evaluation_, wanted); })) placementNoteDone_ = true;
      edited = true;
    }
    any = any || (m && *m != 1.0);
  }
  if (!edited) {
    ImGui::BeginDisabled(!any);
    if (ImGui::Button("Reset the multipliers")) {
      for (std::size_t i = 0; i < sides.size(); ++i)
        if (const std::optional<double> m = patch::multiplier(sides[i]); m && *m != 1.0) wanted[i] = 1.0;
      if (constrain([&] { patch::setMultipliers(model_, *evaluation_, wanted); })) placementNoteDone_ = true;
    }
    ImGui::EndDisabled();
    ImGui::SetItemTooltip("Every multiplier back to 1 (sides whose alpha varies, or that are sheared,\n"
                          "are left as they are: \"Reset\" above clears those)");
  } else {
    ImGui::Dummy(ImVec2(0, ImGui::GetFrameHeight()));
  }
  ImGui::PopID();
}

void Multisided::hWidthControls() {
  const patch::HWidths before = settings_.hWidths;
  static const std::vector<patch::HWidths> kModes{patch::HWidths::Off, patch::HWidths::Automatic,
                                                  patch::HWidths::KnotSpans, patch::HWidths::Manual};
  bool changed = combo("h-widths", settings_.hWidths, kModes, kHWidthNames);
  ImGui::SetItemTooltip("How far a side's distance parameter h reaches along its two neighbouring sides,\n"
                        "as a fraction of the neighbour (1 = all of it).\n"
                        "Automatic: from the shape of the neighbour.\n"
                        "First knot span: h is restricted to the neighbour's knot span at the shared corner\n"
                        "(its first span of non-zero length from there) - the ribbon at the corner of a side\n"
                        "merged of several, the first or last span of another B-spline side, all of a Bezier\n"
                        "side.\n"
                        "Manual: per side, starting from the widths in effect - switch to it to see and\n"
                        "change the automatic ones or those of the knot spans.");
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
    // with the type) take the width in effect.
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

// How the ribbons of the file are made to agree at the corners (under "Input").
void Multisided::cornerControls() {
  ImGui::PushID("corners");
  ImGui::BeginDisabled(!lastFile_.has_value());
  bool twists = compatibleTwists_, derivatives = compatibleDerivatives_;
  if (ImGui::Checkbox("Compatible twists", &twists)) setCompatibleCorners(twists, compatibleDerivatives_, true);
  ImGui::SetItemTooltip("Change the ribbons that meet at a corner so that their twists there -- the mixed\n"
                        "derivative along the one side and across the other -- are the same vector, the mean\n"
                        "of the two: the twist point of each ribbon (the second control point of its second\n"
                        "row) moves, each giving way by half. With compatible derivatives the two twist points\n"
                        "of cubic ribbons become one point. Without it the curvature of the patch at a corner\n"
                        "depends on the direction from which the corner is approached. Changing this reads\n"
                        "the file again: what was edited since it was opened is lost.");
  if (ImGui::Checkbox("Compatible derivatives", &derivatives)) setCompatibleCorners(compatibleTwists_, derivatives, true);
  ImGui::SetItemTooltip("Change the ribbons so that the end of the second row of each of the two sides at a\n"
                        "corner is on the control point next to the corner of the other's boundary curve, as\n"
                        "in one control net (cubic ribbons; in proportion for other degrees, and over the end\n"
                        "knot span of a side that has several). This changes how far a ribbon reaches there.\n"
                        "Equal twists only describe one surface where the derivatives agree. Reads the file\n"
                        "again.");
  ImGui::EndDisabled();
  if (corners_.corners > 0) {
    ImGui::TextWrapped("As given, at %d corners: derivatives off by %.3g %%, twists by %.3g %%; rates %.2f to %.2f.%s",
                       corners_.corners, 100.0 * corners_.derivativeGap, 100.0 * corners_.twistGap, corners_.rateMin, corners_.rateMax,
                       corners_.changed > 0 ? "" : " Nothing was changed.");
    if (corners_.changed > 0) ImGui::TextWrapped("%d changed; control points moved by up to %.3g.", corners_.changed, corners_.moved);
  } else {
    ImGui::TextWrapped("The patch has no corners of ribbons.");
  }
  ImGui::PopID();
}

// The domain of a patch over the curved domain: its shape -- as generated, or
// simplified to lines, parabolas, circles and ellipses, which can be set by hand -- and
// how it is generated: the samples of the boundary, the mesh, the place of the
// holes.  (The last two folded: the values are the library's own and seldom
// need a change.)
void Multisided::domainTab() {
  ImGui::PushID("domain");
  bool changed = false;
  const bool usesSimplified =
      settings_.simpleDomain || settings_.localParameters == patch::Settings::LocalParameters::Implicit;
  if (section("Shape")) {
    // Implicit parameters are those of the simplified domain: it is used
    // then, whatever this switch says.
    const bool implied = settings_.localParameters == patch::Settings::LocalParameters::Implicit;
    {
      static const std::vector<patch::Settings::DomainShape> kShapes{patch::Settings::DomainShape::Curved,
                                                                    patch::Settings::DomainShape::Polygonal,
                                                                    patch::Settings::DomainShape::Regular};
      const patch::Settings::DomainShape before = settings_.domainShape;
      if (combo("Domain", settings_.domainShape, kShapes, kDomainShapeNames)) {
        // (Curves set by hand were for the domain as it was.)
        if (settings_.domainShape != before) settings_.simpleDomainShape.reset();
        changed = true;
      }
      ImGui::SetItemTooltip("The shape of the domain.\n"
                            "Curved: the boundary developed into the plane, its sides curved as the boundary is.\n"
                            "Polygonal: straight sides, with the lengths and the corner angles of the boundary\n"
                            "(it need not be convex).\n"
                            "Regular: a regular polygon with one side per side of the perimeter.\n"
                            "A polygon needs a perimeter of three sides or more and a patch without holes;\n"
                            "otherwise the curved domain is used, with a note.");
      if (evaluation_ && !evaluation_->domainShapeProblem.empty() && shown_.domainShape != patch::Settings::DomainShape::Curved)
        ImGui::TextWrapped("Curved: %s.", evaluation_->domainShapeProblem.c_str());
    }
    bool simplified = settings_.simpleDomain || implied;
    ImGui::BeginDisabled(implied);
    if (ImGui::Checkbox("Simplified domain", &simplified)) {
      settings_.simpleDomain = simplified;
      changed = true;
    }
    ImGui::EndDisabled();
    ImGui::SetItemTooltip("The domain made of straight lines, parabolas, circles and ellipses in place of the\n"
                          "curved one: a side of the perimeter becomes the straight line between its ends or, where\n"
                          "it curves into the domain by enough, a parabolic arc; a hole becomes a circle, or an\n"
                          "ellipse if it is clearly longer than wide. If these would cross each other the curved\n"
                          "domain is kept, with a note.\n"
                          "Implicit local parameters always use it.");
    // The simplified domain set by hand: the switch of the Domain window, where it is done.
    ImGui::BeginDisabled(!domainEditable());
    if (ImGui::Checkbox("Edit by hand", &editDomain_) && editDomain_) showDomain_ = true;
    ImGui::EndDisabled();
    ImGui::SetItemTooltip("%s", domainEditable()
                                    ? "Set the lines, parabolas, circles and ellipses of the simplified domain by hand, in the Domain\n"
                                      "window (\"Edit\" there is this switch): Shift-drag a handle. The curves then stay as\n"
                                      "set while the patch is edited; Reset fits them again."
                                    : "The simplified domain can be set by hand: switch on Simplified domain,\n"
                                      "or the implicit parameters (Parameters tab), first.");
    if (settings_.simpleDomainShape) {
      ImGui::SameLine();
      if (ImGui::SmallButton("Reset")) resetDomainShape();
      ImGui::SetItemTooltip("Back to the fitted lines, parabolas, circles and ellipses");
      ImGui::SameLine();
      ImGui::TextDisabled("set by hand");
    }
    ImGui::Checkbox("Domain window", &showDomain_);
  }
  if (usesSimplified && section("Simplified domain fit")) {
    changed |= slider("Parabola from", settings_.simpleDomainMinBulge, 0.0, kMaxMinBulge);
    ImGui::SetItemTooltip("Simplified domain: a side becomes a parabola if it curves into the domain by at least\n"
                          "this fraction of its chord, and otherwise the straight line between its ends (or a\n"
                          "reversed parabola, see below).\n"
                          "(Measured at the middle control point of the parabola, twice as far from the chord\n"
                          "as the arc itself: a side as round as a half circle has about 1.)");
    {
      const double least = 0.0, most = kMaxMinBulge;
      changed |= ImGui::SliderScalar("Reversed from", ImGuiDataType_Double, &settings_.simpleDomainMinReverseBulge, &least, &most, "%.3f",
                                     ImGuiSliderFlags_Logarithmic | ImGuiSliderFlags_AlwaysClamp);
    }
    ImGui::SetItemTooltip("Simplified domain: a side that curves OUT of the domain by at least this fraction of\n"
                          "its chord becomes a reversed parabola, one that has the domain in its hollow (measured\n"
                          "as above). 0.01 by default: such a side is a straight line only if it is very nearly\n"
                          "straight. For the implicit parameters a reversed parabola has a distance of its own,\n"
                          "and keeps the blended s; where that distance would have a zone node in the domain the\n"
                          "parabola is pulled towards its chord, with a note (Messages).");
    if (model_.loops.size() > 1) {
      const double least = 0.0, most = patch::Settings::kMaxMinEllipse;
      changed |= ImGui::SliderScalar("Ellipse from", ImGuiDataType_Double, &settings_.simpleDomainMinEllipse, &least, &most, "%.3f",
                                     ImGuiSliderFlags_Logarithmic | ImGuiSliderFlags_AlwaysClamp);
      ImGui::SetItemTooltip("Simplified domain: a hole becomes an ellipse instead of a circle if the major axis of\n"
                            "the ellipse that fits its samples best differs from the diameter of its circle (centre:\n"
                            "the mean of the samples, radius: their mean distance from it) by more than this\n"
                            "fraction. 0.05 by default. 0: every hole is an ellipse; 10: none is.");
    }
    bool byDistance = settings_.simpleDomainFit == patch::Settings::ParabolaFit::Distance;
    if (ImGui::Checkbox("Fit parabolas by distance", &byDistance)) {
      settings_.simpleDomainFit = byDistance ? patch::Settings::ParabolaFit::Distance : patch::Settings::ParabolaFit::Parameter;
      changed = true;
    }
    ImGui::SetItemTooltip("Simplified domain: the parabola of a side fitted to the shape of the side.\n"
                          "Off: to its samples at parameters given in advance, which drags the parabola off a\n"
                          "side that turns far (a U).");
    changed |= ImGui::Checkbox("Parabola samples by arc", &settings_.simpleDomainArcSamples);
    ImGui::SetItemTooltip("Simplified domain: the samples of a parabolic side at equal arc lengths along it,\n"
                          "as the samples of the boundary are in 3D. Off: at uniform parameters of the parabola,\n"
                          "crowded around its apex.");
  }
  if (section("Sampling and mesh", false)) {
    changed |= ImGui::Checkbox("Sample by arc length", &settings_.arcLengthSampling);
    ImGui::SetItemTooltip("The samples of a side of the boundary evenly by arc length.\n"
                          "Off: evenly in the parameter of its curve.");
    changed |= ImGui::Checkbox("Sample holes by parameter", &settings_.uniformHoleSampling);
    ImGui::SetItemTooltip("The holes are sampled evenly in the parameter of their curves, whatever the setting above,\n"
                          "with as many samples on every side of a hole. With the implicit local parameters the s of\n"
                          "a hole is then the angle around it itself. Off: that angle is mapped piecewise linearly\n"
                          "between the samples, which leaves a faint crease in the patch on the ray through each.");
    changed |= slider("Mesh angle", settings_.meshMinAngle, 0.0, kMaxMeshAngle, "%.1f deg");
    ImGui::SetItemTooltip("The smallest angle of the triangles of the domain mesh (0: no bound). The samples of the\n"
                          "boundary stay as they are, so triangles at the boundary may still be worse.");
    const double minArea = kMinMeshArea, maxArea = kMaxMeshArea;
    changed |= ImGui::SliderScalar("Mesh area", ImGuiDataType_Double, &settings_.meshAreaFactor, &minArea, &maxArea, "%.2f",
                                   ImGuiSliderFlags_Logarithmic | ImGuiSliderFlags_AlwaysClamp);
    ImGui::SetItemTooltip("The largest area of a triangle, as a multiple of the equilateral triangle whose edge is\n"
                          "the edge length of the boundary (which Resolution sets). Above 1 the interior of the mesh\n"
                          "is coarser than its boundary, below 1 finer.");
  }
  if (model_.loops.size() > 1 && section("Holes", false)) {
    static const std::vector<patch::Settings::HolePlacement> kPlacements{patch::Settings::HolePlacement::Projected,
                                                                         patch::Settings::HolePlacement::Scaled,
                                                                         patch::Settings::HolePlacement::Fitted};
    changed |= combo("Holes", settings_.holePlacement, kPlacements, kHolePlacementNames);
    ImGui::SetItemTooltip("Where the holes are in the domain.\n"
                          "As projected: where they project onto the patch of the perimeter.\n"
                          "Scaled: that, shrunk about their centres.\n"
                          "Fitted: each shifted and scaled so that the distances in the domain between the hole\n"
                          "and the other loops, and across the hole, come near the ones measured in space.");
    if (settings_.holePlacement == patch::Settings::HolePlacement::Scaled) {
      changed |= slider("Hole scale", settings_.holeScale, kMinHoleScale, 1.0);
    } else if (settings_.holePlacement == patch::Settings::HolePlacement::Fitted) {
      patch::Settings::HoleFit& fit = settings_.holeFit;
      const auto logSlider = [](const char* label, double& value, double min, double max) {
        return ImGui::SliderScalar(label, ImGuiDataType_Double, &value, &min, &max, "%.1e",
                                   ImGuiSliderFlags_Logarithmic | ImGuiSliderFlags_AlwaysClamp);
      };
      changed |= ImGui::SliderInt("Fit steps", &fit.iterations, 0, 200, "%d");
      fit.iterations = std::clamp(fit.iterations, 0, kMaxFitIterations);
      ImGui::SetItemTooltip("The most steps of the fit (0: the holes as it starts from them, at half their size).\n"
                            "Ctrl+click, on a Mac Cmd+click, to type a larger number.");
      changed |= logSlider("Damping", fit.damping, kMinFitDamping, kMaxFitDamping);
      ImGui::SetItemTooltip("The damping the fit starts with; it adapts as steps are taken or refused.");
      changed |= logSlider("Step tolerance", fit.stepTolerance, 1e-12, kMaxFitTolerance);
      ImGui::SetItemTooltip("The fit is done when a step is shorter than this (in the units of the domain).");
      changed |= logSlider("Cost tolerance", fit.costTolerance, 1e-15, kMaxFitTolerance);
      ImGui::SetItemTooltip("... or lowers the cost by less than this fraction of it.");
      changed |= ImGui::Checkbox("Relative residuals", &fit.relative);
      ImGui::SetItemTooltip("Every distance counts alike, whatever its length. Off: long distances count more.");
      changed |= ImGui::Checkbox("Holes may turn", &fit.rotate);
      ImGui::SetItemTooltip("Off: a hole keeps the angle it has from its projection, and is only shifted and scaled.");
      changed |= ImGui::SliderInt("Diameter step", &fit.diameterStride, 0, 20, "%d");
      fit.diameterStride = std::clamp(fit.diameterStride, 0, kMaxFitStride);
      ImGui::SetItemTooltip("The size of a hole is held by the distances across it, from every n-th of its\n"
                            "samples to the one half way around (0: none; 1: from every sample).");
    }
  }
  if (ImGui::Button("Defaults")) {
    const patch::Settings defaults;
    settings_.arcLengthSampling = defaults.arcLengthSampling;
    settings_.uniformHoleSampling = defaults.uniformHoleSampling;
    settings_.meshMinAngle = defaults.meshMinAngle;
    settings_.meshAreaFactor = defaults.meshAreaFactor;
    settings_.simpleDomainMinBulge = defaults.simpleDomainMinBulge;
    settings_.simpleDomainMinReverseBulge = defaults.simpleDomainMinReverseBulge;
    settings_.simpleDomainMinEllipse = defaults.simpleDomainMinEllipse;
    settings_.simpleDomainFit = defaults.simpleDomainFit;
    settings_.simpleDomainArcSamples = defaults.simpleDomainArcSamples;
    settings_.holePlacement = defaults.holePlacement;
    settings_.holeScale = defaults.holeScale;
    settings_.holeFit = defaults.holeFit;
    changed = true;
  }
  ImGui::SetItemTooltip("The fit of the simplified domain, the sampling, the mesh and the holes as they are\n"
                        "when the applet starts: the values of libcdgbs,\n"
                        "and the holes fitted (the library by itself has them as projected).");
  ImGui::PopID();
  if (changed) evaluate(patch::Change::Everything);
}

// The local parameters s and h of the sides of a patch over the curved domain.
void Multisided::parametersTab() {
  ImGui::PushID("parameters");
  bool changed = false;
  const bool implied = settings_.localParameters == patch::Settings::LocalParameters::Implicit;
  static const std::vector<patch::Settings::LocalParameters> kKinds{patch::Settings::LocalParameters::Harmonic,
                                                                    patch::Settings::LocalParameters::Implicit};
  changed |= combo("Parameters", settings_.localParameters, kKinds, kLocalParameterNames);
  ImGui::SetItemTooltip("Harmonic: s and h of every side solved for on the mesh of the domain (libcdgbs's own).\n"
                        "Implicit: in closed form from the distances of a point to the straight lines, parabolas,\n"
                        "circles and ellipses of the simplified domain (P. Salvi's side-based parameters). They need a\n"
                        "perimeter of three sides or more and holes without corners; otherwise the harmonic\n"
                        "ones are used, with a note.");
  if (implied && section("Distances")) {
    static const std::vector<patch::Settings::ImplicitDistance> kDistances{
        patch::Settings::ImplicitDistance::Euclidean, patch::Settings::ImplicitDistance::Algebraic,
        patch::Settings::ImplicitDistance::Radial};
    changed |= combo("Distance", settings_.implicitDistance, kDistances, kImplicitDistanceNames);
    ImGui::SetItemTooltip("How the distance from a parabolic side is measured (holes have a distance of their\n"
                          "own, straight sides the one of the checkbox below):\n"
                          "Euclidean: to the nearest point of the arc\n"
                          "Algebraic: the implicit equation of the parabola, scaled to about 1 at unit distance\n"
                          "Radial: along the line towards the centre of the arc's osculating circle\n"
                          "A reversed parabola (one that bulges out of the domain) has a distance of its own\n"
                          "with the last two: its implicit equation over the length of its gradient.");
    if (model_.loops.size() > 1) {
      static const std::vector<patch::Settings::ImplicitHoleDistance> kHoleDistances{
          patch::Settings::ImplicitHoleDistance::Euclidean, patch::Settings::ImplicitHoleDistance::Algebraic,
          patch::Settings::ImplicitHoleDistance::AlgebraicGradient, patch::Settings::ImplicitHoleDistance::Radial};
      changed |= combo("Hole distance", settings_.implicitHoleDistance, kHoleDistances, kHoleDistanceNames);
      ImGui::SetItemTooltip("How the distance from a hole (a circle or an ellipse) is measured:\n"
                            "Euclidean: to the nearest point of its edge (for an ellipse by iteration)\n"
                            "Algebraic: its implicit equation, scaled to about 1 at unit distance\n"
                            "Algebraic / gradient: that equation over the length of its gradient\n"
                            "Simple radial (the default): from the osculating circle of the ellipse where the\n"
                            "hyperbola through the point that has the foci of the ellipse meets it -- in closed\n"
                            "form, within a few percent of the Euclidean distance.\n"
                            "For a circle the first and the last are the distance from the circle.");
    }
    static const std::vector<patch::Settings::ImplicitReversedDistance> kReversedDistances{
        patch::Settings::ImplicitReversedDistance::Capped, patch::Settings::ImplicitReversedDistance::Straightened};
    changed |= combo("Reversed distance", settings_.implicitReversedDistance, kReversedDistances, kReversedDistanceNames);
    ImGui::SetItemTooltip("Which distance a reversed parabola has (with the algebraic and the radial distance).\n"
                          "Capped (the default): the one of the note on such parabolas: the implicit equation of\n"
                          "the arc over its gradient, with caps beyond the ends. It follows the Euclidean distance\n"
                          "from the arc, and has its ridge: in the hollow of the arc, beyond where the normals of\n"
                          "the arc meet, it hardly grows, and the s of the neighbouring sides can stall or turn\n"
                          "back there (a crease in the patch).\n"
                          "Straightened: the distance from a straight side in a picture in which the arc is\n"
                          "straight. The arc matters next to itself only; farther away the distance is that of\n"
                          "its chord. No ridge, no caps to settle. For arcs whose ends make up to about 45 degrees\n"
                          "with their chord; of deeper ones it is a valid distance, but not an even one.\n"
                          "Inspect > Sectors shows where each holds.");
    const bool capped = settings_.implicitReversedDistance == patch::Settings::ImplicitReversedDistance::Capped;
    if (!capped) {
      changed |= slider("Reach", settings_.implicitReversedReach, patch::Settings::kMinReversedReach, 3.0, "%.2f");
      ImGui::SetItemTooltip("How far from a reversed parabola the arc still matters, as a fraction of the length of\n"
                            "its control polygon; beyond it the distance is that of the chord. 0.75 by default.\n"
                            "Smaller: the iso-lines turn from following the arc to following the chord within a\n"
                            "shorter way (never less than about 2.3 times the height of the arc: below that the\n"
                            "picture would fold). Larger: the ridge of the capped distance comes back, from about\n"
                            "twice the distance at which the normals of the two ends meet. (By script: up to 10.)\n"
                            "Inspect > Sectors draws the line at the reach.");
      static const std::vector<patch::Settings::ImplicitReversedContinuation> kContinuations{
          patch::Settings::ImplicitReversedContinuation::Tangent, patch::Settings::ImplicitReversedContinuation::Faded};
      changed |= combo("Continuation", settings_.implicitReversedContinuation, kContinuations, kReversedContinuationNames);
      ImGui::SetItemTooltip("How a reversed parabola goes on beyond its two ends in the picture in which it is\n"
                            "straight (Inspect > Sectors draws that line in grey).\n"
                            "Into the tangent (the default): it joins its tangent at the end. On the way it bends\n"
                            "the other way, more sharply than the arc is curved, and the iso-lines of the distance\n"
                            "on the outer side of the arc ripple; more so for a skew arc.\n"
                            "Faded curvature: its curvature goes to 0 without changing its sign, and it ends up\n"
                            "straight a few degrees off the tangent. No ripples.");
    }
    if (capped) {
      static const std::vector<patch::Settings::ImplicitReversedCap> kCaps{patch::Settings::ImplicitReversedCap::Blend,
                                                                           patch::Settings::ImplicitReversedCap::Sinus};
      changed |= combo("Reversed caps", settings_.implicitReversedCap, kCaps, kReversedCapNames);
      ImGui::SetItemTooltip("The distance from a reversed parabola beyond an end of its arc.\n"
                            "Blended (the default): blended into the distance from the end, as beyond the ends of\n"
                            "the other sides (with the order of \"Parabola ends\"), and where a reflex corner has\n"
                            "the domain reach behind the tangent, back into the distance of the arc.\n"
                            "Sinus: the caps of the note on such parabolas: the distance of the arc at the angle\n"
                            "sin(alpha) from the normal instead of alpha. On the tangent beyond the end that is\n"
                            "about 0.54 of the distance from the end, which makes the s of the neighbouring\n"
                            "sides stall more.");
      static const std::vector<patch::Settings::ImplicitReversedOverlap> kOverlaps{patch::Settings::ImplicitReversedOverlap::Normals,
                                                                                   patch::Settings::ImplicitReversedOverlap::Quarters};
      changed |= combo("Reversed overlap", settings_.implicitReversedOverlap, kOverlaps, kReversedOverlapNames);
      ImGui::SetItemTooltip("The distance from a reversed parabola where the caps of its two ends overlap: beyond\n"
                            "the point where the normals at the two ends meet.\n"
                            "By the normals (the default): one blend of the two caps, by the distances past the two\n"
                            "normals. No jump anywhere.\n"
                            "By quarters: the rule of the note, by the quarters of the caps. Along the normal of\n"
                            "one end, beyond its crossing with the tangent of the other (a zone node), it jumps;\n"
                            "so with it a parabola that has a zone node in the domain is pulled towards its chord,\n"
                            "with a note (Messages) -- as far as needed, which leaves the node on the boundary.");
      static const std::vector<patch::Settings::ImplicitReversedSeam> kSeams{patch::Settings::ImplicitReversedSeam::Band,
                                                                           patch::Settings::ImplicitReversedSeam::Power};
      changed |= combo("Reversed seam", settings_.implicitReversedSeam, kSeams, kReversedSeamNames);
      ImGui::SetItemTooltip("How the distance from a reversed parabola is made of q, its implicit equation over the\n"
                            "length of its gradient, and delta, how far the point is beyond the strip between the two\n"
                            "ends of the arc, across the axis of the parabola (what keeps the distance from vanishing\n"
                            "on the parabola continued). The note has sqrt(q^2 + delta^2): its second derivative\n"
                            "jumps across the two lines along the axis through the ends of the arc.\n"
                            "Band (the default): that distance, blended into q within a band next to the two lines.\n"
                            "No jump, and the note's distance beyond the band.\n"
                            "Power: (q^p + delta^p)^(1/p). 2 is the note's; a higher power has no jump either, but\n"
                            "makes the distance less sensitive everywhere, and the s of neighbouring sides can stall\n"
                            "(on DoubleVB the patch all but folds with 4).");
      if (settings_.implicitReversedSeam == patch::Settings::ImplicitReversedSeam::Band) {
        changed |= slider("Seam band", settings_.implicitSeamBand, patch::Settings::kMinSeamBand, patch::Settings::kMaxSeamBand, "%.0f deg");
        ImGui::SetItemTooltip("The angle of the band, seen from the arc: the distance is changed where delta is less\n"
                              "than the tangent of it times q. 6 degrees by default. Narrower: nearer the note's\n"
                              "distance, with a steeper change inside the band. Wider: as a power does, the s of\n"
                              "neighbouring sides can stall (DoubleVB folds from about 30 degrees).");
      } else {
        changed |= ImGui::SliderInt("Seam power", &settings_.implicitDeltaPower, patch::Settings::kMinDeltaPower, patch::Settings::kMaxDeltaPower,
                                    "%d", ImGuiSliderFlags_AlwaysClamp);
        // (Even: an odd one counts as the even one above it, and is shown as that.)
        settings_.implicitDeltaPower += settings_.implicitDeltaPower % 2;
        ImGui::SetItemTooltip("The power p: 2 (the note's distance), 4, 6 or 8. With p above 2 the distance is p - 1\n"
                              "times continuously differentiable where delta sets in.");
      }
    }
    changed |= ImGui::Checkbox("Smooth line distance", &settings_.implicitSmoothLines);
    ImGui::SetItemTooltip("The distance from a straight side: from its line, blended into the distance from its\n"
                          "end beyond the end; twice continuously differentiable. Off: the Euclidean distance from\n"
                          "the segment, with which the curvature of the patch jumps along the perpendiculars\n"
                          "through the ends of every straight side.");
  }
  if (section("h: across the side")) {
    hWidthControls();
    if (implied) {
      changed |= slider("Pullback", settings_.implicitPullback, kMinImplicitPullback, kMaxImplicitPullback);
      ImGui::SetItemTooltip("For a side with an h-width below 1: the far sides are taken to be nearer the farther\n"
                            "a point is from the side, so that its h reaches 1 sooner.\n"
                            "2 by default, 0: off. No effect on sides whose h-widths are both 1.\n"
                            "(This is not the drawback of the blend functions.)");
      static const std::vector<patch::Settings::ImplicitFarSides> kFarSides{patch::Settings::ImplicitFarSides::Pullback,
                                                                            patch::Settings::ImplicitFarSides::M8};
      changed |= combo("Far sides", settings_.implicitFarSides, kFarSides, kFarSidesNames);
      ImGui::SetItemTooltip("Which sides the pullback takes as far from a side:\n"
                            "Beyond neighbours (the default): all but the side and its two neighbours.\n"
                            "Beyond two (M8): all but the side and the two sides on either side of it - those more\n"
                            "than two places away around the perimeter, as in \"M8\" of the note. None in a\n"
                            "perimeter of five sides or fewer.\n"
                            "The two differ in this alone.");
      if (model_.loops.size() > 1) {
        static const std::vector<patch::Settings::ImplicitHoleWeight> kHoleWeights{patch::Settings::ImplicitHoleWeight::Partner,
                                                                                   patch::Settings::ImplicitHoleWeight::Square};
        changed |= combo("Hole weight", settings_.implicitHoleWeight, kHoleWeights, kHoleWeightNames);
        ImGui::SetItemTooltip("What a hole counts for in h, with d its distance.\n"
                              "Partner (the default; \"M6\" of the note, which its \"M8\" keeps): 1 / (d (d + r)), as if the hole had a neighbour at the\n"
                              "distance r beyond it, the way a side has its neighbours; h of the hole is 1 - its share\n"
                              "and starts linearly at its edge.\n"
                              "Square, root: 1 / d^2, and h of the hole the square root of 1 - its share (the former form).");
        if (settings_.implicitHoleWeight == patch::Settings::ImplicitHoleWeight::Partner) {
          changed |= slider("Hole partner", settings_.implicitHolePartner, 0.0, patch::Settings::kMaxHolePartner);
          ImGui::SetItemTooltip("r as a multiple of the radius of the hole (of an ellipse: its mean radius). 1 by default.\n"
                                "Smaller: h of the hole starts more level at its edge (0: 1 / d^2 without the root);\n"
                                "larger: more steeply, and its lines crowd there.");
        }
      }
      changed |= slider("Width fade", settings_.implicitCutFade, 0.0, 1.0);
      ImGui::SetItemTooltip("The h-widths taken up gradually. Just below a width of 1 the neighbour is cut, the\n"
                            "piece cut off counts as a side of its own however short it is, and the pullback sets\n"
                            "in in full: h jumps. With a fade above 0 both come in smoothly over the widths from\n"
                            "1 down to 1 - fade; widths below that are as without. 0: off.");
      changed |= ImGui::Checkbox("Corners by angle", &settings_.implicitCornerAngles);
      ImGui::SetItemTooltip("In h, a corner of the perimeter counts by the angle under which the point sees the\n"
                            "corner's two sides (the sine that Wachspress's weights have, taken at the point). A\n"
                            "side seen from beyond its end, or from across the domain, then has less of a share\n"
                            "than one that faces the point. h on the boundary, and s, stay as they are. h loses one\n"
                            "order of smoothness: raise the orders of the line and parabola ends (Smoothness orders)\n"
                          "by one to make up for it. Off by default.");
    }
  }
  if (implied && section("s: along the side")) {
    static const std::vector<patch::Settings::ImplicitS> kSParameters{patch::Settings::ImplicitS::Blended,
                                                                      patch::Settings::ImplicitS::Foot,
                                                                      patch::Settings::ImplicitS::Confocal,
                                                                      patch::Settings::ImplicitS::ConfocalBezier,
                                                                      patch::Settings::ImplicitS::ConfocalShepard,
                                                                      patch::Settings::ImplicitS::Calibrated};
    changed |= combo("s parameter", settings_.implicitS, kSParameters, kImplicitSNames);
    ImGui::SetItemTooltip("What s of a side of the perimeter is:\n"
                          "Blended: d of the previous side / (that + d of the next side). 0 and 1 on the two\n"
                          "neighbours, but on the side itself not the parameter of its curve.\n"
                          "Foot point: that, mixed with the parameter of the point of the side's line or parabola\n"
                          "that the distance is measured to, by the weight\n"
                          "d previous * d next / (d previous * d next + d of the side squared):\n"
                          "on the side s is the parameter of its curve and the s-lines leave it at right angles;\n"
                          "on the two neighbours it is the blended s. The patch keeps its boundary; its interior\n"
                          "changes.\n"
                          "Confocal: as Foot point, with another parameter along a parabolic side - where the side\n"
                          "is met by the parabola through the point that shares its focus and opens the other\n"
                          "way. One expression, with no root to choose; next to the side it is the foot point's.\n"
                          "Confocal (B\u00e9zier): the blended s, corrected only on the sides where it runs badly -\n"
                          "where on the side itself it is far from the side's own parameter (see the limit\n"
                          "below). There s = (1 - w) blended + w confocal, w = 2 blended (1 - blended): the\n"
                          "blended s near the two neighbours, half way to the confocal parameter in the middle.\n"
                          "Confocal (Shepard): s = (tau / d^p + 1 / d next^p) / (1 / d previous^p + 1 / d^p + 1 / d next^p):\n"
                          "0 on the previous side, the confocal parameter tau (as it is) on the side and 1 on the\n"
                          "next, by the distances from the three sides to the power -p (the exponent below). On\n"
                          "the side itself s is its parameter exactly. Only on the sides above the limit below,\n"
                          "as for Confocal (B\u00e9zier); the others keep the blended s.\n"
                          "Calibrated: the blended s with one distance scaled, s = c d previous / (c d previous + d next).\n"
                          "The factor c is a function along the side, taken at the confocal parameter of the\n"
                          "point, and is what makes s the side's parameter on the side. 0 and 1 on the neighbours,\n"
                          "each reached with a slope; no clamp, and nothing to set. For a side that turns far (a U),\n"
                          "where the blended s stalls. On the parabolas that bulge into the domain; straight sides\n"
                          "and reversed parabolas keep the blended s. Twice continuously differentiable, or\n"
                          "more: \"Calibrated s\" under Smoothness orders.");
    if (settings_.implicitS == patch::Settings::ImplicitS::Calibrated && evaluation_ && evaluation_->implicitParameters &&
        !evaluation_->implicitParameters->sideCalibrations.empty() && shown_.implicitS == settings_.implicitS) {
      // Which sides, and how close s is to the parameter on them.
      std::string taken;
      double residual = 0.0;
      const auto& calibrations = evaluation_->implicitParameters->sideCalibrations;
      for (std::size_t side = 0; side < calibrations.size(); ++side) {
        if (!calibrations[side].applied) continue;
        taken += (taken.empty() ? "" : ", ") + std::to_string(side);
        residual = std::max(residual, calibrations[side].residual);
      }
      if (taken.empty()) ImGui::TextWrapped("Calibrated on no side: none is a parabola that bulges into the domain.");
      else ImGui::TextWrapped("Calibrated on side %s, within %.4f.", taken.c_str(), residual);
      ImGui::SetItemTooltip("The sides that take the form, and how far their s is, at worst, from the parameter\n"
                            "of the side on the side itself. The others keep the blended s.");
    }
    const bool bezierS = settings_.implicitS == patch::Settings::ImplicitS::ConfocalBezier;
    const bool shepardS = settings_.implicitS == patch::Settings::ImplicitS::ConfocalShepard;
    if (bezierS || shepardS) {
      changed |= slider("Dev. limit", settings_.implicitDeviationThreshold, 0.0, 1.0);
      ImGui::SetItemTooltip("For every side the blended s is measured on the side itself against the side's own\n"
                            "parameter: the largest difference is its deviation. The sides whose deviation is\n"
                            "above this limit get the confocal parameter (mixed in, or interpolated); the others\n"
                            "keep the blended s. 0.2 by default. 0: every side; 1: none.");
      // Which sides: their deviations, as the patch on screen has them.
      if (evaluation_ && evaluation_->implicitParameters && !evaluation_->implicitParameters->sideDeviations.empty() &&
          shown_.implicitS == settings_.implicitS) {
        const std::vector<double>& deviations = evaluation_->implicitParameters->sideDeviations;
        std::string above, all;
        for (std::size_t side = 0; side < deviations.size(); ++side) {
          char text[32];
          std::snprintf(text, sizeof text, "%s%zu: %.2f", side > 0 ? ", " : "", side, deviations[side]);
          all += text;
          // (Not a reversed parabola, which keeps the blended s whatever its deviation.)
          const bool reversed = evaluation_->simpleDomain && side < evaluation_->simpleDomain->sides.size() &&
                                evaluation_->simpleDomain->sides[side].reversed;
          if (deviations[side] > shown_.implicitDeviationThreshold && !reversed) above += (above.empty() ? "" : ", ") + std::to_string(side);
        }
        ImGui::TextWrapped("Confocal on %s.", above.empty() ? "no side" : ("side " + above).c_str());
        ImGui::SetItemTooltip("The deviation of every side of the perimeter:\n%s", all.c_str());
      }
      if (shepardS) {
        changed |= ImGui::Checkbox("s by arc length", &settings_.implicitArcLength);
        ImGui::SetItemTooltip("The parameter along a parabolic side by arc length: s runs evenly along the side.\n"
                              "Off: the parabola's own parameter, slow around its apex and fast along its legs -\n"
                              "which stretches the patch along a side that turns far (a U).");
        const double minPower = kMinShepardPower, maxPower = kMaxShepardPower;
        changed |= ImGui::SliderScalar("Exponent", ImGuiDataType_Double, &settings_.implicitShepardPower, &minPower, &maxPower,
                                       "%.2f", ImGuiSliderFlags_Logarithmic | ImGuiSliderFlags_AlwaysClamp);
        ImGui::SetItemTooltip("The exponent p of the weights d^-p by which 0, the confocal parameter and 1 are\n"
                              "interpolated, d being the distances from the previous side, the side and the next.\n"
                              "2 by default. Larger: the value of the nearest side holds farther and gives way more\n"
                              "abruptly. Above 1 the s-lines leave the side at right angles; with 1 the neighbours\n"
                              "turn them.");
      }
    } else if (settings_.implicitS != patch::Settings::ImplicitS::Blended && settings_.implicitS != patch::Settings::ImplicitS::Calibrated) {
      changed |= slider("Softness", settings_.implicitFootSoftness, kMinFootSoftness, kMaxFootSoftness);
      ImGui::SetItemTooltip("How softly the parameter along the side is kept within the side beyond its ends -\n"
                            "over a width of this times the distance from the side. 0 clamps it, which leaves a\n"
                            "bend in the s-lines there. 0.5 by default.");
      changed |= ImGui::Checkbox("s by arc length", &settings_.implicitArcLength);
      ImGui::SetItemTooltip("The parameter along a parabolic side by arc length: s runs evenly along the side.\n"
                            "Off: the parabola's own parameter, slow around its apex and fast along its legs -\n"
                            "which stretches the patch along a side that turns far (a U).");
      const double minPower = kMinBlendPower, maxPower = kMaxBlendPower;
      changed |= ImGui::SliderScalar("Blend power", ImGuiDataType_Double, &settings_.implicitBlendPower, &minPower,
                                     &maxPower, "%.2f", ImGuiSliderFlags_Logarithmic | ImGuiSliderFlags_AlwaysClamp);
      ImGui::SetItemTooltip("The exponent k of the weight of the parameter along the side against the blended s,\n"
                            "P^k / (P^k + d^2k): P = the product of the distances from the two neighbours, d = the\n"
                            "distance from the side. 1 by default. Larger: the side's parameter holds farther into\n"
                            "the domain and gives way more abruptly near the neighbours.");
    }
    static const std::vector<patch::Settings::ImplicitReparameterization> kReparameterizations{
        patch::Settings::ImplicitReparameterization::None, patch::Settings::ImplicitReparameterization::Parabola,
        patch::Settings::ImplicitReparameterization::ArcLength, patch::Settings::ImplicitReparameterization::Ribbon};
    changed |= combo("s along side", settings_.implicitReparameterization, kReparameterizations, kReparameterizationNames);
    ImGui::SetItemTooltip("Re-parameterizes the s of every side, whatever it is above: s becomes g(s), with g a\n"
                          "cubic spline of one variable per side, fitted so that on the side itself s is\n"
                          "Side's curve: the parameter of the side's own line or parabola;\n"
                          "Arc length: the arc length along the side;\n"
                          "Ribbon: the parameter of the boundary curve of the ribbon there (what the harmonic s has).\n"
                          "On the two neighbours s stays 0 and 1; inside, the s-lines are the same lines with\n"
                          "other values. A side whose s does not rise all along it, or stalls so that no such\n"
                          "function comes within 0.02 of the parameter wanted, keeps its s.");
    if (settings_.implicitReparameterization != patch::Settings::ImplicitReparameterization::None && evaluation_ &&
        evaluation_->implicitParameters && !evaluation_->implicitParameters->sideSplines.empty() &&
        shown_.implicitReparameterization == settings_.implicitReparameterization) {
      const auto& splines = evaluation_->implicitParameters->sideSplines;
      std::string kept, all;
      double worst = 0;
      for (std::size_t side = 0; side < splines.size(); ++side) {
        char text[48];
        if (splines[side].applied) {
          std::snprintf(text, sizeof text, "%s%zu: %.4f", side > 0 ? ", " : "", side, splines[side].residual);
          worst = std::max(worst, splines[side].residual);
        } else {
          std::snprintf(text, sizeof text, "%s%zu: kept", side > 0 ? ", " : "", side);
          kept += (kept.empty() ? "" : ", ") + std::to_string(side);
        }
        all += text;
      }
      if (kept.empty()) ImGui::TextWrapped("Every side, within %.4f.", worst);
      else ImGui::TextWrapped("Not side %s (its s stalls or falls along it); the others within %.4f.", kept.c_str(), worst);
      ImGui::SetItemTooltip("How far s is on each side, at worst, from the parameter wanted (the residual of the fit):\n%s", all.c_str());
    }
  }
  if (implied && section("Smoothness orders")) {
    const char* const kOrderTip =
        "A blend of order k uses the step polynomial of degree 2k + 1 and is k times continuously\n"
        "differentiable where it starts and ends. Higher: smoother there, steeper in between.";
    changed |= ImGui::SliderInt("Line ends", &settings_.implicitLineOrder, 1, patch::Settings::kMaxBlendOrder, "%d",
                                ImGuiSliderFlags_AlwaysClamp);
    ImGui::SetItemTooltip("The blend at the end of a straight side, with the smooth line distance (2 by default).\n%s", kOrderTip);
    changed |= ImGui::SliderInt("Parabola ends", &settings_.implicitParabolaOrder, 1, patch::Settings::kMaxBlendOrder, "%d",
                                ImGuiSliderFlags_AlwaysClamp);
    ImGui::SetItemTooltip("The blend at the end of a parabola, with the algebraic or the radial distance (2 by default).\n%s",
                          kOrderTip);
    changed |= ImGui::SliderInt("Width fade##order", &settings_.implicitCutFadeOrder, 1, patch::Settings::kMaxBlendOrder, "%d",
                                ImGuiSliderFlags_AlwaysClamp);
    ImGui::SetItemTooltip("The gradual take-up of the h-widths, with a width fade above 0 (1 by default).\n%s", kOrderTip);
    ImGui::BeginDisabled(settings_.implicitS != patch::Settings::ImplicitS::Calibrated);
    changed |= ImGui::SliderInt("Calibrated s##order", &settings_.implicitCalibrationOrder, 2, patch::Settings::kMaxCalibrationOrder, "%d",
                                ImGuiSliderFlags_AlwaysClamp);
    ImGui::EndDisabled();
    ImGui::SetItemTooltip("With the s parameter \"Calibrated\": how many times continuously differentiable its factor\n"
                          "is as a function of the confocal parameter, and with it s where the distances are as\n"
                          "smooth (2 by default). It sets the spline through the samples of the factor along the\n"
                          "side - cubic for 2, quintic for 3 and 4 (four continuous derivatives), of degree 7 for\n"
                          "5 and 6 (six) - and the order of the levelling of the confocal parameter beyond the ends\n"
                          "of the side.");
  }
  if (section("Deformation")) {
    changed |= ImGui::Checkbox("Deform parameters", &settings_.deformParameters);
    ImGui::SetItemTooltip("libcdgbs's deformation of the distance parameter h: on the sides whose ribbons have more\n"
                          "control points than their degree plus one, h leaves the boundary slower or faster in the\n"
                          "middle of the side, and as before at its ends. Off: the local parameters as they are.");
    if (settings_.deformParameters) {
      const bool wasPerSide = settings_.deformPerSide;
      ImGui::BeginDisabled(settings_.deformPerSide);
      changed |= slider("Deformation", settings_.deformValue, kMinDeformValue, kMaxDeformValue);
      ImGui::EndDisabled();
      ImGui::SetItemTooltip("-0.25: h leaves the middle of a side at a quarter of the speed\n"
                            "0: at half the speed (libcdgbs's default)\n"
                            "0.5: no change\n1: at one and a half times the speed");
      changed |= ImGui::Checkbox("Per side", &settings_.deformPerSide);
      ImGui::SetItemTooltip("A value for every side; then any side can be deformed, whatever its ribbon\n"
                            "(0.5 leaves a side as it is). A closed side - a hole without corners - is\n"
                            "deformed in h alone, all around it the way another side is in its middle.");
      // The values per side start from the ones in effect.
      if (settings_.deformPerSide && !wasPerSide && evaluation_) settings_.deformValues = evaluation_->deformValues;
      if (settings_.deformPerSide && evaluation_) {
        // Sides without a value of their own (the number of sides can change,
        // with the type) take the value in effect.
        for (std::size_t i = settings_.deformValues.size(); i < evaluation_->deformValues.size(); ++i)
          settings_.deformValues.push_back(evaluation_->deformValues[i]);
        settings_.deformValues.resize(evaluation_->deformValues.size());
        ImGui::PushID("deformation per side");
        for (std::size_t i = 0; i < settings_.deformValues.size(); ++i) {
          const std::string label = "Side " + std::to_string(i);
          changed |= slider(label.c_str(), settings_.deformValues[i], kMinDeformValue, kMaxDeformValue);
        }
        if (ImGui::Button("Set all to the value above")) {
          std::fill(settings_.deformValues.begin(), settings_.deformValues.end(), settings_.deformValue);
          changed = true;
        }
        ImGui::PopID();
      }
    }
  }
  if (changed) evaluate(patch::Change::Everything);
  ImGui::PopID();
}

// How the file is read: which sides it has and how its ribbons agree at the
// corners.  At the top of the Ribbons tab.
void Multisided::inputControls() {
  const bool open = section("Input");
  ImGui::SetItemTooltip("How the file is read: which of its sides are joined into one, and how its ribbons are\n"
                        "made to agree at the corners. Changing any of these reads the file again: what was\n"
                        "edited since it was opened is lost.");
  if (!open) return;
  ImGui::PushID("input");
  // Not a setting of the patch but of how its file is read: the file is
  // read again, and what follows knows only the sides as read.
  bool merge = mergeSmoothCorners_;
  ImGui::BeginDisabled(!lastFile_.has_value());
  if (ImGui::Checkbox("Merge smooth corners", &merge)) setMergeSmoothCorners(merge, mergeAngle_, mergeContinuity_, true);
  ImGui::EndDisabled();
  ImGui::SetItemTooltip("Sides that join smoothly are read as ONE side, and a hole without a corner as one\n"
                        "closed side; the patch, its control nets and everything else then know only these.\n"
                        "(A hole that keeps a corner keeps three sides.)\n"
                        "Changing this reads the file again: what was edited since it was opened is lost.");
  // The file is read again when the slider is let go, not while it moves.
  double angle = mergeAngleEdit_.value_or(mergeAngle_);
  ImGui::BeginDisabled(!lastFile_.has_value() || !mergeSmoothCorners_);
  if (slider("Corner angle", angle, 0.0, patch::kMaxMergeAngle, "%.2f deg")) mergeAngleEdit_ = angle;
  const bool released = ImGui::IsItemDeactivatedAfterEdit(), done = ImGui::IsItemDeactivated();
  ImGui::EndDisabled();
  ImGui::SetItemTooltip("A corner is smooth if the boundary turns by less than this angle there (Ctrl+click, on\n"
                        "a Mac Cmd+click, to type a value).\n"
                        "Changing this reads the file again: what was edited since it was opened is lost.");
  if (done) {
    const std::optional<double> wanted = mergeAngleEdit_;
    mergeAngleEdit_.reset();
    if (released && wanted) setMergeSmoothCorners(mergeSmoothCorners_, *wanted, mergeContinuity_, true);
  }
  // (In the order C1, C0, C2: the default first.)
  static const int kContinuityOfChoice[] = {1, 0, 2};
  int joints = mergeContinuity_ == 1 ? 0 : mergeContinuity_ == 0 ? 1 : 2;
  ImGui::BeginDisabled(!lastFile_.has_value() || !mergeSmoothCorners_);
  if (ImGui::Combo("Joints", &joints, "C1\0C0\0C2\0"))
    setMergeSmoothCorners(mergeSmoothCorners_, mergeAngle_, kContinuityOfChoice[joints], true);
  ImGui::EndDisabled();
  ImGui::SetItemTooltip("How the sides are joined where a corner is merged.\n"
                        "C1: the control points at the joint are dropped and the side is smooth along its\n"
                        "length. It is the sides of the file only if they were C1 there; otherwise it passes\n"
                        "near them - a kink is smoothed away, a joint of unequal tangents moves a little.\n"
                        "C0: every control point is kept. The side is exactly the sides of the file, kink\n"
                        "and all, and the patch has a crease running in from the joint.\n"                            "C2: as C1, and the two columns of control points next to the joint become one, so\n"
                        "that the side is C2 along its length. It is the sides of the file where they were C2;\n"
                        "otherwise it moves further from them than with C1. (Sides of degree 2: as C1.)\n"
                        "Changing this reads the file again: what was edited since it was opened is lost.");
  ImGui::PopID();
  cornerControls();
}

// The control points and nets: how much of the nets of the patch, then the
// other nets this patch has.  (Those have their switches where they are
// worked with, too: these are the same.)
void Multisided::controlStructureSection() {
  ImGui::PushID("control structure");
  {
    static constexpr const char* kLevels[] = {"Hidden", "Boundary control polygons", "Full"};
    // (Inner rows exist unless the type works from the boundary curves alone.)
    const int levels = patch::fromBoundaryCurves(settings_.type) ? 2 : 3;
    const int level = controlNetLevel();
    if (ImGui::BeginCombo("Control nets", kLevels[level])) {
      for (int i = 0; i < levels; ++i)
        if (ImGui::Selectable(kLevels[i], i == level) && i != level) setControlNetLevel(i);
      ImGui::EndCombo();
    }
    ImGui::SetItemTooltip("The control points and control nets of the patch:\n"
                          "none of them; the control polygons of the boundary curves only, which keeps the\n"
                          "boundary editable and the picture clear; or all rows.\n"
                          "The other nets, below, have switches of their own.");

    // The other nets: each on its own, whatever the choice above.  (With all
    // of the control structure off by the style, none of them is on screen.)
    const bool awake = style.handles;
    const patch::Evaluation* e = hasPatch_ ? evaluation_.get() : nullptr;
    if (e && e->templateNet) {
      bool on = awake && showTemplateNet_;
      if (ImGui::Checkbox("Template net", &on)) {
        wakeControlStructure();
        showTemplateNet_ = on;
        showTemplateNet();
      }
      ImGui::SetItemTooltip("The control net of the template, whose interior points can be dragged");
    }
    if (e && e->derivedNet) {
      bool on = awake && showDerivedNet_;
      if (ImGui::Checkbox("S-patch net", &on)) {
        wakeControlStructure();
        showDerivedNet_ = on;
        controls_->setDerivedNet(e, showDerivedNet_);
        requestRedraw();
      }
      ImGui::SetItemTooltip("The control net of the S-patch that follows from the control points (also in the Patch tab)");
    }
    const bool constrainable = e && std::any_of(e->constraints.begin(), e->constraints.end(),
                                                [](const patch::Evaluation::Constraint& c) { return c.unavailable.empty(); });
    if (constrainable) {
      const auto selected = selectedControlVector();
      bool vectorsOn = awake && showVectors_;
      if (ImGui::Checkbox("Control vectors", &vectorsOn)) {
        wakeControlStructure();
        showVectors_ = vectorsOn;
        showControlVectors(selected);
      }
      ImGui::SetItemTooltip("The control vectors of constrained ribbons (also in the Ribbons tab, with their settings)");
      ImGui::BeginDisabled(std::none_of(e->constraints.begin(), e->constraints.end(),
                                        [](const patch::Evaluation::Constraint& c) { return !c.net[0].empty(); }));
      bool inputOn = awake && showInputRibbons_;
      if (ImGui::Checkbox("Input ribbons", &inputOn)) {
        wakeControlStructure();
        showInputRibbons_ = inputOn;
        showInputRibbons();
      }
      ImGui::EndDisabled();
      ImGui::SetItemTooltip("The ribbons as given of the sides that are scaled or sheared, with all their rows\n"
                            "(also in the Ribbons tab)");
    }
  }
  ImGui::Checkbox("Tap selects", &editor.clickSelects);
  ImGui::SetItemTooltip("Select and drag with a plain click or tap, without holding Shift");
  ImGui::PopID();
}

void Multisided::showSection() {
  ImGui::PushID("show");

  // (A Generalized Bezier net has no ribbons of its own, and some patches
  // take the boundary curves alone.)
  const bool hasRibbons = patch::hasRibbonSurfaces(settings_.type);
  ImGui::BeginDisabled(!hasRibbons);
  bool ribbons = ImGui::Checkbox("Ribbon surfaces", &showRibbonSurfaces_);
  if (showRibbonSurfaces_ && hasRibbons) ribbons |= slider("Ribbon length", ribbonLength_, 0.05, 1.0);
  if (ribbons) showRibbons();
  ImGui::EndDisabled();

  ImGui::Checkbox("Boundary curves", &showCurves_);

  ImGui::Checkbox("Domain window", &showDomain_);
  ImGui::SameLine();
  ImGui::Checkbox("Messages", &messages_.shown);
  ImGui::PopID();
}

// The medial template and what it can be compared with, on the surface and in
// the domain: in the Inspect tab, for the patches over the curved domain.
void Multisided::medialTemplateControls() {
  ImGui::PushID("medial template");
  const auto templatesBefore =
      std::make_tuple(showSurfaceTemplate_, showDomainTemplate_, templateDepth_, templateOfPatch_, overlays3d_, overlays2d_);
  // The template and what it can be compared with, each on the surface (3D)
  // and in the domain (2D) on its own.
  bool templates = false;
  const int shownDepth = hasTemplateNet() && templateOfPatch_ ? settings_.patchDepth : templateDepth_;
  if (ImGui::BeginTable("medial", 3, ImGuiTableFlags_SizingFixedFit)) {
    ImGui::TableNextRow();
    ImGui::TableNextColumn();
    ImGui::TextUnformatted("Overlay");
    ImGui::TableNextColumn();
    ImGui::TextUnformatted("3D");
    ImGui::SetItemTooltip("On the surface");
    ImGui::TableNextColumn();
    ImGui::TextUnformatted("2D");
    ImGui::SetItemTooltip("In the domain");
    const auto row = [&templates](const char* label, const char* tip, bool& on3d, bool& on2d) {
      ImGui::PushID(label);
      ImGui::TableNextRow();
      ImGui::TableNextColumn();
      ImGui::AlignTextToFramePadding();
      ImGui::Text("  %s", label);
      ImGui::SetItemTooltip("%s", tip);
      ImGui::TableNextColumn();
      templates |= ImGui::Checkbox("##3d", &on3d);
      ImGui::TableNextColumn();
      templates |= ImGui::Checkbox("##2d", &on2d);
      ImGui::PopID();
    };
    row("Template", "The medial template of the depth shown, in the colours of its classes",
        showSurfaceTemplate_, showDomainTemplate_);
    row("Parametric MAT", "The parametric medial axis of the domain as traced, which the templates are built on",
        overlays3d_.medialAxis, overlays2d_.medialAxis);
    // (A template of depth 2 has no previous depth.)
    ImGui::BeginDisabled(shownDepth <= 2);
    row("Previous depth", "The template of the depth before the one shown, fainter\n(a template of depth 2 has none)",
        overlays3d_.previousDepth, overlays2d_.previousDepth);
    ImGui::EndDisabled();
    row("Base (depth 2)", "The template of depth 2, which the deeper ones refine: fainter and thinner",
        overlays3d_.base, overlays2d_.base);
    row("At blend maxima", "The template with every interior vertex moved to the maximum of its blending\n"
                           "function in a template patch: where the smoothing of the interior control points\n"
                           "takes it to be (Patch tab, \"Weights at\"). Drawn like the template.",
        overlays3d_.atMaxima, overlays2d_.atMaxima);
    // (A template patch takes a depth of 4 or more, and so does its fit.)
    ImGui::BeginDisabled(shownDepth < 4);
    row("Fitted to domain", "The template with its vertices where the control net of the domain has them in the\n"
                            "basis of the template patch (Patch tab, \"Weights at: Fit to domain with template\n"
                            "basis\"). Its outer rows may leave the domain. Drawn like the template.",
        overlays3d_.atDomainFit, overlays2d_.atDomainFit);
    ImGui::EndDisabled();
    row("At basis nodes", "The template with every vertex at the node of its basis function: along its side the\n"
                          "Greville abscissa of its column, across h = 1 / depth for row 1 (Patch tab,\n"
                          "\"Weights at: Basis nodes\"). Drawn like the template.",
        overlays3d_.atNodes, overlays2d_.atNodes);
    ImGui::EndTable();
  }
  if (wantedTemplateDepth() > 0) {
    // A patch with a template shows the one it is built on, unless another
    // depth is asked for.
    if (hasTemplateNet()) {
      templates |= ImGui::Checkbox("Template of the patch", &templateOfPatch_);
      ImGui::SetItemTooltip("On: the template the patch is built on (\"Template depth\" in the Patch tab).\n"
                            "Off: the template of the depth chosen below, from 2, to look at;\n"
                            "the patch stays as it is.");
    }
    if (!hasTemplateNet() || !templateOfPatch_) {
      templates |= ImGui::SliderInt("Shown depth", &templateDepth_, kMinShownDepth, kMaxShownDepth, "%d",
                                    ImGuiSliderFlags_AlwaysClamp);
      ImGui::SetItemTooltip("Depth of the medial template that is drawn (and the previous depth is the one before it):\n"
                            "2 is the base template, which the deeper ones refine");
    }
  }
  if (templates) {
    setTemplateSettings(settings_);
    // A template that cannot be built: the switches go back to what is shown.
    if (isCurvedDomain() && !evaluate(patch::Change::Everything)) {
      std::tie(showSurfaceTemplate_, showDomainTemplate_, templateDepth_, templateOfPatch_, overlays3d_,
               overlays2d_) = templatesBefore;
      setTemplateSettings(settings_);
    }
  }
  ImGui::PopID();
}

bool Multisided::levelControls(const char* label, Levels& levels, std::array<char, 128>& text) {
  ImGui::PushID(label);
  bool changed = ImGui::SliderInt(label, &levels.count, 0, kMaxIsolines, "%d", ImGuiSliderFlags_AlwaysClamp);
  if (ImGui::InputTextWithHint("##list", "or values, e.g. 0.1 0.25 0.5", text.data(), text.size())) {
    levels.list = text.data();
    changed = true;
  }
  if (!levels.list.empty() && parseLevels(levels.list).empty()) ImGui::TextDisabled("(no numbers in the list)");
  ImGui::PopID();
  return changed;
}

void Multisided::inspectTab() {
  ImGui::PushID("inspect");
  const patch::Evaluation& e = *evaluation_;
  bool changed = false;

  ImGui::Checkbox("Pick & Examine", &examine_);
  ImGui::SetItemTooltip("Click a point of the surface or of the domain\nto see the values of the fields there");

  if (section("Iso-lines")) {
    ImGui::TextUnformatted("Drawn in:");
    ImGui::SameLine();
    ImGui::Checkbox("3D", &showSurfaceIso_);
    ImGui::SetItemTooltip("On the surface");
    ImGui::SameLine();
    ImGui::Checkbox("2D", &showDomainIso_);
    ImGui::SetItemTooltip("In the Domain window (also switched there)");

    const int sides = sideCount(e);
    changed |= ImGui::SliderInt("Side", &inspector_.side, 0, std::max(sides - 1, 0), "%d", ImGuiSliderFlags_AlwaysClamp);
    ImGui::SetItemTooltip("The side whose parameters and blends are shown\n(Shift+Left / Shift+Right: the previous / the next one)");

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
      // What the implicit local parameters are formed from.
      if (e.has(patch::FieldId::Distance)) {
        changed |= scopeRow(kFieldNames[int(FieldType::Distance)].label, inspector_.distance,
                            "Implicit parameters: the distance of a point from the side's curve in the\n"
                            "simplified domain - its straight line or parabola, a hole's circle or ellipse -,\n"
                            "measured as Distance and Hole distance in the Parameters tab say. s is formed from the\n"
                            "distances of the two neighbours: d of the previous / (that + d of the next);\n"
                            "with the s parameter Foot point, mixed with the parameter of the nearest\n"
                            "point of the side, the more the smaller the side's own d is.");
        changed |= scopeRow(kFieldNames[int(FieldType::ViewDistance)].label, inspector_.viewDistance,
                            "Implicit parameters: the distances that the h of the SELECTED side is formed\n"
                            "from - as d-lines, but its neighbours are cut in two at its h-widths, and the\n"
                            "far sides are nearer by the pullback.\n"
                            "side: from the side itself; -1, +1: from the previous and from the next side -\n"
                            "where an h-width has cut it, from the piece next to the selected side, which\n"
                            "is the neighbour in the formula; all: from every curve, the far pieces and\n"
                            "the holes included.");
        changed |= scopeRow(kFieldNames[int(FieldType::ViewWeight)].label, inspector_.viewWeight,
                            "Implicit parameters: the weights that the h of the SELECTED side is formed from,\n"
                            "as shares of their sum: of a piece of the perimeter 1 / (d of the piece before\n"
                            "it * its d) - the weight of the corner it starts at -, of a hole 1 / (d (d + r))\n"
                            "or 1 / d^2 (Hole weight, Parameters tab), with the distances of the row above.\n"
                            "h = 1 - (w of the side + w of the next piece); of a hole 1 - w of the hole (with the\n"
                            "weight 1 / d^2: the square root of that).\n"
                            "side, -1, +1, all: the curves, as in the row above.");
      }
      ImGui::EndTable();
    }
    // The distances as functions of the whole plane (in the Domain window).
    if (e.has(patch::FieldId::Distance)) {
      bool beyond = ImGui::Checkbox("Sectors", &showSectors_);
      ImGui::SetItemTooltip("In the Domain window: the sectors of the plane in which the distance from the SELECTED\n"
                            "side's curve is formed in one way each, in colours (listed below), and the lines\n"
                            "between them. Dark lines separate two sectors; grey ones mark a change within one: the\n"
                            "two lines along the axis of a reversed parabola through the ends of its arc (beyond\n"
                            "them delta sets in, see Reversed seam), and the line of a straight side beyond its\n"
                            "ends (the smooth line distance is blended there).\n"
                            "The distance is smooth across every one of these lines, to the order chosen under\n"
                            "Parameters; what changes is the formula. With the Euclidean distance a parabola has\n"
                            "just the normals at its two ends.");
      ImGui::SameLine();
      beyond |= ImGui::Checkbox("Lines outside", &showOutsideIso_);
      ImGui::SetItemTooltip("In the Domain window: the d-lines and the lines of d for h that are shown, carried on\n"
                            "out of the domain (and into its holes), with the levels continued in the same steps.\n"
                            "The distances are functions of the whole plane; a curve of the domain shapes the\n"
                            "parameters by how its distance behaves over the domain, which is easier to judge\n"
                            "with the whole picture.");
      if (showSectors_ || showOutsideIso_) {
        beyond |= ImGui::SliderScalar("Margin", ImGuiDataType_Double, &outsideMargin_, &kMinOutsideMargin, &kMaxOutsideMargin,
                                      "%.2f", ImGuiSliderFlags_AlwaysClamp | ImGuiSliderFlags_Logarithmic);
        ImGui::SetItemTooltip("How far around the domain the sectors and the lines are drawn, as a share of the\n"
                              "domain's larger extent");
      }
      if (beyond) {
        changed = true;
        fitDomain_ = true;  // the picture is a larger or a smaller one now
      }
      if (showSectors_) {
        ImGui::Indent();
        const float side = ImGui::GetTextLineHeight();
        for (std::size_t zone = 0; zone < kZoneNames.size(); ++zone) {
          if (!zonesShown_[zone]) continue;
          const ZoneName& name = kZoneNames[zone];
          ImGui::PushID(int(zone));
          ImGui::ColorButton("##sector", ImVec4(name.r, name.g, name.b, 1.0f),
                             ImGuiColorEditFlags_NoTooltip | ImGuiColorEditFlags_NoDragDrop | ImGuiColorEditFlags_NoPicker,
                             ImVec2(side, side));
          ImGui::PopID();
          ImGui::SameLine();
          ImGui::TextUnformatted(name.label);
        }
        ImGui::Unindent();
      }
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
  }
  if (section("Iso-line levels", false)) {
    changed |= levelControls("h", inspector_.hLevels, levelText_[0]);
    changed |= levelControls("s", inspector_.sLevels, levelText_[1]);
    changed |= levelControls("Blends", inspector_.blendLevels, levelText_[2]);
    changed |= levelControls("Deficiency", inspector_.deficiencyLevels, levelText_[3]);
    if (e.has(patch::FieldId::Distance)) {
      changed |= levelControls("Distances", inspector_.distanceLevels, levelText_[4]);
      changed |= levelControls("Weights", inspector_.weightLevels, levelText_[5]);
    }
  }
  ImGui::PopID();
  if (changed) inspectorChanged();
  // (Last: showing a template may evaluate the patch anew.)
  if (isCurvedDomain() && section("Medial template")) medialTemplateControls();
}

void Multisided::displaySection() {
  // (Without the panel's "Control net" checkbox: "Control structure" below has that.)
  af::panels::display(style, kSurfaceFields, false, &scene);
  if (const DistortionName* shown = style.shading == af::Shading::Field ? distortionName(style.field) : nullptr) {
    const char* map = shown->ofSide ? "The map from the domain to (s, h) of the selected side (Inspect tab)"
                                    : "The patch as a map from its domain";
    if (!distortionProblem_.empty()) ImGui::TextWrapped("No map: %s.", distortionProblem_.c_str());
    else if (shown->measure == patch::Distortion::Conformal)
      ImGui::TextWrapped("%s: (s1 / s2 + s2 / s1) / 2 of its two stretches s1, s2. 1 where angles are kept.", map);
    else
      ImGui::TextWrapped("%s, scaled to the area of the domain: E = (s - 1)^2 + (1 / s - 1)^2 of its two stretches, "
                         "added; shown as log10(1 + E). 0 (blue) where lengths are kept.", map);
    ImGui::SetItemTooltip("A distortion map, shown in the domain as well. Per triangle, from the corners of the\n"
                          "triangle in the domain and in the image; at a vertex the mean over its triangles.\n"
                          "Of the parameters of a side: grey where h of the side is above 0.95, where its\n"
                          "ribbon has no weight and the map means nothing.");
  }
  applyTransparency();
  ImGui::Checkbox("Transparent (T)", &transparent_);
  ImGui::SetItemTooltip("See through the surface, to what is behind and inside it");
  if (transparent_) {
    af::panels::opacity("Opacity", opacity_);
    ImGui::SetItemTooltip("Opacity of the surface while it is transparent");
  }
  applyTransparency();
}

void Multisided::appearanceSection() {
  ImGui::PushID("appearance");
  af::panels::markers(style);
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
    // Of the implicit local parameters.
    af::panels::color("d", look_.fieldColors[int(FieldType::Distance)]);
    ImGui::SameLine();
    af::panels::color("d for h", look_.fieldColors[int(FieldType::ViewDistance)]);
    ImGui::SameLine();
    af::panels::color("w for h", look_.fieldColors[int(FieldType::ViewWeight)]);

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

void Multisided::selectionPanel() {
  ImGui::Separator();
  ImGui::PushID("editing");
  if (const std::optional<patch::Handle> selected = selectedControlPoint()) {
    const patch::Handle& h = *selected;
    if (h.kind == patch::Handle::Center) ImGui::TextUnformatted("Central control point");
    else if (h.kind == patch::Handle::Midpoint) ImGui::TextUnformatted("Central point of the patch");
    else if (h.kind == patch::Handle::Net) {
      // A point of an S-patch net, by its index.
      std::string index;
      for (int entry : model_.spatch->indices[std::size_t(h.column)]) index += (index.empty() ? "" : " ") + std::to_string(entry);
      ImGui::Text("Control point (%s)", index.c_str());
    }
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
        patch::moveControlVector(model_, *evaluation_, vector->first, vector->second, p, pinnedEnds_);
      });
    } else {
      std::array<double, 2> values{v.alpha, v.beta};
      if (ImGui::InputScalarN("alpha, beta", ImGuiDataType_Double, values.data(), 2, nullptr, nullptr, "%.5g"))
        constrain([&] {
          patch::setControlValues(model_, *evaluation_, vector->first, v.s, values[0], values[1], pinnedEnds_);
        });
      ImGui::SetItemTooltip("The scaling and the shearing of the cross-derivative there");
    }
  } else {
    ImGui::TextDisabled(showVectors_ ? "Shift-click a control point or the tip\nof a control vector to edit it."
                                     : "Shift-click a control point to edit it.");
  }
  ImGui::PopID();
}

void Multisided::domainWindow() {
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
    // The simplified domain set by hand.
    ImGui::SameLine();
    ImGui::BeginDisabled(!domainEditable());
    ImGui::Checkbox("Edit", &editDomain_);
    ImGui::EndDisabled();
    ImGui::SetItemTooltip("%s", domainEditable()
                                    ? "Set the lines, parabolas, circles and ellipses of the simplified domain by hand:\n"
                                      "Shift-drag a handle. Squares are the corners, dots the middle control points of the\n"
                                      "sides (hollow: a straight side, which becomes a parabola when its dot is drawn into the\n"
                                      "domain, and straight again when the dot is put back on the chord), and a hole has its\n"
                                      "centre and the ends of its two axes: of a circle the point to its right sets the radius\n"
                                      "and the point above it makes it an ellipse; of an ellipse each sets the length of its\n"
                                      "axis and turns it, and axes left nearly equal make the circle again.\n"
                                      "A position that would not bound a domain is not taken.\n"
                                      "The curves then stay as set while the patch is edited; Reset fits them again."
                                    : "The simplified domain can be set by hand: switch on Simplified domain (Domain tab)\n"
                                      "or the implicit parameters (Parameters tab) first.");
    // (A row of its own, while there is something to say: the window need not be wide.)
    if ((editDomain_ && domainEditable()) || settings_.simpleDomainShape) {
      ImGui::BeginDisabled(!settings_.simpleDomainShape);
      if (ImGui::SmallButton("Reset")) resetDomainShape();
      ImGui::EndDisabled();
      ImGui::SetItemTooltip("Back to the fitted lines, parabolas, circles and ellipses");
      ImGui::SameLine();
      ImGui::TextDisabled("%s", !settings_.simpleDomainShape ? "fitted; Shift-drag a handle"
                                : editDomain_             ? "set by hand; Shift-drag a handle"
                                                          : "set by hand");
    }
    domainHovered_ = viewWidget(domainView_, kDomainBackground, [this](af::Renderer& renderer) {
      domainScene_.draw(renderer, domainView_, domainStyle_);
    });
    if (fitDomain_) {  // after viewWidget(): the view's rectangle is known
      setDomainCamera();
      fitDomain_ = false;
    }
    domainEditing();
  } else {
    finishDomainDrag();  // (folded while a handle of the domain was held)
    ImGui::End();
    return;
  }
  {
    // Number the sides at the middle of their outline.
    ImDrawList* drawList = ImGui::GetWindowDrawList();
    const bool marked = !sideMark_->bounds().empty();
    // (The number of the selected side in a light tone of the side's colour.)
    const af::Vec3 markTone = Look::light(selectedSideColor() / 0.85);
    const ImU32 markText = IM_COL32(int(255 * std::min(markTone.x(), 1.0)), int(255 * std::min(markTone.y(), 1.0)),
                                    int(255 * std::min(markTone.z(), 1.0)), 255);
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
                        marked && int(i) == inspector_.side ? markText : IM_COL32(240, 240, 240, 255),
                        label.c_str());
    }
  }
  ImGui::End();
}

// The handles of the simplified domain in the Domain window, and the drag that moves one
// (after viewWidget(): the view has its rectangle, and the pointer is known to be over it or not).
void Multisided::domainEditing() {
  const bool active = editDomain_ && domainEditable() && !lifted_;
  if (!active) {
    finishDomainDrag();
    return;
  }
  const ImGuiIO& io = ImGui::GetIO();
  const auto pixelOf = [this](const af::Vec2& at) {
    const af::Vec3 pixel = domainView_.project({at.x(), at.y(), 0.0});
    return ImVec2(float(pixel.x()), float(pixel.y()));
  };
  // The handle under the pointer: the nearest within a few pixels.
  constexpr float kReach = 9.0f;
  std::vector<DomainHandle> handles = domainHandles();
  std::optional<std::size_t> hovered;
  if (domainHovered_ || draggedDomainHandle_) {
    float nearest = kReach;
    for (std::size_t i = 0; i < handles.size(); ++i) {
      const ImVec2 pixel = pixelOf(handles[i].at);
      const float distance = std::hypot(pixel.x - io.MousePos.x, pixel.y - io.MousePos.y);
      if (distance <= nearest) {
        nearest = distance;
        hovered = i;
      }
    }
  }
  // Shift-drag, as the control points of the patch are dragged (a plain drag moves the view).
  if (domainHovered_ && hovered && io.KeyShift && ImGui::IsMouseClicked(ImGuiMouseButton_Left)) {
    draggedDomainHandle_ = {handles[*hovered].kind, handles[*hovered].index};
    domainDragMoved_ = false;
    domainShapeBeforeDrag_ = shown_.simpleDomainShape;
  }
  if (draggedDomainHandle_ && !ImGui::IsMouseDown(ImGuiMouseButton_Left)) {
    finishDomainDrag();
    handles = domainHandles();
  }
  if (draggedDomainHandle_ && (io.MouseDelta.x != 0.0f || io.MouseDelta.y != 0.0f)) {
    // Where the pointer is in the plane of the domain (the view looks straight down on it).
    const af::Ray ray = domainView_.ray({io.MousePos.x, io.MousePos.y});
    if (ray.direction.z() != 0.0) {
      const af::Vec3 at = ray.origin - ray.direction * (ray.origin.z() / ray.direction.z());
      // (Refused where the curves would not bound a domain: the handle stays, the reason is told.)
      if (moveDomainHandle(draggedDomainHandle_->first, draggedDomainHandle_->second, {at.x(), at.y()}, true)) domainDragMoved_ = true;
      handles = domainHandles();
      requestRedraw();
    }
  }

  // Drawn over the view: the control polygons of the parabolas, then the handles.
  ImDrawList* drawList = ImGui::GetWindowDrawList();
  const af::Rect& rect = domainView_.rect;
  drawList->PushClipRect({rect.x, rect.y}, {rect.x + rect.w, rect.y + rect.h}, true);
  const ImU32 rim = IM_COL32(20, 20, 20, 255), fill = IM_COL32(250, 250, 250, 255), lit = IM_COL32(255, 170, 40, 255),
              polygon = IM_COL32(60, 60, 60, 160);
  if (domainEditable()) {
    const patch::Settings::SimpleDomainShape shape = domainShape();
    for (const auto& side : shape.sides)
      if (side.parabola) {
        const ImVec2 points[3] = {pixelOf(side.points[0]), pixelOf(side.points[1]), pixelOf(side.points[2])};
        drawList->AddPolyline(points, 3, polygon, ImDrawFlags_None, 1.0f);
      }
    // (The two half axes of a hole, to their handles.)
    for (const DomainHandle& handle : handles)
      if ((handle.kind == DomainHandle::Kind::Radius || handle.kind == DomainHandle::Kind::OtherRadius) && handle.index < shape.holes.size())
        drawList->AddLine(pixelOf(shape.holes[handle.index].center), pixelOf(handle.at), polygon, 1.0f);
  }
  for (std::size_t i = 0; i < handles.size(); ++i) {
    const DomainHandle& handle = handles[i];
    const ImVec2 at = pixelOf(handle.at);
    const bool held = draggedDomainHandle_ && draggedDomainHandle_->first == handle.kind && draggedDomainHandle_->second == handle.index;
    const ImU32 colour = held || (!draggedDomainHandle_ && hovered && *hovered == i) ? lit : fill;
    if (handle.kind == DomainHandle::Kind::Corner) {
      drawList->AddRectFilled({at.x - 4.5f, at.y - 4.5f}, {at.x + 4.5f, at.y + 4.5f}, colour);
      drawList->AddRect({at.x - 4.5f, at.y - 4.5f}, {at.x + 4.5f, at.y + 4.5f}, rim, 0.0f, ImDrawFlags_None, 1.5f);
    } else {
      // (Hollow: the middle of a straight side, which has no control point there.)
      if (!handle.straight) drawList->AddCircleFilled(at, 4.5f, colour);
      else if (colour == lit) drawList->AddCircleFilled(at, 4.5f, IM_COL32(255, 170, 40, 110));
      drawList->AddCircle(at, 4.5f, handle.straight && colour != lit ? IM_COL32(20, 20, 20, 200) : rim, 0, 1.5f);
    }
  }
  drawList->PopClipRect();
}

void Multisided::setDomainCamera() {
  af::Camera& camera = domainView_.camera;
  camera.orthographic = !lifted_;
  // Steeper than any field surface rises (its height is half the domain's
  // size), so that the view never looks along it.
  if (lifted_) camera.lookAlong({0.3, 0.4, -0.87}, {0, 0, 1});
  else camera.lookAlong({0, 0, -1}, {0, 1, 0});
  domainView_.fit(domainScene_.bounds());
}

}  // namespace ms
