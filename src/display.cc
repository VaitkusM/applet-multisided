// From the patch to what is on screen: the scene objects of the surface and of
// the domain, brought up to date with every evaluation; the iso-lines of the
// inspected fields; the point picked to examine.
#include "multisided.hh"

namespace ms {

void Multisided::showObject(std::shared_ptr<af::Object> object, const std::string& name) {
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

void Multisided::showPatch(patch::PatchModel model, const std::string& name) {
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
  allMultiplier_ = 1.0;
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
  // Before the template: under it.
  static constexpr std::array kOverlayObjects{"base template", "previous template", "medial axis"};
  for (std::size_t i = 0; i < 3; ++i)
    surfaceOverlays_[i] = scene.add<GroupedLinesObject>(kOverlayObjects[i], overlayColor(kSurfaceAxisColor));
  surfaceTemplate_ = scene.add<GroupedLinesObject>("medial template", classColor);
  surfaceMaxima_ = scene.add<GroupedLinesObject>("template at the blend maxima", classColor);
  surfaceFitted_ = scene.add<GroupedLinesObject>("template fitted to the domain", classColor);
  surfaceNodes_ = scene.add<GroupedLinesObject>("template at the basis nodes", classColor);
  controls_ = scene.add<ControlsObject>(model_, look_);
  constrainedNets_ = scene.add<GroupedLinesObject>("constrained ribbon nets", [this](int group) {
    return look_.color(patch::Grouping::Ribbon, group, kNeutralColor);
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
  for (std::size_t i = 0; i < 3; ++i)
    domainOverlays_[i] = domainScene_.add<GroupedLinesObject>(kOverlayObjects[i], overlayColor(kDomainAxisColor));
  domainTemplate_ = domainScene_.add<GroupedLinesObject>("medial template", classColor);
  domainMaxima_ = domainScene_.add<GroupedLinesObject>("template at the blend maxima", classColor);
  domainFitted_ = domainScene_.add<GroupedLinesObject>("template fitted to the domain", classColor);
  domainNodes_ = domainScene_.add<GroupedLinesObject>("template at the basis nodes", classColor);
  domainMark_ = domainScene_.add<af::PointsObject>("picked point");
  surfaceMark_->color = domainMark_->color = kPickColor;
  surfaceMark_->visible = domainMark_->visible = false;

  controls_->innerRows = showRibbonNets_;
  controls_->modelNets = showModelNets_;
  controls_->refresh(settings_.type);
  showEvaluation();
  fitView();
  fitDomain_ = true;
  say("Loaded " + name);
  messages_.forgetNotes();
  messages_.notes(evaluation_->warning);
}

void Multisided::showTemplateNet() {
  // (All of the net where it is what controls the patch; of a Hybrid GBS
  // patch its interior.)
  const bool wasSelected = editor.selectedObject() == controls_ &&
                           controls_->templateVertex(editor.selectedHandle()).has_value();
  const bool changed = controls_->setTemplateNet(showTemplateNet_ ? evaluation_ : nullptr,
                                                 shown_.type == patch::PatchType::TemplateGBS);
  if (changed && (wasSelected || controls_->templateVertex(editor.selectedHandle())))
    editor.clear();  // the selected control point of the net is no more, or the numbers have moved
  requestRedraw();
}

int Multisided::controlNetLevel() const {
  if (!style.handles || !showModelNets_) return 0;
  return showRibbonNets_ && !patch::fromBoundaryCurves(settings_.type) ? 2 : 1;
}

void Multisided::wakeControlStructure() {
  if (style.handles) return;
  style.handles = true;
  setControlNetLevel(0);
}

void Multisided::setControlNetLevel(int level) {
  if (level > 0) style.handles = true;
  // (The inner rows stay as they were chosen while nothing is shown, and for
  // the types that have none.)
  const bool inner = level > 0 && !patch::fromBoundaryCurves(settings_.type) ? level == 2 : showRibbonNets_;
  const bool shown = level > 0;
  if (inner != showRibbonNets_ || shown != showModelNets_) {
    showRibbonNets_ = inner;
    showModelNets_ = shown;
    controls_->innerRows = showRibbonNets_;
    controls_->modelNets = showModelNets_;
    controls_->refresh(settings_.type);
    showConstrainedNets();
    editor.clear();  // the handles are different ones now
    showFields();    // ... so no control point is selected any more
  }
  requestRedraw();
}

void Multisided::showEvaluation() {
  const patch::Evaluation& e = *evaluation_;
  // Moving the vertices of an unchanged triangulation is much cheaper than
  // replacing the mesh, and is what happens on every step of a drag.
  // The control net of a patch with a template; all of it where it is
  // what controls the patch.
  const auto selectedVector = selectedControlVector();  // (its handle comes after those of the net)
  showInputRibbons();
  showTemplateNet();
  controls_->setDerivedNet(evaluation_.get(), showDerivedNet_);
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

  // The medial template in its class colours, and the one with its vertices
  // at the blend maxima likewise.
  const auto drawTemplate = [](const std::optional<patch::Evaluation::Template>& t, GroupedLinesObject& surface,
                               GroupedLinesObject& domain) {
    surface.markers.clear();
    domain.markers.clear();
    if (!t) return;
    const std::vector<af::Vec3> segments = flat(t->domainSegments);
    for (std::size_t i = 0; i < t->segmentClasses.size(); ++i) {
      const int group = int(t->segmentClasses[i]);
      surface.markers.addSegment(group, t->surfaceSegments[2 * i], t->surfaceSegments[2 * i + 1]);
      domain.markers.addSegment(group, segments[2 * i], segments[2 * i + 1]);
    }
    const std::vector<af::Vec3> vertices = flat(t->domainVertices);
    for (std::size_t i = 0; i < t->vertexClasses.size(); ++i) {
      surface.markers.addPoint(int(t->vertexClasses[i]), t->surfaceVertices[i]);
      domain.markers.addPoint(int(t->vertexClasses[i]), vertices[i]);
    }
  };
  drawTemplate(e.medialTemplate, *surfaceTemplate_, *domainTemplate_);
  drawTemplate(e.templateOverlays.atMaxima, *surfaceMaxima_, *domainMaxima_);
  drawTemplate(e.templateOverlays.atDomainFit, *surfaceFitted_, *domainFitted_);
  drawTemplate(e.templateOverlays.atNodes, *surfaceNodes_, *domainNodes_);
  // What is shown under it: another template in its classes, or the
  // medial axis, which has none.
  const std::array<const std::optional<patch::Evaluation::Template>*, 3> under{
      &e.templateOverlays.base, &e.templateOverlays.previousDepth, &e.templateOverlays.medialAxis};
  for (std::size_t k = 0; k < 3; ++k) {
    surfaceOverlays_[k]->markers.clear();
    domainOverlays_[k]->markers.clear();
    const auto& t = *under[k];
    if (!t) continue;
    const bool axis = k == 2;
    const std::vector<af::Vec3> segments = flat(t->domainSegments);
    for (std::size_t i = 0; i < t->segmentClasses.size(); ++i) {
      const int group = axis ? -1 : int(t->segmentClasses[i]);
      surfaceOverlays_[k]->markers.addSegment(group, t->surfaceSegments[2 * i], t->surfaceSegments[2 * i + 1]);
      domainOverlays_[k]->markers.addSegment(group, segments[2 * i], segments[2 * i + 1]);
    }
  }
  showRibbons();
  showFields();
}

void Multisided::showInputRibbons() {
  // The sides of the model whose ribbon is replaced by a constrained one.
  std::vector<int> replaced;
  if (evaluation_ && patch::grouping(shown_.type) == patch::Grouping::Ribbon)
    for (const patch::Evaluation::Constraint& c : evaluation_->constraints)
      if (!c.net[0].empty()) replaced.insert(replaced.end(), c.ribbons.begin(), c.ribbons.end());
  // ... or by a scaled one (a ribbon multiplier other than 1).
  if (evaluation_ && patch::grouping(shown_.type) == patch::Grouping::Ribbon)
    for (const patch::Evaluation::ScaledNet& net : evaluation_->scaledNets) replaced.push_back(net.ribbon);
  std::sort(replaced.begin(), replaced.end());
  replaced.erase(std::unique(replaced.begin(), replaced.end()), replaced.end());
  if (!controls_->setReplaced(std::move(replaced), showInputRibbons_)) return;

  // The handles of the model are other ones now, and those of the template
  // net and the control vectors, which come after them, have other numbers.
  const bool mine = editor.selectedObject() == controls_;
  const std::size_t selected = editor.selectedHandle();
  const std::vector<patch::Handle> before = controls_->patchHandles();
  controls_->refresh(shown_.type);
  requestRedraw();
  if (!mine) return;
  const std::vector<patch::Handle>& now = controls_->patchHandles();
  if (selected >= before.size()) {
    editor.renumber(selected - before.size() + now.size());
  } else if (const auto same = std::find(now.begin(), now.end(), before[selected]); same != now.end()) {
    editor.renumber(std::size_t(same - now.begin()));
  } else {
    editor.clear();  // a control point that is not shown any more
  }
}

void Multisided::showConstrainedNets() {
  MarkerGroups& markers = constrainedNets_->markers;
  markers.clear();
  for (const patch::Evaluation::Constraint& c : evaluation_->constraints) {
    // (A closed side repeats its first columns at the end: once is enough,
    // and the rows close on themselves.)
    const bool closed = c.scalars.periodic;
    const std::size_t count = c.net[0].size() - (closed ? std::min(c.net[0].size(), std::size_t(c.degree)) : 0);
    for (std::size_t column = 0; column < count && !c.net[0].empty(); ++column) {
      const std::size_t next = column + 1 < count ? column + 1 : 0;
      // (Without the inner rows — "Ribbon nets" — only the boundary polygon.)
      for (std::size_t r = 0; r < (showRibbonNets_ ? c.net.size() : 1); ++r) {
        const std::vector<af::Vec3>& row = c.net[r];
        markers.addPoint(c.ribbon, row[column]);
        if (next != 0 || (closed && count > 2)) markers.addSegment(c.ribbon, row[column], row[next]);
      }
      if (showRibbonNets_) markers.addSegment(c.ribbon, c.net[0][column], c.net[1][column]);
    }
  }
  // The same for the sides with a ribbon multiplier: the net of the scaled
  // ribbon, with all its rows.
  for (const patch::Evaluation::ScaledNet& net : evaluation_->scaledNets) {
    const std::size_t count = net.rows.empty() ? 0 : net.rows[0].size();
    const std::size_t rows = showRibbonNets_ ? net.rows.size() : std::min<std::size_t>(net.rows.size(), 1);
    for (std::size_t column = 0; column < count; ++column) {
      const std::size_t next = column + 1 < count ? column + 1 : 0;
      for (std::size_t r = 0; r < rows; ++r) {
        markers.addPoint(net.ribbon, net.rows[r][column]);
        if (next != 0 || (net.closed && count > 2)) markers.addSegment(net.ribbon, net.rows[r][column], net.rows[r][next]);
        if (r + 1 < rows) markers.addSegment(net.ribbon, net.rows[r][column], net.rows[r + 1][column]);
      }
    }
  }
  requestRedraw();
}

void Multisided::showControlVectors(const std::optional<std::pair<int, std::size_t>>& selected) {
  controls_->setControlVectors(evaluation_, showVectors_, pinnedEnds_);
  if (selected && selectedControlVector() != selected) editor.clear();  // it is no more, or another one now
  showTangentPlanes();
}

void Multisided::showTangentPlanes() {
  lastControlVector_ = selectedControlVector();
  planes_->set(showVectors_ && showPlanes_ ? evaluation_.get() : nullptr, lastControlVector_);
  requestRedraw();
}

void Multisided::showRibbons() {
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

void Multisided::showFields() {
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
  const bool perSide = inspector_.h.any() || inspector_.s.any() || inspector_.sideBlend.any() ||
                       ((inspector_.distance.any() || inspector_.viewDistance.any() || inspector_.viewWeight.any()) &&
                        e.has(patch::FieldId::Distance));
  if (perSide && inspector_.side < int(e.outline.size())) {
    sideMark_->color = selectedSideColor();
    sideMark_->addPolyline(flat(e.outline[std::size_t(inspector_.side)]));
  }
  refreshExamination();  // (the picked point sits on the domain as it is drawn now)
  requestRedraw();
}

void Multisided::setPick(const af::MeshPoint& at) {
  pick_ = at;
  pickKind_ = domainKind(shown_);
  refreshExamination();
}

void Multisided::refreshExamination() {
  examined_.reset();
  if (hasPatch_ && evaluation_ && pick_) {
    try {
      const patch::Evaluation& e = *evaluation_;
      const SideRef viewed = sideRef(e, std::clamp(inspector_.side, 0, std::max(sideCount(e) - 1, 0)));
      examined_ = examine(e, snapPick_ ? snapped(*pick_) : *pick_, selectedControlPoint(), viewed.loop, viewed.side);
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

void Multisided::examineInput() {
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

void Multisided::inspectorChanged() {
  const bool wasLifted = lifted_;
  showFields();
  if (lifted_ != wasLifted) fitDomain_ = true;
}

void Multisided::update() {
  applyTransparency();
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
  planes_->visible = style.handles;  // with the vectors (they are set only while those are shown)
  // The nets of the constrained ribbons are part of the control structure
  // like the nets of the others; their points, which cannot be dragged (the
  // control vectors are what moves them), are smaller.
  constrainedNets_->visible = style.handles && showModelNets_;
  constrainedNets_->width = style.netWidth / std::max(style.curveScale, 1e-6f);
  constrainedNets_->pointSize = 0.7f * style.pointSize;
  // A control vector dragged with the mouse stays under the pointer.
  controls_->dragView = ImGui::IsMouseDown(ImGuiMouseButton_Left) ? &view : nullptr;

  // Visibility and look can change at any time: apply them to the objects.
  curves_->visible = showCurves_;
  curves_->width = look_.curveWidth;
  outline_->width = 2.5f;
  surfaceTemplate_->visible = showSurfaceTemplate_;
  domainTemplate_->visible = showDomainTemplate_;
  // The base template thinner than the previous depth's, to tell them apart.
  for (std::size_t k = 0; k < 3; ++k) {
    const auto wanted = [k](const patch::Settings::TemplateOverlays& o) {
      return k == 0 ? o.base : k == 1 ? o.previousDepth : o.medialAxis;
    };
    surfaceOverlays_[k]->visible = wanted(overlays3d_);
    domainOverlays_[k]->visible = wanted(overlays2d_);
    surfaceOverlays_[k]->width = domainOverlays_[k]->width = (k == 0 ? 0.4f : 0.6f) * look_.templateWidth;
  }
  surfaceMaxima_->visible = overlays3d_.atMaxima;
  domainMaxima_->visible = overlays2d_.atMaxima;
  surfaceFitted_->visible = overlays3d_.atDomainFit;
  domainFitted_->visible = overlays2d_.atDomainFit;
  surfaceNodes_->visible = overlays3d_.atNodes;
  domainNodes_->visible = overlays2d_.atNodes;
  for (const auto& t : {surfaceTemplate_, domainTemplate_, surfaceMaxima_, domainMaxima_, surfaceFitted_, domainFitted_,
                        surfaceNodes_, domainNodes_}) {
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

}  // namespace ms
