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
  fitMainView();
  say("Loaded " + name);
}

void Multisided::showPatch(patch::PatchModel model, const std::string& name) {
  // Evaluate before replacing anything, so that a file that cannot be
  // evaluated leaves the current patch in place.
  const patch::Settings settings = initialSettings(model);
  auto evaluation = evaluator_.evaluate(model, settings);

  model_ = std::move(model);
  goodModel_ = model_;
  undoPending_ = false;
  staleBackend_ = false;
  draggedDomainHandle_.reset();  // (a handle of the domain of the patch before)
  domainDragMoved_ = false;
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
  // (After the domain, which they tint; before every line.)
  sectors_ = domainScene_.add<RegionsObject>("distance sectors");
  innerSeparators_ = domainScene_.add<GroupedLinesObject>("lines within the sectors", [](int) { return kInnerSeparatorColor; });
  separators_ = domainScene_.add<GroupedLinesObject>("lines between the sectors", [](int) { return kSeparatorColor; });
  outline_ = domainScene_.add<GroupedLinesObject>("outline", sideColor);
  sideMark_ = domainScene_.add<af::LinesObject>("side");
  sideMark_->color = kSideColor;
  sideMark_->width = 6.0f;
  outsideIso_ = domainScene_.add<GroupedLinesObject>("iso-lines out of the domain", isoColor);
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
  fitMainView();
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
  // The control net of a patch with a template; all of it where it is
  // what controls the patch.
  const auto selectedVector = selectedControlVector();  // (its handle comes after those of the net)
  showInputRibbons();
  showTemplateNet();
  controls_->setDerivedNet(evaluation_.get(), showDerivedNet_);
  showControlVectors(selectedVector);
  showConstrainedNets();
  // Moving the vertices of an unchanged triangulation is much cheaper than
  // replacing the mesh, and is what happens on every step of a drag.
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

  {
    std::vector<std::pair<Inspector::Request, const std::vector<double>*>> distances;
    for (const Shown& f : fields)
      if (f.request.type == FieldType::Distance || f.request.type == FieldType::ViewDistance)
        distances.emplace_back(f.request, &f.values);
    showBeyondDomain(distances);
  }

  if (e.surface.triangles == domainMesh_->mesh().triangles) domainMesh_->setPoints(std::move(domain));
  else domainMesh_->setMesh({std::move(domain), e.surface.triangles});

  // Mark the selected side while something is shown for it.
  sideMark_->clear();
  const bool perSide = inspector_.h.any() || inspector_.s.any() || inspector_.sideBlend.any() ||
                       ((inspector_.distance.any() || inspector_.viewDistance.any() || inspector_.viewWeight.any() || showSectors_) &&
                        e.has(patch::FieldId::Distance));
  if (perSide && inspector_.side < int(e.outline.size())) {
    sideMark_->color = selectedSideColor();
    sideMark_->addPolyline(flat(e.outline[std::size_t(inspector_.side)]));
  }
  refreshExamination();  // (the picked point sits on the domain as it is drawn now)
  // (The meshes may be new ones, without the field; and the side another.)
  distortionField_.reset();
  refreshDistortionField();
  requestRedraw();
}

// The maps of distortion: scalar fields of the surface and of the domain,
// made when one is shown and when what it is made of has changed.
void Multisided::refreshDistortionField() {
  const DistortionName* name = style.shading == af::Shading::Field ? distortionName(style.field) : nullptr;
  if (!name || !evaluation_) return;
  const patch::Evaluation& e = *evaluation_;
  const DistortionField wanted{evaluation_.get(), name->field, name->ofSide ? inspector_.side : -1};
  if (distortionField_ == wanted) return;
  distortionField_ = wanted;
  const std::string before = std::exchange(distortionProblem_, std::string());
  std::vector<double> values;
  try {
    if (!name->ofSide) {
      values = patch::distortion(e.domain, e.surface.triangles, e.surface.points, name->measure);
    } else {
      if (!e.has(patch::FieldId::S) || !e.has(patch::FieldId::H) || sideCount(e) == 0)
        throw af::Error("this patch has no local parameters s and h of its sides");
      const SideRef side = sideRef(e, std::clamp(inspector_.side, 0, sideCount(e) - 1));
      const std::vector<double> s = e.field({patch::FieldId::S, side.loop, side.side, 0, 0});
      const std::vector<double> h = e.field({patch::FieldId::H, side.loop, side.side, 0, 0});
      std::vector<af::Vec3> image(e.domain.size());
      if (s.size() != image.size() || h.size() != image.size()) throw af::Error("s and h are not given at every vertex");
      for (std::size_t i = 0; i < image.size(); ++i) image[i] = {s[i], h[i], 0.0};
      values = patch::distortion(e.domain, e.surface.triangles, image, name->measure);
    }
  } catch (const af::Error& error) {
    // (Nothing to show: zeros, and the reason once.)
    distortionProblem_ = error.what();
    if (distortionProblem_ != before) say("No map of distortion: " + distortionProblem_);
    values.clear();
  }
  values.resize(surface_->mesh().points.size(), 0.0);
  af::FieldInfo info;
  if (name->measure == patch::Distortion::SymmetricArap) {
    // On a logarithmic scale, which is 0 where the measure is: log10(1 + E).
    // The measure itself runs over many orders of magnitude, and a few
    // triangles would take the whole range of the colours.
    for (double& value : values) value = std::log10(1.0 + value);
    info.floor = 0.0;
    info.label = "log10(1 + ARAP)";
  } else {
    info.label = "conformal";
  }
  if (name->ofSide && distortionProblem_.empty()) {
    // Where the side has no say -- its h near 1, its ribbon without weight --
    // the map of its parameters means nothing (it is flattened there, and
    // the measures are huge): no value, which is drawn grey.
    const SideRef side = sideRef(e, std::clamp(inspector_.side, 0, sideCount(e) - 1));
    const std::vector<double> h = e.field({patch::FieldId::H, side.loop, side.side, 0, 0});
    for (std::size_t i = 0; i < values.size() && i < h.size(); ++i)
      if (h[i] > kDistortionShownBelow) values[i] = af::kNoValue;
    info.label += ", side " + std::to_string(inspector_.side);
  }
  if (domainMesh_->mesh().points.size() == values.size()) domainMesh_->setField(name->field, values, info);
  surface_->setField(name->field, std::move(values), std::move(info));
  requestRedraw();
}

void Multisided::showBeyondDomain(const std::vector<std::pair<Inspector::Request, const std::vector<double>*>>& shown) {
  sectors_->clear();
  separators_->markers.clear();
  innerSeparators_->markers.clear();
  outsideIso_->markers.clear();
  zonesShown_.fill(false);
  separatorsShown_ = outsideSegments_ = 0;
  if (!evaluation_ || !(showSectors_ || showOutsideIso_)) return;
  const patch::Evaluation& e = *evaluation_;
  if (!e.has(patch::FieldId::Distance) || sideCount(e) == 0) return;

  // The region: the box of the domain and a margin around it.
  af::Vec2 low(std::numeric_limits<double>::max(), std::numeric_limits<double>::max()), high = -low;
  for (const auto& side : e.outline)
    for (const af::Vec2& p : side) {
      low = low.cwiseMin(p);
      high = high.cwiseMax(p);
    }
  if (!(high.x() > low.x()) || !(high.y() > low.y())) return;
  const double reach = outsideMargin_ * (high - low).maxCoeff();
  low -= af::Vec2(reach, reach);
  high += af::Vec2(reach, reach);
  const af::Vec2 size = high - low;
  // Just above the plane of the domain: two meshes in one plane would flicker.
  const double lift = 1e-4 * size.norm();

  try {
    if (showSectors_) {
      const SideRef chosen = sideRef(e, std::clamp(inspector_.side, 0, sideCount(e) - 1));
      // The sector at the middle of every cell of a fine grid; a row of cells
      // in one sector is one rectangle.
      constexpr int kColumns = 400, kRows = 400;
      std::vector<af::Vec2> middles;
      middles.reserve(std::size_t(kColumns) * kRows);
      for (int j = 0; j < kRows; ++j)
        for (int i = 0; i < kColumns; ++i)
          middles.emplace_back(low.x() + size.x() * (i + 0.5) / kColumns, low.y() + size.y() * (j + 0.5) / kRows);
      const std::vector<patch::Evaluation::DistanceZone> zones = e.distanceZones(chosen.loop, chosen.side, middles);
      if (zones.size() != middles.size()) throw af::Error("the sectors of the distance are not known");
      std::vector<af::TriMesh> regions(kZoneNames.size());
      for (int j = 0; j < kRows; ++j) {
        const double y0 = low.y() + size.y() * j / kRows, y1 = low.y() + size.y() * (j + 1) / kRows;
        int from = 0;
        for (int i = 1; i <= kColumns; ++i) {
          const auto zone = zones[std::size_t(j) * kColumns + std::size_t(from)];
          if (i < kColumns && zones[std::size_t(j) * kColumns + std::size_t(i)] == zone) continue;
          const double x0 = low.x() + size.x() * from / kColumns, x1 = low.x() + size.x() * i / kColumns;
          af::TriMesh& region = regions[std::size_t(zone)];
          const auto first = af::Index(region.points.size());
          region.points.insert(region.points.end(), {{x0, y0, lift}, {x1, y0, lift}, {x1, y1, lift}, {x0, y1, lift}});
          region.triangles.push_back({first, first + 1, first + 2});
          region.triangles.push_back({first, first + 2, first + 3});
          zonesShown_[std::size_t(zone)] = true;
          from = i;
        }
      }
      std::vector<af::Vec3> colors;
      for (const ZoneName& name : kZoneNames) colors.emplace_back(name.r, name.g, name.b);
      sectors_->set(std::move(regions), std::move(colors));

      // The lines between them, as far as they cross the region.
      for (const patch::Evaluation::ZoneSeparator& separator : e.zoneSeparators(chosen.loop, chosen.side)) {
        using Kind = patch::Evaluation::ZoneSeparator::Kind;
        af::Vec2 direction = separator.direction;
        double from = 0, to = std::numeric_limits<double>::infinity();
        if (separator.kind == Kind::Line) from = -to;
        if (separator.kind == Kind::Segment) {
          direction = separator.to - separator.from;
          to = direction.norm();
          if (!(to > 0)) continue;
          direction /= to;
        }
        // (The part of from + t * direction in the box.)
        bool crosses = true;
        for (int axis = 0; axis < 2 && crosses; ++axis) {
          const double p = separator.from[axis], d = direction[axis];
          if (d == 0) {
            crosses = p >= low[axis] && p <= high[axis];
          } else {
            const double a = (low[axis] - p) / d, b = (high[axis] - p) / d;
            from = std::max(from, std::min(a, b));
            to = std::min(to, std::max(a, b));
          }
        }
        if (!crosses || !(to > from)) continue;
        const af::Vec2 a = separator.from + from * direction, b = separator.from + to * direction;
        (separator.within ? innerSeparators_ : separators_)->markers.addSegment(0, {a.x(), a.y(), lift}, {b.x(), b.y(), lift});
        ++separatorsShown_;
      }
    }

    if (showOutsideIso_ && !shown.empty()) {
      // The distances at the nodes of a grid over the region, and their
      // iso-lines there, of which the part out of the domain is drawn: in the
      // domain the mesh has them.
      constexpr int kGrid = 128;
      std::vector<af::Vec2> nodes;
      std::vector<af::Vec3> places;
      nodes.reserve(std::size_t(kGrid + 1) * (kGrid + 1));
      for (int j = 0; j <= kGrid; ++j)
        for (int i = 0; i <= kGrid; ++i) {
          nodes.emplace_back(low.x() + size.x() * i / kGrid, low.y() + size.y() * j / kGrid);
          places.emplace_back(nodes.back().x(), nodes.back().y(), 0.0);
        }
      // (Even-odd over all loops: a hole is out of the domain.)
      const auto inDomain = [&e](const af::Vec3& p) {
        bool in = false;
        for (const auto& side : e.outline)
          for (std::size_t k = 0; k + 1 < side.size(); ++k) {
            const af::Vec2 &a = side[k], &b = side[k + 1];
            if ((a.y() > p.y()) != (b.y() > p.y()) && p.x() < a.x() + (b.x() - a.x()) * (p.y() - a.y()) / (b.y() - a.y())) in = !in;
          }
        return in;
      };
      for (const auto& [request, inside] : shown) {
        const std::vector<double> values = e.distanceAt(request.id, nodes);
        if (values.size() != nodes.size()) continue;
        // (Where a distance is not defined - the radial one behind a parabola - there are no lines.)
        std::vector<std::array<af::Index, 3>> triangles;
        double most = 0;
        const auto known = [&values](af::Index v) { return std::isfinite(values[std::size_t(v)]); };
        for (int j = 0; j < kGrid; ++j)
          for (int i = 0; i < kGrid; ++i) {
            const auto a = af::Index(j * (kGrid + 1) + i), b = a + 1, c = a + kGrid + 2, d = a + kGrid + 1;
            if (known(a) && known(b) && known(c)) triangles.push_back({a, b, c});
            if (known(a) && known(c) && known(d)) triangles.push_back({a, c, d});
          }
        for (const double value : values)
          if (std::isfinite(value)) most = std::max(most, value);
        const std::vector<double> levels = inspector_.levelsUpTo(request.type, *inside, most);
        const std::vector<af::EdgePoint> ends = af::isolines(triangles, values, levels);
        const std::vector<af::Vec3> points = af::positions(ends, places);
        const int group = 2 * int(request.type) + (request.emphasized ? 0 : 1);
        for (std::size_t k = 0; k + 1 < points.size(); k += 2) {
          if (inDomain(af::Vec3(0.5 * (points[k] + points[k + 1])))) continue;
          outsideIso_->markers.addSegment(group, points[k], points[k + 1]);
          ++outsideSegments_;
        }
      }
    }
  } catch (const af::Error& error) {
    inspectNote_ = error.what();
  }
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
  // File > Save picture, two frames after the choice: the menu has closed.
  if (pictureFrames_ > 0) {
    if (--pictureFrames_ == 0) capture([](std::string png) { af::platform::saveFile("patch.png", png); });
    else requestRedraw();
  }
  // A camera that was set while a fit of the view was still to come (see holdCamera()).
  if (fitAge_ < 100) ++fitAge_;
  if (heldFrames_ > 0 && heldCamera_) {
    try {
      setCamera(view.camera, *heldCamera_);
    } catch (const af::Error&) {
    }
    if (--heldFrames_ == 0) heldCamera_.reset();
    requestRedraw();
  }
  if (!hasPatch_) return;
  // A drag has ended: replace the quick approximation by the real thing.
  if (refineAfterDrag_ && !ImGui::IsMouseDown(ImGuiMouseButton_Left)) {
    refineAfterDrag_ = false;
    // The patch may not be evaluated where the drag ended.  What is on screen is then the
    // approximation of some step of the drag, for a model that is none of it: the edit
    // is undone, and the patch shown as it was before.
    if (!evaluate(patch::Change::Everything)) undoPending_ = true;
  }
  if (undoPending_) {
    undoPending_ = false;
    if (goodModel_) {
      const std::string why = error_;
      model_ = *goodModel_;
      if (modelChanged(patch::Change::Everything)) say("The edit was undone: " + why);
    }
  }
  refreshDistortionField();  // (cheap while nothing it is made of has changed)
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
  outsideIso_->width = look_.isoWidth;
  outsideIso_->visible = showDomainIso_ && showOutsideIso_;
  sectors_->visible = separators_->visible = innerSeparators_->visible = showSectors_;
  separators_->width = 2.5f;
  innerSeparators_->width = 1.5f;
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
  // A map of distortion is shown on the domain as on the surface.
  if (style.shading == af::Shading::Field && distortionName(style.field) && distortionField_ && distortionProblem_.empty()) {
    domainStyle_.shading = af::Shading::Field;
    domainStyle_.field = style.field;
    domainStyle_.colormap = style.colormap;
    domainStyle_.rangeMode = style.rangeMode;
    domainStyle_.cutoff = style.cutoff;
    domainStyle_.range = style.range;
    domainStyle_.isolines = style.isolines;
    domainStyle_.banding = style.banding;
    domainStyle_.bands = style.bands;
  }
}

}  // namespace ms
