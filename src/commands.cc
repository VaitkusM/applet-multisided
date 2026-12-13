// The applet's own script commands (patch.*), on top of the framework's.
#include "multisided.hh"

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
                          {"blend", x.hasBlends ? af::Json(side.blend) : af::Json()},
                          {"blendNormalized", orNull(Examined::share(side.blend, blendTotal))},
                          {"plain", orNull(side.plain)},
                          {"plainNormalized", orNull(Examined::share(side.plain, plainTotal))}});
  r["blendTotal"] = x.hasBlends ? af::Json(blendTotal) : af::Json();
  r["plainTotal"] = orNull(plainTotal);
  r["deficiency"] = orNull(x.deficiency());
  r["controlBlend"] = orNull(x.controlBlend);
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
    for (const af::Json& v : value) levels.list += std::to_string(v.get<double>()) + " ";
  } else {
    levels.count = std::clamp(value.get<int>(), 0, kMaxIsolines);
  }
  return levels;
}

void Multisided::syncLevelText() {
  const Levels* all[] = {&inspector_.hLevels, &inspector_.sLevels, &inspector_.blendLevels,
                         &inspector_.deficiencyLevels};
  for (std::size_t i = 0; i < 4; ++i) {
    levelText_[i].fill('\0');
    std::strncpy(levelText_[i].data(), all[i]->list.c_str(), levelText_[i].size() - 1);
  }
}

void Multisided::addCommands() {
  af::commands().add("patch.sample", "Load a bundled sample: {name}.", [this](const af::Json& args, const af::Arrays&) {
    load(sample(args.at("name").get<std::string>()), true);
    requestRedraw();
    return af::Reply{};
  });

  af::commands().add(
      "patch.info",
      "Get {file, type, category (of the type: polygonalRibbons|polygonalControlPoints|curvedRibbons|"
      "curvedControlPoints), domain, parameterization, resolution, types, sides, vertices, triangles, handles, hWidths, "
      "deformParameters, deformValue, deformPerSide, deformValues (in effect, one per side; 0.5: not deformed), "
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
        r["category"] = kTypeCategories[typeCategory(settings_.type)].key;
        r["types"] = af::Json::array();
        for (patch::PatchType type : offeredTypes()) r["types"].push_back(kTypeNames[std::size_t(type)].key);
        r["sides"] = sideCount(*evaluation_);
        r["vertices"] = evaluation_->surface.points.size();
        r["triangles"] = evaluation_->surface.triangles.size();
        r["handles"] = controls_->patchHandles().size();
        r["hWidths"] = evaluation_->hWidths;
        r["deformParameters"] = settings_.deformParameters;
        r["deformValue"] = settings_.deformValue;
        r["deformPerSide"] = settings_.deformPerSide;
        r["deformValues"] = evaluation_->deformValues;  // in effect, per side (0.5: not deformed)
        // A patch evaluated from a net made of the model's: the size of that net.
        if (const auto& net = evaluation_->derivedNet) r["spatchNet"] = {{"depth", net->depth}, {"points", net->points.size()}};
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
      "deformParameters, deformValue (0 ... 1; the deformation of the local parameters, off by default), "
      "deformPerSide, deformValues: [value per side, ...] (0 ... 1 each, 0.5 leaves a side as it is), "
      "hWidths: off|automatic|manual, hWidthAngle, hWidthRatio, hWidthValues: [[previous, next], ...]}; for the "
      "types with a template also {depth: 4 ... 10, templateType: auto|bezier|bspline, interior: smoothing|"
      "elevation|gbsGuide|biharmonicGuide, resetInterior: true (forget the interior control points placed by "
      "hand)}; for constrained ribbons {constraintForm: exact|approximate, ng1Tolerance: degrees, "
      "ng1Refinements: 0 ... 6, ng1KeepEndDerivatives: bool}.",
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
        next.ng1KeepEndDerivatives = args.value("ng1KeepEndDerivatives", next.ng1KeepEndDerivatives);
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
      "spatchNet (the control net of a biharmonic S-patch), "
      "surfaceIsolines, "
      "controlVectors, pinnedEnds: 0|1|2, tangentPlanes, inputRibbons (the control vectors of constrained "
      "ribbons; how many of them stay put at each end of a side; the planes the vectors are confined to; the "
      "ribbons as given of the sides that are blended from a constrained ribbon, with their control points as "
      "handles), messages (the Messages window), tab: patch|ribbons|inspect|view (of the sidebar)}.",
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
        // (freeCorners is the former name of pinnedEnds 0, as against 1.)
        const int pinned = args.contains("pinnedEnds") ? pinnedEndsOf(args["pinnedEnds"])
                           : args.contains("freeCorners") ? (args["freeCorners"].get<bool>() ? 0 : 1)
                           : pinnedEnds_;
        const bool planes = args.value("tangentPlanes", showPlanes_);
        const bool inputRibbons = args.value("inputRibbons", showInputRibbons_);
        const bool messages = args.value("messages", messages_.shown);
        const bool derivedNet = args.value("spatchNet", showDerivedNet_);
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
                          showDomainIso_, showSurfaceIso_, showVectors_, pinnedEnds_, showPlanes_,
                          showInputRibbons_, messages_.shown);
        };
        const auto before = std::make_tuple(showRibbonNets_, showRibbonSurfaces_, ribbonLength_, showCurves_,
                                            showSurfaceTemplate_, showDomainTemplate_, templateDepth_,
                                            templateOverlay_, showDomain_, showDomainMesh_, showDomainIso_,
                                            showSurfaceIso_, showVectors_, pinnedEnds_, showPlanes_,
                                            showInputRibbons_, messages_.shown);
        const auto selectedVector = selectedControlVector();
        all() = std::make_tuple(nets, surfaces, length, curves, template3d, template2d, depth, overlay, domain,
                                domainMesh, domainIso, surfaceIso, vectors, pinned, planes, inputRibbons, messages);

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
        showDerivedNet_ = derivedNet;
        controls_->setDerivedNet(evaluation_.get(), showDerivedNet_);
        showInputRibbons();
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
      "patch.recent",
      "The recent files (File > Recent), most recent first: returns {files: [{name, sample, bytes}]}. {open: index} "
      "opens one of them again, {clear: true} empties the list.",
      [this](const af::Json& args, const af::Arrays&) {
        if (args.contains("open")) {
          const std::int64_t index = args["open"].get<std::int64_t>();
          if (index < 0 || std::size_t(index) >= recent_.entries().size()) throw af::Error("there is no such recent file");
          const af::RecentFiles::Entry entry = recent_.entries()[std::size_t(index)];  // (opening reorders the list)
          if (entry.sample) load(sample(entry.name), true);
          else load(af::File{entry.name, entry.data});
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
      "patch.messages",
      "Get the list of the Messages window: {messages: [{time (seconds since start), text, count (times in a row)}], "
      "notes (those on the patch as it is now, as in patch.info's warning)}; {clear: true} empties the list.",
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
      "Get the constrained ribbons: {form, sides: [{loop, side, ribbon, unavailable (why the side cannot be "
      "constrained, or \"\"), given, constrained, alpha: [min, max], beta: [min, max], degree, knots, "
      "alphaCoefficients, betaCoefficients, periodic (the scalar functions), crossDegree, built, exact, maxAngle, "
      "meanAngle, refinements, withinTolerance, endDerivativesKept, ribbons (the sides of the model the side "
        "consists of), ribbonDegree, ribbonColumns, vectors: [{s, base, tip, alpha, beta, "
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
      "freedom, the same functions), {reset: true}. pinnedEnds: 0, 1 or 2 - what an edit or the placement leaves "
      "alone at the ends of a side: nothing, the vectors at the corners, those and the twists (default: as set in "
      "the Ribbons tab). Returns what patch.constraints returns, and for place also placement: [{placed, samples, extended, "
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
          if (!selected || (selected->kind != patch::Handle::Control && selected->kind != patch::Handle::Net))
            throw af::Error("no control point is selected");
          id = {id.kind, selected->loop, selected->side, selected->row, selected->column};
        }
        af::Reply reply;
        reply.arrays.add<double>("values", e.field(id));
        return reply;
      });
}

}  // namespace ms
