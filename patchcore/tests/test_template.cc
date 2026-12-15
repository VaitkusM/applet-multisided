// The template patch and the Hybrid GBS patch: their control net, the
// placing of interior control points, and their fields.
#include "samples.hh"

#include <algorithm>
#include <limits>
#include <numeric>
#include <set>

using namespace patch;

namespace {

Settings settingsFor(PatchType type, int depth, int resolution = 12) {
  Settings settings = samples::settingsFor(type, resolution);
  settings.patchDepth = depth;
  return settings;
}

std::size_t firstInterior(const Evaluation::TemplateNet& net) {
  const auto found = std::find(net.interior.begin(), net.interior.end(), char(1));
  REQUIRE(found != net.interior.end());
  return std::size_t(found - net.interior.begin());
}

}  // namespace

TEST_CASE("template types: offered for ribbons, with a well-formed control net") {
  for (const samples::Sample& sample : samples::kSamples) {
    INFO(std::string(sample.file));
    const PatchModel model = samples::load(sample.file);
    const auto types = availableTypes(model);
    const bool ribbons = std::find(types.begin(), types.end(), PatchType::CurvedDomainGBS) != types.end();
    for (PatchType type : {PatchType::TemplateGBS, PatchType::HybridGBS}) {
      CAPTURE(int(type));
      REQUIRE((std::find(types.begin(), types.end(), type) != types.end()) == ribbons);
      if (!ribbons) continue;
      CHECK(domains(type).empty());
      CHECK(parameterizations(type).empty());
      // The handles and the control net of the model are those of its ribbons.
      CHECK(handles(model, type) == handles(model, PatchType::CurvedDomainGBS));
      CHECK(controlNet(model, type) == controlNet(model, PatchType::CurvedDomainGBS));
      CHECK(grouping(type) == Grouping::Ribbon);
      for (int depth : {4, 5}) {
        CAPTURE(depth);
        const auto e = Evaluator().evaluate(model, settingsFor(type, depth));
        REQUIRE(e->templateNet);
        const auto& net = *e->templateNet;
        const std::size_t n = net.points.size();
        CHECK(n > 0);
        CHECK(net.classes.size() == n);
        CHECK(net.interior.size() == n);
        CHECK(net.placed.size() == n);
        // Every vertex has its own place in the grids of the sides; an
        // interior one from row 2 on.
        REQUIRE(net.places.size() == n);
        CHECK(std::set<std::array<int, 3>>(net.places.begin(), net.places.end()).size() == n);
        for (std::size_t v = 0; v < n; ++v) {
          CHECK(net.places[v][0] >= 0);
          CHECK(net.places[v][0] < int(e->outline.size()));
          CHECK((net.places[v][1] >= 2) == bool(net.interior[v]));
          CHECK(net.places[v][2] >= 0);
        }
        CHECK(std::count(net.interior.begin(), net.interior.end(), char(1)) > 0);
        CHECK(std::count(net.placed.begin(), net.placed.end(), char(1)) == 0);
        CHECK(net.structure != 0);
        const double size = e->surface.bounds().diagonal();
        af::Box3 box = e->surface.bounds();
        for (const af::Vec3& p : net.points) {
          REQUIRE(p.allFinite());
          // A control net stays in the neighbourhood of its patch.
          CHECK((p - box.center()).norm() < 2 * size);
        }
        std::set<std::pair<af::Index, af::Index>> seen;
        for (const auto& edge : net.edges) {
          REQUIRE(edge[0] < n);
          REQUIRE(edge[1] < n);
          CHECK(edge[0] != edge[1]);
          CHECK(seen.insert(std::minmax(edge[0], edge[1])).second);
        }
        // An interior vertex is two rows or more from every side: never of
        // the classes of the first two rows.
        for (std::size_t v = 0; v < n; ++v)
          if (net.interior[v]) {
            CHECK(net.classes[v] != NetClass::Corner);
            CHECK(net.classes[v] != NetClass::Outer);
          }
        // The other types have no such net.
        CHECK_FALSE(Evaluator().evaluate(model, samples::settingsFor(PatchType::CurvedDomainGBS))->templateNet);
      }
    }
  }
}

TEST_CASE("template types: the depth is checked, and tells the nets apart") {
  const PatchModel model = samples::load("cagd86.gbp");
  for (PatchType type : {PatchType::TemplateGBS, PatchType::HybridGBS}) {
    for (int depth : {-1, 0, 3, 11}) CHECK_THROWS_AS(Evaluator().evaluate(model, settingsFor(type, depth)), af::Error);
    Evaluator evaluator;
    const auto four = evaluator.evaluate(model, settingsFor(type, 4));
    const auto five = evaluator.evaluate(model, settingsFor(type, 5));
    CHECK(five->templateNet->points.size() > four->templateNet->points.size());
    CHECK(five->templateNet->structure != four->templateNet->structure);
    // The same template again: the same structure, also at another resolution.
    CHECK(Evaluator().evaluate(model, settingsFor(type, 4))->templateNet->structure == four->templateNet->structure);
    CHECK(Evaluator().evaluate(model, settingsFor(type, 4, 17))->templateNet->structure ==
          four->templateNet->structure);
  }
  // The depth elevation of control points is for Bezier templates.
  Settings settings = settingsFor(PatchType::TemplateGBS, 4);
  settings.templateInterior = Settings::TemplateInterior::Elevation;
  CHECK_NOTHROW(Evaluator().evaluate(model, settings));
  settings.templateType = Settings::TemplateType::BSpline;
  CHECK_THROWS_AS(Evaluator().evaluate(model, settings), af::Error);
  CHECK_THROWS_AS(Evaluator().evaluate(samples::load("VShape_hole.mgbs"), settings), af::Error);
}

TEST_CASE("template types: the Hybrid patch interpolates the ribbons like the GBS patch") {
  for (const char* file : {"cagd86.gbp", "patch-1.mgbs", "DoubleVB.gbs"}) {
    INFO(std::string(file));
    const PatchModel model = samples::load(file);
    const auto gbs = Evaluator().evaluate(model, samples::settingsFor(PatchType::CurvedDomainGBS));
    const auto hybrid = Evaluator().evaluate(model, settingsFor(PatchType::HybridGBS, 4));
    // The same domain and mesh ...
    REQUIRE(hybrid->surface.triangles == gbs->surface.triangles);
    CHECK(hybrid->domain == gbs->domain);
    // ... the same boundary, another interior.
    const double size = gbs->surface.bounds().diagonal();
    std::set<af::Index> boundary;
    for (const auto& edge : samples::boundaryEdges(gbs->surface)) boundary.insert(edge[0]);
    double onBoundary = 0, inside = 0;
    for (std::size_t v = 0; v < gbs->surface.points.size(); ++v) {
      const double d = (hybrid->surface.points[v] - gbs->surface.points[v]).norm();
      (boundary.count(af::Index(v)) ? onBoundary : inside) = std::max(boundary.count(af::Index(v)) ? onBoundary : inside, d);
    }
    CHECK(onBoundary < 1e-9 * size);
    CHECK(inside > 1e-6 * size);
    CHECK(inside < 0.2 * size);
  }
}

TEST_CASE("template types: placing interior control points") {
  for (PatchType type : {PatchType::TemplateGBS, PatchType::HybridGBS}) {
    CAPTURE(int(type));
    PatchModel model = samples::load("cagd86.gbp");
    const Settings settings = settingsFor(type, 5);
    Evaluator evaluator;
    const auto before = evaluator.evaluate(model, settings);
    const auto& net = *before->templateNet;
    const double size = before->surface.bounds().diagonal();
    const std::size_t vertex = firstInterior(net);
    const af::Vec3 to = net.points[vertex] + af::Vec3(0.02, -0.03, 0.1) * size;

    // Only interior control points can be placed, and only where there are any.
    const auto exterior = std::size_t(std::find(net.interior.begin(), net.interior.end(), char(0)) - net.interior.begin());
    REQUIRE(exterior < net.interior.size());
    PatchModel untouched = model;
    CHECK_THROWS_AS(moveTemplatePoint(untouched, *before, exterior, to), af::Error);
    CHECK_THROWS_AS(moveTemplatePoint(untouched, *before, net.points.size(), to), af::Error);
    CHECK_THROWS_AS(moveTemplatePoint(untouched, *before, vertex, af::Vec3(0, std::nan(""), 0)), af::Error);
    const auto gbs = Evaluator().evaluate(model, samples::settingsFor(PatchType::CurvedDomainGBS));
    CHECK_THROWS_AS(moveTemplatePoint(untouched, *gbs, 0, to), af::Error);
    CHECK(untouched.templatePoints.empty());
    CHECK(untouched.templateStructure == 0);

    CHECK(moveTemplatePoint(model, *before, vertex, to) == Change::Interior);
    CHECK(model.templatePoints.size() == 1);
    CHECK(model.templateStructure == net.structure);
    const auto after = evaluator.evaluate(model, settings, Change::Interior);
    const auto& moved = *after->templateNet;
    // The point is where it was put, and marked; the patch follows; the
    // domain, the boundary of the patch and the exterior of the net stay.
    CHECK((moved.points[vertex] - to).norm() < 1e-12 * size);
    CHECK(moved.placed[vertex]);
    CHECK(std::count(moved.placed.begin(), moved.placed.end(), char(1)) == 1);
    CHECK(moved.structure == net.structure);
    CHECK(after->domain == before->domain);
    CHECK(after->surface.triangles == before->surface.triangles);
    CHECK(samples::distance(after->surface.points, before->surface.points) > 1e-3 * size);
    for (const auto& edge : samples::boundaryEdges(before->surface))
      CHECK((after->surface.points[edge[0]] - before->surface.points[edge[0]]).norm() < 1e-9 * size);
    bool othersFollow = false;
    for (std::size_t v = 0; v < net.points.size(); ++v) {
      const double d = (moved.points[v] - net.points[v]).norm();
      if (!net.interior[v]) CHECK(d < 1e-9 * size);
      else if (v != vertex) othersFollow |= d > 1e-6 * size;
    }
    CHECK(othersFollow);  // (the smoothing lets them)

    // An interior update gives what a fresh evaluation gives.
    const auto fresh = Evaluator().evaluate(model, settings);
    CHECK(samples::distance(after->surface.points, fresh->surface.points) < 1e-9 * size);
    CHECK(samples::distance(moved.points, fresh->templateNet->points) < 1e-9 * size);

    // The placed point stays through an edit of the ribbons (an interior
    // row: the domain and the template stay) ...
    const Handle inner{Handle::Control, 0, 0, 2, 2};
    REQUIRE(move(model, inner, position(model, inner) + af::Vec3(0, 0, 0.05 * size)) == Change::Interior);
    const auto edited = evaluator.evaluate(model, settings, Change::Interior);
    CHECK((edited->templateNet->points[vertex] - to).norm() < 1e-12 * size);
    CHECK(samples::distance(edited->surface.points, Evaluator().evaluate(model, settings)->surface.points) < 1e-9 * size);
    // ... and through a change of the resolution (the same template) ...
    Settings finer = settings;
    finer.resolution = 17;
    const auto refined = evaluator.evaluate(model, finer);
    CHECK(refined->warning.empty());
    CHECK((refined->templateNet->points[vertex] - to).norm() < 1e-12 * size);
    // ... but means nothing in the template of another depth: it is left
    // out, with a note, and forgotten when a point of that template is placed.
    Settings deeper = settings;
    deeper.patchDepth = 6;
    const auto other = evaluator.evaluate(model, deeper);
    CHECK(other->warning.find("another template") != std::string::npos);
    CHECK(std::count(other->templateNet->placed.begin(), other->templateNet->placed.end(), char(1)) == 0);
    PatchModel plain = model;
    plain.templatePoints.clear();
    CHECK(samples::distance(other->surface.points, Evaluator().evaluate(plain, deeper)->surface.points) < 1e-9 * size);
    CHECK(model.templatePoints.size() == 1);  // kept: going back to depth 5 finds it again
    CHECK(evaluator.evaluate(model, settings)->templateNet->placed[vertex]);
    const std::size_t second = firstInterior(*other->templateNet);
    moveTemplatePoint(model, *other, second, other->templateNet->points[second] + af::Vec3(0, 0, 0.1 * size));
    CHECK(model.templatePoints.size() == 1);
    CHECK(model.templatePoints.count(other->templateNet->places[second]) == 1);
    CHECK(model.templateStructure == other->templateNet->structure);
  }
}

TEST_CASE("template types: the order of the smoothing and the place of its weights") {
  using Interior = Settings::TemplateInterior;
  const PatchModel model = samples::load("DoubleVB.gbs");
  for (PatchType type : {PatchType::TemplateGBS, PatchType::HybridGBS}) {
    CAPTURE(int(type));
    Settings settings = settingsFor(type, 6);
    Evaluator evaluator;
    const auto usual = evaluator.evaluate(model, settings);
    const double size = usual->surface.bounds().diagonal();
    const auto& net = *usual->templateNet;

    // The defaults: triharmonic, with the weights at the maxima.
    settings.templateSmoothingOrder = 3;
    settings.templateWeights = Settings::TemplateWeights::Maxima;
    CHECK(evaluator.evaluate(model, settings)->templateNet->points == net.points);

    // Every other choice moves interior control points, and those only.
    std::vector<std::vector<af::Vec3>> nets{net.points};
    for (int order = 1; order <= 3; ++order)
      for (bool atMaxima : {true, false}) {
        if (order == 3 && atMaxima) continue;
        CAPTURE(order);
        CAPTURE(atMaxima);
        settings.templateSmoothingOrder = order;
        settings.templateWeights = atMaxima ? Settings::TemplateWeights::Maxima : Settings::TemplateWeights::Vertices;
        const auto e = evaluator.evaluate(model, settings);
        const auto& other = *e->templateNet;
        REQUIRE(other.points.size() == net.points.size());
        CHECK(other.structure == net.structure);
        double interior = 0, exterior = 0;
        for (std::size_t v = 0; v < net.points.size(); ++v) {
          REQUIRE(other.points[v].allFinite());
          double& moved = net.interior[v] ? interior : exterior;
          moved = std::max(moved, (other.points[v] - net.points[v]).norm());
        }
        CHECK(exterior == 0);
        CHECK(interior > 1e-4 * size);
        for (const af::Vec3& p : e->surface.points) REQUIRE(p.allFinite());
        // ... and differs from the choices before it.
        for (const auto& before : nets) CHECK(samples::distance(before, other.points) > 1e-6 * size);
        nets.push_back(other.points);
      }

    // The third layout: the control net of the domain.
    {
      using Weights = Settings::TemplateWeights;
      settings.templateSmoothingOrder = 3;
      settings.templateWeights = Weights::DomainFit;
      const auto e = evaluator.evaluate(model, settings);
      const auto& other = *e->templateNet;
      REQUIRE(other.points.size() == net.points.size());
      double interior = 0, exterior = 0;
      for (std::size_t v = 0; v < net.points.size(); ++v) {
        REQUIRE(other.points[v].allFinite());
        double& moved = net.interior[v] ? interior : exterior;
        moved = std::max(moved, (other.points[v] - net.points[v]).norm());
      }
      CHECK(exterior == 0);
      CHECK(interior > 1e-4 * size);
      CHECK(interior < size);
      for (const auto& before : nets) CHECK(samples::distance(before, other.points) > 1e-6 * size);
      // A point placed by hand stays, and the others follow.
      PatchModel placed = model;
      const std::size_t vertex = firstInterior(other);
      const af::Vec3 to = other.points[vertex] + af::Vec3(0, 0, 0.05 * size);
      moveTemplatePoint(placed, *e, vertex, to);
      const auto after = evaluator.evaluate(placed, settings, Change::Interior);
      CHECK((after->templateNet->points[vertex] - to).norm() < 1e-12 * size);
      CHECK(samples::distance(after->templateNet->points, other.points) > 1e-4 * size);
      // The layout can be shown: the same template, its vertices elsewhere.
      settings.templateDepth = 6;
      settings.templateOverlays.atDomainFit = true;
      const auto shown = evaluator.evaluate(model, settings);
      REQUIRE(shown->medialTemplate);
      REQUIRE(shown->templateOverlays.atDomainFit);
      const auto& fitted = *shown->templateOverlays.atDomainFit;
      CHECK(fitted.depth == 6);
      CHECK(fitted.domainVertices.size() == shown->medialTemplate->domainVertices.size());
      CHECK(fitted.vertexClasses == shown->medialTemplate->vertexClasses);
      CHECK(fitted.domainSegments.size() == shown->medialTemplate->domainSegments.size());
      CHECK(samples::distance(fitted.surfaceVertices, shown->medialTemplate->surfaceVertices) > 1e-4 * size);
      for (const af::Vec3& p : fitted.surfaceSegments) REQUIRE(p.allFinite());
      CHECK(shown->templateNet->points == other.points);  // showing it changes nothing
      // Not below depth 4 (shown for another depth than the patch's).
      settings.templateOfPatch = false;
      settings.templateDepth = 3;
      const auto shallow = evaluator.evaluate(model, settings);
      CHECK_FALSE(shallow->templateOverlays.atDomainFit);
      CHECK(shallow->warning.find("depth 4 or more") != std::string::npos);
      settings.templateDepth = 5;
      const auto deeper = evaluator.evaluate(model, settings);
      REQUIRE(deeper->templateOverlays.atDomainFit);
      CHECK(deeper->templateOverlays.atDomainFit->depth == 5);
      settings.templateDepth = 0;
      settings.templateOfPatch = true;
      settings.templateOverlays = {};
    }

    // The fourth layout (the nodes of the basis functions), the thin-plate
    // operator in every layout, and the fit to a guide that holds the net
    // smooth: other nets all, with the exterior and placed points as they are.
    {
      using Weights = Settings::TemplateWeights;
      using Operator = Settings::TemplateOperator;
      std::vector<std::vector<af::Vec3>> seen{net.points};
      const auto check = [&](const Settings& chosen) {
        const auto e = evaluator.evaluate(model, chosen);
        const auto& other = *e->templateNet;
        REQUIRE(other.points.size() == net.points.size());
        double interior = 0, exterior = 0;
        for (std::size_t v = 0; v < net.points.size(); ++v) {
          REQUIRE(other.points[v].allFinite());
          double& moved = net.interior[v] ? interior : exterior;
          moved = std::max(moved, (other.points[v] - net.points[v]).norm());
        }
        CHECK(exterior == 0);
        CHECK(interior > 1e-4 * size);
        CHECK(interior < size);
        for (const af::Vec3& p : e->surface.points) REQUIRE(p.allFinite());
        for (const auto& before : seen) CHECK(samples::distance(before, other.points) > 1e-6 * size);
        seen.push_back(other.points);
        // A point placed by hand stays, and the others follow.
        PatchModel placed = model;
        const std::size_t vertex = firstInterior(other);
        const af::Vec3 to = other.points[vertex] + af::Vec3(0, 0, 0.05 * size);
        moveTemplatePoint(placed, *e, vertex, to);
        const auto after = evaluator.evaluate(placed, chosen, Change::Interior);
        CHECK((after->templateNet->points[vertex] - to).norm() < 1e-12 * size);
        CHECK(samples::distance(after->templateNet->points, other.points) > 1e-4 * size);
        return e;
      };
      Settings chosen = settings;
      chosen.templateSmoothingOrder = 3;
      chosen.templateWeights = Weights::Nodes;
      check(chosen);
      chosen.templateOperator = Operator::ThinPlate;
      for (Weights weights : {Weights::Maxima, Weights::Vertices, Weights::DomainFit, Weights::Nodes}) {
        CAPTURE(int(weights));
        chosen.templateWeights = weights;
        const auto e = check(chosen);
        // (The order is not the spline's.)
        Settings another = chosen;
        another.templateSmoothingOrder = 1;
        CHECK(evaluator.evaluate(model, another)->templateNet->points == e->templateNet->points);
      }
      // The fit to a guide, the net held smooth: it does not depend on the
      // operator (nothing starts from the smoothing), but on the weight.
      chosen.templateInterior = Settings::TemplateInterior::GuideBiharmonic;
      chosen.templateWeights = Weights::Vertices;
      chosen.templateGuideSmoothNet = true;
      const auto smooth = check(chosen);
      chosen.templateOperator = Operator::MeanValue;
      CHECK(samples::distance(evaluator.evaluate(model, chosen)->templateNet->points, smooth->templateNet->points) <
            1e-9 * size);
      chosen.templateGuideSmoothness = 0.05;
      const auto close = check(chosen);
      chosen.templateGuideSmoothness = 20;
      const auto regular = check(chosen);
      // Less weight: nearer the guide (the biharmonic surface of the ribbons).
      Settings guideSettings = settings;
      guideSettings.type = PatchType::CurvedDomainBiharmonic;
      const auto guide = evaluator.evaluate(model, guideSettings);
      REQUIRE(guide->surface.points.size() == close->surface.points.size());
      const auto meanDistance = [&](const Evaluation& e) {
        double sum = 0;
        for (std::size_t p = 0; p < e.surface.points.size(); ++p) sum += (e.surface.points[p] - guide->surface.points[p]).norm();
        return sum / double(e.surface.points.size());
      };
      CHECK(meanDistance(*close) < meanDistance(*smooth));
      CHECK(meanDistance(*smooth) < meanDistance(*regular));
      // The weight is checked.
      for (double weight : {0.0, -1.0, std::numeric_limits<double>::quiet_NaN()}) {
        chosen.templateGuideSmoothness = weight;
        CHECK_THROWS_AS(evaluator.evaluate(model, chosen), af::Error);
      }
      // The layout of the nodes can be shown.
      Settings shownSettings = settings;
      shownSettings.templateDepth = 6;
      shownSettings.templateOverlays.atNodes = true;
      const auto shown = evaluator.evaluate(model, shownSettings);
      REQUIRE(shown->medialTemplate);
      REQUIRE(shown->templateOverlays.atNodes);
      const auto& nodes = *shown->templateOverlays.atNodes;
      CHECK(nodes.domainVertices.size() == shown->medialTemplate->domainVertices.size());
      CHECK(nodes.vertexClasses == shown->medialTemplate->vertexClasses);
      CHECK(samples::distance(nodes.surfaceVertices, shown->medialTemplate->surfaceVertices) > 1e-4 * size);
      for (const af::Vec3& p : nodes.surfaceSegments) REQUIRE(p.allFinite());
    }

    // The fits to a guide start from the smoothing: the choice reaches them.
    settings.templateInterior = Interior::GuideGBS;
    settings.templateSmoothingOrder = 3;
    settings.templateWeights = Settings::TemplateWeights::Maxima;
    const auto fitted = evaluator.evaluate(model, settings);
    settings.templateWeights = Settings::TemplateWeights::Vertices;
    CHECK(samples::distance(evaluator.evaluate(model, settings)->templateNet->points, fitted->templateNet->points) >
          1e-6 * size);

    // A harmonic net has every free interior point inside the hull of the
    // rest, so within the bounds of the exterior control points.
    settings.templateInterior = Interior::Smoothing;
    settings.templateSmoothingOrder = 1;
    const auto harmonic = evaluator.evaluate(model, settings);
    af::Box3 box;
    for (std::size_t v = 0; v < net.points.size(); ++v)
      if (!net.interior[v]) box.extend(harmonic->templateNet->points[v]);
    for (std::size_t v = 0; v < net.points.size(); ++v) {
      const af::Vec3& p = harmonic->templateNet->points[v];
      for (int c = 0; c < 3; ++c) {
        CHECK(p[c] >= box.min[c] - 1e-9 * size);
        CHECK(p[c] <= box.max[c] + 1e-9 * size);
      }
    }

    // The order is checked.
    for (int order : {0, 4}) {
      settings.templateSmoothingOrder = order;
      CHECK_THROWS_AS(evaluator.evaluate(model, settings), af::Error);
    }
  }
}

TEST_CASE("template types: placed points are kept by every way of setting the interior") {
  using Interior = Settings::TemplateInterior;
  for (PatchType type : {PatchType::TemplateGBS, PatchType::HybridGBS})
    for (Interior interior : {Interior::Smoothing, Interior::Elevation, Interior::GuideGBS, Interior::GuideBiharmonic}) {
      CAPTURE(int(type));
      CAPTURE(int(interior));
      PatchModel model = samples::load("cagd86.gbp");
      Settings settings = settingsFor(type, 5);
      settings.templateInterior = interior;
      Evaluator evaluator;
      const auto before = evaluator.evaluate(model, settings);
      const double size = before->surface.bounds().diagonal();
      const std::size_t vertex = firstInterior(*before->templateNet);
      const af::Vec3 to = before->templateNet->points[vertex] + af::Vec3(0, 0, 0.1 * size);
      moveTemplatePoint(model, *before, vertex, to);
      const auto after = evaluator.evaluate(model, settings, Change::Interior);
      CHECK((after->templateNet->points[vertex] - to).norm() < 1e-12 * size);
      CHECK(samples::distance(after->surface.points, before->surface.points) > 1e-4 * size);
    }
}

TEST_CASE("template types: the depth a Hybrid patch needs") {
  const PatchModel three = samples::load("cagd86.gbp"), two = samples::load("patch-1.mgbs");
  REQUIRE(three.loops[0][0].rows.size() == 3);
  REQUIRE(two.loops[0][0].rows.size() == 2);
  CHECK(hybridDepth(three) == 5);
  CHECK(hybridDepth(two) == 4);
  const auto deficiency = [](const PatchModel& model, PatchType type, int depth, std::string& warning) {
    const auto e = Evaluator().evaluate(model, settingsFor(type, depth));
    warning = e->warning;
    const auto d = e->field({FieldId::Deficiency});
    return *std::min_element(d.begin(), d.end());
  };
  std::string warning;
  // Below that depth the exterior weighs more than 1 inside, which is said.
  CHECK(deficiency(three, PatchType::HybridGBS, 4, warning) < -0.1);
  CHECK(warning.find("negative weight") != std::string::npos);
  CHECK(deficiency(three, PatchType::HybridGBS, 5, warning) > -0.01);
  CHECK(warning.empty());
  CHECK(deficiency(two, PatchType::HybridGBS, 4, warning) > -0.01);
  CHECK(warning.empty());
  // The template patch has its own two exterior rows, whatever the ribbons.
  CHECK(deficiency(three, PatchType::TemplateGBS, 4, warning) > -0.01);
  CHECK(warning.empty());
}

TEST_CASE("template types: fields") {
  for (const char* file : {"cagd86.gbp", "DoubleVB.gbs", "VShape_hole.mgbs"})
    for (PatchType type : {PatchType::TemplateGBS, PatchType::HybridGBS}) {
      INFO(std::string(file));
      CAPTURE(int(type));
      const PatchModel model = samples::load(file);
      // (Depth 5: cagd86.gbp has ribbons of three rows, see hybridDepth().)
      const auto e = Evaluator().evaluate(model, settingsFor(type, 5));
      CHECK(e->warning.empty());
      const auto gbs = Evaluator().evaluate(model, samples::settingsFor(PatchType::CurvedDomainGBS));
      const std::size_t n = e->surface.points.size();
      CHECK(e->has(FieldId::S));
      CHECK(e->has(FieldId::H));
      CHECK(e->has(FieldId::SideBlend));
      CHECK(e->has(FieldId::Deficiency));
      // Only the Hybrid patch blends the control points of the ribbons as they are.
      CHECK(e->has(FieldId::ControlBlend) == (type == PatchType::HybridGBS));
      if (type == PatchType::TemplateGBS) CHECK_THROWS_AS(e->field({FieldId::ControlBlend, 0, 0, 0, 0}), af::Error);
      else CHECK(e->field({FieldId::ControlBlend, 0, 0, 0, 0}).size() == n);

      // The side blends and the deficiency make up 1; the deficiency is what
      // the interior control points get: none on the boundary, some inside.
      std::vector<double> total(n, 0.0);
      for (int loop = 0; loop < e->loops(); ++loop)
        for (int side = 0; side < e->sides(loop); ++side) {
          const auto blend = e->field({FieldId::SideBlend, loop, side});
          REQUIRE(blend.size() == n);
          for (std::size_t v = 0; v < n; ++v) {
            CHECK(blend[v] >= -1e-12);
            total[v] += blend[v];
          }
          if (e->domain == gbs->domain) {  // (a hole is not placed the same way twice)
            CHECK(e->field({FieldId::S, loop, side}) == gbs->field({FieldId::S, loop, side}));
            CHECK(e->field({FieldId::H, loop, side}) == gbs->field({FieldId::H, loop, side}));
          }
        }
      const auto deficiency = e->field({FieldId::Deficiency});
      std::set<af::Index> boundary;
      for (const auto& edge : samples::boundaryEdges(e->surface)) boundary.insert(edge[0]);
      double largest = 0;
      for (std::size_t v = 0; v < n; ++v) {
        CHECK(total[v] + deficiency[v] == doctest::Approx(1.0).epsilon(1e-12));
        if (boundary.count(af::Index(v))) CHECK(std::abs(deficiency[v]) < 1e-9);
        largest = std::max(largest, deficiency[v]);
      }
      CHECK(largest > 0.05);
    }
}

// The biharmonic guide reads the cross-derivatives of the ribbons along the
// boundary; an interior update must give it those of the ribbons as they are
// now — as it does for a patch with constraints, whose ribbons the library
// rebuilds (identity scalars leave them the given ones, to the bit).
TEST_CASE("template types: an interior update of a ribbon reaches the biharmonic guide") {
  for (const char* file : {"patch-1.mgbs", "VShape.ngbs"}) {
    INFO(std::string(file));
    const PatchModel original = samples::load(file);
    Settings settings = settingsFor(PatchType::HybridGBS, hybridDepth(original), 8);
    settings.templateInterior = Settings::TemplateInterior::GuideBiharmonic;
    PatchModel moved = original;
    const Handle handle{Handle::Control, 0, 1, 1, 1};
    const af::Vec3 size = Evaluator().evaluate(original, settings)->surface.bounds().size();
    REQUIRE(move(moved, handle, position(moved, handle) + 0.1 * af::Vec3(0.0, 0.0, size.norm())) == Change::Interior);

    // Without constraints ...
    Evaluator plain;
    const auto before = plain.evaluate(original, settings);
    const auto updated = plain.evaluate(moved, settings, Change::Interior);
    CHECK(samples::distance(updated->surface.points, before->surface.points) > 1e-4 * size.norm());
    // ... and with scalars that are 1 and 0.
    Evaluator constrained;
    PatchModel same = original;
    setConstantScalars(same, *constrained.evaluate(original, settings), 1.0, 0.0);
    constrained.evaluate(same, settings, Change::Interior);
    PatchModel sameMoved = moved;
    sameMoved.constraints = same.constraints;
    sameMoved.constraintStructure = same.constraintStructure;
    const auto reference = constrained.evaluate(sameMoved, settings, Change::Interior);
    CHECK(samples::distance(updated->surface.points, reference->surface.points) < 1e-9 * size.norm());
  }
}
