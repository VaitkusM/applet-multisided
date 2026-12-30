// Evaluation: every offered combination gives a valid mesh that interpolates
// the boundary; fields; cheap updates equal full evaluations; errors.
#include "samples.hh"

#include <libcdgbs/SurfGBS.hpp>

#include <cmath>
#include <set>

using namespace patch;

namespace {

// Every combination of domain and parameterization offered for `type`.
std::vector<Settings> combinations(PatchType type, int resolution) {
  Settings settings = samples::settingsFor(type, resolution);
  if (overCurvedDomain(type)) return {settings};
  std::vector<Settings> all;
  for (DomainType domain : domains(type))
    for (ParamType parameterization : parameterizations(type)) {
      settings.domain = domain;
      settings.parameterization = parameterization;
      all.push_back(settings);
    }
  return all;
}

// `count` + 1 points along the boundary curve of a side.
std::vector<af::Vec3> sampleBoundary(const Side& side, int count) {
  Geometry::PointVector row;
  for (const af::Vec3& p : side.rows[0]) row.push_back(samples::point(p));
  const auto degree = std::size_t(side.degree);
  // A closed side in libcdgbs's form: an ordinary B-spline over [0, 1].
  const Geometry::BSSurface closed =
      side.closed ? libcdgbs::SurfGBS::makePeriodicRibbon(degree, side.knots, row, 1) : Geometry::BSSurface();
  const Geometry::BSCurve clamped = side.closed ? Geometry::BSCurve() : Geometry::BSCurve(degree, side.knots, row);
  std::vector<af::Vec3> points;
  for (int i = 0; i <= count; ++i) {
    const double u = double(i) / count;
    points.push_back(samples::vec(side.closed ? closed.eval(u, 0.0) : clamped.eval(u)));
  }
  return points;
}

template <class Vec>
double distanceToSegment(const Vec& p, const Vec& a, const Vec& b) {
  const Vec ab = b - a;
  const double t = ab.squaredNorm() > 0 ? std::clamp((p - a).dot(ab) / ab.squaredNorm(), 0.0, 1.0) : 0.0;
  return (p - (a + t * ab)).norm();
}

template <class Vec>
double distanceToPolyline(const Vec& p, const std::vector<Vec>& polyline) {
  double d = std::numeric_limits<double>::infinity();
  for (std::size_t i = 0; i + 1 < polyline.size(); ++i)
    d = std::min(d, distanceToSegment(p, polyline[i], polyline[i + 1]));
  return d;
}

double sizeOf(const af::TriMesh& mesh) { return mesh.bounds().diagonal(); }

// The checks every evaluation must pass, whatever the type and settings.
void checkEvaluation(const PatchModel& model, const Settings& settings, const Evaluation& e) {
  const af::TriMesh& mesh = e.surface;
  const double size = sizeOf(mesh);
  REQUIRE(e.domain.size() == mesh.points.size());
  REQUIRE_FALSE(mesh.triangles.empty());
  CHECK(e.seconds > 0);

  // Finite points; triangles counter-clockwise in the domain.
  std::size_t notFinite = 0, clockwise = 0;
  for (const af::Vec3& p : mesh.points) notFinite += !p.allFinite();
  for (const auto& t : mesh.triangles) {
    REQUIRE(std::max({t[0], t[1], t[2]}) < mesh.points.size());
    const af::Vec2 a = e.domain[t[1]] - e.domain[t[0]], b = e.domain[t[2]] - e.domain[t[0]];
    clockwise += a.x() * b.y() - a.y() * b.x() <= 0;
  }
  CHECK(notFinite == 0);
  CHECK(clockwise == 0);

  // The patch faces the side from which its outer loop runs counter-clockwise:
  // the vector area of the mesh agrees with that of the loop (same for all types).
  af::Vec3 meshArea = af::Vec3::Zero(), loopArea = af::Vec3::Zero();
  for (const auto& t : mesh.triangles)
    meshArea += (mesh.points[t[1]] - mesh.points[t[0]]).cross(mesh.points[t[2]] - mesh.points[t[0]]);
  for (const Side& side : model.loops[0]) {
    const auto curve = sampleBoundary(side, 50);
    for (std::size_t i = 0; i + 1 < curve.size(); ++i) loopArea += curve[i].cross(curve[i + 1]);
  }
  CHECK(meshArea.normalized().dot(loopArea.normalized()) > 0.9);

  // The outline: one polyline per side, joined around each loop.
  const std::size_t loops = overCurvedDomain(settings.type) ? model.loops.size() : 1;
  REQUIRE(e.loops() == int(loops));
  std::size_t first = 0;
  for (int l = 0; l < e.loops(); ++l) {
    const auto n = std::size_t(e.sides(l));
    REQUIRE(first + n <= e.outline.size());
    for (std::size_t i = 0; i < n; ++i)
      CHECK((e.outline[first + i].back() - e.outline[first + (i + 1) % n].front()).norm() < 1e-9);
    first += n;
  }
  CHECK(first == e.outline.size());

  // Boundary interpolation, both ways.  (1) Every boundary vertex of the mesh
  // is on a boundary curve: up to the sag of the 400-segment polylines the
  // curves are sampled as, far below 1e-4 of the size.  (2) Every curve point
  // is near the mesh boundary: within the sag of a boundary edge, for which a
  // quarter of the longest edge is a generous bound.
  std::vector<std::vector<af::Vec3>> curves;
  for (std::size_t l = 0; l < loops; ++l)
    for (const Side& side : model.loops[l]) curves.push_back(sampleBoundary(side, 400));
  const auto edges = samples::boundaryEdges(mesh);
  double offCurve = 0, longest = 0, offMesh = 0;
  for (const auto& edge : edges) {
    double d = std::numeric_limits<double>::infinity();
    for (const auto& curve : curves) d = std::min(d, distanceToPolyline(mesh.points[edge[0]], curve));
    offCurve = std::max(offCurve, d);
    longest = std::max(longest, (mesh.points[edge[1]] - mesh.points[edge[0]]).norm());
  }
  // (The template patch has its own exterior control points, fitted to the
  // ribbons: it approximates the boundary curves unless they are Bezier.  The
  // pullback of the implicit parameters changes the h of the other sides along
  // a side, and with it how near: measured up to 1.6% on pd-pocket.mgbs with
  // the default of 2, against 0.3% without.)
  const bool pulledBack = settings.localParameters == Settings::LocalParameters::Implicit && settings.implicitPullback > 0;
  CHECK(offCurve < (settings.type == PatchType::TemplateGBS ? (pulledBack ? 2e-2 : 1e-2) : 1e-4) * size);
  for (const auto& curve : curves)
    for (std::size_t i = 0; i < curve.size(); i += 8) {
      double d = std::numeric_limits<double>::infinity();
      for (const auto& edge : edges)
        d = std::min(d, distanceToSegment(curve[i], mesh.points[edge[0]], mesh.points[edge[1]]));
      offMesh = std::max(offMesh, d);
    }
  CHECK(offMesh < 0.25 * longest);
}

// The local parameters and the blend functions of an evaluation.
void checkFields(const Evaluation& e) {
  std::set<af::Index> boundary;
  for (const auto& edge : samples::boundaryEdges(e.surface)) boundary.insert(edge[0]);
  double domainSize = 0;
  for (const af::Vec2& p : e.domain) domainSize = std::max(domainSize, p.norm());
  const std::size_t vertices = e.domain.size();

  std::vector<double> total(vertices, 0.0);  // of all blends
  std::size_t outline = 0;
  for (int l = 0; l < e.loops(); ++l)
    for (int i = 0; i < e.sides(l); ++i, ++outline) {
      CAPTURE(l);
      CAPTURE(i);
      const auto s = e.field({FieldId::S, l, i}), h = e.field({FieldId::H, l, i});
      REQUIRE(s.size() == vertices);
      REQUIRE(h.size() == vertices);
      const auto& polyline = e.outline[outline];
      const bool closed = (polyline.front() - polyline.back()).norm() < 1e-9 * domainSize;
      double sMin = 1, sMax = 0, hMin = 1, hOnSide = 0, sAtStart = 1, sAtEnd = 0;
      for (std::size_t v = 0; v < vertices; ++v) {
        sMin = std::min(sMin, s[v]);
        sMax = std::max(sMax, s[v]);
        hMin = std::min(hMin, h[v]);
        // (CD-GBS stores its domain mesh in single precision.)
        if (boundary.count(af::Index(v)) && distanceToPolyline(e.domain[v], polyline) < 1e-6 * domainSize) {
          hOnSide = std::max(hOnSide, std::abs(h[v]));
          if ((e.domain[v] - polyline.front()).norm() < 1e-6 * domainSize) sAtStart = s[v];
          if ((e.domain[v] - polyline.back()).norm() < 1e-6 * domainSize) sAtEnd = s[v];
        }
      }
      CHECK(sMin >= -1e-9);
      CHECK(sMax <= 1 + 1e-9);
      CHECK(hMin >= -1e-9);
      CHECK(hOnSide < 1e-9);
      if (!closed) {  // a closed side has no ends: its s is periodic
        CHECK(std::abs(sAtStart) < 1e-9);
        CHECK(std::abs(sAtEnd - 1) < 1e-9);
      }
      if (!e.has(FieldId::SideBlend)) continue;
      const auto blend = e.field({FieldId::SideBlend, l, i});
      for (std::size_t v = 0; v < vertices; ++v) total[v] += blend[v];
    }
  // Patches that are not blends of their sides (the discrete surfaces, the
  // elastic patch, the S-patch) have the local parameters — and the S-patch
  // the blends of its control points.
  if (!e.has(FieldId::SideBlend)) {
    CHECK_FALSE(e.has(FieldId::Deficiency));
    CHECK_THROWS_AS(e.field({FieldId::SideBlend, 0, 0}), af::Error);
    CHECK_THROWS_AS(e.field({FieldId::Deficiency}), af::Error);
    return;
  }
  if (e.has(FieldId::Deficiency)) {
    const auto deficiency = e.field({FieldId::Deficiency});
    for (std::size_t v = 0; v < vertices; ++v) total[v] += deficiency[v];
  }
  double error = 0;
  for (double t : total) error = std::max(error, std::abs(t - 1));
  CHECK(error < 1e-9);
}

std::shared_ptr<const Evaluation> fresh(const PatchModel& model, const Settings& settings) {
  return Evaluator().evaluate(model, settings);
}

}  // namespace

TEST_CASE("every offered combination evaluates, interpolates the boundary and has sound fields") {
  for (const auto& sample : samples::kSamples) {
    const PatchModel model = samples::load(sample.file);
    Evaluator evaluator;
    for (PatchType type : sample.types) {
      // Two corners of this loop are smooth.  The transfinite types take the
      // surface normal at a corner from the two tangents there, so they are
      // ill-defined for it (some combinations give non-finite points, which
      // the Evaluator reports); only CD-GBS, which merges such sides, is checked.
      if (std::string(sample.file) == "pd-pocket.mgbs" && !overCurvedDomain(type)) continue;
      for (const Settings& settings : combinations(type, 8)) {
        INFO(std::string(sample.file));
        CAPTURE(int(type));
        CAPTURE(int(settings.domain));
        CAPTURE(int(settings.parameterization));
        const auto evaluation = evaluator.evaluate(model, settings);
        checkEvaluation(model, settings, *evaluation);
        checkFields(*evaluation);
        // (Not blends of their sides: the discrete surfaces and the elastic patch.)
        CHECK(evaluation->has(FieldId::SideBlend) ==
              (type != PatchType::CurvedDomainBiharmonic && type != PatchType::Elastic && type != PatchType::Harmonic &&
               type != PatchType::SPatch && type != PatchType::BiharmonicSPatch));
        CHECK(evaluation->has(FieldId::Deficiency) ==
              (type == PatchType::Midpoint || type == PatchType::GeneralizedBezier || type == PatchType::HybridGB ||
               (overCurvedDomain(type) && type != PatchType::CurvedDomainBiharmonic)));
        CHECK(evaluation->midpoint.has_value() == (type == PatchType::Midpoint));
      }
    }
  }
}

TEST_CASE("curve loops evaluate as CD-GBS once they have ribbons") {
  for (const char* file : {"cagd86.lop", "pocket6sided.lop"}) {
    INFO(std::string(file));
    PatchModel model = samples::load(file);
    Evaluator evaluator;
    CHECK_THROWS_AS(evaluator.evaluate(model, samples::settingsFor(PatchType::CurvedDomainGBS)), af::Error);
    generateRibbons(model);
    const Settings settings = samples::settingsFor(PatchType::CurvedDomainGBS);
    const auto evaluation = evaluator.evaluate(model, settings);
    checkEvaluation(model, settings, *evaluation);
    checkFields(*evaluation);
  }
}

TEST_CASE("the resolution of CD-GBS does not depend on the scale of the model") {
  PatchModel model = samples::load("patch-1.mgbs");
  Evaluator evaluator;
  const Settings settings = samples::settingsFor(PatchType::CurvedDomainGBS, 10);
  const auto small = evaluator.evaluate(model, settings);
  for (auto& side : model.loops[0])
    for (auto& row : side.rows)
      for (af::Vec3& p : row) p *= 1024;  // a power of two: the same arithmetic
  const auto large = evaluator.evaluate(model, settings);
  CHECK(large->surface.points.size() == small->surface.points.size());
  // Roughly `resolution` edges along each of the four sides.
  const std::size_t boundary = samples::boundaryEdges(small->surface).size();
  CHECK(boundary >= 4 * 8);
  CHECK(boundary <= 4 * 12);
}

TEST_CASE("control point blends") {
  SUBCASE("GB: the blends of the control points and the deficiency sum to 1") {
    const PatchModel model = samples::load("cagd86.gbp");
    const auto e = fresh(model, samples::settingsFor(PatchType::GeneralizedBezier, 6));
    std::vector<double> total = e->field({FieldId::Deficiency});
    for (const Handle& handle : handles(model, PatchType::GeneralizedBezier)) {
      if (handle.kind != Handle::Control) continue;
      const auto blend = e->field({FieldId::ControlBlend, 0, handle.side, handle.row, handle.column});
      for (std::size_t v = 0; v < total.size(); ++v) total[v] += blend[v];
    }
    for (double t : total) CHECK(std::abs(t - 1) < 1e-12);
    CHECK_THROWS_AS(e->field({FieldId::ControlBlend, 0, 0, 3, 0}), af::Error);  // no such layer
    CHECK_THROWS_AS(e->field({FieldId::S, 0, 5}), af::Error);                   // no such side
    CHECK_FALSE(fresh(model, samples::settingsFor(PatchType::Midpoint, 6))->has(FieldId::ControlBlend));
  }
  SUBCASE("CD-GBS: the blends of a side's control points sum to the side's blend") {
    for (const char* file : {"patch-1.mgbs", "DoubleVB.gbs", "VShape_hole.mgbs"}) {
      INFO(std::string(file));
      const PatchModel model = samples::loadRaw(file);
      Settings settings = samples::settingsFor(PatchType::CurvedDomainGBS, 6);
      const auto e = fresh(model, settings);
      for (std::size_t l = 0; l < model.loops.size(); ++l)
        for (std::size_t i = 0; i < model.loops[l].size(); ++i) {
          const Side& side = model.loops[l][i];
          std::vector<double> total(e->domain.size(), 0.0);
          for (int row = 0; row < int(side.rows.size()); ++row)
            for (int column = 0; column < side.columns(); ++column) {
              const auto blend = e->field({FieldId::ControlBlend, int(l), int(i), row, column});
              for (std::size_t v = 0; v < total.size(); ++v) total[v] += blend[v];
            }
          const auto expected = e->field({FieldId::SideBlend, int(l), int(i)});
          double error = 0;
          for (std::size_t v = 0; v < total.size(); ++v) error = std::max(error, std::abs(total[v] - expected[v]));
          CHECK(error < 1e-12);
          CHECK_THROWS_AS(e->field({FieldId::ControlBlend, int(l), int(i), 0, side.columns()}), af::Error);
        }
      settings.displacement = true;  // not a blend of the model's control points
      CHECK_FALSE(fresh(model, settings)->has(FieldId::ControlBlend));
    }
  }
}

TEST_CASE("the blend of a control point is how the patch follows it") {
  // Moving one control point by `offset` moves every vertex by its blend
  // times the offset; CD-GBS then divides by the sum of all blends.
  const af::Vec3 offset(3, -2, 5);
  const auto check = [&](const char* file, PatchType type, bool merge) {
    INFO(std::string(file));
    const PatchModel model = merge ? samples::load(file) : samples::loadRaw(file);
    Settings settings = samples::settingsFor(type, 6);
    Evaluator evaluator;
    const auto before = evaluator.evaluate(model, settings);
    std::vector<double> sum(before->domain.size(), 1.0);
    if (type == PatchType::CurvedDomainGBS) {
      const auto deficiency = before->field({FieldId::Deficiency});
      for (std::size_t v = 0; v < sum.size(); ++v) sum[v] = 1 - deficiency[v];
    }
    int checked = 0;
    for (const Handle& handle : handles(model, type)) {
      if (handle.kind != Handle::Control || handle.row == 0) continue;
      // CD-GBS has a blend per control point of a side, and a handle may move
      // several: leave those out.  (A GB blend is that of the shared point.)
      int twins = 0;
      for (const auto& loop : model.loops)
        for (const Side& side : loop)
          for (const auto& row : side.rows)
            for (const af::Vec3& p : row) twins += (p - position(model, handle)).norm() < 1e-3;
      if (type == PatchType::CurvedDomainGBS && twins != 1) continue;
      PatchModel moved = model;
      move(moved, handle, position(model, handle) + offset);
      const auto after = evaluator.evaluate(moved, settings, Change::Interior);
      const auto blend = before->field({FieldId::ControlBlend, handle.loop, handle.side, handle.row, handle.column});
      double error = 0;
      for (std::size_t v = 0; v < blend.size(); ++v)
        error = std::max(error, (after->surface.points[v] - before->surface.points[v] - blend[v] / sum[v] * offset).norm());
      INFO("side " << handle.side << ", row " << handle.row << ", column " << handle.column);
      CHECK(error < 1e-9);
      ++checked;
    }
    return checked;
  };
  CHECK(check("cagd86.gbp", PatchType::GeneralizedBezier, false) == 20);  // all but the boundary
  CHECK(check("patch-1.mgbs", PatchType::CurvedDomainGBS, false) >= 8);
  // Sides merged at smooth corners: the control points are found in the merged sides.
  CHECK(Evaluator().evaluate(samples::load("pd-pocket.mgbs"), samples::settingsFor(PatchType::CurvedDomainGBS, 6))->sides() == 6);
  CHECK(check("pd-pocket.mgbs", PatchType::CurvedDomainGBS, true) >= 12);
  CHECK(check("pd-pocket.mgbs", PatchType::CurvedDomainGBS, false) >= 16);
  // A closed hole side: every column, also those the library stores twice.
  CHECK(check("VShape_hole.mgbs", PatchType::CurvedDomainGBS, true) >= 12);
}

TEST_CASE("an interior update equals a full evaluation") {
  SUBCASE("transfinite types: multiplier, handler, midpoint; boundary changes") {
    for (PatchType type : samples::kTransfinite)
      for (DomainType domain : domains(type)) {
        CAPTURE(int(type));
        CAPTURE(int(domain));
        PatchModel model = samples::load("cagd86.lop");
        Settings settings = samples::settingsFor(type);
        settings.domain = domain;
        Evaluator evaluator;
        const auto before = evaluator.evaluate(model, settings);

        model.loops[0][2].multiplier = 1.5;
        model.loops[0][0].handler = af::Vec3(0, 0, 1);
        if (type == PatchType::Midpoint) model.midpoint = *before->midpoint + af::Vec3(0, 0, 10);
        auto updated = evaluator.evaluate(model, settings, Change::Interior);
        // (The C0 Coons and the harmonic surface have no cross-tangents to lengthen or turn.)
        if (hasCrossTangents(type)) CHECK(samples::distance(updated->surface.points, before->surface.points) > 1);
        else CHECK(samples::distance(updated->surface.points, before->surface.points) == 0);
        CHECK(samples::distance(updated->surface.points, fresh(model, settings)->surface.points) == 0);
        if (type == PatchType::Midpoint) CHECK((*updated->midpoint - *model.midpoint).norm() < 1e-9);

        model.loops[0][0].handler.reset();  // back to automatic
        model.midpoint.reset();
        updated = evaluator.evaluate(model, settings, Change::Interior);
        CHECK(samples::distance(updated->surface.points, fresh(model, settings)->surface.points) == 0);

        // A boundary point: the normals remembered for the old curves must go.
        const Handle corner = handles(model, type).front();
        CHECK(move(model, corner, position(model, corner) + af::Vec3(3, 1, -2)) == Change::Boundary);
        updated = evaluator.evaluate(model, settings, Change::Boundary);
        CHECK(samples::distance(updated->surface.points, fresh(model, settings)->surface.points) == 0);
        updated = evaluator.evaluate(model, settings, Change::Interior);
        CHECK(samples::distance(updated->surface.points, fresh(model, settings)->surface.points) == 0);
      }
  }
  SUBCASE("GB: any control point") {
    for (DomainType domain : domains(PatchType::GeneralizedBezier)) {
      CAPTURE(int(domain));
      PatchModel model = samples::load("cagd86.gbp");
      Settings settings = samples::settingsFor(PatchType::GeneralizedBezier);
      settings.domain = domain;
      Evaluator evaluator;
      const auto before = evaluator.evaluate(model, settings);
      for (const Handle& handle : handles(model, settings.type)) {
        if (handle.kind == Handle::Control && handle.row == 0) continue;
        CHECK(move(model, handle, position(model, handle) + af::Vec3(1, -2, 3)) == Change::Interior);
      }
      auto updated = evaluator.evaluate(model, settings, Change::Interior);
      CHECK(samples::distance(updated->surface.points, before->surface.points) > 0.1);
      CHECK(samples::distance(updated->surface.points, fresh(model, settings)->surface.points) == 0);
      CHECK(move(model, {Handle::Control, 0, 2, 0, 1}, af::Vec3(-100, 50, 60)) == Change::Boundary);
      updated = evaluator.evaluate(model, settings, Change::Boundary);
      CHECK(samples::distance(updated->surface.points, fresh(model, settings)->surface.points) == 0);
    }
  }
  SUBCASE("CD-GBS: rows from the third on leave the domain alone") {
    for (bool displacement : {false, true}) {
      CAPTURE(displacement);
      PatchModel model = samples::load("cagd86.gbp");  // three rows
      Settings settings = samples::settingsFor(PatchType::CurvedDomainGBS);
      settings.displacement = displacement;
      Evaluator evaluator;
      const auto before = evaluator.evaluate(model, settings);
      for (const Handle& handle : handles(model, settings.type))
        if (handle.row == 2)
          CHECK(move(model, handle, position(model, handle) + af::Vec3(2, 2, 2)) == Change::Interior);
      const auto updated = evaluator.evaluate(model, settings, Change::Interior);
      CHECK(updated->domain == before->domain);
      CHECK(samples::distance(updated->surface.points, before->surface.points) > 0.01);
      CHECK(samples::distance(updated->surface.points, fresh(model, settings)->surface.points) <
            1e-12 * sizeOf(before->surface));
    }
  }
  SUBCASE("CD-GBS: the second row moves the patch over the domain it has") {
    for (const char* file : {"patch-1.mgbs", "VShape_hole.mgbs"}) {
      INFO(std::string(file));
      const PatchModel original = samples::load(file);
      PatchModel model = original;
      const Settings settings = samples::settingsFor(PatchType::CurvedDomainGBS);
      Evaluator evaluator;
      const auto before = evaluator.evaluate(model, settings);
      const double size = sizeOf(before->surface);
      for (const Handle& handle : handles(model, settings.type))
        if (handle.row == 1)
          CHECK(move(model, handle, position(model, handle) + af::Vec3(0.01, 0.02, 0.03) * size) == Change::Interior);
      const auto updated = evaluator.evaluate(model, settings, Change::Interior);
      CHECK(updated->domain == before->domain);
      CHECK(updated->surface.triangles == before->surface.triangles);
      CHECK(samples::distance(updated->surface.points, before->surface.points) > 1e-3 * size);
      // The boundary is where it was.
      double moved = 0;
      for (const auto& edge : samples::boundaryEdges(before->surface))
        moved = std::max(moved, (updated->surface.points[edge[0]] - before->surface.points[edge[0]]).norm());
      CHECK(moved < 1e-12 * size);
      // Moving back restores the patch exactly: nothing accumulates.
      const auto restored = evaluator.evaluate(original, settings, Change::Interior);
      CHECK(samples::distance(restored->surface.points, before->surface.points) < 1e-12 * size);
    }
  }
  SUBCASE("a change that is not interior after all is evaluated in full") {
    const Settings settings = samples::settingsFor(PatchType::CurvedDomainGBS);
    Evaluator evaluator;
    evaluator.evaluate(samples::load("patch-1.mgbs"), settings);
    const PatchModel other = samples::load("DoubleVB.gbs");
    const auto updated = evaluator.evaluate(other, settings, Change::Interior);
    CHECK(samples::distance(updated->surface.points, fresh(other, settings)->surface.points) == 0);

    const Settings coons = samples::settingsFor(PatchType::GeneralizedCoons);
    evaluator.evaluate(samples::load("cagd86.lop"), coons);
    const PatchModel six = samples::load("pocket6sided.lop");
    CHECK(samples::distance(evaluator.evaluate(six, coons, Change::Interior)->surface.points,
                            fresh(six, coons)->surface.points) == 0);
  }
}

TEST_CASE("earlier evaluations are not affected by later ones") {
  const PatchModel model = samples::load("cagd86.gbp");
  for (PatchType type : {PatchType::GeneralizedBezier, PatchType::Midpoint, PatchType::CurvedDomainGBS}) {
    CAPTURE(int(type));
    const Settings settings = samples::settingsFor(type);
    Evaluator evaluator;
    const auto first = evaluator.evaluate(model, settings);
    const auto points = first->surface.points;
    const auto s = first->field({FieldId::S, 0, 1}), blend = first->field({FieldId::SideBlend, 0, 1});
    PatchModel edited = model;
    move(edited, {Handle::Control, 0, 1, 1, 2}, af::Vec3(0, 0, 0));
    evaluator.evaluate(edited, settings, Change::Interior);
    move(edited, {Handle::Control, 0, 1, 0, 2}, af::Vec3(0, 0, 0));
    evaluator.evaluate(edited, settings, Change::Boundary);
    CHECK(first->surface.points == points);
    CHECK(first->field({FieldId::S, 0, 1}) == s);
    CHECK(first->field({FieldId::SideBlend, 0, 1}) == blend);
  }
}

// --- h-widths ---------------------------------------------------------------------

namespace {

using Widths = std::vector<std::array<double, 2>>;

Settings withHWidths(HWidths mode, Widths values = {}, int resolution = 12) {
  Settings settings = samples::settingsFor(PatchType::CurvedDomainGBS, resolution);
  settings.hWidths = mode;
  settings.hWidthValues = std::move(values);
  return settings;
}

Settings withThresholds(double angle, double ratio) {
  Settings settings = withHWidths(HWidths::Automatic);
  settings.hWidthAngle = angle;
  settings.hWidthRatio = ratio;
  return settings;
}

// What an h-width is, for a single loop without merged sides.  On the
// vertices of the next side, where that side's own parameter is t, the h of
// side i is min(1, t / width towards it) — a ramp over the window, 1 beyond —
// and its s is 1 within the window; on those of the previous side they are
// min(1, (1 - t) / width towards that) and 0.  Checks this for every side with
// the given widths; returns the number of vertices checked.
int checkWindows(const Evaluation& e, const Widths& widths) {
  const auto n = std::size_t(e.sides());
  REQUIRE(widths.size() == n);
  REQUIRE(e.outline.size() == n);
  std::set<af::Index> boundary;
  for (const auto& edge : samples::boundaryEdges(e.surface)) boundary.insert(edge[0]);
  double domainSize = 0;
  for (const af::Vec2& p : e.domain) domainSize = std::max(domainSize, p.norm());
  int checked = 0;
  double errorH = 0, errorS = 0;
  for (std::size_t i = 0; i < n; ++i) {
    const auto h = e.field({FieldId::H, 0, int(i)}), s = e.field({FieldId::S, 0, int(i)});
    for (const bool towardsNext : {false, true}) {
      const std::size_t neighbour = towardsNext ? (i + 1) % n : (i + n - 1) % n;
      const double width = widths[i][towardsNext ? 1 : 0];
      const auto t = e.field({FieldId::S, 0, int(neighbour)});
      for (af::Index v : boundary) {
        if (distanceToPolyline(e.domain[v], e.outline[neighbour]) > 1e-6 * domainSize) continue;
        const double fromCorner = towardsNext ? t[v] : 1 - t[v];
        errorH = std::max(errorH, std::abs(h[v] - std::min(1.0, fromCorner / width)));
        // (Not at the very end of the window, where rounding decides.)
        if (fromCorner < width - 1e-6) errorS = std::max(errorS, std::abs(s[v] - (towardsNext ? 1 : 0)));
        ++checked;
      }
    }
  }
  CHECK(errorH < 1e-9);
  CHECK(errorS < 1e-9);
  return checked;
}

double maxDifference(const std::vector<double>& a, const std::vector<double>& b) {
  REQUIRE(a.size() == b.size());
  double d = 0;
  for (std::size_t v = 0; v < a.size(); ++v) d = std::max(d, std::abs(a[v] - b[v]));
  return d;
}

}  // namespace

TEST_CASE("h-widths are reported per evaluated side") {
  for (const auto& sample : samples::kSamples) {
    INFO(std::string(sample.file));
    const PatchModel model = samples::load(sample.file);
    for (PatchType type : sample.types) {
      if (std::string(sample.file) == "pd-pocket.mgbs" && !overCurvedDomain(type)) continue;
      if (!overCurvedDomain(type)) {
        CHECK(fresh(model, samples::settingsFor(type, 4))->hWidths.empty());
        continue;
      }
      const auto automatic = fresh(model, withHWidths(HWidths::Automatic, {}, 6));
      CHECK(automatic->hWidths.size() == automatic->outline.size());
      for (const auto& widths : automatic->hWidths)
        for (double width : widths) CHECK((width > 0 && width <= 1));
      // Off: all windows are whole sides.
      const auto off = fresh(model, withHWidths(HWidths::Off, {}, 6));
      CHECK(off->hWidths == Widths(off->outline.size(), {1.0, 1.0}));
    }
  }
  // The sides are those of the model: two fewer where smooth corners were merged.
  Settings settings = withHWidths(HWidths::Automatic);
  CHECK(fresh(samples::load("pd-pocket.mgbs"), settings)->hWidths.size() == 6);
  CHECK(fresh(samples::loadRaw("pd-pocket.mgbs"), settings)->hWidths.size() == 8);
}

TEST_CASE("h-widths: the window is where h rises from 0 to 1 along the neighbouring sides") {
  const PatchModel model = samples::load("DoubleVB.gbs");  // eight sides, none merged
  const auto automatic = fresh(model, withHWidths(HWidths::Automatic));
  const auto off = fresh(model, withHWidths(HWidths::Off));
  REQUIRE(automatic->sides() == 8);
  CHECK(checkWindows(*automatic, automatic->hWidths) > 8 * 2 * 10);
  // Off is windows of width 1: a window includes the sample at its edge, so
  // one of width 1 holds the s of a side at the far end of its previous side
  // too, and the patch is the same.
  const Widths whole(8, {1.0, 1.0});
  const auto ones = fresh(model, withHWidths(HWidths::Manual, whole));
  CHECK(off->hWidths == whole);
  CHECK(ones->hWidths == whole);
  CHECK(checkWindows(*off, whole) > 8 * 2 * 10);
  CHECK(checkWindows(*ones, whole) > 8 * 2 * 10);
  REQUIRE(ones->domain == off->domain);
  int found = 0;
  for (std::size_t v = 0; v < off->domain.size(); ++v)
    if (off->domain[v] == off->outline[7].front()) {  // where side 7, the one before side 0, begins
      CHECK(std::abs(off->field({FieldId::S, 0, 0})[v]) < 1e-9);
      CHECK(std::abs(ones->field({FieldId::S, 0, 0})[v]) < 1e-9);
      ++found;
    }
  CHECK(found == 1);
  CHECK(samples::distance(ones->surface.points, off->surface.points) == 0.0);
  // The automatic windows of this patch are narrower, and the patch is another.
  CHECK(automatic->hWidths != whole);
  CHECK(samples::distance(automatic->surface.points, off->surface.points) > 1e-3 * sizeOf(off->surface));

  // Manual: side 0 gets a narrower window on its previous side, 7, and a wider
  // one on its next side, 1; the other sides, without an entry, keep theirs.
  REQUIRE(automatic->hWidths[0][0] > 0.3);
  REQUIRE(automatic->hWidths[0][1] < 0.8);
  const Settings settings = withHWidths(HWidths::Manual, {{0.25, 0.9}});
  const auto manual = fresh(model, settings);
  Widths expected = automatic->hWidths;
  expected[0] = {0.25, 0.9};
  CHECK(manual->hWidths == expected);
  CHECK(checkWindows(*manual, expected) > 8 * 2 * 10);
  // The h of side 0 is another function, those of the other sides are the same ...
  REQUIRE(manual->domain == automatic->domain);
  CHECK(maxDifference(manual->field({FieldId::H, 0, 0}), automatic->field({FieldId::H, 0, 0})) > 0.1);
  for (int i = 1; i < 8; ++i)
    CHECK(maxDifference(manual->field({FieldId::H, 0, i}), automatic->field({FieldId::H, 0, i})) < 1e-12);
  // Beyond its window on side 7 the s of side 0 is free, no longer 0 as it is all along that side without windows.
  const auto s0 = manual->field({FieldId::S, 0, 0}), s0Off = off->field({FieldId::S, 0, 0}),
             t7 = manual->field({FieldId::S, 0, 7}), h7 = manual->field({FieldId::H, 0, 7});
  double beyond = 0, beyondOff = 0;
  for (std::size_t v = 0; v < s0.size(); ++v)
    if (h7[v] < 1e-9 && 1 - t7[v] > 0.3) {  // on side 7, outside the window of width 0.25
      beyond = std::max(beyond, std::abs(s0[v]));
      beyondOff = std::max(beyondOff, std::abs(s0Off[v]));
    }
  CHECK(beyond > 0.01);
  CHECK(beyondOff < 1e-9);
  // ... and the patch, which has changed, still interpolates its boundary.
  CHECK(samples::distance(manual->surface.points, automatic->surface.points) > 1e-4 * sizeOf(manual->surface));
  checkEvaluation(model, settings, *manual);
  checkFields(*manual);
}

TEST_CASE("h-widths: lower thresholds give narrower automatic windows") {
  // A window ends at the first sample of the neighbour that reaches the
  // turning angle or the length ratio, so no width grows when a threshold is
  // lowered.  The pocket has long, curved sides: some of its widths do shrink.
  const PatchModel model = samples::load("Pocket.cgb");
  const auto widths = [&](double angle, double ratio) { return fresh(model, withThresholds(angle, ratio))->hWidths; };
  const auto narrower = [](const Widths& a, const Widths& b) {  // nowhere wider, somewhere narrower
    REQUIRE(a.size() == b.size());
    bool nowhereWider = true, somewhere = false;
    for (std::size_t i = 0; i < a.size(); ++i)
      for (std::size_t k = 0; k < 2; ++k) {
        nowhereWider = nowhereWider && a[i][k] <= b[i][k];
        somewhere = somewhere || a[i][k] < b[i][k];
      }
    return nowhereWider && somewhere;
  };
  const Widths standard = widths(30, 2);
  CHECK(standard == fresh(model, withHWidths(HWidths::Automatic))->hWidths);  // the defaults
  CHECK(narrower(widths(15, 2), standard));
  CHECK(narrower(standard, widths(60, 2)));
  CHECK(narrower(widths(30, 1), standard));
  CHECK(narrower(standard, widths(30, 4)));
  // Thresholds that nothing reaches (no side is 100 times as long as its
  // neighbour, nor seen at 180 degrees from the corner): no windows at all.
  CHECK(widths(180, 100) == Widths(standard.size(), {1.0, 1.0}));
  // Out of range: clamped to [1, 180] degrees and [0.1, 100].
  CHECK(widths(1e9, 1e9) == widths(180, 100));
  CHECK(widths(-5, 0) == widths(1, 0.1));
}

TEST_CASE("h-widths: manual values are clamped, kept by interior updates and part of the settings") {
  PatchModel model = samples::load("cagd86.gbp");  // three rows
  const Settings settings = withHWidths(HWidths::Manual, {{0.5, 0.6}, {7, -1}});
  Evaluator evaluator;
  const auto before = evaluator.evaluate(model, settings);
  Widths expected = fresh(model, withHWidths(HWidths::Automatic))->hWidths;
  REQUIRE(expected.size() == 5);
  expected[0] = {0.5, 0.6};
  expected[1] = {1, 0.01};  // clamped to [0.01, 1]
  CHECK(before->hWidths == expected);
  checkEvaluation(model, settings, *before);

  // An interior update keeps the local parameters and the widths they were computed with.
  for (const Handle& handle : handles(model, settings.type))
    if (handle.row == 2) move(model, handle, position(model, handle) + af::Vec3(2, 2, 2));
  const auto updated = evaluator.evaluate(model, settings, Change::Interior);
  CHECK(updated->hWidths == expected);
  CHECK(updated->domain == before->domain);
  CHECK(maxDifference(updated->field({FieldId::H, 0, 0}), before->field({FieldId::H, 0, 0})) == 0);
  CHECK(samples::distance(updated->surface.points, fresh(model, settings)->surface.points) <
        1e-12 * sizeOf(before->surface));

  // Other widths are other settings: everything is recomputed, whatever the change is said to be.
  Settings other = settings;
  other.hWidthValues[0] = {0.9, 0.2};
  const auto changed = evaluator.evaluate(model, other, Change::Interior);
  expected[0] = {0.9, 0.2};
  CHECK(changed->hWidths == expected);
  CHECK(samples::distance(changed->surface.points, fresh(model, other)->surface.points) == 0);
  CHECK(maxDifference(changed->field({FieldId::H, 0, 0}), before->field({FieldId::H, 0, 0})) > 0.1);
  // The same for the mode and the thresholds.
  for (const Settings& next : {withHWidths(HWidths::Off), withThresholds(30, 0.5), withThresholds(10, 2)}) {
    const auto result = evaluator.evaluate(model, next, Change::Interior);
    CHECK(result->hWidths == fresh(model, next)->hWidths);
    CHECK(samples::distance(result->surface.points, fresh(model, next)->surface.points) == 0);
  }
  // More values than sides: the rest is ignored.
  CHECK(fresh(model, withHWidths(HWidths::Manual, Widths(9, {0.5, 0.5})))->hWidths == Widths(5, {0.5, 0.5}));

  // Not-a-number is an error, and only where h-widths exist.
  Settings invalid = settings;
  invalid.hWidthValues[1][0] = std::nan("");
  CHECK_THROWS_AS(evaluator.evaluate(model, invalid), af::Error);
  invalid = settings;
  invalid.hWidthRatio = std::nan("");
  CHECK_THROWS_AS(evaluator.evaluate(model, invalid), af::Error);
  invalid.type = PatchType::Midpoint;
  invalid.domain = domains(invalid.type).front();
  invalid.parameterization = parameterizations(invalid.type).front();
  CHECK_NOTHROW(evaluator.evaluate(model, invalid));
}

TEST_CASE("the simplified domain: straight lines, parabolas and circles in place of the curved one") {
  // (Which sides curve into the domain by enough is a property of the models.)
  const std::map<std::string, std::array<std::size_t, 2>> expected{
      // (Parabolas: with the reversed ones -- 3 of DoubleVB's, 3 of VShape_hole's, all of patch-1's.)
      {"DoubleVB.gbs", {7, 0}}, {"threeloops.mlp", {0, 2}}, {"VShape_hole.mgbs", {4, 1}}, {"patch-1.mgbs", {4, 0}}};
  int simplified = 0;
  for (const auto& sample : samples::kSamples) {
    if (std::find(sample.types.begin(), sample.types.end(), PatchType::CurvedDomainGBS) == sample.types.end()) continue;
    INFO(std::string(sample.file));
    const PatchModel model = samples::load(sample.file);
    Settings settings = samples::settingsFor(PatchType::CurvedDomainGBS, 8);
    const auto curved = fresh(model, settings);
    CHECK_FALSE(curved->simpleDomain.has_value());
    settings.simpleDomain = true;
    CHECK(settings != samples::settingsFor(PatchType::CurvedDomainGBS, 8));
    Evaluator evaluator;
    const auto e = evaluator.evaluate(model, settings);
    REQUIRE(e->simpleDomain.has_value());
    const Evaluation::SimpleDomain& simple = *e->simpleDomain;
    if (!simple.applied) {
      // Refused: the curved domain, with the reason.
      CHECK_FALSE(simple.problem.empty());
      CHECK(e->warning.find("not simplified") != std::string::npos);
      CHECK(e->domain == curved->domain);
      CHECK(samples::distance(e->surface.points, curved->surface.points) == 0);
      continue;
    }
    ++simplified;
    CHECK(simple.problem.empty());
    CHECK(e->warning.find("not simplified") == std::string::npos);
    checkEvaluation(model, settings, *e);
    checkFields(*e);

    // The sides are those of the curved domain, with as many samples each and
    // the corners of the perimeter where they were.
    REQUIRE(e->outline.size() == curved->outline.size());
    REQUIRE(int(simple.sides.size()) == e->sides(0));
    REQUIRE(int(simple.holes.size()) + 1 == e->loops());
    double size = 0;
    for (const af::Vec2& p : e->domain) size = std::max(size, p.norm());
    const double tolerance = 1e-5 * size;  // the mesh has the domain in single precision
    std::size_t parabolas = 0, side = 0;
    for (int loop = 0; loop < e->loops(); ++loop)
      for (int i = 0; i < e->sides(loop); ++i, ++side) {
        CAPTURE(side);
        const auto& polyline = e->outline[side];
        REQUIRE(polyline.size() == curved->outline[side].size());
        double off = 0;
        if (loop == 0) {
          const auto& curve = simple.sides[side];
          parabolas += curve.parabola;
          CHECK((polyline.front() - curved->outline[side].front()).norm() < tolerance);
          CHECK((polyline.back() - curved->outline[side].back()).norm() < tolerance);
          CHECK((curve.points[0] - polyline.front()).norm() < tolerance);
          CHECK((curve.points[2] - polyline.back()).norm() < tolerance);
          if (!curve.parabola) CHECK((curve.points[1] - 0.5 * (curve.points[0] + curve.points[2])).norm() < tolerance);
          // Sample k of n is the curve at k / n.
          const double n = double(polyline.size() - 1);
          for (std::size_t k = 0; k < polyline.size(); ++k) {
            const double u = double(k) / n;
            const af::Vec2 q = (1 - u) * (1 - u) * curve.points[0] + 2 * u * (1 - u) * curve.points[1] + u * u * curve.points[2];
            off = std::max(off, (polyline[k] - q).norm());
          }
          CHECK((!curve.reversed || curve.parabola));
          if (curve.parabola) {
            // Into the domain: the middle control point is on the inner side of
            // the chord (the perimeter runs counter-clockwise), by the threshold at least.
            // A reversed one: on the outer side, by its own threshold.
            const af::Vec2 chord = curve.points[2] - curve.points[0], to = curve.points[1] - curve.points[0];
            const double bulge = chord.x() * to.y() - chord.y() * to.x();
            if (curve.reversed) CHECK(-bulge >= 0.01 * chord.squaredNorm() * (1 - 1e-9));
            else CHECK(bulge >= 0.1 * chord.squaredNorm() * (1 - 1e-9));
          }
        } else {
          const auto& circle = simple.holes[std::size_t(loop - 1)];
          CHECK(circle.radius > 0);
          CHECK(circle.major >= circle.minor);
          CHECK(circle.minor > 0);
          if (!circle.ellipse) {
            CHECK(circle.major == circle.radius);
            CHECK(circle.minor == circle.radius);
            CHECK(circle.axisAngle == 0);
          }
          // The samples in the frame of the axes, the semi-axes scaled to 1: on the unit
          // circle, at equal steps (of the angle around a circle, of the eccentric anomaly
          // around an ellipse), the way the loop ran.
          const double ca = std::cos(circle.axisAngle), sa = std::sin(circle.axisAngle);
          const auto scaled = [&](const af::Vec2& q) {
            const af::Vec2 r = q - circle.center;
            return af::Vec2((ca * r.x() + sa * r.y()) / circle.major, (-sa * r.x() + ca * r.y()) / circle.minor);
          };
          for (const af::Vec2& q : polyline) off = std::max(off, std::abs(scaled(q).norm() - 1) * circle.major);
          double cross = 0;
          for (std::size_t k = 0; k + 1 < polyline.size(); ++k) {
            const af::Vec2 a = polyline[k] - circle.center, b = polyline[k + 1] - circle.center;
            cross += a.x() * b.y() - a.y() * b.x();
            CHECK((scaled(polyline[k + 1]) - scaled(polyline[k])).norm() == doctest::Approx((scaled(polyline[1]) - scaled(polyline[0])).norm()).epsilon(1e-3));
          }
          CHECK((cross < 0) == circle.clockwise);
          double before = 0;
          const auto& old = curved->outline[side];
          for (std::size_t k = 0; k + 1 < old.size(); ++k)
            before += (old[k].x() - circle.center.x()) * (old[k + 1].y() - circle.center.y()) -
                      (old[k].y() - circle.center.y()) * (old[k + 1].x() - circle.center.x());
          CHECK((before < 0) == circle.clockwise);
        }
        CHECK(off < tolerance);
      }
    if (const auto known = expected.find(sample.file); known != expected.end()) {
      CHECK(parabolas == known->second[0]);
      CHECK(simple.holes.size() == known->second[1]);
    }

    // An interior update keeps the domain and what is told of it.
    PatchModel moved = model;
    moved.loops[0][0].rows[1][1] += af::Vec3(0.01, 0.0, 0.0);
    const auto updated = evaluator.evaluate(moved, settings, Change::Interior);
    REQUIRE(updated->simpleDomain.has_value());
    CHECK(updated->simpleDomain->applied);
    CHECK(updated->domain == e->domain);

    // The other types over the curved domain are built on the same domain.
    for (PatchType type : {PatchType::TemplateGBS, PatchType::HybridGBS, PatchType::CurvedDomainBiharmonic}) {
      CAPTURE(int(type));
      Settings other = samples::settingsFor(type, 8);
      other.simpleDomain = true;
      const auto o = fresh(model, other);
      REQUIRE(o->simpleDomain.has_value());
      CHECK(o->simpleDomain->applied);
      checkEvaluation(model, other, *o);
      // (Hybrid GBS loads the ribbons with another cross-degree, which does
      // not move the boundary: the same domain.)
      CHECK(o->outline == e->outline);
    }
  }
  CHECK(simplified >= 8);

  // Many samples on one straight side: the check for a domain that crosses
  // itself must not take the rounding of collinear points for a crossing
  // (it did, in the WebAssembly build, for this model at this resolution).
  for (const char* file : {"VShape_hole.mgbs", "threeloops.mlp", "DoubleVB.gbs"}) {
    INFO(std::string(file));
    Settings fine = samples::settingsFor(PatchType::CurvedDomainGBS, 30);
    fine.simpleDomain = true;
    const auto e = fresh(samples::load(file), fine);
    REQUIRE(e->simpleDomain.has_value());
    CHECK(e->simpleDomain->applied);
  }

  // The types over a polygonal domain have none.
  const PatchModel loop = samples::load("cagd86.lop");
  Settings polygonal = samples::settingsFor(PatchType::Midpoint, 8);
  polygonal.simpleDomain = true;
  CHECK_FALSE(fresh(loop, polygonal)->simpleDomain.has_value());
}

TEST_CASE("the simplified domain set by hand: Settings::simpleDomainShape") {
  const auto shapeOf = [](const Evaluation& e) {
    Settings::SimpleDomainShape shape;
    for (const auto& side : e.simpleDomain->sides) shape.sides.push_back({side.parabola, side.points});
    for (const auto& hole : e.simpleDomain->holes)
      shape.holes.push_back({hole.center, hole.ellipse ? hole.major : hole.radius, hole.ellipse ? hole.minor : 0.0, hole.ellipse ? hole.axisAngle : 0.0});
    return shape;
  };
  for (const char* file : {"DoubleVB.gbs", "VShape_hole.mgbs"})
    for (const bool implicit : {false, true}) {
      INFO(std::string(file) << (implicit ? ", implicit parameters" : ", harmonic parameters"));
      const PatchModel model = samples::load(file);
      Settings settings = samples::settingsFor(PatchType::CurvedDomainGBS, 8);
      settings.simpleDomain = true;
      if (implicit) settings.localParameters = Settings::LocalParameters::Implicit;
      Evaluator evaluator;
      const auto fitted = evaluator.evaluate(model, settings);
      REQUIRE(fitted->simpleDomain);
      REQUIRE(fitted->simpleDomain->applied);

      // The fitted curves given back: the same patch, bit for bit.
      Settings same = settings;
      same.simpleDomainShape = shapeOf(*fitted);
      CHECK(same != settings);
      const auto again = evaluator.evaluate(model, same);
      REQUIRE(again->simpleDomain);
      CHECK(again->simpleDomain->applied);
      CHECK(again->domain == fitted->domain);
      CHECK(samples::distance(again->surface.points, fitted->surface.points) == 0);

      // A parabola made flatter, a corner moved along its side (in both sides that meet
      // there), a hole moved and made smaller: another domain, with these curves, and a
      // sound patch that still has its boundary.
      Settings edited = same;
      auto& shape = *edited.simpleDomainShape;
      const std::size_t n = shape.sides.size();
      std::size_t curved = 0;
      while (curved < n && !shape.sides[curved].parabola) ++curved;
      REQUIRE(curved < n);
      shape.sides[curved].points[1] = (shape.sides[curved].points[1] + (shape.sides[curved].points[0] + shape.sides[curved].points[2]) / 2) / 2;
      std::size_t side = 0;  // (a straight one)
      while (side < n && shape.sides[side].parabola) ++side;
      REQUIRE(side < n);
      const std::size_t before = (side + n - 1) % n;
      const af::Vec2 corner = shape.sides[side].points[0] + 0.04 * (shape.sides[side].points[2] - shape.sides[side].points[0]);
      shape.sides[side].points[0] = corner;
      shape.sides[before].points[2] = corner;
      if (!shape.holes.empty()) {
        shape.holes[0].radius *= 0.8;
        shape.holes[0].center += af::Vec2(0.1, -0.1) * shape.holes[0].radius;
      }
      const auto e = evaluator.evaluate(model, edited);
      REQUIRE(e->simpleDomain);
      REQUIRE(e->simpleDomain->applied);
      checkEvaluation(model, edited, *e);
      CHECK(e->simpleDomain->sides[curved].points[1] == shape.sides[curved].points[1]);
      CHECK(e->simpleDomain->sides[side].points[0] == corner);
      CHECK(e->simpleDomain->sides[before].points[2] == corner);
      if (!shape.holes.empty()) {
        // (VShape_hole.mgbs has an ellipse for its hole.)
        const auto& hole = e->simpleDomain->holes[0];
        CHECK(hole.center == shape.holes[0].center);
        CHECK(hole.ellipse == (shape.holes[0].otherRadius > 0));
        CHECK(hole.ellipse == fitted->simpleDomain->holes[0].ellipse);
        CHECK(hole.ellipse);
        if (hole.ellipse) {
          CHECK(hole.major == shape.holes[0].radius);
          CHECK(hole.minor == shape.holes[0].otherRadius);
          CHECK(hole.axisAngle == shape.holes[0].axisAngle);
          CHECK(hole.radius < hole.major);  // the mean radius
          CHECK(hole.radius > hole.minor);
        } else {
          CHECK(hole.radius == shape.holes[0].radius);
        }
        // A circle made an ellipse and an ellipse made a circle, by hand; an ellipse given
        // by its shorter axis.
        Settings turned = edited;
        auto& first = turned.simpleDomainShape->holes[0];
        const double radius = first.radius;
        if (hole.ellipse) {
          first.otherRadius = 0.0;
          first.radius = hole.minor;
        } else {
          first.otherRadius = 0.6 * radius;
          first.axisAngle = 0.4;
        }
        const auto t = evaluator.evaluate(model, turned);
        REQUIRE(t->simpleDomain);
        REQUIRE(t->simpleDomain->applied);
        checkEvaluation(model, turned, *t);
        CHECK(t->simpleDomain->holes[0].ellipse == !hole.ellipse);
        if (!hole.ellipse) {
          CHECK(t->simpleDomain->holes[0].major == radius);
          CHECK(t->simpleDomain->holes[0].minor == 0.6 * radius);
          CHECK(t->simpleDomain->holes[0].axisAngle == doctest::Approx(0.4));
          Settings swapped = turned;
          auto& again = swapped.simpleDomainShape->holes[0];
          again.radius = 0.6 * radius;
          again.otherRadius = radius;
          again.axisAngle = 0.4 - std::acos(-1.0) / 2;
          const auto w = evaluator.evaluate(model, swapped);
          REQUIRE(w->simpleDomain);
          CHECK(w->simpleDomain->holes[0].major == radius);
          CHECK(w->simpleDomain->holes[0].minor == 0.6 * radius);
          CHECK(w->simpleDomain->holes[0].axisAngle == doctest::Approx(0.4));
          CHECK(samples::distance(w->surface.points, t->surface.points) < 1e-9);
        } else {
          CHECK(t->simpleDomain->holes[0].radius == hole.minor);
        }
        if (implicit) {
          REQUIRE(t->implicitParameters);
          CHECK(t->implicitParameters->applied);
        }
        Settings bad = edited;
        bad.simpleDomainShape->holes[0].otherRadius = -1.0;
        CHECK_THROWS_AS(evaluator.evaluate(model, bad), af::Error);
        bad.simpleDomainShape->holes[0].otherRadius = std::numeric_limits<double>::quiet_NaN();
        CHECK_THROWS_AS(evaluator.evaluate(model, bad), af::Error);
        // (The evaluator is good for the next patch.)
        CHECK(samples::distance(evaluator.evaluate(model, edited)->surface.points, e->surface.points) == 0);
      }
      CHECK(e->domain != fitted->domain);
      // (The outline of the domain is on the curves given: its corner, to the rounding of the mesh.)
      REQUIRE(e->outline.size() > side);
      CHECK((e->outline[side].front() - corner).norm() < 1e-5 * (1 + corner.norm()));
      if (implicit) {
        REQUIRE(e->implicitParameters);
        CHECK(e->implicitParameters->applied);
      }
      // Evaluated afresh it is the same: nothing of the evaluations before is in it.
      const auto alone = fresh(model, edited);
      CHECK(alone->domain == e->domain);
      CHECK(samples::distance(alone->surface.points, e->surface.points) == 0);
      // The deformation alone changed after it (the quick way): as evaluated afresh.
      Settings deformed = edited;
      deformed.deformParameters = true;
      deformed.deformValue = 0.2;
      const auto quick = evaluator.evaluate(model, deformed);
      const auto slow = fresh(model, deformed);
      CHECK(quick->domain == slow->domain);
      CHECK(samples::distance(quick->surface.points, slow->surface.points) == 0);

      // Curves that cannot be used are an error that says why, the curved domain is not shown
      // in their place, and the evaluator is good for the next patch.
      const auto refused = [&](const Settings& bad, const char* reason) {
        try {
          evaluator.evaluate(model, bad);
          FAIL_CHECK("evaluated, where it should have said: " << reason);
        } catch (const af::Error& error) {
          CHECK_MESSAGE(std::string(error.what()).find(reason) != std::string::npos, error.what());
        }
        CHECK(samples::distance(evaluator.evaluate(model, edited)->surface.points, e->surface.points) == 0);
      };
      Settings bad = edited;
      bad.simpleDomainShape->sides.pop_back();
      refused(bad, "sides and holes");
      bad = edited;
      bad.simpleDomainShape->sides[side].points[0] += af::Vec2(1e-7, 0);
      refused(bad, "does not end where");
      {
        // A parabola that curves away from the domain (this one mirrored in the middle of its
        // chord) is a reversed one: taken as it is, unless its distance would have a zone node
        // in the domain -- then it is pulled towards its chord, and the evaluation says so.
        // (Of a parabola that curves in.)
        std::size_t inward = 0;
        while (inward < n && !(e->simpleDomain->sides[inward].parabola && !e->simpleDomain->sides[inward].reversed)) ++inward;
        REQUIRE(inward < n);
        Settings turned = edited;
        auto& s = turned.simpleDomainShape->sides[inward];
        s.points[1] = s.points[0] + s.points[2] - s.points[1];
        const auto r = evaluator.evaluate(model, turned);
        REQUIRE(r->simpleDomain.has_value());
        REQUIRE(r->simpleDomain->applied);
        const auto& side_r = r->simpleDomain->sides[inward];
        CHECK(std::isfinite(double(r->surface.points[0].x())));
        if (r->simpleDomain->repairs.empty()) {
          CHECK(side_r.parabola);
          CHECK(side_r.reversed);
          CHECK(side_r.points[1] == s.points[1]);
          CHECK(r->warning.find("pulled towards its chord") == std::string::npos);
        } else {
          CHECK(r->simpleDomain->repairs[0].side == inward);
          CHECK(r->simpleDomain->repairs[0].lambda < 1.0);
          // (By default only for an arc that passes behind the normal at one of its ends.)
          CHECK(r->simpleDomain->repairs[0].behindNormal);
          CHECK_FALSE(r->simpleDomain->repairs[0].zoneNode);
          CHECK(side_r.points[1] != s.points[1]);
          CHECK(r->warning.find("of the simplified domain, a parabola that bulges out") != std::string::npos);
          CHECK(r->warning.find("behind the normal") != std::string::npos);
        }
        if (implicit) {
          REQUIRE(r->implicitParameters.has_value());
          CHECK(r->implicitParameters->applied);
        }
        CHECK(samples::distance(evaluator.evaluate(model, edited)->surface.points, e->surface.points) == 0);
      }
      bad = edited;
      bad.simpleDomainShape->sides[curved].points[1].x() = std::nan("");
      refused(bad, "not finite");
      if (!shape.holes.empty()) {
        bad = edited;
        bad.simpleDomainShape->holes[0].radius = 0;
        refused(bad, "radius above 0");
        bad = edited;
        bad.simpleDomainShape->holes[0].radius *= 50;
        refused(bad, "not valid");
      }

      // Without the simplified domain the curves are not looked at.
      if (!implicit) {
        Settings off = edited;
        off.simpleDomain = false;
        Settings plain = settings;
        plain.simpleDomain = false;
        CHECK(samples::distance(fresh(model, off)->surface.points, fresh(model, plain)->surface.points) == 0);
      }
    }
}

TEST_CASE("implicit local parameters: Euclidean, algebraic and radial distances on the simplified domain") {
  using Local = Settings::LocalParameters;
  using Distance = Settings::ImplicitDistance;
  int implicit = 0, refused = 0;
  for (const auto& sample : samples::kSamples)
   // (threeloops.mlp also as it is in the file, every ribbon a side: see below.)
   for (const bool raw : {false, true}) {
    if (std::find(sample.types.begin(), sample.types.end(), PatchType::CurvedDomainGBS) == sample.types.end()) continue;
    if (raw && std::string(sample.file) != "threeloops.mlp") continue;
    INFO(std::string(sample.file));
    CAPTURE(raw);
    const PatchModel model = raw ? samples::loadRaw(sample.file) : samples::load(sample.file);
    Settings settings = samples::settingsFor(PatchType::CurvedDomainGBS, 8);
    const auto harmonic = fresh(model, settings);
    CHECK_FALSE(harmonic->implicitParameters.has_value());
    CHECK_FALSE(harmonic->has(FieldId::Distance));
    CHECK_FALSE(harmonic->has(FieldId::ViewWeight));
    CHECK(harmonic->implicitView(0, 0).empty());
    CHECK_THROWS_AS(harmonic->field({FieldId::Distance, 0, 0}), af::Error);
    CHECK_THROWS_AS(harmonic->distanceAt({FieldId::Distance, 0, 0}, {af::Vec2(0, 0)}), af::Error);
    CHECK_THROWS_AS(harmonic->distanceZones(0, 0, {af::Vec2(0, 0)}), af::Error);
    CHECK_THROWS_AS(harmonic->zoneSeparators(0, 0), af::Error);
    CHECK_FALSE(harmonic->sideValues(0).front().distance.has_value());
    settings.simpleDomain = true;
    const auto simple = fresh(model, settings);
    REQUIRE(simple->simpleDomain.has_value());
    settings.simpleDomain = false;  // implied by the implicit parameters
    settings.localParameters = Local::Implicit;
    CHECK(settings.implicitDistance == Distance::Radial);  // the defaults
    CHECK(settings.implicitPullback == 2.0);
    settings.implicitPullback = 0.0;
    // (This test is of the weight 1 / d^2 of a hole, with the root in its h, which is no
    // longer the default. The weight with a partner is tested below: "elliptic holes, ...".)
    CHECK(settings.implicitFarSides == Settings::ImplicitFarSides::Pullback);
    CHECK(settings.implicitHoleWeight == Settings::ImplicitHoleWeight::Partner);
    settings.implicitHoleWeight = Settings::ImplicitHoleWeight::Square;
    std::vector<std::vector<af::Vec3>> surfaces;
    for (Distance distance : {Distance::Euclidean, Distance::Algebraic, Distance::Radial}) {
      CAPTURE(int(distance));
      settings.implicitDistance = distance;
      Evaluator evaluator;
      const auto e = evaluator.evaluate(model, settings);
      REQUIRE(e->implicitParameters.has_value());
      REQUIRE(e->simpleDomain.has_value());
      CHECK(e->simpleDomain->applied == simple->simpleDomain->applied);
      // The holes of threeloops.mlp are four ribbons each that join smoothly:
      // merged into closed sides they have the implicit parameters; as they
      // are in the file they are holes with corners: harmonic parameters,
      // on the simplified domain, with the reason.
      const bool expected = !raw;
      CHECK(e->implicitParameters->applied == expected);
      CHECK(e->implicitParameters->problem.empty() == expected);
      CHECK((e->warning.find("No implicit parameters") == std::string::npos) == expected);
      // (Told once: not also in the library's words.)
      CHECK(e->warning.find("Warning: no implicit parameters") == std::string::npos);
      CHECK(e->domain == simple->domain);
      checkEvaluation(model, settings, *e);
      if (!expected) {
        CHECK_FALSE(e->has(FieldId::Distance));  // only with the implicit parameters in effect
        CHECK(samples::distance(e->surface.points, simple->surface.points) == 0);
        ++refused;
        continue;
      }
      ++implicit;
      // s and h of every side: in [0, 1] everywhere, h = 0 exactly on the
      // side's own part of the boundary and nowhere else.
      std::size_t outline = 0;
      for (int l = 0; l < e->loops(); ++l)
        for (int i = 0; i < e->sides(l); ++i, ++outline) {
          CAPTURE(l);
          CAPTURE(i);
          const auto s = e->field({FieldId::S, l, i}), h = e->field({FieldId::H, l, i});
          REQUIRE(s.size() == e->domain.size());
          REQUIRE(h.size() == e->domain.size());
          std::size_t outside = 0, wrongZero = 0;
          for (std::size_t v = 0; v < h.size(); ++v) {
            // (To rounding: the library takes them through the deformation
            // of the parameters, here the identity, as a spline.)
            const double eps = 1e-12;
            outside += !(s[v] >= -eps && s[v] <= 1 + eps && h[v] >= -eps && h[v] <= 1 + eps);
            // A closed loop of several sides shares one h: zero on all of it.
            double off = std::numeric_limits<double>::infinity();
            for (int j = 0; j < e->sides(l); ++j)
              if (j == i || l > 0) off = std::min(off, distanceToPolyline(e->domain[v], e->outline[outline - std::size_t(i) + std::size_t(j)]));
            wrongZero += (h[v] == 0) != (off == 0);
          }
          CHECK(outside == 0);
          CHECK(wrongZero == 0);
        }
      // What they are formed from: the distances of the sides and, per side,
      // the distances and weights of the curves in its view.
      {
        const int n = e->sides(0), holes = e->loops() - 1;
        const std::size_t vertices = e->domain.size();
        CHECK(e->has(FieldId::Distance));
        CHECK(e->has(FieldId::ViewDistance));
        CHECK(e->has(FieldId::ViewWeight));
        std::vector<std::vector<double>> d;  // the sides of the perimeter, then the holes
        for (int i = 0; i < n; ++i) d.push_back(e->field({FieldId::Distance, 0, i}));
        for (int l = 1; l <= holes; ++l) {
          d.push_back(e->field({FieldId::Distance, l, 0}));
          for (int i = 1; i < e->sides(l); ++i) CHECK(e->field({FieldId::Distance, l, i}) == d.back());
        }
        // The same at points given: at the interior vertices what field() has, and beyond
        // the domain too; the sectors of the distances and their separators.
        {
          std::vector<af::Vec2> at = e->domain;
          af::Vec2 low = at.front(), high = at.front();
          for (const af::Vec2& p : at) {
            low = low.cwiseMin(p);
            high = high.cwiseMax(p);
          }
          const std::size_t inside = at.size();
          for (int k = 0; k < 8; ++k) {
            const double angle = 2 * M_PI * (k + 0.5) / 8;
            at.push_back((low + high) / 2 + 1.3 * af::Vec2((high - low).x() * std::cos(angle), (high - low).y() * std::sin(angle)));
          }
          std::vector<char> interior(vertices, 1);
          for (const auto& values : d)
            for (std::size_t v = 0; v < vertices; ++v) interior[v] = interior[v] && values[v] > 0;
          std::size_t different = 0, compared = 0, missing = 0, strange = 0;
          for (int l = 0; l <= holes; ++l)
            for (int i = 0; i < (l == 0 ? n : 1); ++i) {
              const std::vector<double> there = e->distanceAt({FieldId::Distance, l, i}, at);
              REQUIRE(there.size() == at.size());
              const auto& here = d[std::size_t(l == 0 ? i : n + l - 1)];
              for (std::size_t v = 0; v < inside; ++v)
                if (interior[v]) {
                  ++compared;
                  different += there[v] != here[v];
                }
              // (Lines and circles have a distance everywhere; so have the parabolas, but
              // for the radial distance behind one.)
              const bool parabola = l == 0 && e->simpleDomain->sides[std::size_t(i)].parabola;
              for (std::size_t v = inside; v < at.size(); ++v) missing += !(parabola ? std::isnan(there[v]) || there[v] > 0 : there[v] > 0);
              // The side's own curve is the first of those its h is formed from.
              {
                const std::vector<double> own = e->distanceAt({FieldId::ViewDistance, l, i, 0, l == 0 ? 0 : n + l - 1}, at);
                REQUIRE(own.size() == there.size());
                std::size_t other = 0;
                for (std::size_t v = 0; v < own.size(); ++v) other += !(own[v] == there[v] || (std::isnan(own[v]) && std::isnan(there[v])));
                CHECK(other == 0);
              }
              // Its sectors.
              const auto zones = e->distanceZones(l, i, at);
              REQUIRE(zones.size() == at.size());
              using Zone = Evaluation::DistanceZone;
              for (const Zone zone : zones) {
                const bool ofLine = zone == Zone::Beside || zone == Zone::BeyondStart || zone == Zone::BeyondEnd;
                strange += l > 0 ? zone != Zone::Circle : parabola ? (ofLine || zone == Zone::Circle) : !ofLine;
              }
              const auto separators = e->zoneSeparators(l, i);
              CHECK((l > 0 ? separators.empty() : separators.size() >= 2));
              for (const auto& separator : separators) CHECK(separator.direction.norm() == doctest::Approx(1.0));
            }
          CHECK(compared > 0);
          CHECK(different == 0);
          CHECK(missing == 0);
          CHECK(strange == 0);
          CHECK_THROWS_AS(e->distanceAt({FieldId::S, 0, 0}, at), af::Error);
          CHECK_THROWS_AS(e->distanceAt({FieldId::ViewWeight, 0, 0}, at), af::Error);
          CHECK_THROWS_AS(e->distanceAt({FieldId::Distance, 0, n}, at), af::Error);
          CHECK_THROWS_AS(e->distanceAt({FieldId::ViewDistance, 0, 0, 0, -1}, at), af::Error);
          CHECK_THROWS_AS(e->distanceZones(holes + 1, 0, at), af::Error);
          CHECK_THROWS_AS(e->zoneSeparators(0, -1), af::Error);
          CHECK(e->distanceAt({FieldId::Distance, 0, 0}, {}).empty());
        }
        std::size_t bad = 0, offSide = 0;
        double worst = 0;
        for (const auto& field : d) {
          REQUIRE(field.size() == vertices);
          for (double x : field) bad += !(std::isfinite(x) && x >= 0);
        }
        for (int l = 0; l < e->loops(); ++l)
          for (int i = 0; i < e->sides(l); ++i) {
            CAPTURE(l);
            CAPTURE(i);
            const auto h = e->field({FieldId::H, l, i}), s = e->field({FieldId::S, l, i});
            const auto& own = d[std::size_t(l == 0 ? i : n + l - 1)];
            const auto view = e->implicitView(l, i);
            // The side itself first, uncut; a hole's view is the plain perimeter.
            REQUIRE(int(view.size()) >= n + holes);
            const bool narrowed = l == 0 && (e->hWidths[std::size_t(i)][0] < 1 || e->hWidths[std::size_t(i)][1] < 1);
            CHECK((int(view.size()) > n + holes) == narrowed);
            if (l == 0) {
              CHECK(view[0].loop == 0);
              CHECK(view[0].side == i);
              CHECK(view[0].from == 0);
              CHECK(view[0].to == 1);
              CHECK(e->field({FieldId::ViewDistance, 0, i, 0, 0}) == own);
            }
            std::vector<std::vector<double>> w, dv;
            int ownEntry = -1;
            for (std::size_t k = 0; k < view.size(); ++k) {
              w.push_back(e->field({FieldId::ViewWeight, l, i, 0, int(k)}));
              dv.push_back(e->field({FieldId::ViewDistance, l, i, 0, int(k)}));
              if (view[k].loop == l && (l > 0 || k == 0)) ownEntry = int(k);
              CHECK(view[k].from < view[k].to);
              // A whole side or a hole: the plain distance (no pullback here).
              if (view[k].from == 0 && view[k].to == 1)
                CHECK(dv.back() == d[std::size_t(view[k].loop == 0 ? view[k].side : n + view[k].loop - 1)]);
            }
            REQUIRE(ownEntry >= 0);
            CHECK_THROWS_AS(e->field({FieldId::ViewWeight, l, i, 0, int(view.size())}), af::Error);
            CHECK_THROWS_AS(e->field({FieldId::ViewDistance, l, i, 0, -1}), af::Error);
            for (std::size_t v = 0; v < vertices; ++v) {
              double sum = 0;
              for (std::size_t k = 0; k < view.size(); ++k) {
                bad += !(std::isfinite(w[k][v]) && w[k][v] >= 0 && std::isfinite(dv[k][v]) && dv[k][v] >= 0);
                sum += w[k][v];
              }
              worst = std::max(worst, std::abs(sum - 1));
              // h from the weights; s of a side of the perimeter from the
              // distances of its neighbours.
              const double formed = l == 0 ? 1 - (w[0][v] + w[1][v]) : std::sqrt(1 - w[std::size_t(ownEntry)][v]);
              worst = std::max(worst, std::abs(formed - h[v]));
              if (l == 0) {
                const double before = d[std::size_t((i + n - 1) % n)][v], after = d[std::size_t((i + 1) % n)][v];
                if (before + after > 0) worst = std::max(worst, std::abs(before / (before + after) - s[v]));
              }
              offSide += (own[v] == 0) != (h[v] == 0);
            }
          }
        CHECK(bad == 0);
        CHECK(offSide == 0);  // the distance is zero exactly on the side
        CHECK(worst < 1e-9);
        // The values of one vertex.
        const auto values = e->sideValues(vertices / 2);
        REQUIRE(values.size() == d.size() + std::size_t(e->outline.size() - std::size_t(n) - std::size_t(holes)));
        for (int i = 0; i < n; ++i) {
          REQUIRE(values[std::size_t(i)].distance.has_value());
          CHECK(*values[std::size_t(i)].distance == d[std::size_t(i)][vertices / 2]);
        }
      }
      // An interior update keeps the parameters and what is told of them.
      PatchModel moved = model;
      moved.loops[0][0].rows[1][1] += af::Vec3(0.01, 0.0, 0.0);
      const auto updated = evaluator.evaluate(moved, settings, Change::Interior);
      REQUIRE(updated->implicitParameters.has_value());
      CHECK(updated->implicitParameters->applied);
      CHECK(updated->field({FieldId::H, 0, 0}) == e->field({FieldId::H, 0, 0}));
      surfaces.push_back(e->surface.points);
    }
    if (surfaces.size() != 3) continue;
    // Not the harmonic parameters; and the distances differ from each other
    // exactly where there is a parabola to measure from.
    CHECK(samples::distance(surfaces[1], simple->surface.points) > 0);
    const auto& sides = simple->simpleDomain->sides;
    const bool parabolas = std::any_of(sides.begin(), sides.end(), [](const auto& side) { return side.parabola; });
    CHECK((samples::distance(surfaces[0], surfaces[1]) > 0) == parabolas);
    // (A reversed parabola has one distance for the algebraic and the radial choice.)
    const bool inward = std::any_of(sides.begin(), sides.end(), [](const auto& side) { return side.parabola && !side.reversed; });
    CHECK((samples::distance(surfaces[1], surfaces[2]) > 0) == inward);

    // Pullback: only where a side has an h-width below 1 and sides beyond
    // its neighbours, and not without h-widths.
    settings.implicitDistance = Distance::Algebraic;
    settings.implicitPullback = 2.0;
    const auto pulled = fresh(model, settings);
    REQUIRE(pulled->implicitParameters.has_value());
    CHECK(pulled->implicitParameters->applied);
    // The pullback shortens distances in the views, never the plain ones,
    // and only of whole sides (the far ones).
    {
      Settings plainSettings = settings;
      plainSettings.implicitPullback = 0.0;
      const auto plain = fresh(model, plainSettings);
      std::size_t longer = 0, cutChanged = 0;
      for (int i = 0; i < pulled->sides(0); ++i) {
        CHECK(pulled->field({FieldId::Distance, 0, i}) == plain->field({FieldId::Distance, 0, i}));
        const auto view = pulled->implicitView(0, i);
        REQUIRE(view.size() == plain->implicitView(0, i).size());
        for (std::size_t k = 0; k < view.size(); ++k) {
          const auto with = pulled->field({FieldId::ViewDistance, 0, i, 0, int(k)});
          const auto without = plain->field({FieldId::ViewDistance, 0, i, 0, int(k)});
          const bool far = view[k].loop == 0 && view[k].side != i && view[k].side != (i + 1) % pulled->sides(0) &&
                           view[k].side != (i + pulled->sides(0) - 1) % pulled->sides(0);
          for (std::size_t v = 0; v < with.size(); ++v) {
            longer += with[v] > without[v];
            cutChanged += !far && with[v] != without[v];
          }
        }
      }
      CHECK(longer == 0);
      CHECK(cutChanged == 0);
    }
    bool narrowed = false;
    for (const auto& widths : pulled->hWidths) narrowed = narrowed || widths[0] < 1 || widths[1] < 1;
    if (!narrowed || pulled->sides(0) < 4) CHECK(samples::distance(pulled->surface.points, surfaces[1]) == 0);
    Settings without = settings;
    without.hWidths = HWidths::Off;
    const auto pulledOff = fresh(model, without);
    without.implicitPullback = 0.0;
    CHECK(samples::distance(pulledOff->surface.points, fresh(model, without)->surface.points) == 0);

    // The other types over the curved domain take the same parameters.
    for (PatchType type : {PatchType::TemplateGBS, PatchType::HybridGBS, PatchType::CurvedDomainBiharmonic}) {
      CAPTURE(int(type));
      Settings other = samples::settingsFor(type, 8);
      other.localParameters = Local::Implicit;
      const auto o = fresh(model, other);
      REQUIRE(o->implicitParameters.has_value());
      CHECK(o->implicitParameters->applied);
      CHECK(o->has(FieldId::Distance));
      CHECK(o->field({FieldId::Distance, 0, 0}).size() == o->domain.size());
      CHECK_FALSE(o->implicitView(0, 0).empty());
      checkEvaluation(model, other, *o);
    }
  }
  CHECK(implicit == 3 * 9);
  CHECK(refused == 3);
  // DoubleVB has narrowed windows and eight sides: there the pullback counts.
  {
    const PatchModel model = samples::load("DoubleVB.gbs");
    Settings settings = samples::settingsFor(PatchType::CurvedDomainGBS, 8);
    settings.localParameters = Local::Implicit;
    settings.implicitPullback = 0.0;
    const auto plain = fresh(model, settings);
    settings.implicitPullback = 2.0;
    CHECK(samples::distance(fresh(model, settings)->surface.points, plain->surface.points) > 0);
  }
  // The types over a polygonal domain have none.
  Settings polygonal = samples::settingsFor(PatchType::Midpoint, 8);
  polygonal.localParameters = Local::Implicit;
  CHECK_FALSE(fresh(samples::load("cagd86.lop"), polygonal)->implicitParameters.has_value());
  CHECK_FALSE(fresh(samples::load("cagd86.lop"), polygonal)->has(FieldId::Distance));
}

TEST_CASE("elliptic holes, the distance from a hole, the weight with a partner and the far sides of M8") {
  using Local = Settings::LocalParameters;
  using HoleDistance = Settings::ImplicitHoleDistance;
  using HoleWeight = Settings::ImplicitHoleWeight;
  using FarSides = Settings::ImplicitFarSides;
  const auto fresh = [](const PatchModel& model, const Settings& settings) { return Evaluator().evaluate(model, settings); };
  {
    const Settings defaults;
    CHECK(defaults.simpleDomainMinEllipse == 0.05);
    CHECK(defaults.implicitHoleDistance == HoleDistance::Radial);
    CHECK(defaults.implicitHoleWeight == HoleWeight::Partner);
    CHECK(defaults.implicitHolePartner == 1.0);
    CHECK(defaults.implicitFarSides == FarSides::Pullback);
    CHECK(defaults.implicitPullback == 2.0);
  }

  // The holes of the examples: which are ellipses, and that the threshold decides.
  struct Example {
    const char* file;
    std::vector<bool> ellipse;  // per hole, with the defaults
  };
  for (const Example& example : {Example{"VShape_hole.mgbs", {true}}, Example{"threeloops.mlp", {false, false}}}) {
    INFO(std::string(example.file));
    const PatchModel model = samples::load(example.file);
    Settings settings = samples::settingsFor(PatchType::CurvedDomainGBS, 8);
    settings.localParameters = Local::Implicit;
    Evaluator evaluator;
    const auto e = evaluator.evaluate(model, settings);
    REQUIRE(e->simpleDomain);
    CHECK(e->simpleDomain->applied);
    REQUIRE(e->implicitParameters);
    CHECK(e->implicitParameters->applied);
    checkEvaluation(model, settings, *e);
    REQUIRE(e->simpleDomain->holes.size() == example.ellipse.size());
    for (std::size_t k = 0; k < example.ellipse.size(); ++k) {
      const auto& hole = e->simpleDomain->holes[k];
      CAPTURE(k);
      CHECK(hole.ellipse == example.ellipse[k]);
      CHECK(hole.major >= hole.minor);
      CHECK(hole.minor > 0);
      // (The mean radius of an ellipse is between its semi-axes.)
      CHECK(hole.radius <= hole.major);
      CHECK(hole.radius >= hole.minor);
      if (hole.ellipse) CHECK(std::abs(hole.axisAngle) <= std::acos(-1.0) / 2 + 1e-12);
    }
    // No ellipses: circles, as before.
    Settings circles = settings;
    circles.simpleDomainMinEllipse = Settings::kMaxMinEllipse;
    const auto c = evaluator.evaluate(model, circles);
    REQUIRE(c->simpleDomain);
    CHECK(c->simpleDomain->applied);
    for (const auto& hole : c->simpleDomain->holes) {
      CHECK_FALSE(hole.ellipse);
      CHECK(hole.major == hole.radius);
      CHECK(hole.minor == hole.radius);
    }
    const bool anyEllipse = std::find(example.ellipse.begin(), example.ellipse.end(), true) != example.ellipse.end();
    CHECK((c->domain != e->domain) == anyEllipse);
    if (!anyEllipse) CHECK(samples::distance(c->surface.points, e->surface.points) == 0);
    // Every hole an ellipse.
    Settings all = settings;
    all.simpleDomainMinEllipse = 0.0;
    const auto a = evaluator.evaluate(model, all);
    REQUIRE(a->simpleDomain);
    CHECK(a->simpleDomain->applied);
    REQUIRE(a->simpleDomain->holes.size() == c->simpleDomain->holes.size());
    for (std::size_t k = 0; k < a->simpleDomain->holes.size(); ++k) {
      const auto& hole = a->simpleDomain->holes[k];
      CHECK(hole.ellipse);
      // What the threshold compares: the major axis of the ellipse with the diameter of the circle.
      CHECK((std::abs(1 - hole.major / c->simpleDomain->holes[k].radius) > 0.05) == example.ellipse[k]);
    }
    checkEvaluation(model, all, *a);
    // The harmonic parameters on the simplified domain have the ellipses too.
    Settings harmonic = samples::settingsFor(PatchType::CurvedDomainGBS, 8);
    harmonic.simpleDomain = true;
    const auto h = evaluator.evaluate(model, harmonic);
    REQUIRE(h->simpleDomain);
    CHECK(h->simpleDomain->applied);
    CHECK(h->domain == e->domain);
    checkEvaluation(model, harmonic, *h);

    // h from the weights of the view, with either weight of a hole; and the four distances.
    const int n = e->sides(0), holes = e->loops() - 1;
    for (const HoleWeight weight : {HoleWeight::Partner, HoleWeight::Square})
      for (const HoleDistance distance : {HoleDistance::Euclidean, HoleDistance::Algebraic, HoleDistance::AlgebraicGradient, HoleDistance::Radial}) {
        CAPTURE(int(weight));
        CAPTURE(int(distance));
        Settings with = settings;
        with.implicitHoleWeight = weight;
        with.implicitHoleDistance = distance;
        const auto w = evaluator.evaluate(model, with);
        REQUIRE(w->implicitParameters);
        CHECK(w->implicitParameters->applied);
        CHECK(w->domain == e->domain);
        checkEvaluation(model, with, *w);
        double worst = 0;
        std::size_t bad = 0;
        for (int l = 1; l <= holes; ++l) {
          const auto hOfHole = w->field({FieldId::H, l, 0});
          const auto view = w->implicitView(l, 0);
          REQUIRE(int(view.size()) == n + holes);
          const auto share = w->field({FieldId::ViewWeight, l, 0, 0, n + l - 1});
          const auto d = w->field({FieldId::Distance, l, 0});
          for (std::size_t v = 0; v < hOfHole.size(); ++v) {
            const double formed = weight == HoleWeight::Partner ? 1 - share[v] : std::sqrt(1 - share[v]);
            worst = std::max(worst, std::abs(formed - hOfHole[v]));
            bad += !(d[v] >= 0 && std::isfinite(d[v])) || (d[v] == 0) != (hOfHole[v] == 0);
          }
        }
        CHECK(worst < 1e-9);
        CHECK(bad == 0);
      }
    // The distances differ from each other on an ellipse; on a circle the radial one is the
    // Euclidean one.
    const auto surfaceWith = [&](HoleDistance distance) {
      Settings with = settings;
      with.implicitHoleDistance = distance;
      return evaluator.evaluate(model, with)->surface.points;
    };
    const auto euclidean = surfaceWith(HoleDistance::Euclidean), radial = surfaceWith(HoleDistance::Radial),
               algebraic = surfaceWith(HoleDistance::Algebraic), gradient = surfaceWith(HoleDistance::AlgebraicGradient);
    CHECK((samples::distance(euclidean, radial) > 0) == anyEllipse);
    CHECK(samples::distance(euclidean, algebraic) > 0);
    CHECK(samples::distance(euclidean, gradient) > 0);
    CHECK(samples::distance(algebraic, gradient) > 0);
    // (The radial distance is near the Euclidean one: so are the patches, next to the others.)
    if (anyEllipse) CHECK(samples::distance(euclidean, radial) < 0.2 * samples::distance(euclidean, algebraic));
    // The partner: another patch than the former weight; its size counts, and at 0 it is
    // 1 / d^2 without the root.
    Settings square = settings, wide = settings, none = settings;
    square.implicitHoleWeight = HoleWeight::Square;
    wide.implicitHolePartner = 3.0;
    none.implicitHolePartner = 0.0;
    const auto sq = evaluator.evaluate(model, square), wd = evaluator.evaluate(model, wide), nn = evaluator.evaluate(model, none);
    CHECK(samples::distance(sq->surface.points, e->surface.points) > 0);
    CHECK(samples::distance(wd->surface.points, e->surface.points) > 0);
    CHECK(samples::distance(nn->surface.points, e->surface.points) > 0);
    {
      const auto rooted = sq->field({FieldId::H, 1, 0}), plain = nn->field({FieldId::H, 1, 0});
      double worst = 0;
      for (std::size_t v = 0; v < rooted.size(); ++v) worst = std::max(worst, std::abs(rooted[v] * rooted[v] - plain[v]));
      CHECK(worst < 1e-9);
      // (With the weight 1 / d^2 the partner has no say.)
      Settings other = square;
      other.implicitHolePartner = 3.0;
      CHECK(samples::distance(evaluator.evaluate(model, other)->surface.points, sq->surface.points) == 0);
    }

    // A circle made an ellipse by hand, and back.
    if (!anyEllipse) {
      Settings byHand = settings;
      Settings::SimpleDomainShape shape;
      for (const auto& side : e->simpleDomain->sides) shape.sides.push_back({side.parabola, side.points});
      for (const auto& hole : e->simpleDomain->holes) shape.holes.push_back({hole.center, hole.radius});
      const double radius = shape.holes[0].radius;
      byHand.simpleDomainShape = shape;
      const auto same = evaluator.evaluate(model, byHand);
      CHECK(same->domain == e->domain);
      CHECK(samples::distance(same->surface.points, e->surface.points) == 0);
      byHand.simpleDomainShape->holes[0].otherRadius = 0.6 * radius;
      byHand.simpleDomainShape->holes[0].axisAngle = 0.4;
      const auto oval = evaluator.evaluate(model, byHand);
      REQUIRE(oval->simpleDomain);
      REQUIRE(oval->simpleDomain->applied);
      checkEvaluation(model, byHand, *oval);
      CHECK(oval->simpleDomain->holes[0].ellipse);
      CHECK(oval->simpleDomain->holes[0].major == radius);
      CHECK(oval->simpleDomain->holes[0].minor == 0.6 * radius);
      CHECK(oval->simpleDomain->holes[0].axisAngle == doctest::Approx(0.4));
      CHECK_FALSE(oval->simpleDomain->holes[1].ellipse);
      CHECK(oval->implicitParameters->applied);
      // Given by its shorter axis: the same ellipse.
      Settings swapped = byHand;
      swapped.simpleDomainShape->holes[0].radius = 0.6 * radius;
      swapped.simpleDomainShape->holes[0].otherRadius = radius;
      swapped.simpleDomainShape->holes[0].axisAngle = 0.4 - std::acos(-1.0) / 2;
      const auto w = evaluator.evaluate(model, swapped);
      REQUIRE(w->simpleDomain);
      CHECK(w->simpleDomain->holes[0].major == radius);
      CHECK(w->simpleDomain->holes[0].minor == 0.6 * radius);
      CHECK(samples::distance(w->surface.points, oval->surface.points) < 1e-9);
      // Two equal radii: the circle again.
      Settings round = byHand;
      round.simpleDomainShape->holes[0].otherRadius = radius;
      const auto r = evaluator.evaluate(model, round);
      CHECK_FALSE(r->simpleDomain->holes[0].ellipse);
      CHECK(samples::distance(r->surface.points, e->surface.points) == 0);
      Settings bad = byHand;
      bad.simpleDomainShape->holes[0].otherRadius = -1.0;
      CHECK_THROWS_AS(evaluator.evaluate(model, bad), af::Error);
      bad.simpleDomainShape->holes[0].otherRadius = std::numeric_limits<double>::infinity();
      CHECK_THROWS_AS(evaluator.evaluate(model, bad), af::Error);
      bad.simpleDomainShape->holes[0].otherRadius = std::nan("");
      CHECK_THROWS_AS(evaluator.evaluate(model, bad), af::Error);
      bad.simpleDomainShape->holes[0].otherRadius = 0.6 * radius;
      bad.simpleDomainShape->holes[0].axisAngle = std::nan("");
      CHECK_THROWS_AS(evaluator.evaluate(model, bad), af::Error);
      bad.simpleDomainShape->holes[0].axisAngle = std::numeric_limits<double>::infinity();
      CHECK_THROWS_AS(evaluator.evaluate(model, bad), af::Error);
      // (The evaluator is good for the next patch.)
      CHECK(samples::distance(evaluator.evaluate(model, byHand)->surface.points, oval->surface.points) == 0);
    }
  }

  // The far sides of "M8": the pullback as it is -- for the sides with an h-width below 1, by
  // the same factor --, but for the sides more than two places away only. DoubleVB has eight
  // sides, four of them narrowed.
  {
    const PatchModel model = samples::load("DoubleVB.gbs");
    Settings settings = samples::settingsFor(PatchType::CurvedDomainGBS, 8);
    settings.localParameters = Local::Implicit;
    settings.hWidths = HWidths::Automatic;
    Settings m8Settings = settings;
    m8Settings.implicitFarSides = FarSides::M8;
    const auto pullback = fresh(model, settings), m8 = fresh(model, m8Settings);
    REQUIRE(pullback->implicitParameters);
    REQUIRE(m8->implicitParameters);
    REQUIRE(pullback->implicitParameters->applied);
    REQUIRE(m8->implicitParameters->applied);
    checkEvaluation(model, m8Settings, *m8);
    const int n = pullback->sides(0);
    REQUIRE(n == 8);
    REQUIRE(m8->hWidths == pullback->hWidths);
    std::size_t narrowed = 0, pulled = 0, kept = 0, wrong = 0;
    double worst = 0;
    for (int i = 0; i < n; ++i) {
      const bool narrow = pullback->hWidths[std::size_t(i)][0] < 1 || pullback->hWidths[std::size_t(i)][1] < 1;
      narrowed += narrow;
      const auto view = pullback->implicitView(0, i);
      REQUIRE(m8->implicitView(0, i).size() == view.size());
      const auto own = pullback->field({FieldId::Distance, 0, i});
      for (std::size_t k = 0; k < view.size(); ++k) {
        if (view[k].loop != 0) continue;
        const auto plain = pullback->field({FieldId::Distance, 0, view[k].side});
        const auto p = pullback->field({FieldId::ViewDistance, 0, i, 0, int(k)}), m = m8->field({FieldId::ViewDistance, 0, i, 0, int(k)});
        const int ahead = (view[k].side - i + n) % n, away = std::min(ahead, n - ahead);
        const bool whole = view[k].from == 0 && view[k].to == 1;
        for (std::size_t v = 0; v < p.size(); ++v) {
          if (!(own[v] > 0) || !(plain[v] > 0)) continue;
          // Pullback: all but the side and its neighbours are nearer; M8: those more than
          // two away, by the very same factor; a side two away is as it is with M8.
          if (narrow && whole && away > 2) {
            ++pulled;
            wrong += !(p[v] < plain[v]);
            worst = std::max(worst, std::abs(m[v] - p[v]) / plain[v]);
          } else if (narrow && whole && away == 2) {
            ++kept;
            wrong += !(p[v] < plain[v]) || m[v] != plain[v];
          } else if (whole) {
            wrong += p[v] != plain[v] || m[v] != plain[v];
          } else {
            wrong += m[v] != p[v];  // (the pieces of the neighbours: never pulled back)
          }
        }
      }
    }
    CHECK(narrowed == 4);
    CHECK(pulled > 0);
    CHECK(kept > 0);
    CHECK(wrong == 0);
    CHECK(worst == 0);
    // Another patch than with the pullback's own far sides; the same without h-widths, and
    // without a pullback.
    CHECK(samples::distance(m8->surface.points, pullback->surface.points) > 0);
    for (const bool noWidths : {true, false}) {
      Settings a = settings, b = m8Settings;
      if (noWidths) a.hWidths = b.hWidths = HWidths::Off;
      else a.implicitPullback = b.implicitPullback = 0.0;
      CHECK(samples::distance(fresh(model, a)->surface.points, fresh(model, b)->surface.points) == 0);
    }
    // A perimeter of five sides or fewer has no side more than two away: no pullback at all.
    {
      const PatchModel small = samples::load("patch-1.mgbs");
      Settings s = samples::settingsFor(PatchType::CurvedDomainGBS, 8);
      s.localParameters = Local::Implicit;
      s.implicitFarSides = FarSides::M8;
      const auto with = fresh(small, s);
      REQUIRE(with->sides(0) <= 5);
      s.implicitPullback = 0.0;
      CHECK(samples::distance(fresh(small, s)->surface.points, with->surface.points) == 0);
    }
    // Settings that are not numbers are refused.
    for (int which = 0; which < 2; ++which) {
      Settings bad = settings;
      (which == 0 ? bad.implicitHolePartner : bad.simpleDomainMinEllipse) = std::nan("");
      CHECK_THROWS_AS(fresh(model, bad), af::Error);
    }
  }
}

TEST_CASE("implicit local parameters: the foot point parameter as s") {
  using Local = Settings::LocalParameters;
  using S = Settings::ImplicitS;
  CHECK(Settings().implicitS == S::Blended);  // the defaults
  CHECK(Settings().implicitFootSoftness == 0.5);
  int tried = 0;
  for (const auto& sample : samples::kSamples) {
    if (std::find(sample.types.begin(), sample.types.end(), PatchType::CurvedDomainGBS) == sample.types.end()) continue;
    INFO(std::string(sample.file));
    const PatchModel model = samples::load(sample.file);
    Settings settings = samples::settingsFor(PatchType::CurvedDomainGBS, 8);
    // Without the implicit parameters the choice changes nothing.
    {
      Settings harmonic = settings;
      harmonic.implicitS = S::Foot;
      CHECK(samples::distance(fresh(model, harmonic)->surface.points, fresh(model, settings)->surface.points) == 0);
    }
    settings.localParameters = Local::Implicit;
    const auto blended = fresh(model, settings);
    REQUIRE(blended->implicitParameters.has_value());
    if (!blended->implicitParameters->applied) continue;
    for (const auto distance : {Settings::ImplicitDistance::Euclidean, Settings::ImplicitDistance::Algebraic,
                                Settings::ImplicitDistance::Radial}) {
      CAPTURE(int(distance));
      Settings plain = settings;
      plain.implicitDistance = distance;
      const auto b = fresh(model, plain);
      Settings footSettings = plain;
      footSettings.implicitS = S::Foot;
      const auto e = fresh(model, footSettings);
      REQUIRE(e->implicitParameters.has_value());
      REQUIRE(e->implicitParameters->applied);
      ++tried;
      // The patch is evaluated and on its boundary curves as before.
      checkEvaluation(model, footSettings, *e);
      CHECK(e->domain == b->domain);
      // h is the same; on the perimeter s is another function, in [0, 1].
      double changed = 0;
      for (int i = 0; i < e->sides(0); ++i) {
        CAPTURE(i);
        {
          // (To rounding: the library takes h through the deformation of the
          // parameters, here the identity, which is evaluated with s.)
          const auto h = e->field({FieldId::H, 0, i}), hb = b->field({FieldId::H, 0, i});
          REQUIRE(h.size() == hb.size());
          double off = 0;
          for (std::size_t v = 0; v < h.size(); ++v) off = std::max(off, std::abs(h[v] - hb[v]));
          CHECK(off < 1e-12);
        }
        const auto s = e->field({FieldId::S, 0, i}), sb = b->field({FieldId::S, 0, i});
        REQUIRE(s.size() == e->domain.size());
        std::size_t outside = 0;
        for (std::size_t v = 0; v < s.size(); ++v) {
          outside += !(s[v] >= -1e-12 && s[v] <= 1 + 1e-12);
          changed = std::max(changed, std::abs(double(s[v]) - double(sb[v])));
        }
        CHECK(outside == 0);
        // On the side itself s is the parameter of its line or parabola: the
        // samples of the side are at uniform parameters.
        const auto& own = e->outline[std::size_t(i)];
        REQUIRE(own.size() >= 2);
        std::size_t found = 0;
        double worst = 0, worstBlended = 0;
        for (std::size_t v = 0; v < e->domain.size(); ++v)
          for (std::size_t k = 0; k < own.size(); ++k)
            if (e->domain[v] == own[k]) {
              ++found;
              const double u = double(k) / double(own.size() - 1);
              worst = std::max(worst, std::abs(double(s[v]) - u));
              worstBlended = std::max(worstBlended, std::abs(double(sb[v]) - u));
            }
        CHECK(found >= own.size());
        // (A reversed parabola keeps the blended s.)
        REQUIRE(e->simpleDomain.has_value());
        if (!e->simpleDomain->sides[std::size_t(i)].reversed) CHECK(worst < 1e-12);
        (void)worstBlended;
        // On the two neighbours it is the blended s: 0 and 1.
        const int n = e->sides(0);
        for (const int neighbour : {(i + n - 1) % n, (i + 1) % n}) {
          const auto& other = e->outline[std::size_t(neighbour)];
          for (std::size_t v = 0; v < e->domain.size(); ++v)
            for (std::size_t k = 0; k < other.size(); ++k)
              if (e->domain[v] == other[k]) REQUIRE(std::abs(s[v] - sb[v]) < 1e-12);
        }
      }
      // (Where the perimeter is not all reversed parabolas, which keep the blended s.)
      const auto& curves = e->simpleDomain->sides;
      const bool foots = std::any_of(curves.begin(), curves.end(), [](const auto& side) { return !side.reversed; });
      CHECK((changed > 1e-3) == foots);
      CHECK((samples::distance(e->surface.points, b->surface.points) > 0) == foots);
      // The softness counts, and is kept within its range.
      Settings hard = footSettings;
      hard.implicitFootSoftness = 0.0;
      CHECK((samples::distance(fresh(model, hard)->surface.points, e->surface.points) > 0) == foots);
      Settings beyond = footSettings, most = footSettings;
      beyond.implicitFootSoftness = 7.0;
      most.implicitFootSoftness = Settings::kMaxFootSoftness;
      CHECK(samples::distance(fresh(model, beyond)->surface.points, fresh(model, most)->surface.points) == 0);
      beyond.implicitFootSoftness = -3.0;
      CHECK(samples::distance(fresh(model, beyond)->surface.points, fresh(model, hard)->surface.points) == 0);
    }
    // The other patches over the curved domain take it too.
    for (PatchType type : {PatchType::TemplateGBS, PatchType::CurvedDomainBiharmonic}) {
      if (std::find(sample.types.begin(), sample.types.end(), type) == sample.types.end()) continue;
      CAPTURE(int(type));
      Settings other = samples::settingsFor(type, 8);
      other.localParameters = Local::Implicit;
      const auto b = fresh(model, other);
      other.implicitS = S::Foot;
      const auto o = fresh(model, other);
      REQUIRE(o->implicitParameters.has_value());
      CHECK(o->implicitParameters->applied);
      checkEvaluation(model, other, *o);
      // (Unless every side of the perimeter is a reversed parabola: those keep the blended s.)
      REQUIRE(o->simpleDomain.has_value());
      const auto& curves = o->simpleDomain->sides;
      const bool foots = std::any_of(curves.begin(), curves.end(), [](const auto& side) { return !side.reversed; });
      CHECK((samples::distance(o->surface.points, b->surface.points) > 0) == foots);
    }
  }
  CHECK(tried == 3 * 9);
}

TEST_CASE("the medial template") {
  const PatchModel model = samples::load("cagd86.gbp");
  Settings settings = samples::settingsFor(PatchType::CurvedDomainGBS);
  Evaluator evaluator;
  CHECK_FALSE(evaluator.evaluate(model, settings)->medialTemplate);
  settings.templateDepth = 4;
  const auto e = evaluator.evaluate(model, settings);
  REQUIRE(e->medialTemplate);
  const auto& medial = *e->medialTemplate;
  CHECK(medial.domainSegments.size() > 20);
  CHECK(medial.domainSegments.size() % 2 == 0);
  CHECK(medial.surfaceSegments.size() == medial.domainSegments.size());
  for (const af::Vec3& p : medial.surfaceSegments) REQUIRE(p.allFinite());
  // It follows the patch through an interior update, and stays put in the domain.
  PatchModel edited = model;
  const Handle inner{Handle::Control, 0, 0, 2, 2};
  move(edited, inner, position(edited, inner) + af::Vec3(0, 0, 20));
  const auto updated = evaluator.evaluate(edited, settings, Change::Interior);
  REQUIRE(updated->medialTemplate);
  CHECK(updated->medialTemplate->domainSegments == medial.domainSegments);
  CHECK(samples::distance(updated->medialTemplate->surfaceSegments, medial.surfaceSegments) > 0.1);
}

TEST_CASE("the medial template shown for a patch with a template: its own, or of another depth") {
  const PatchModel model = samples::load("cagd86.gbp");
  for (PatchType type : {PatchType::TemplateGBS, PatchType::HybridGBS}) {
    CAPTURE(int(type));
    Settings settings = samples::settingsFor(type);
    settings.patchDepth = 5;
    Evaluator evaluator;
    const auto plain = evaluator.evaluate(model, settings);
    CHECK_FALSE(plain->medialTemplate);

    // Its own: of the depth of the patch, whatever depth is asked for.
    settings.templateDepth = 2;
    const auto own = evaluator.evaluate(model, settings);
    REQUIRE(own->medialTemplate);
    CHECK(own->medialTemplate->depth == 5);
    REQUIRE(own->templateNet);
    CHECK(own->medialTemplate->domainVertices.size() == own->templateNet->points.size());

    // Of the depth asked for, from 2: fewer vertices the shallower it is,
    // and the patch is not affected.
    settings.templateOfPatch = false;
    std::size_t before = 0;
    for (int depth = 2; depth <= 6; ++depth) {
      CAPTURE(depth);
      settings.templateDepth = depth;
      const auto e = evaluator.evaluate(model, settings);
      REQUIRE(e->medialTemplate);
      const auto& shown = *e->medialTemplate;
      CHECK(shown.depth == depth);
      CHECK(shown.domainVertices.size() > before);
      before = shown.domainVertices.size();
      CHECK(shown.surfaceSegments.size() == shown.domainSegments.size());
      CHECK(shown.segmentClasses.size() == shown.domainSegments.size() / 2);
      for (const af::Vec3& p : shown.surfaceSegments) REQUIRE(p.allFinite());
      CHECK(e->surface.points == plain->surface.points);
      REQUIRE(e->templateNet);
      CHECK(e->templateNet->points == own->templateNet->points);
      if (depth == 5) {  // the same template as the patch's
        CHECK(shown.domainVertices.size() == own->medialTemplate->domainVertices.size());
        CHECK(shown.domainSegments.size() == own->medialTemplate->domainSegments.size());
      }
    }

    // What is drawn under it goes by the depth shown.
    settings.templateDepth = 3;
    settings.templateOverlays.previousDepth = true;
    const auto under = evaluator.evaluate(model, settings);
    REQUIRE(under->templateOverlays.previousDepth);
    CHECK(under->templateOverlays.previousDepth->depth == 2);
    settings.templateDepth = 2;
    CHECK_FALSE(evaluator.evaluate(model, settings)->templateOverlays.previousDepth);
    settings.templateOfPatch = true;
    const auto underOwn = evaluator.evaluate(model, settings);
    REQUIRE(underOwn->templateOverlays.previousDepth);
    CHECK(underOwn->templateOverlays.previousDepth->depth == 4);

    // With the template off nothing is given, whichever is chosen.
    settings.templateDepth = 0;
    settings.templateOfPatch = false;
    CHECK_FALSE(evaluator.evaluate(model, settings)->medialTemplate);
  }
}

TEST_CASE("the medial template with its vertices at the blend maxima") {
  const PatchModel model = samples::load("DoubleVB.gbs");
  for (PatchType type : {PatchType::TemplateGBS, PatchType::HybridGBS, PatchType::CurvedDomainGBS}) {
    CAPTURE(int(type));
    Settings settings = samples::settingsFor(type);
    settings.patchDepth = 6;
    settings.templateDepth = 6;
    Evaluator evaluator;
    CHECK_FALSE(evaluator.evaluate(model, settings)->templateOverlays.atMaxima);
    settings.templateOverlays.atMaxima = true;
    const auto e = evaluator.evaluate(model, settings);
    CHECK(e->warning.find("maxima") == std::string::npos);
    REQUIRE(e->medialTemplate);
    REQUIRE(e->templateOverlays.atMaxima);
    const auto& plain = *e->medialTemplate;
    const auto& moved = *e->templateOverlays.atMaxima;
    // The same template: vertices, classes and segments, one for one.
    CHECK(moved.depth == 6);
    REQUIRE(moved.domainVertices.size() == plain.domainVertices.size());
    CHECK(moved.vertexClasses == plain.vertexClasses);
    CHECK(moved.segmentClasses == plain.segmentClasses);
    REQUIRE(moved.domainSegments.size() == plain.domainSegments.size());
    CHECK(moved.surfaceSegments.size() == moved.domainSegments.size());
    CHECK(moved.surfaceVertices.size() == moved.domainVertices.size());
    for (const af::Vec3& p : moved.surfaceSegments) REQUIRE(p.allFinite());
    for (const af::Vec3& p : moved.surfaceVertices) REQUIRE(p.allFinite());
    af::Box3 box;
    for (const af::Vec2& p : e->domain) box.extend({p.x(), p.y(), 0.0});
    const double size = box.diagonal();
    // Corner and outer vertices (rows 0 and 1) stay; interior ones move,
    // inside the domain's bounds.
    std::size_t movedCount = 0, interior = 0;
    for (std::size_t v = 0; v < plain.domainVertices.size(); ++v) {
      const double by = (moved.domainVertices[v] - plain.domainVertices[v]).norm();
      const bool exterior = plain.vertexClasses[v] == NetClass::Corner || plain.vertexClasses[v] == NetClass::Outer;
      if (exterior) {
        CHECK(by == 0);
      } else {
        ++interior;
        if (by > 1e-6 * size) ++movedCount;
        CHECK(by < 0.2 * size);
        CHECK(moved.domainVertices[v].x() >= box.min.x());
        CHECK(moved.domainVertices[v].x() <= box.max.x());
        CHECK(moved.domainVertices[v].y() >= box.min.y());
        CHECK(moved.domainVertices[v].y() <= box.max.y());
      }
    }
    CHECK(interior > 0);
    CHECK(movedCount > interior / 2);
    // The edges move with their ends: no point of one by more than a vertex
    // does, and most segments are where they were (the exterior ones).
    double farthestVertex = 0, farthestPoint = 0;
    for (std::size_t v = 0; v < plain.domainVertices.size(); ++v)
      farthestVertex = std::max(farthestVertex, (moved.domainVertices[v] - plain.domainVertices[v]).norm());
    std::size_t same = 0;
    for (std::size_t i = 0; i < plain.domainSegments.size(); ++i) {
      const double by = (moved.domainSegments[i] - plain.domainSegments[i]).norm();
      farthestPoint = std::max(farthestPoint, by);
      if (by == 0) ++same;
    }
    CHECK(farthestPoint <= farthestVertex * (1 + 1e-12));
    CHECK(farthestPoint > 0.5 * farthestVertex);
    CHECK(same > 0);
    CHECK(same < plain.domainSegments.size());

    // Without the template itself, and at a depth with no interior vertex.
    settings.templateShown = false;
    const auto alone = evaluator.evaluate(model, settings);
    CHECK_FALSE(alone->medialTemplate);
    REQUIRE(alone->templateOverlays.atMaxima);
    CHECK(alone->templateOverlays.atMaxima->domainVertices == moved.domainVertices);
    settings.templateShown = true;
    settings.templateOfPatch = false;
    settings.templateDepth = 3;
    const auto shallow = evaluator.evaluate(model, settings);
    REQUIRE(shallow->medialTemplate);
    REQUIRE(shallow->templateOverlays.atMaxima);
    CHECK(shallow->templateOverlays.atMaxima->domainVertices == shallow->medialTemplate->domainVertices);
    CHECK(shallow->templateOverlays.atMaxima->domainSegments == shallow->medialTemplate->domainSegments);
    // Another depth than the patch's: of that depth.
    settings.templateDepth = 5;
    const auto other = evaluator.evaluate(model, settings);
    REQUIRE(other->templateOverlays.atMaxima);
    CHECK(other->templateOverlays.atMaxima->depth == 5);
    CHECK(other->templateOverlays.atMaxima->domainVertices.size() == other->medialTemplate->domainVertices.size());
  }
}

TEST_CASE("what is shown under the medial template") {
  const PatchModel model = samples::load("cagd86.gbp");
  Settings settings = samples::settingsFor(PatchType::CurvedDomainGBS);
  Evaluator evaluator;
  const auto wellFormed = [](const Evaluation::Template& t) {
    CHECK(t.domainSegments.size() >= 2);
    CHECK(t.domainSegments.size() % 2 == 0);
    CHECK(t.surfaceSegments.size() == t.domainSegments.size());
    CHECK(t.segmentClasses.size() == t.domainSegments.size() / 2);
    CHECK(t.surfaceVertices.size() == t.domainVertices.size());
    CHECK(t.vertexClasses.size() == t.domainVertices.size());
    for (const af::Vec3& p : t.surfaceSegments) REQUIRE(p.allFinite());
  };

  // Nothing without a template, whatever is asked for.
  settings.templateOverlays = {true, true, true};
  const auto without = evaluator.evaluate(model, settings);
  CHECK_FALSE(without->templateOverlays.medialAxis);
  CHECK_FALSE(without->templateOverlays.previousDepth);
  CHECK_FALSE(without->templateOverlays.base);

  // The templates of depths 2 ... 5 on their own, to compare with.
  std::vector<Evaluation::Template> plain(6);
  settings.templateOverlays = {};
  for (int depth = 2; depth <= 5; ++depth) {
    settings.templateDepth = depth;
    const auto e = evaluator.evaluate(model, settings);
    REQUIRE(e->medialTemplate);
    CHECK_FALSE(e->templateOverlays.medialAxis);
    CHECK_FALSE(e->templateOverlays.previousDepth);
    CHECK_FALSE(e->templateOverlays.base);
    plain[std::size_t(depth)] = *e->medialTemplate;
  }

  for (int depth = 2; depth <= 5; ++depth) {
    CAPTURE(depth);
    settings.templateDepth = depth;
    // Each on its own, and the two together (which changes neither).
    for (int choice = 0; choice < 4; ++choice) {
      const bool base = choice % 2 == 1, both = choice >= 2;
      settings.templateOverlays = {false, both || !base, both || base};
      const auto e = evaluator.evaluate(model, settings);
      // The template itself is not affected.
      REQUIRE(e->medialTemplate);
      CHECK(e->medialTemplate->domainSegments == plain[std::size_t(depth)].domainSegments);
      if (depth == 2) {  // no previous depth, and its own base
        CHECK_FALSE(e->templateOverlays.previousDepth);
        CHECK(e->templateOverlays.base.has_value() == (both || base));
        if (e->templateOverlays.base) CHECK(e->templateOverlays.base->domainSegments == plain[2].domainSegments);
        continue;
      }
      const auto& given = base ? e->templateOverlays.base : e->templateOverlays.previousDepth;
      const auto& other = base ? e->templateOverlays.previousDepth : e->templateOverlays.base;
      CHECK(other.has_value() == both);
      CHECK_FALSE(e->templateOverlays.medialAxis);
      REQUIRE(given);
      wellFormed(*given);
      CHECK(given->depth == (base ? 2 : depth - 1));
      const auto& expected = plain[std::size_t(base ? 2 : depth - 1)];
      CHECK(given->domainSegments == expected.domainSegments);
      CHECK(given->surfaceSegments == expected.surfaceSegments);
      CHECK(given->segmentClasses == expected.segmentClasses);
      CHECK(given->domainVertices == expected.domainVertices);
      CHECK(given->vertexClasses == expected.vertexClasses);
    }
  }

  // The medial axis: lines only, in the domain, the same at every depth.
  settings.templateOverlays = {true, false, false};
  settings.templateDepth = 2;
  const auto shallow = evaluator.evaluate(model, settings);
  settings.templateDepth = 4;
  const auto e = evaluator.evaluate(model, settings);
  REQUIRE(shallow->templateOverlays.medialAxis);
  REQUIRE(e->templateOverlays.medialAxis);
  CHECK_FALSE(e->templateOverlays.base);
  const auto& axis = *e->templateOverlays.medialAxis;
  wellFormed(axis);
  CHECK(axis.domainVertices.empty());
  CHECK(axis.domainSegments == shallow->templateOverlays.medialAxis->domainSegments);
  for (NetClass c : axis.segmentClasses) REQUIRE(c == NetClass::Middle);
  // It lies within the domain's box ...
  af::Box3 box;
  for (const af::Vec2& p : e->domain) box.extend({p.x(), p.y(), 0.0});
  for (const af::Vec2& p : axis.domainSegments) {
    REQUIRE(p.x() >= box.min.x());
    REQUIRE(p.x() <= box.max.x());
    REQUIRE(p.y() >= box.min.y());
    REQUIRE(p.y() <= box.max.y());
  }
  // ... reaches every corner of the domain (the spurs) ...
  for (const auto& side : e->outline) {
    double nearest = std::numeric_limits<double>::infinity();
    for (const af::Vec2& p : axis.domainSegments) nearest = std::min(nearest, (p - side.front()).norm());
    CHECK(nearest < 1e-6 * box.diagonal());
  }
  // ... and follows the patch through an interior update, staying put in the domain.
  PatchModel edited = model;
  const Handle inner{Handle::Control, 0, 0, 2, 2};
  move(edited, inner, position(edited, inner) + af::Vec3(0, 0, 20));
  const auto updated = evaluator.evaluate(edited, settings, Change::Interior);
  REQUIRE(updated->templateOverlays.medialAxis);
  CHECK(updated->templateOverlays.medialAxis->domainSegments == axis.domainSegments);
  CHECK(samples::distance(updated->templateOverlays.medialAxis->surfaceSegments, axis.surfaceSegments) > 0.1);

  // All three at once: the axis is the same with the templates beside it.
  settings.templateOverlays = {true, true, true};
  const auto all = evaluator.evaluate(model, settings);
  REQUIRE(all->templateOverlays.medialAxis);
  REQUIRE(all->templateOverlays.previousDepth);
  REQUIRE(all->templateOverlays.base);
  CHECK(all->templateOverlays.medialAxis->domainSegments == axis.domainSegments);
  CHECK(all->templateOverlays.previousDepth->depth == 3);
  CHECK(all->templateOverlays.base->depth == 2);

  // Without the template itself: the same three, and no template.
  settings.templateShown = false;
  const auto alone = evaluator.evaluate(model, settings);
  CHECK_FALSE(alone->medialTemplate);
  REQUIRE(alone->templateOverlays.medialAxis);
  REQUIRE(alone->templateOverlays.previousDepth);
  REQUIRE(alone->templateOverlays.base);
  CHECK(alone->templateOverlays.medialAxis->domainSegments == axis.domainSegments);
  CHECK(alone->templateOverlays.previousDepth->domainSegments == all->templateOverlays.previousDepth->domainSegments);
  CHECK(alone->templateOverlays.base->domainSegments == all->templateOverlays.base->domainSegments);
  CHECK(alone->surface.points == all->surface.points);
  settings.templateOverlays = {};
  const auto nothing = evaluator.evaluate(model, settings);
  CHECK_FALSE(nothing->medialTemplate);
  CHECK_FALSE(nothing->templateOverlays.base);
}

TEST_CASE("defaults") {
  for (const auto& sample : samples::kSamples) {
    INFO(std::string(sample.file));
    const PatchModel model = samples::load(sample.file);
    const Settings settings = defaults(model);
    const std::string file = sample.file;
    const bool isNet = file.ends_with(".gbp"), isCurves = file.ends_with(".lop"), isSPatch = file.ends_with(".sp");
    CHECK(settings.type == (isSPatch   ? PatchType::SPatch
                            : isNet    ? PatchType::GeneralizedBezier
                            : isCurves ? PatchType::Midpoint
                                       : PatchType::CurvedDomainGBS));
    CHECK_NOTHROW(Evaluator().evaluate(model, settings));
  }
  CHECK(domains(PatchType::CurvedDomainGBS).empty());
  CHECK(parameterizations(PatchType::CurvedDomainGBS).empty());
  CHECK(domains(PatchType::SideBased).front() == DomainType::Angular);
  CHECK(parameterizations(PatchType::GeneralizedCoons).front() == ParamType::Interconnected);
}

TEST_CASE("errors are af::Error and leave the evaluator usable") {
  const PatchModel curves = samples::load("cagd86.lop");
  Evaluator evaluator;
  const Settings settings = samples::settingsFor(PatchType::GeneralizedCoons);
  const auto good = evaluator.evaluate(curves, settings);

  CHECK_THROWS_AS(evaluator.evaluate(curves, samples::settingsFor(PatchType::GeneralizedBezier)), af::Error);
  CHECK_THROWS_AS(evaluator.evaluate(curves, samples::settingsFor(PatchType::CurvedDomainGBS)), af::Error);
  Settings invalid = settings;
  invalid.parameterization = ParamType::Parallel;  // not for corner interpolants
  CHECK_THROWS_AS(evaluator.evaluate(curves, invalid), af::Error);
  invalid = settings;
  invalid.resolution = 0;
  CHECK_THROWS_AS(evaluator.evaluate(curves, invalid), af::Error);
  CHECK_THROWS_AS(evaluator.evaluate(PatchModel{}, settings), af::Error);

  // A ribbon patch whose boundary has collapsed to a point.
  PatchModel collapsed = samples::load("patch-1.mgbs");
  for (auto& side : collapsed.loops[0])
    for (auto& row : side.rows) std::fill(row.begin(), row.end(), af::Vec3(1, 1, 1));
  CHECK_THROWS_AS(evaluator.evaluate(collapsed, samples::settingsFor(PatchType::CurvedDomainGBS)), af::Error);
  // A planar bow-tie: its domain, the loop developed into the plane, crosses itself.
  PatchModel bowTie;
  const af::Vec3 corners[] = {{0, 0, 0}, {10, 10, 0}, {10, 0, 0}, {0, 10, 0}};
  for (int i = 0; i < 4; ++i) {
    const af::Vec3 a = corners[i], b = corners[(i + 1) % 4], inward = af::Vec3(0, 0, 1).cross(b - a) / 3;
    Side side;
    side.degree = 3;
    side.knots = {0, 0, 0, 0, 1, 1, 1, 1};
    for (const af::Vec3& offset : {af::Vec3(0, 0, 0), inward}) {
      auto& row = side.rows.emplace_back();
      for (int j = 0; j < 4; ++j) row.push_back(a + (b - a) * j / 3 + offset);
    }
    bowTie.loops.resize(1);
    bowTie.loops[0].push_back(side);
  }
  try {
    evaluator.evaluate(bowTie, samples::settingsFor(PatchType::CurvedDomainGBS));
    FAIL("a self-intersecting domain was accepted");
  } catch (const af::Error& e) {
    CHECK(std::string(e.what()).find("intersects itself") != std::string::npos);
  }
  // A non-finite control point.
  PatchModel broken = curves;
  broken.loops[0][0].rows[0][1].x() = std::nan("");
  CHECK_THROWS_AS(evaluator.evaluate(broken, settings), af::Error);

  const auto again = evaluator.evaluate(curves, settings, Change::Interior);
  CHECK(samples::distance(again->surface.points, good->surface.points) == 0);
}

// The loop of pd-pocket.mgbs has two smooth corners, where the transfinite
// types (which take the surface normal at a corner from the two tangents
// there) are ill-defined.  They are offered all the same — the corners are
// not examined — and every combination then either evaluates to a patch of
// finite points or is refused with an af::Error; nothing else.
TEST_CASE("transfinite types at smooth corners: a patch or an error") {
  const PatchModel model = samples::load("pd-pocket.mgbs");
  const auto types = availableTypes(model);
  int patches = 0, errors = 0;
  for (PatchType type : {PatchType::SideBased, PatchType::GeneralizedCoons, PatchType::Midpoint}) {
    REQUIRE(std::find(types.begin(), types.end(), type) != types.end());
    for (DomainType domain : domains(type))
      for (ParamType parameterization : parameterizations(type)) {
        CAPTURE(int(type));
        CAPTURE(int(domain));
        CAPTURE(int(parameterization));
        Settings settings = samples::settingsFor(type, 8);
        settings.domain = domain;
        settings.parameterization = parameterization;
        Evaluator evaluator;
        try {
          const auto e = evaluator.evaluate(model, settings);
          ++patches;
          REQUIRE(e->surface.points.size() == e->domain.size());
          for (const af::Vec3& p : e->surface.points) REQUIRE(p.allFinite());
        } catch (const af::Error& error) {
          ++errors;
          CHECK(std::string(error.what()).size() > 0);
        }
        // Whatever happened, the evaluator is good for a sound patch afterwards.
        CHECK_NOTHROW(evaluator.evaluate(model, samples::settingsFor(PatchType::CurvedDomainGBS, 8)));
      }
  }
  CHECK(patches + errors > 0);
  MESSAGE("pd-pocket.mgbs as transfinite patches: " << patches << " evaluated, " << errors << " refused");
}

TEST_CASE("the calibrated s: on the parabolas that bulge into the domain, with its calibrations told") {
  using Local = Settings::LocalParameters;
  using S = Settings::ImplicitS;
  CHECK(Settings().implicitS == S::Blended);  // (the default is as before)
  struct Example {
    const char* file;
    int calibrated;  // how many sides take the form
  };
  for (const Example& example : {Example{"DoubleVB.gbs", 4}, Example{"pd-pocket.mgbs", 1}, Example{"patch-1.mgbs", 0}, Example{"VShape_hole.mgbs", 1}}) {
    INFO(std::string(example.file));
    const PatchModel model = samples::load(example.file);
    Settings blended = samples::settingsFor(PatchType::CurvedDomainGBS, 10);
    blended.localParameters = Local::Implicit;
    Settings calibrated = blended;
    calibrated.implicitS = S::Calibrated;
    const auto b = Evaluator().evaluate(model, blended), c = Evaluator().evaluate(model, calibrated);
    REQUIRE(b->implicitParameters);
    REQUIRE(c->implicitParameters);
    REQUIRE(c->implicitParameters->applied);
    REQUIRE(c->simpleDomain);
    // Told only with this s; one entry per side of the perimeter; the parabolas that bulge in.
    CHECK(b->implicitParameters->sideCalibrations.empty());
    const auto& told = c->implicitParameters->sideCalibrations;
    const auto& sides = c->simpleDomain->sides;
    REQUIRE(told.size() == sides.size());
    int taken = 0;
    for (std::size_t i = 0; i < sides.size(); ++i) {
      CAPTURE(i);
      CHECK(told[i].applied == (sides[i].parabola && !sides[i].reversed));
      if (!told[i].applied) {
        CHECK(told[i].residual == 0.0);
        continue;
      }
      ++taken;
      CHECK(told[i].residual < 5e-3);
    }
    CHECK(taken == example.calibrated);
    // One mesh; h is not touched; s of the calibrated sides is another, of the others the same.
    REQUIRE(c->domain == b->domain);
    af::Vec3 lo = b->surface.points.front(), hi = lo;
    for (const af::Vec3& q : b->surface.points) {
      lo = lo.cwiseMin(q);
      hi = hi.cwiseMax(q);
    }
    const double size = (hi - lo).norm();
    for (std::size_t i = 0; i < sides.size(); ++i) {
      CAPTURE(i);
      const FieldId h{FieldId::H, 0, int(i), 0, 0}, s{FieldId::S, 0, int(i), 0, 0};
      {
        // (On a calibrated side to the last bit or two only -- measured: 4e-16 at most -- although
        // the library's h is the same exactly: its own test checks that.)
        const std::vector<double> mine = c->field(h), theirs = b->field(h);
        REQUIRE(mine.size() == theirs.size());
        double off = 0.0;
        for (std::size_t v = 0; v < mine.size(); ++v) off = std::max(off, std::abs(mine[v] - theirs[v]));
        CAPTURE(off);
        CHECK(off <= (told[i].applied ? 1e-12 : 0.0));
      }
      const std::vector<double> mine = c->field(s), theirs = b->field(s);
      CHECK((mine != theirs) == told[i].applied);
      for (const double value : mine) {
        CHECK(value >= 0.0);
        CHECK(value <= 1.0);
      }
    }
    // The patch is another one exactly when a side is calibrated.  On the calibrated sides s is the
    // parameter of the side, as with the Confocal s: there the two patches have the same boundary
    // vertices (with the blended s a vertex of the boundary is at another place of the curve).
    const double apart = samples::distance(c->surface.points, b->surface.points);
    CHECK((apart > 1e-9 * size) == (taken > 0));
    Settings confocal = blended;
    confocal.implicitS = S::Confocal;
    const auto f = Evaluator().evaluate(model, confocal);
    REQUIRE(f->domain == c->domain);
    for (std::size_t i = 0; i < sides.size() && i < c->outline.size(); ++i) {
      if (!told[i].applied) continue;
      CAPTURE(i);
      double boundary = 0.0;
      int found = 0;
      // (Not its two ends, which belong to the neighbours as well.)
      for (std::size_t k = 1; k + 1 < c->outline[i].size(); ++k)
        for (std::size_t v = 0; v < c->domain.size(); ++v)
          if ((c->domain[v] - c->outline[i][k]).norm() <= 1e-9 * (1 + c->outline[i][k].norm())) {
            boundary = std::max(boundary, (c->surface.points[v] - f->surface.points[v]).norm());
            ++found;
          }
      CHECK(found > 2);
      CHECK(boundary <= 1e-9 * size);
    }
    // With a re-parameterization on top: the calibrated sides have their functions.
    Settings ribbon = calibrated;
    ribbon.implicitReparameterization = Settings::ImplicitReparameterization::Ribbon;
    const auto r = Evaluator().evaluate(model, ribbon);
    REQUIRE(r->implicitParameters);
    REQUIRE(r->implicitParameters->sideSplines.size() == sides.size());
    for (std::size_t i = 0; i < sides.size(); ++i)
      if (told[i].applied) CHECK(r->implicitParameters->sideSplines[i].applied);
  }
}

TEST_CASE("the calibrated s: the order of its factor") {
  CHECK(Settings().implicitCalibrationOrder == 2);  // (the default)
  for (const char* file : {"DoubleVB.gbs", "pd-pocket.mgbs", "patch-1.mgbs"}) {
    INFO(std::string(file));
    const PatchModel model = samples::load(file);
    Settings second = samples::settingsFor(PatchType::CurvedDomainGBS, 10);
    second.localParameters = Settings::LocalParameters::Implicit;
    second.implicitS = Settings::ImplicitS::Calibrated;
    const auto a = Evaluator().evaluate(model, second);
    REQUIRE(a->implicitParameters);
    REQUIRE(a->implicitParameters->applied);
    bool any = false;
    for (const auto& side : a->implicitParameters->sideCalibrations) any = any || side.applied;
    af::Vec3 lo = af::Vec3::Constant(1e300), hi = -lo;
    for (const auto& q : a->surface.points) {
      lo = lo.cwiseMin(q);
      hi = hi.cwiseMax(q);
    }
    const double size = (hi - lo).norm();
    const auto with = [&](int order) {
      Settings higher = second;
      higher.implicitCalibrationOrder = order;
      return Evaluator().evaluate(model, higher);
    };
    for (const int order : {3, 4, 6}) {
      CAPTURE(order);
      const auto b = with(order);
      REQUIRE(b->implicitParameters);
      REQUIRE(b->implicitParameters->applied);
      REQUIRE(b->domain == a->domain);
      // The same sides are calibrated, about as near their parameter; the patch is finite, and next to that of
      // the order 2 without being it (the same one without such a side).
      REQUIRE(b->implicitParameters->sideCalibrations.size() == a->implicitParameters->sideCalibrations.size());
      for (std::size_t i = 0; i < b->implicitParameters->sideCalibrations.size(); ++i) {
        CHECK(b->implicitParameters->sideCalibrations[i].applied == a->implicitParameters->sideCalibrations[i].applied);
        CHECK(b->implicitParameters->sideCalibrations[i].residual <= 2.0 * a->implicitParameters->sideCalibrations[i].residual + 1e-9);
      }
      double apart = 0;
      bool finite = true;
      for (std::size_t v = 0; v < a->surface.points.size(); ++v) {
        finite = finite && b->surface.points[v].allFinite();
        apart = std::max(apart, (b->surface.points[v] - a->surface.points[v]).norm());
      }
      CHECK(finite);
      CHECK(apart <= 5e-3 * size);
      CHECK((apart > 0.0) == any);
    }
    // An order out of range counts as the nearer end of the range.
    CHECK(with(1)->surface.points == a->surface.points);
    CHECK(with(9)->surface.points == with(6)->surface.points);
    // Not read with another s.
    Settings blended = second;
    blended.implicitS = Settings::ImplicitS::Blended;
    Settings other = blended;
    other.implicitCalibrationOrder = 5;
    CHECK(Evaluator().evaluate(model, other)->surface.points == Evaluator().evaluate(model, blended)->surface.points);
  }
}
