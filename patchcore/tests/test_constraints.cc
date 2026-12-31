// Constrained ribbons: the scalar functions alpha and beta of the sides, their
// control vectors and their editing, the initial placement, the two forms of
// the constrained ribbon, and .ngbs files — each against libcdgbs used
// directly, in the order patchcore applies the constraints: after the domain
// and the local parameters have been computed from the ribbons as given.
#include "reference.hh"
#include "samples.hh"

#include <array>
#include <limits>
#include <libcdgbs/SurfGBS.hpp>
#include <libcdgbs/TemplatePatch.hpp>

#include <cmath>
#include <cstdio>
#include <filesystem>
#include <functional>
#include <sstream>

using namespace patch;
using libcdgbs::SurfGBS;

namespace {

libcdgbs::RibbonScalars toLib(const Scalars& scalars) {
  libcdgbs::RibbonScalars result;
  result.degree = std::size_t(scalars.degree);
  result.knots = scalars.knots;
  result.alpha = scalars.alpha;
  result.beta = scalars.beta;
  result.periodic = scalars.periodic;
  return result;
}

bool same(const libcdgbs::RibbonScalars& a, const Scalars& b) {
  return (a.empty() && b.empty()) || (int(a.degree) == b.degree && a.knots == b.knots && a.alpha == b.alpha &&
                                      a.beta == b.beta && a.periodic == b.periodic);
}

using direct::Quiet;

struct Reference {
  std::vector<af::Vec3> points;
  std::vector<std::vector<libcdgbs::RibbonScalars>> constraints;  // as the library has them in the end
  std::vector<std::vector<libcdgbs::ConstrainedRibbonReport>> reports;
};

// libcdgbs's own way from a ribbon file to a mesh (direct::prepare(), then
// the blend functions and the evaluation), with `constrain` called once the
// local parameters exist; the constraints it sets are then applied.  `params`
// may ask for the initial placement, which the library runs at the same
// point.  With `options`: the template or Hybrid GBS patch.
Reference reference(const std::string& path, int resolution, SurfGBS::InputParams params,
                    const std::function<void(SurfGBS&)>& constrain,
                    const libcdgbs::TemplatePatchOptions* options = nullptr) {
  const Quiet quiet;
  if (options && options->kind == libcdgbs::TemplatePatchOptions::Kind::Hybrid)
    params.cross_degree = std::size_t(options->depth);
  SurfGBS surf;
  direct::prepare(surf, path, resolution, params);
  if (constrain) {
    constrain(surf);
    surf.apply_constraints();
  }
  surf.compute_blend_functions();
  if (options) {
    std::string error;
    const bool ok = libcdgbs::evaluateTemplatePatchMesh(surf, *options, surf.meshSurface, nullptr, &error);
    REQUIRE_MESSAGE(ok, error);
  } else {
    REQUIRE(surf.evaluate_mesh(surf.meshSurface, true, SurfGBS::GBS));
  }
  Reference result;
  result.points = direct::surfacePoints(surf);
  result.constraints = surf.constraints;
  result.reports = surf.constraint_reports;
  return result;
}

// Gives the library the constraints of `model`: those of the model's sides,
// joined (libcdgbs::joinScalars) where the library has merged sides.  A side
// without scalars among sides that have some counts as alpha = 1, beta = 0.
std::function<void(SurfGBS&)> constraintsOf(const PatchModel& model) {
  return [&model](SurfGBS& surf) {
    REQUIRE((model.constraints.empty() || model.constraintStructure == sideStructure(model)));
    std::size_t first = 0;
    for (std::size_t loop = 0; loop < surf.ribbons.size(); first += model.loops[loop].size(), ++loop)
      for (std::size_t side = 0; side < surf.ribbons[loop].size(); ++side) {
        std::vector<libcdgbs::RibbonScalars> pieces;
        std::size_t degree = 3;
        // (A model that was merged when it was read has the library's sides.)
        const bool same = model.loops[loop].size() == surf.ribbons[loop].size();
        for (std::size_t input : same ? std::vector<std::size_t>{side} : surf.side_inputs[loop][side]) {
          const std::size_t index = first + input;
          pieces.push_back(toLib(index < model.constraints.size() ? model.constraints[index] : Scalars{}));
          if (!pieces.back().empty()) degree = pieces.back().degree;
        }
        libcdgbs::RibbonScalars scalars = pieces.front();
        if (pieces.size() > 1 && std::any_of(pieces.begin(), pieces.end(), [](const auto& p) { return !p.empty(); })) {
          for (libcdgbs::RibbonScalars& piece : pieces)
            if (piece.empty()) {
              piece.degree = degree;
              piece.knots.assign(degree + 1, 0.0);
              piece.knots.insert(piece.knots.end(), degree + 1, 1.0);
              piece.alpha.assign(degree + 1, 1.0);
              piece.beta.assign(degree + 1, 0.0);
            }
          REQUIRE(libcdgbs::joinScalars(pieces, scalars));
        }
        std::string problem;
        const bool ok = surf.set_constraint(loop, side, scalars, &problem);
        REQUIRE_MESSAGE(ok, problem);
      }
  };
}

// Boundary point, first cross difference and derivative of the boundary
// curve of a clamped side of the model at s, from its control points.
struct RibbonFrame {
  af::Vec3 point, difference, derivative;
};
RibbonFrame frameOf(const Side& side, double s) {
  const auto curve = [&](std::size_t row) {
    Geometry::PointVector points;
    for (const af::Vec3& p : side.rows[row]) points.push_back(samples::point(p));
    return Geometry::BSCurve(std::size_t(side.degree), side.knots, points);
  };
  Geometry::VectorVector derivatives;
  const Geometry::Point3D point = curve(0).eval(s, 1, derivatives);
  return {samples::vec(point), samples::vec(curve(1).eval(s)) - samples::vec(point), samples::vec(derivatives[1])};
}

// The cross-degree a side of the model is blended with as CurvedDomainGBS.
int crossDegreeOf(const Side& side) { return side.crossDegree > 0 ? side.crossDegree : 2 * int(side.rows.size()) - 1; }

// Every control vector of an evaluation of `model` whose sides are the
// model's own, clamped ones, is where the scalars put it:
//     tip = C + alpha (Q1 - Q0) + (beta / d) C'.
void checkVectors(const PatchModel& model, const Evaluation& e, double size) {
  REQUIRE(e.constraintStructure == sideStructure(model));
  std::size_t index = 0;
  for (const auto& loop : model.loops)
    for (const Side& side : loop) {
      const Evaluation::Constraint& c = e.constraints[index++];
      if (side.closed || !c.unavailable.empty()) continue;
      CHECK(c.crossDegree == crossDegreeOf(side));
      for (const Evaluation::ControlVector& v : c.vectors) {
        const RibbonFrame frame = frameOf(side, v.s);
        CHECK((v.base - frame.point).norm() < 1e-9 * size);
        const af::Vec3 tip = frame.point + v.alpha * frame.difference + v.beta / c.crossDegree * frame.derivative;
        CHECK((v.tip - tip).norm() < 1e-9 * size);
        // ... in the tangent plane of the given ribbon, whose normal it has.
        CHECK(v.normal.norm() == doctest::Approx(1.0));
        CHECK(v.normal.cross(frame.difference.cross(frame.derivative).normalized()).norm() < 1e-9);
        CHECK(std::abs(v.normal.dot(v.tip - v.base)) < 1e-9 * size);
        CHECK((v.direction - frame.difference.normalized()).norm() < 1e-9);
        CHECK((v.tangent - frame.derivative.normalized()).norm() < 1e-9);
      }
    }
}

double sizeOf(const Evaluation& e) { return e.surface.bounds().diagonal(); }

std::size_t sideCount(const PatchModel& model) {
  std::size_t count = 0;
  for (const auto& loop : model.loops) count += loop.size();
  return count;
}

// An interior (not corner) control vector of the side.
std::size_t innerVector(const Evaluation::Constraint& c) {
  for (std::size_t i = 1; i < c.vectors.size(); ++i)
    if (c.vectors[i].fromEnd != 0) return i;
  FAIL("the side has no inner control vector");
  return 0;
}

// `tip` of a vector moved along the vector: at `factor` times its length.
af::Vec3 scaled(const Evaluation::ControlVector& v, double factor) { return v.base + factor * (v.tip - v.base); }

// The same patch file with other numbers on its alpha/beta lines, which in
// VShape.ngbs are the lines "1 0 0": `change(k)` gives the line of the k-th
// coefficient of the file, or nothing to keep it.
std::string withScalars(const std::string& text, const std::function<std::string(int)>& change) {
  const std::string identity = "1.00000000 0.00000000 0.00000000";
  std::string result;
  std::size_t from = 0;
  int k = 0;
  for (std::size_t at; (at = text.find(identity, from)) != std::string::npos; from = at + identity.size(), ++k) {
    const std::string line = change(k);
    result += text.substr(from, at - from) + (line.empty() ? identity : line);
  }
  return result + text.substr(from);
}

// A file with this text, for the library's readers; removed again.
struct TemporaryFile {
  std::string path;
  TemporaryFile(const std::string& name, const std::string& text)
      : path((std::filesystem::temp_directory_path() / name).string()) {
    std::ofstream(path, std::ios::binary) << text;
  }
  ~TemporaryFile() { std::remove(path.c_str()); }
};

const char* const kTwoRowFiles[] = {"patch-1.mgbs", "pd-pocket.mgbs", "DoubleVB.gbs", "Pocket.cgb",
                                    "threeloops.mlp", "VShape_hole.mgbs", "VShape.ngbs", "Pocket6.gbp"};

}  // namespace

TEST_CASE("constraints: a patch as loaded has none, and control vectors on its ribbons") {
  for (const char* file : kTwoRowFiles) {
    INFO(std::string(file));
    const PatchModel model = samples::loadRaw(file);  // (every ribbon a side)
    CHECK(model.constraints.empty());
    for (PatchType type : {PatchType::CurvedDomainGBS, PatchType::TemplateGBS, PatchType::HybridGBS}) {
      CAPTURE(int(type));
      Settings settings = samples::settingsFor(type, 8);
      if (type == PatchType::HybridGBS) settings.patchDepth = hybridDepth(model);
      const auto e = Evaluator().evaluate(model, settings);
      REQUIRE(e->constraints.size() == e->outline.size());
      CHECK(e->constraintStructure == sideStructure(model));
      int ribbon = 0;
      for (const Evaluation::Constraint& c : e->constraints) {
        CHECK(c.unavailable.empty());
        CHECK(c.ribbon == ribbon++);
        CHECK_FALSE(c.given);
        CHECK_FALSE(c.constrained);
        CHECK(c.net[0].empty());
        CHECK(c.net[1].empty());
        CHECK(c.built);
        CHECK(c.exact);
        CHECK(c.alphaRange == std::array{1.0, 1.0});
        CHECK(c.betaRange == std::array{0.0, 0.0});
        CHECK(c.scalars.degree == 3);
        CHECK(c.scalars.periodic == model.loops[std::size_t(c.loop)][std::size_t(c.side)].closed);
        // One vector per independent coefficient; the ends of an open side
        // are its corners, a closed side has none.
        REQUIRE(c.vectors.size() >= 3);
        CHECK(c.vectors.size() == c.scalars.alpha.size() - (c.scalars.periodic ? 3 : 0));
        for (std::size_t i = 0; i < c.vectors.size(); ++i) {
          const Evaluation::ControlVector& v = c.vectors[i];
          CHECK(v.alpha == doctest::Approx(1.0).epsilon(1e-12));
          CHECK(std::abs(v.beta) < 1e-12);
          CHECK(v.fromEnd == (c.scalars.periodic ? -1 : int(std::min(i, c.vectors.size() - 1 - i))));
          CHECK(v.s >= 0.0);
          CHECK(v.s <= 1.0);
        }
        if (!c.scalars.periodic) {
          CHECK(c.vectors.front().s == 0.0);
          CHECK(c.vectors.back().s == 1.0);
          for (std::size_t i = 1; i < c.vectors.size(); ++i) CHECK(c.vectors[i].s > c.vectors[i - 1].s);
        }
      }
      checkVectors(model, *e, sizeOf(*e));
    }
  }
  SUBCASE("the other patch types have no constrained ribbons") {
    const PatchModel model = samples::load("cagd86.lop");
    const auto e = Evaluator().evaluate(model, samples::settingsFor(PatchType::Midpoint));
    CHECK(e->constraints.empty());
    PatchModel edited = model;
    CHECK_THROWS_AS(moveControlVector(edited, *e, 0, 1, af::Vec3::Zero()), af::Error);
    CHECK_THROWS_AS(setConstantScalars(edited, *e, 1.2, 0.0), af::Error);
    CHECK_THROWS_AS(Evaluator().placeRibbons(edited, samples::settingsFor(PatchType::Midpoint)), af::Error);
    CHECK(edited.constraints.empty());
  }
  SUBCASE("a ribbon with more than two rows cannot be constrained") {
    const PatchModel model = samples::load("cagd86.gbp");
    const auto e = Evaluator().evaluate(model, samples::settingsFor(PatchType::CurvedDomainGBS));
    REQUIRE(e->constraints.size() == 5);
    for (const Evaluation::Constraint& c : e->constraints) {
      CHECK_FALSE(c.unavailable.empty());
      CHECK(c.vectors.empty());
      CHECK(c.scalars.empty());
    }
    PatchModel edited = model;
    CHECK_THROWS_AS(moveControlVector(edited, *e, 0, 1, af::Vec3::Zero()), af::Error);
    CHECK_THROWS_AS(setControlValues(edited, *e, 0, 0.5, 1.2, 0.0), af::Error);
    CHECK_THROWS_AS(elevateScalars(edited, *e, 0), af::Error);
    CHECK_THROWS_AS(refineScalars(edited, *e, 0), af::Error);
    CHECK_THROWS_AS(setConstantScalars(edited, *e, 1.2, 0.0), af::Error);
    CHECK(edited.constraints.empty());
    // The initial placement leaves such sides alone and says so.
    Evaluator evaluator;
    const auto placed = evaluator.placeRibbons(edited, samples::settingsFor(PatchType::CurvedDomainGBS));
    REQUIRE(placed.size() == 5);
    for (const Placement& p : placed) {
      CHECK_FALSE(p.placed);
      CHECK_FALSE(p.note.empty());
    }
    const auto after = evaluator.evaluate(edited, samples::settingsFor(PatchType::CurvedDomainGBS), Change::Interior);
    CHECK(samples::distance(after->surface.points, e->surface.points) == 0);
  }
}

TEST_CASE("constraints: moving a control vector") {
  const PatchModel original = samples::load("patch-1.mgbs");
  const Settings settings = samples::settingsFor(PatchType::CurvedDomainGBS);
  Evaluator evaluator;
  const auto before = evaluator.evaluate(original, settings);
  const double size = sizeOf(*before);
  const int side = 1;
  const Evaluation::Constraint& c = before->constraints[side];
  const std::size_t index = innerVector(c);
  const Evaluation::ControlVector vector = c.vectors[index];
  REQUIRE(vector.s == doctest::Approx(1.0 / 3));  // Greville abscissa of a cubic Bezier coefficient

  // The tangent plane of the direction blend there.
  const RibbonFrame frame = frameOf(original.loops[0][side], vector.s);
  const af::Vec3 normal = frame.difference.cross(frame.derivative).normalized();
  // Longer, sheared, and off the plane.
  const af::Vec3 target = vector.tip + 0.4 * (vector.tip - vector.base) + 0.05 * frame.derivative +
                          0.1 * size * normal;

  PatchModel model = original;
  CHECK(moveControlVector(model, *before, side, index, target) == Change::Interior);
  REQUIRE(model.constraints.size() == 4);
  CHECK(model.constraintStructure == before->constraintStructure);
  for (int i = 0; i < 4; ++i) CHECK(model.constraints[std::size_t(i)].empty() == (i != side));
  // Only the coefficient of the vector has moved.
  const Scalars& scalars = model.constraints[side];
  for (std::size_t i = 0; i < scalars.alpha.size(); ++i) {
    CHECK((scalars.alpha[i] == 1.0) == (i != index));
    CHECK((scalars.beta[i] == 0.0) == (i != index));
  }

  const auto after = evaluator.evaluate(model, settings, Change::Interior);
  CHECK(after->warning.empty());
  const Evaluation::Constraint& moved = after->constraints[side];
  CHECK(moved.given);
  CHECK(moved.constrained);
  CHECK(moved.built);
  CHECK(moved.exact);
  CHECK(moved.degree == 6);  // cubic ribbon, cubic scalars
  CHECK(moved.alphaRange[1] > 1.0);
  CHECK(moved.betaRange[1] > 0.0);
  // The vector ends at the target, projected to the tangent plane.
  const af::Vec3 off = moved.vectors[index].tip - target;
  CHECK((off - off.dot(normal) * normal).norm() < 1e-9 * size);
  CHECK(std::abs((moved.vectors[index].tip - vector.base).dot(normal)) < 1e-9 * size);
  CHECK(std::abs(off.dot(normal)) > 0.09 * size);
  checkVectors(model, *after, size);
  // The corners of the side and the other sides are as they were.
  for (int i = 0; i < 4; ++i) {
    const auto& was = before->constraints[std::size_t(i)].vectors;
    const auto& is = after->constraints[std::size_t(i)].vectors;
    REQUIRE(was.size() == is.size());
    for (std::size_t k = 0; k < was.size(); ++k)
      if (i != side || (was[k].fromEnd == 0)) CHECK((was[k].tip - is[k].tip).norm() < 1e-12 * size);
    if (i != side) CHECK_FALSE(after->constraints[std::size_t(i)].constrained);
  }

  // Same domain and mesh; the boundary of the patch stays, its interior moves.
  REQUIRE(after->domain == before->domain);
  REQUIRE(after->surface.triangles == before->surface.triangles);
  std::vector<char> onBoundary(after->surface.points.size(), 0);
  for (const auto& edge : samples::boundaryEdges(after->surface)) onBoundary[edge[0]] = onBoundary[edge[1]] = 1;
  double boundaryMove = 0, interiorMove = 0;
  for (std::size_t v = 0; v < onBoundary.size(); ++v) {
    double& most = onBoundary[v] ? boundaryMove : interiorMove;
    most = std::max(most, (after->surface.points[v] - before->surface.points[v]).norm());
  }
  CHECK(boundaryMove < 1e-9 * size);
  CHECK(interiorMove > 1e-3 * size);

  SUBCASE("an interior update gives what a full evaluation gives") {
    const auto full = Evaluator().evaluate(model, settings);
    CHECK(full->domain == after->domain);
    CHECK(samples::distance(full->surface.points, after->surface.points) < 1e-12 * size);
    CHECK(full->constraints[side].scalars == after->constraints[side].scalars);
  }
  SUBCASE("... which is what libcdgbs gives") {
    const Reference expected = reference(samples::path("patch-1.mgbs"), settings.resolution, {}, constraintsOf(model));
    CHECK(samples::distance(after->surface.points, expected.points) < 1e-9 * size);
  }
  SUBCASE("the ribbon surface of the side is the constrained ribbon") {
    // 4 vertices along: the second is at s = 1/3; the far row is the second control row.
    const auto strips = after->ribbonSurfaces(1.0, 4, 2);
    REQUIRE(strips.size() == 4);
    CHECK((strips[side].points[4 + 1] - moved.vectors[index].tip).norm() < 1e-9 * size);
    CHECK((strips[side].points[1] - vector.base).norm() < 1e-9 * size);
    // The others are the model's ribbons, as before.
    const auto plain = before->ribbonSurfaces(1.0, 4, 2);
    for (int i = 0; i < 4; ++i)
      CHECK((samples::distance(strips[std::size_t(i)].points, plain[std::size_t(i)].points) < 1e-12 * size) == (i != side));
    // With the vector back where it was, the constrained ribbon is the given one.
    PatchModel reset = model;
    moveControlVector(reset, *after, side, index, vector.tip);
    const auto again = evaluator.evaluate(reset, settings, Change::Interior);
    CHECK(again->constraints[side].given);
    CHECK(samples::distance(again->ribbonSurfaces(1.0, 4, 2)[side].points, plain[side].points) < 1e-9 * size);
    // The patch is not quite the original one, though: its ribbon is now
    // given with degree 6, and near the corners the weights of the control
    // points depend on the representation.  (Scalars that are 1 and 0
    // exactly give the original, see the next subcase.)
    CHECK(samples::distance(again->surface.points, before->surface.points) < 5e-2 * size);
  }
  SUBCASE("without constraints again, the patch is the original to the bit") {
    PatchModel reset = model;
    reset.constraints.clear();
    const auto again = evaluator.evaluate(reset, settings, Change::Interior);
    CHECK(samples::distance(again->surface.points, before->surface.points) == 0);
    CHECK_FALSE(again->constraints[side].constrained);
  }
  SUBCASE("the control points of a constrained side have no blend of their own") {
    CHECK_THROWS_AS(after->field({FieldId::ControlBlend, 0, side, 1, 1}), af::Error);
    CHECK_NOTHROW(after->field({FieldId::ControlBlend, 0, 0, 1, 1}));
    // The fields of the sides are those of the constrained ribbons.
    const auto blend = after->field({FieldId::SideBlend, 0, side, 0, 0});
    for (std::size_t v = 0; v < blend.size(); v += 37)
      CHECK(after->sideValues(v)[side].blend == doctest::Approx(blend[v]).epsilon(1e-12));
  }
  SUBCASE("moving the direction blend moves the vectors with it") {
    PatchModel bent = model;
    const Handle handle{Handle::Control, 0, side, 1, 2};
    REQUIRE(move(bent, handle, position(bent, handle) + af::Vec3(0.0, 0.0, 0.05 * size)) == Change::Interior);
    const auto follows = evaluator.evaluate(bent, settings, Change::Interior);
    checkVectors(bent, *follows, size);
    CHECK(samples::distance(follows->surface.points, after->surface.points) > 1e-4 * size);
    CHECK(follows->constraints[side].scalars == after->constraints[side].scalars);
    // ... and back.
    const auto back = evaluator.evaluate(model, settings, Change::Interior);
    CHECK(samples::distance(back->surface.points, after->surface.points) < 1e-12 * size);
  }
  SUBCASE("what cannot be done changes nothing") {
    PatchModel same = model;
    const auto& vectors = after->constraints[side].vectors;
    // A corner stays unless it is asked for.
    CHECK_THROWS_AS(moveControlVector(same, *after, side, 0, vectors[0].tip + af::Vec3(0.1, 0.0, 0.0)), af::Error);
    // To the other side of the boundary: alpha would be negative.
    CHECK_THROWS_AS(moveControlVector(same, *after, side, index, 2.0 * vector.base - vector.tip), af::Error);
    CHECK_THROWS_AS(moveControlVector(same, *after, side, index, vector.base), af::Error);
    const double nan = std::numeric_limits<double>::quiet_NaN();
    CHECK_THROWS_AS(moveControlVector(same, *after, side, index, af::Vec3(nan, 0.0, 0.0)), af::Error);
    CHECK_THROWS_AS(moveControlVector(same, *after, side, vectors.size(), target), af::Error);
    CHECK_THROWS_AS(moveControlVector(same, *after, 4, 1, target), af::Error);
    CHECK_THROWS_AS(moveControlVector(same, *after, -1, 1, target), af::Error);
    CHECK_THROWS_AS(setControlValues(same, *after, side, 0.5, 0.0, 0.0), af::Error);
    CHECK_THROWS_AS(setControlValues(same, *after, side, 0.5, -1.0, 0.0), af::Error);
    CHECK_THROWS_AS(setControlValues(same, *after, side, 1.5, 1.0, 0.0), af::Error);
    CHECK_THROWS_AS(setControlValues(same, *after, side, 0.5, nan, 0.0), af::Error);
    CHECK_THROWS_AS(setControlValues(same, *after, side, 0.0, 1.5, 0.0), af::Error);  // a pinned corner
    CHECK_THROWS_AS(setConstantScalars(same, *after, 0.0, 0.0), af::Error);
    CHECK_THROWS_AS(setConstantScalars(same, *after, 1.0, nan), af::Error);
    CHECK(same.constraints == model.constraints);
    CHECK(same.constraintStructure == model.constraintStructure);
  }
  SUBCASE("a corner vector moves when it is not pinned") {
    PatchModel corner = model;
    moveControlVector(corner, *after, side, 0, scaled(after->constraints[side].vectors[0], 1.5), false);
    CHECK(corner.constraints[side].alpha[0] == doctest::Approx(1.5));
    const auto e = evaluator.evaluate(corner, settings, Change::Interior);
    CHECK(e->constraints[side].vectors[0].alpha == doctest::Approx(1.5));
    checkVectors(corner, *e, size);
  }
  SUBCASE("several edits without an evaluation in between add up") {
    PatchModel twice = original;
    moveControlVector(twice, *before, side, 1, scaled(c.vectors[1], 1.2));
    moveControlVector(twice, *before, side, 2, scaled(c.vectors[2], 0.8));
    moveControlVector(twice, *before, 3, 1, before->constraints[3].vectors[1].tip);  // where it is
    const auto e = evaluator.evaluate(twice, settings, Change::Interior);
    CHECK(e->constraints[side].constrained);
    // The second edit is met; it moved another coefficient than the first,
    // whose value at its own parameter it changes with it.
    CHECK(e->constraints[side].vectors[2].alpha == doctest::Approx(0.8));
    CHECK(twice.constraints[side].alpha[1] == doctest::Approx(1.45));  // 1 + 0.2 / B_1(1/3)
    CHECK(twice.constraints[side].alpha[2] != 1.0);
    CHECK(twice.constraints[side].alpha[0] == 1.0);
    CHECK(twice.constraints[side].alpha[3] == 1.0);
    CHECK(e->constraints[3].given);
    CHECK(e->constraints[3].alphaRange[0] == doctest::Approx(1.0).epsilon(1e-12));
    CHECK(e->constraints[3].alphaRange[1] == doctest::Approx(1.0).epsilon(1e-12));
  }
}

TEST_CASE("constraints: edited patches evaluate as libcdgbs evaluates them, in both forms") {
  struct Case {
    const char* file;
    PatchType type;
    bool merge;
  };
  for (const Case& test : {Case{"patch-1.mgbs", PatchType::CurvedDomainGBS, true},
                           Case{"pd-pocket.mgbs", PatchType::CurvedDomainGBS, true},  // a side merged from three
                           Case{"pd-pocket.mgbs", PatchType::CurvedDomainGBS, false},
                           Case{"DoubleVB.gbs", PatchType::CurvedDomainGBS, true},
                           Case{"Pocket.cgb", PatchType::CurvedDomainGBS, true},
                           Case{"threeloops.mlp", PatchType::CurvedDomainGBS, true},
                           Case{"VShape_hole.mgbs", PatchType::CurvedDomainGBS, true},  // a closed side
                           Case{"VShape.ngbs", PatchType::CurvedDomainGBS, true},
                           Case{"patch-1.mgbs", PatchType::HybridGBS, true},
                           Case{"VShape_hole.mgbs", PatchType::HybridGBS, true},
                           Case{"Pocket.cgb", PatchType::TemplateGBS, true}}) {
    for (const auto form : {Settings::ConstraintForm::ExactG1, Settings::ConstraintForm::ApproxNG1}) {
      INFO(std::string(test.file));
      CAPTURE(int(test.type));
      CAPTURE(test.merge);
      CAPTURE(int(form));
      PatchModel model = test.merge ? samples::load(test.file) : samples::loadRaw(test.file);
      Settings settings = samples::settingsFor(test.type, 8);
      settings.constraintForm = form;
      settings.ng1Refinements = 3;  // enough for the tolerance, which is checked below
      settings.patchDepth = 4;
      Evaluator evaluator;
      auto e = evaluator.evaluate(model, settings);
      const double size = sizeOf(*e);
      const int sides = int(e->constraints.size());

      // On every side: more freedom on some, then a vector lengthened or
      // shortened, and other values at a parameter of its own.
      for (int side = 0; side < sides; ++side) {
        if (side % 3 == 1) elevateScalars(model, *e, side);
        if (side % 3 == 2) refineScalars(model, *e, side);
      }
      e = evaluator.evaluate(model, settings, Change::Interior);
      for (int side = 0; side < sides; ++side) {
        const Evaluation::Constraint& c = e->constraints[std::size_t(side)];
        const std::size_t index = innerVector(c);
        moveControlVector(model, *e, side, index, scaled(c.vectors[index], side % 2 == 0 ? 1.35 : 0.7));
        // No shear on a side merged at smooth corners (it has knots of full
        // multiplicity): beta has to vanish at its joints.
        const bool merged = c.scalars.alpha.size() > 9 && !c.scalars.periodic && test.merge &&
                            std::string(test.file) == "pd-pocket.mgbs";
        setControlValues(model, *e, side, 0.52, 1.1, merged ? 0.0 : 0.02);
      }
      e = evaluator.evaluate(model, settings, Change::Interior);
      CHECK(e->warning.empty());

      libcdgbs::TemplatePatchOptions options;
      options.kind = test.type == PatchType::HybridGBS ? libcdgbs::TemplatePatchOptions::Kind::Hybrid
                                                        : libcdgbs::TemplatePatchOptions::Kind::Template;
      options.depth = settings.patchDepth;
      SurfGBS::InputParams params;
      params.merge_smooth_corners = test.merge;
      params.constraint_form = form == Settings::ConstraintForm::ExactG1
                                   ? libcdgbs::ConstrainedRibbonOptions::Form::ExactG1
                                   : libcdgbs::ConstrainedRibbonOptions::Form::ApproxNG1;
      params.ng1_max_refinements = std::size_t(settings.ng1Refinements);
      const Reference expected = reference(samples::path(test.file), settings.resolution, params,
                                           constraintsOf(model), hasTemplateNet(test.type) ? &options : nullptr);
      CHECK(samples::distance(e->surface.points, expected.points) < 1e-9 * size);
      // ... also from scratch.
      CHECK(samples::distance(Evaluator().evaluate(model, settings)->surface.points, e->surface.points) < 1e-12 * size);

      std::size_t index = 0;
      for (std::size_t loop = 0; loop < expected.reports.size(); ++loop)
        for (std::size_t side = 0; side < expected.reports[loop].size(); ++side, ++index) {
          const Evaluation::Constraint& c = e->constraints[index];
          const libcdgbs::ConstrainedRibbonReport& report = expected.reports[loop][side];
          CHECK(same(expected.constraints[loop][side], c.scalars));
          CHECK(c.constrained);
          CHECK(c.built);
          CHECK(report.built);
          CHECK(c.exact == report.exact);
          CHECK(c.exact == (form == Settings::ConstraintForm::ExactG1));
          CHECK(c.maxAngle == report.max_angle);
          CHECK(c.meanAngle == report.mean_angle);
          CHECK(c.refinements == int(report.refinements));
          CHECK(c.withinTolerance == report.within_tolerance);
          CHECK(c.withinTolerance);
          if (form == Settings::ConstraintForm::ApproxNG1) {
            CHECK(c.maxAngle <= settings.ng1Tolerance);
            CHECK(c.refinements <= settings.ng1Refinements);
          } else {
            CHECK(c.maxAngle == 0.0);
          }
          // The control net of the constrained ribbon: the corner vectors
          // of an open side run along its end columns.
          REQUIRE(c.net[0].size() == std::size_t(c.columns));
          REQUIRE(c.net[1].size() == std::size_t(c.columns));
          if (!c.scalars.periodic && test.type == PatchType::CurvedDomainGBS &&
              form == Settings::ConstraintForm::ExactG1) {
            CHECK((c.net[0].front() - c.vectors.front().base).norm() < 1e-9 * size);
            CHECK((c.net[1].front() - c.vectors.front().tip).norm() < 1e-9 * size);
            CHECK((c.net[0].back() - c.vectors.back().base).norm() < 1e-9 * size);
            CHECK((c.net[1].back() - c.vectors.back().tip).norm() < 1e-9 * size);
          }
          // Each vector has the values of its scalars.
          const libcdgbs::RibbonScalars scalars = toLib(c.scalars);
          for (const Evaluation::ControlVector& v : c.vectors) {
            CHECK(v.alpha == doctest::Approx(scalars.alphaAt(v.s)).epsilon(1e-12));
            CHECK(v.beta == doctest::Approx(scalars.betaAt(v.s)).epsilon(1e-12));
          }
          CHECK(scalars.alphaAt(0.52) == doctest::Approx(1.1).epsilon(1e-9));
        }
      CHECK(index == e->constraints.size());
      if (test.type == PatchType::CurvedDomainGBS && e->constraintStructure == sideStructure(model))
        checkVectors(model, *e, size);
    }
  }
}

TEST_CASE("constraints: the approximate form keeps the degree of the ribbons") {
  PatchModel model = samples::load("VShape.ngbs");
  Settings settings = samples::settingsFor(PatchType::CurvedDomainGBS);
  Evaluator evaluator;
  auto e = evaluator.evaluate(model, settings);
  const double size = sizeOf(*e);
  const std::vector<af::Vec3> plain = e->surface.points;
  for (int side = 0; side < 6; ++side) {
    const auto& c = e->constraints[std::size_t(side)];
    const std::size_t index = innerVector(c);
    moveControlVector(model, *e, side, index, scaled(c.vectors[index], 1.6));
  }
  const auto exact = evaluator.evaluate(model, settings, Change::Interior);
  settings.constraintForm = Settings::ConstraintForm::ApproxNG1;
  // By default, as in the library, the knots of the given ribbons are kept.
  CHECK(settings.ng1Refinements == 0);
  CHECK(settings.ng1Refinements == int(libcdgbs::SurfGBS::InputParams().ng1_max_refinements));
  CHECK(settings.ng1Tolerance == libcdgbs::SurfGBS::InputParams().ng1_tolerance);
  const auto approximate = evaluator.evaluate(model, settings);
  for (int side = 0; side < 6; ++side) {
    const auto& x = exact->constraints[std::size_t(side)];
    const auto& a = approximate->constraints[std::size_t(side)];
    CHECK(x.degree == 6);
    CHECK(x.columns > a.columns);
    CHECK(a.degree == 3);
    CHECK(a.columns == model.loops[0][std::size_t(side)].columns());
    CHECK(a.refinements == 0);
    CHECK_FALSE(a.exact);
    CHECK(a.maxAngle > 0.0);
    CHECK(a.scalars == x.scalars);
  }
  // Two representations of nearly the same patch.
  const double apart = samples::distance(exact->surface.points, approximate->surface.points);
  CHECK(apart > 0.0);
  CHECK(apart < 1e-2 * size);
  CHECK(samples::distance(exact->surface.points, plain) > 1e-3 * size);

  SUBCASE("a tolerance that cannot be met is reported") {
    settings.ng1Tolerance = 1e-7;
    settings.ng1Refinements = 0;
    const auto coarse = evaluator.evaluate(model, settings);
    bool missed = false;
    for (const auto& c : coarse->constraints) {
      CHECK(c.refinements == 0);
      CHECK(c.built);
      missed = missed || !c.withinTolerance;
    }
    CHECK(missed);
    CHECK(coarse->warning.find("tangent plane") != std::string::npos);
  }
  SUBCASE("the settings are checked") {
    for (double tolerance : {0.0, -1.0, 91.0, std::numeric_limits<double>::quiet_NaN()}) {
      Settings bad = settings;
      bad.ng1Tolerance = tolerance;
      CHECK_THROWS_AS(evaluator.evaluate(model, bad), af::Error);
    }
    for (int refinements : {-1, 7}) {
      Settings bad = settings;
      bad.ng1Refinements = refinements;
      CHECK_THROWS_AS(evaluator.evaluate(model, bad), af::Error);
    }
    CHECK_NOTHROW(evaluator.evaluate(model, settings));
  }
}

TEST_CASE("constraints: the approximate form can keep the end derivatives of the second row") {
  for (const char* file : {"patch-1.mgbs", "VShape.ngbs", "DoubleVB.gbs"}) {
    INFO(std::string(file));
    PatchModel model = samples::load(file);
    Settings settings = samples::settingsFor(PatchType::CurvedDomainGBS, 8);
    settings.constraintForm = Settings::ConstraintForm::ApproxNG1;
    settings.ng1Refinements = 3;
    Evaluator evaluator;
    auto e = evaluator.evaluate(model, settings);
    const double size = sizeOf(*e);
    for (int side = 0; side < int(e->constraints.size()); ++side) {
      const auto& c = e->constraints[std::size_t(side)];
      const std::size_t index = innerVector(c);
      moveControlVector(model, *e, side, index, scaled(c.vectors[index], 1.4));
    }
    const auto without = evaluator.evaluate(model, settings, Change::Interior);
    for (const auto& c : without->constraints) CHECK_FALSE(c.endDerivativesKept);

    settings.ng1KeepEndDerivatives = true;
    const auto with = evaluator.evaluate(model, settings);
    SurfGBS::InputParams params;
    params.constraint_form = libcdgbs::ConstrainedRibbonOptions::Form::ApproxNG1;
    params.ng1_max_refinements = 3;
    params.ng1_keep_end_derivatives = true;
    const Reference expected = reference(samples::path(file), settings.resolution, params, constraintsOf(model));
    CHECK(samples::distance(with->surface.points, expected.points) < 1e-9 * size);
    std::size_t index = 0, kept = 0;
    for (const auto& loop : expected.reports)
      for (const libcdgbs::ConstrainedRibbonReport& report : loop) {
        const Evaluation::Constraint& c = with->constraints[index++];
        CHECK(c.endDerivativesKept == report.end_derivatives_kept);
        CHECK(c.maxAngle == report.max_angle);
        kept += c.endDerivativesKept;
      }
    CHECK(kept > 0);
    // Another approximation of the same ribbons: a slightly different patch.
    const double apart = samples::distance(with->surface.points, without->surface.points);
    CHECK(apart > 0.0);
    CHECK(apart < 2e-2 * size);
    // The exact form has nothing to keep.
    settings.constraintForm = Settings::ConstraintForm::ExactG1;
    for (const auto& c : evaluator.evaluate(model, settings)->constraints) CHECK_FALSE(c.endDerivativesKept);
  }
}

TEST_CASE("constraints: more freedom keeps the functions") {
  for (const char* file : {"patch-1.mgbs", "VShape_hole.mgbs"}) {
    INFO(std::string(file));
    PatchModel model = samples::load(file);
    const Settings settings = samples::settingsFor(PatchType::CurvedDomainGBS, 8);
    Evaluator evaluator;
    auto e = evaluator.evaluate(model, settings);
    const double size = sizeOf(*e);
    const int side = int(e->constraints.size()) - 1;  // of VShape_hole: the closed one
    {
      const auto& c = e->constraints[std::size_t(side)];
      const std::size_t index = innerVector(c);
      moveControlVector(model, *e, side, index, scaled(c.vectors[index], 1.4));
    }
    e = evaluator.evaluate(model, settings, Change::Interior);
    const std::vector<af::Vec3> shape = e->surface.points;
    const std::vector<af::Vec3> strip = e->ribbonSurfaces(1.0, 12, 3).back().points;
    const auto valuesOf = [&](const Evaluation& evaluation) {
      std::vector<double> values;
      const libcdgbs::RibbonScalars scalars = toLib(evaluation.constraints[std::size_t(side)].scalars);
      for (int i = 0; i <= 50; ++i) values.push_back(scalars.alphaAt(i / 50.0));
      return values;
    };
    const std::vector<double> alpha = valuesOf(*e);
    std::size_t vectors = e->constraints[std::size_t(side)].vectors.size();
    int degree = e->constraints[std::size_t(side)].scalars.degree;
    const bool periodic = e->constraints[std::size_t(side)].scalars.periodic;
    CHECK(periodic == (std::string(file) == "VShape_hole.mgbs"));

    for (const bool elevate : {true, false, true}) {
      CAPTURE(elevate);
      CHECK((elevate ? elevateScalars(model, *e, side) : refineScalars(model, *e, side)) == Change::Interior);
      e = evaluator.evaluate(model, settings, Change::Interior);
      CHECK(e->warning.empty());
      const auto& c = e->constraints[std::size_t(side)];
      CHECK(c.vectors.size() > vectors);
      CHECK(c.scalars.degree == degree + (elevate ? 1 : 0));
      CHECK(c.scalars.periodic == periodic);
      vectors = c.vectors.size();
      degree = c.scalars.degree;
      const std::vector<double> now = valuesOf(*e);
      for (std::size_t i = 0; i < alpha.size(); ++i) CHECK(now[i] == doctest::Approx(alpha[i]).epsilon(1e-9));
      // The ribbon is the same surface in another representation.  A closed
      // side is blended as it is; near the corners of an open one the
      // weights of the control points follow the representation, and the
      // patch with them, a little.
      CHECK(samples::distance(e->ribbonSurfaces(1.0, 12, 3).back().points, strip) < 1e-9 * size);
      CHECK(samples::distance(e->surface.points, shape) < (periodic ? 1e-9 : 2e-2) * size);
      // A closed side: the repeated coefficients stay equal.
      if (periodic) {
        const std::size_t period = c.scalars.alpha.size() - std::size_t(c.scalars.degree);
        CHECK(period == c.vectors.size());
        for (std::size_t i = period; i < c.scalars.alpha.size(); ++i) {
          CHECK(c.scalars.alpha[i] == c.scalars.alpha[i - period]);
          CHECK(c.scalars.beta[i] == c.scalars.beta[i - period]);
        }
      }
      // ... and the new vectors can be moved.
      const std::size_t index = innerVector(c);
      PatchModel moved = model;
      moveControlVector(moved, *e, side, index, scaled(c.vectors[index], 1.2));
      const auto after = Evaluator().evaluate(moved, settings);
      CHECK((after->constraints[std::size_t(side)].vectors[index].tip - scaled(c.vectors[index], 1.2)).norm() <
            1e-9 * size);
    }
  }
  SUBCASE("up to a limit") {
    PatchModel model = samples::load("patch-1.mgbs");
    const Settings settings = samples::settingsFor(PatchType::CurvedDomainGBS, 8);
    Evaluator evaluator;
    auto e = evaluator.evaluate(model, settings);
    for (int i = 0; i < 4; ++i) elevateScalars(model, *e, 0);  // edits add up without an evaluation
    CHECK(model.constraints[0].degree == 7);
    CHECK(model.constraints[0].alpha.size() == 8);
    CHECK_THROWS_AS(elevateScalars(model, *e, 0), af::Error);
    // 64 coefficients at most, whichever way.
    {
      PatchModel other = samples::load("patch-1.mgbs");
      for (int i = 0; i < 5; ++i) refineScalars(other, *e, 1);  // 3 + 32
      CHECK(other.constraints[1].alpha.size() == 35);
      const PatchModel full = other;
      CHECK_THROWS_AS(elevateScalars(other, *e, 1), af::Error);  // 4 + 2 * 32 = 68 would be too many
      CHECK_THROWS_AS(refineScalars(other, *e, 1), af::Error);   // 3 + 64
      CHECK(other.constraints == full.constraints);
    }
    for (int i = 0; i < 5; ++i) refineScalars(model, *e, 0);  // 2, 4, ... 32 spans: 7 + 32 coefficients
    CHECK(model.constraints[0].alpha.size() == 39);
    const PatchModel refined = model;
    CHECK_THROWS_AS(refineScalars(model, *e, 0), af::Error);  // 71 would be more than 64
    CHECK(model.constraints == refined.constraints);
    e = evaluator.evaluate(model, settings, Change::Interior);
    CHECK(e->constraints[0].vectors.size() == 39);
    CHECK(e->constraints[0].alphaRange[0] == doctest::Approx(1.0).epsilon(1e-9));
    CHECK(e->constraints[0].alphaRange[1] == doctest::Approx(1.0).epsilon(1e-9));
  }
}

TEST_CASE("constraints: constant scalars on every side") {
  SUBCASE("a scaling") {
    for (const char* file : {"patch-1.mgbs", "pd-pocket.mgbs", "VShape_hole.mgbs"}) {
      INFO(std::string(file));
      PatchModel model = samples::load(file);
      const Settings settings = samples::settingsFor(PatchType::CurvedDomainGBS, 8);
      Evaluator evaluator;
      auto e = evaluator.evaluate(model, settings);
      const double size = sizeOf(*e);
      const std::vector<af::Vec3> plain = e->surface.points;
      CHECK(setConstantScalars(model, *e, 1.3, 0.0) == Change::Interior);
      CHECK(model.constraints.size() == sideCount(model));  // one per side of the model
      CHECK(model.constraintStructure == sideStructure(model));
      e = evaluator.evaluate(model, settings, Change::Interior);
      CHECK(e->warning.empty());
      for (const auto& c : e->constraints) {
        CHECK(c.constrained);
        CHECK(c.built);
        CHECK(c.alphaRange[0] == doctest::Approx(1.3));
        CHECK(c.alphaRange[1] == doctest::Approx(1.3));
        CHECK(c.betaRange == std::array{0.0, 0.0});
        for (const auto& v : c.vectors) CHECK(v.alpha == doctest::Approx(1.3));
      }
      CHECK(samples::distance(e->surface.points, plain) > 1e-3 * size);
      const Reference expected = reference(samples::path(file), settings.resolution, {}, constraintsOf(model));
      CHECK(samples::distance(e->surface.points, expected.points) < 1e-9 * size);
      // Back to 1 and 0: the patch as given.
      setConstantScalars(model, *e, 1.0, 0.0);
      e = evaluator.evaluate(model, settings, Change::Interior);
      CHECK(samples::distance(e->surface.points, plain) == 0);
    }
  }
  SUBCASE("a shear, also on a side merged at smooth corners") {
    PatchModel model = samples::load("pd-pocket.mgbs");
    const Settings settings = samples::settingsFor(PatchType::CurvedDomainGBS, 8);
    Evaluator evaluator;
    auto e = evaluator.evaluate(model, settings);
    const double size = sizeOf(*e);
    const auto plain = e->ribbonSurfaces(1.0, 5, 2);
    setConstantScalars(model, *e, 1.0, 0.05);
    e = evaluator.evaluate(model, settings, Change::Interior);
    REQUIRE(e->constraints.size() == 6);
    CHECK(e->warning.empty());
    for (std::size_t side = 0; side < 6; ++side) {
      CHECK(e->constraints[side].constrained);
      CHECK(e->constraints[side].built);
      CHECK(e->constraints[side].betaRange[0] == doctest::Approx(0.05));
      CHECK(e->constraints[side].betaRange[1] == doctest::Approx(0.05));
    }
    // Every ribbon is sheared: its far row moved along the side, the boundary not.
    const auto strips = e->ribbonSurfaces(1.0, 5, 2);
    REQUIRE(strips.size() == 6);
    for (std::size_t ribbon = 0; ribbon < 6; ++ribbon)
      for (std::size_t i = 0; i < 5; ++i) {
        CHECK((strips[ribbon].points[i] - plain[ribbon].points[i]).norm() < 1e-9 * size);
        CHECK((strips[ribbon].points[5 + i] - plain[ribbon].points[5 + i]).norm() > 1e-4 * size);
      }
    const Reference expected = reference(samples::path("pd-pocket.mgbs"), settings.resolution, {}, constraintsOf(model));
    CHECK(samples::distance(e->surface.points, expected.points) < 1e-9 * size);
  }
}

TEST_CASE("the parameters of the domain are those of libcdgbs") {
  // The defaults are the library's.
  {
    const Settings s;
    const SurfGBS::InputParams p;
    CHECK(s.arcLengthSampling == p.arclength_sampling);
    CHECK(s.uniformHoleSampling == p.uniform_hole_sampling);
    // (But for the holes: fitted here, as projected there.)
    CHECK(s.holePlacement == Settings::HolePlacement::Fitted);
    CHECK(p.global_inner_loop_scale == 1.0);
    CHECK(s.holeFit.iterations == p.hole_fit.max_iterations);
    CHECK(s.holeFit.damping == p.hole_fit.damping);
    CHECK(s.holeFit.stepTolerance == p.hole_fit.step_tolerance);
    CHECK(s.holeFit.costTolerance == p.hole_fit.cost_tolerance);
    CHECK(s.holeFit.relative == p.hole_fit.relative);
    CHECK(s.holeFit.rotate == p.hole_fit.rotate);
    CHECK(std::size_t(s.holeFit.diameterStride) == p.hole_fit.diameter_stride);
    CHECK(s.meshMinAngle == p.mesh_min_angle);
    CHECK(s.meshAreaFactor == p.mesh_area_factor);
    CHECK(s.simpleDomainMinBulge == p.simple_domain_min_bulge);
  }
  // Each setting gives the patch the library makes with its parameter.
  struct Case {
    const char* name;
    void (*set)(Settings&);
    void (*library)(SurfGBS::InputParams&);
    bool holes;  // about the holes: nothing changes without one
  };
  const Case cases[] = {
      {"by parameter", [](Settings& s) { s.arcLengthSampling = false; },
       [](SurfGBS::InputParams& p) { p.arclength_sampling = false; }, false},
      {"holes by parameter", [](Settings& s) { s.uniformHoleSampling = true; },
       [](SurfGBS::InputParams& p) { p.uniform_hole_sampling = true; }, true},
      {"holes scaled",
       [](Settings& s) {
         s.holePlacement = Settings::HolePlacement::Scaled;
         s.holeScale = 0.6;
       },
       [](SurfGBS::InputParams& p) { p.global_inner_loop_scale = 0.6; }, true},
      {"holes projected", [](Settings& s) { s.holePlacement = Settings::HolePlacement::Projected; },
       [](SurfGBS::InputParams& p) { p.global_inner_loop_scale = direct::kProjectedHoles; }, true},
      {"holes fitted another way",
       [](Settings& s) {
         s.holePlacement = Settings::HolePlacement::Fitted;
         s.holeFit = {7, 0.05, 1e-6, 1e-7, false, true, 2};
       },
       [](SurfGBS::InputParams& p) {
         p.global_inner_loop_scale = 0.0;
         p.hole_fit.max_iterations = 7;
         p.hole_fit.damping = 0.05;
         p.hole_fit.step_tolerance = 1e-6;
         p.hole_fit.cost_tolerance = 1e-7;
         p.hole_fit.relative = false;
         p.hole_fit.rotate = true;
         p.hole_fit.diameter_stride = 2;
       },
       true},
      {"mesh angle 30", [](Settings& s) { s.meshMinAngle = 30.0; },
       [](SurfGBS::InputParams& p) { p.mesh_min_angle = 30.0; }, false},
      {"no mesh angle", [](Settings& s) { s.meshMinAngle = 0.0; },
       [](SurfGBS::InputParams& p) { p.mesh_min_angle = 0.0; }, false},
      {"mesh area 2.5", [](Settings& s) { s.meshAreaFactor = 2.5; },
       [](SurfGBS::InputParams& p) { p.mesh_area_factor = 2.5; }, false},
      {"mesh area 0.4", [](Settings& s) { s.meshAreaFactor = 0.4; },
       [](SurfGBS::InputParams& p) { p.mesh_area_factor = 0.4; }, false},
  };
  for (const char* file : {"VShape_hole.mgbs", "threeloops.mlp", "pd-pocket.mgbs"}) {
    INFO(std::string(file));
    const PatchModel model = samples::load(file);
    const bool holes = model.loops.size() > 1;
    const Settings settings = samples::settingsFor(PatchType::CurvedDomainGBS, 8);
    const auto base = Evaluator().evaluate(model, settings);
    const double size = sizeOf(*base);
    const auto same = [&](const Evaluation& a, const Evaluation& b) {
      return a.surface.points.size() == b.surface.points.size() &&
             samples::distance(a.surface.points, b.surface.points) < 1e-9 * size;
    };
    CHECK(samples::distance(base->surface.points, reference(samples::path(file), settings.resolution, {}, {}).points) <
          1e-9 * size);
    for (const Case& c : cases) {
      INFO(std::string(c.name));
      Settings changed = settings;
      c.set(changed);
      CHECK(changed != settings);
      const auto e = Evaluator().evaluate(model, changed);
      SurfGBS::InputParams params;
      c.library(params);
      const Reference expected = reference(samples::path(file), settings.resolution, params, {});
      REQUIRE(e->surface.points.size() == expected.points.size());
      CHECK(samples::distance(e->surface.points, expected.points) < 1e-9 * size);
      // ... and that is another patch, unless the setting is about holes and there is none.
      CHECK(same(*e, *base) == (c.holes && !holes));
      // The same evaluator, given the changed setting, makes the domain anew.
      Evaluator again;
      again.evaluate(model, settings);
      CHECK(same(*again.evaluate(model, changed), *e));
    }
    // Values beyond their ranges count as the nearest end of them.
    const auto with = [&](void (*set)(Settings&)) {
      Settings changed = settings;
      set(changed);
      return Evaluator().evaluate(model, changed);
    };
    CHECK(same(*with([](Settings& s) {
                 s.holePlacement = Settings::HolePlacement::Scaled;
                 s.holeScale = 7.0;
               }),
               *with([](Settings& s) { s.holePlacement = Settings::HolePlacement::Projected; })));
    CHECK(same(*with([](Settings& s) { s.meshMinAngle = 80.0; }), *with([](Settings& s) { s.meshMinAngle = 33.0; })));
    CHECK(same(*with([](Settings& s) { s.meshMinAngle = -3.0; }), *with([](Settings& s) { s.meshMinAngle = 0.0; })));
    CHECK(same(*with([](Settings& s) { s.meshAreaFactor = 1e6; }), *with([](Settings& s) { s.meshAreaFactor = 20.0; })));
    CHECK(same(*with([](Settings& s) {
                 s.holePlacement = Settings::HolePlacement::Fitted;
                 s.holeFit.iterations = -4;
                 s.holeFit.diameterStride = -1;
               }),
               *with([](Settings& s) {
                 s.holePlacement = Settings::HolePlacement::Fitted;
                 s.holeFit.iterations = 0;
                 s.holeFit.diameterStride = 0;
               })));
    // A number that is none is an error.
    const double nan = std::numeric_limits<double>::quiet_NaN();
    for (double Settings::* field : {&Settings::meshMinAngle, &Settings::meshAreaFactor, &Settings::holeScale,
                                     &Settings::simpleDomainMinBulge, &Settings::simpleDomainMinReverseBulge, &Settings::implicitSeamBand,
                                     &Settings::implicitReversedReach}) {
      Settings bad = settings;
      bad.*field = nan;
      CHECK_THROWS_AS(Evaluator().evaluate(model, bad), af::Error);
    }
    for (double Settings::HoleFit::* field :
         {&Settings::HoleFit::damping, &Settings::HoleFit::stepTolerance, &Settings::HoleFit::costTolerance}) {
      Settings bad = settings;
      bad.holeFit.*field = nan;
      CHECK_THROWS_AS(Evaluator().evaluate(model, bad), af::Error);
    }
  }
  // HWidths::KnotSpans, libcdgbs's restrict_params: the h-widths from the
  // knots.  Towards a neighbour, its knot span at the shared corner: the
  // ribbon at the corner of a merged side, the first or last span of
  // another B-spline side, all of a Bezier side.
  CHECK(Settings().hWidths == HWidths::Automatic);
  CHECK_FALSE(SurfGBS::InputParams().restrict_params);
  for (const char* file : {"pd-pocket.mgbs", "patch-1.mgbs", "threeloops.mlp", "DoubleVB.gbs", "VShape_hole.mgbs"}) {
    INFO(std::string(file));
    const PatchModel model = samples::load(file);
    // What the widths are to be, from the knots of the model's sides.
    const auto spans = [](const Side& side) {
      std::array<double, 2> ends{1.0, 1.0};
      const std::size_t d = std::size_t(side.degree), n = side.knots.size();
      const double a = side.knots[d], b = side.knots[n - 1 - d];
      for (std::size_t i = d + 1; i < n - d; ++i)
        if (side.knots[i] > a + 1e-9 * (b - a)) {
          ends[0] = (side.knots[i] - a) / (b - a);
          break;
        }
      for (std::size_t i = n - 1 - d; i-- > d;)
        if (side.knots[i] < b - 1e-9 * (b - a)) {
          ends[1] = (b - side.knots[i]) / (b - a);
          break;
        }
      return ends;
    };
    std::vector<std::array<double, 2>> expected;
    bool anyBelowOne = false;
    for (const auto& loop : model.loops)
      for (std::size_t i = 0; i < loop.size(); ++i) {
        std::array<double, 2> widths{1.0, 1.0};
        if (!loop[i].closed) {
          widths[0] = spans(loop[(i + loop.size() - 1) % loop.size()])[1];
          widths[1] = spans(loop[(i + 1) % loop.size()])[0];
        }
        anyBelowOne = anyBelowOne || widths[0] < 1.0 || widths[1] < 1.0;
        expected.push_back(widths);
      }
    Settings settings = samples::settingsFor(PatchType::CurvedDomainGBS, 8);
    const auto automatic = Evaluator().evaluate(model, settings);
    const double size = sizeOf(*automatic);
    settings.hWidths = HWidths::KnotSpans;
    const auto restricted = Evaluator().evaluate(model, settings);
    REQUIRE(restricted->hWidths.size() == expected.size());
    for (std::size_t i = 0; i < expected.size(); ++i) {
      CAPTURE(i);
      CHECK(restricted->hWidths[i][0] == doctest::Approx(expected[i][0]).epsilon(1e-12));
      CHECK(restricted->hWidths[i][1] == doctest::Approx(expected[i][1]).epsilon(1e-12));
    }
    // pd-pocket.mgbs has a side merged of three ribbons, DoubleVB.gbs sides of several spans.
    if (std::string(file) == "pd-pocket.mgbs" || std::string(file) == "DoubleVB.gbs") CHECK(anyBelowOne);
    if (std::string(file) == "patch-1.mgbs") CHECK_FALSE(anyBelowOne);
    // The patch is the one the library makes with its parameter ...
    SurfGBS::InputParams params;
    params.restrict_params = true;
    CHECK(samples::distance(restricted->surface.points,
                            reference(samples::path(file), settings.resolution, params, {}).points) < 1e-9 * size);
    // ... and another one than with the automatic widths, unless those are the same.
    const bool sameWidths = automatic->hWidths == restricted->hWidths;
    const double change = samples::distance(restricted->surface.points, automatic->surface.points);
    CAPTURE(change / size);
    if (sameWidths) CHECK(change == 0.0);
    else CHECK(change > 1e-9 * size);
    // Whatever the other h-width settings hold: they are not used.
    {
      Settings other = settings;
      other.hWidthAngle = 80.0, other.hWidthRatio = 0.5;
      other.hWidthValues.assign(expected.size(), {0.37, 0.61});
      const auto e = Evaluator().evaluate(model, other);
      CHECK(e->hWidths == restricted->hWidths);
      CHECK(samples::distance(e->surface.points, restricted->surface.points) == 0.0);
    }
    // Manual widths that are those values give the same patch: what a
    // change to Manual starts from.
    {
      Settings manual = settings;
      manual.hWidths = HWidths::Manual;
      manual.hWidthValues = restricted->hWidths;
      const auto e = Evaluator().evaluate(model, manual);
      for (std::size_t i = 0; i < expected.size(); ++i) {
        CHECK(e->hWidths[i][0] == doctest::Approx(restricted->hWidths[i][0]).epsilon(1e-12));
        CHECK(e->hWidths[i][1] == doctest::Approx(restricted->hWidths[i][1]).epsilon(1e-12));
      }
      CHECK(samples::distance(e->surface.points, restricted->surface.points) < 1e-9 * size);
    }
    // The implicit parameters read the same widths.
    Settings implicit = samples::settingsFor(PatchType::CurvedDomainGBS, 8);
    implicit.localParameters = Settings::LocalParameters::Implicit;
    const auto plain = Evaluator().evaluate(model, implicit);
    if (plain->implicitParameters && plain->implicitParameters->applied) {
      implicit.hWidths = HWidths::KnotSpans;
      const auto e = Evaluator().evaluate(model, implicit);
      REQUIRE(e->hWidths.size() == expected.size());
      for (std::size_t i = 0; i < model.loops[0].size(); ++i) {
        CHECK(e->hWidths[i][0] == doctest::Approx(expected[i][0]).epsilon(1e-12));
        CHECK(e->hWidths[i][1] == doctest::Approx(expected[i][1]).epsilon(1e-12));
      }
      const bool sameImplicit = plain->hWidths == e->hWidths;
      const double changed = samples::distance(e->surface.points, plain->surface.points);
      if (sameImplicit) CHECK(changed == 0.0);
      else CHECK(changed > 1e-9 * size);
    }
  }
  // The simplified domain: how far a side must curve in to be a parabola.
  for (const char* file : {"VShape_hole.mgbs", "DoubleVB.gbs"}) {
    INFO(std::string(file));
    const PatchModel model = samples::load(file);
    Settings settings = samples::settingsFor(PatchType::CurvedDomainGBS, 8);
    settings.simpleDomain = true;
    // (Of the parabolas that curve in; those that curve out, the reversed ones, have a
    // threshold of their own.)
    const auto parabolas = [&](double bulge, double reverse = 0.01, bool reversed = false) {
      Settings changed = settings;
      changed.simpleDomainMinBulge = bulge;
      changed.simpleDomainMinReverseBulge = reverse;
      const auto e = Evaluator().evaluate(model, changed);
      REQUIRE(e->simpleDomain.has_value());
      REQUIRE(e->simpleDomain->applied);
      int count = 0;
      for (const auto& side : e->simpleDomain->sides) {
        CHECK((!side.reversed || side.parabola));
        count += side.parabola && side.reversed == reversed ? 1 : 0;
      }
      return count;
    };
    const int byDefault = parabolas(0.1);
    CHECK(byDefault >= 1);
    CHECK(parabolas(0.5) <= byDefault);
    CHECK(parabolas(2.0) == 0);  // nothing curves in that much
    CHECK(parabolas(0.0) >= byDefault);
    CHECK(parabolas(9.0) == parabolas(2.0));  // (clamped)
    CHECK(parabolas(-1.0) == parabolas(0.0));
    // The sides that curve out: reversed parabolas, unless they are very nearly straight.
    CHECK(Settings().simpleDomainMinReverseBulge == 0.01);
    CHECK(Settings().simpleDomainMinReverseBulge == SurfGBS::InputParams().simple_domain_min_reverse_bulge);
    const int reversedByDefault = parabolas(0.1, 0.01, true);
    CHECK(reversedByDefault >= 1);
    CHECK(parabolas(0.1, 2.0, true) == 0);
    CHECK(parabolas(0.1, 0.0, true) >= reversedByDefault);
    CHECK(parabolas(0.1, 9.0, true) == 0);  // (clamped)
    CHECK(parabolas(0.1, 2.0) == byDefault);  // (those that curve in do not depend on it)
  }
}

TEST_CASE("polygonal domains are those of libcdgbs") {
  CHECK(Settings().domainShape == Settings::DomainShape::Curved);
  CHECK(SurfGBS::InputParams().domain_type == SurfGBS::CURVED);
  struct Shape {
    const char* name;
    Settings::DomainShape shape;
    SurfGBS::DomainType type;
  };
  const Shape shapes[] = {{"polygonal", Settings::DomainShape::Polygonal, SurfGBS::POLYGONAL},
                          {"regular", Settings::DomainShape::Regular, SurfGBS::REGULAR}};
  for (const char* file : {"pd-pocket.mgbs", "VShape_hole.mgbs"}) {
    INFO(std::string(file));
    const PatchModel model = samples::load(file);
    const bool holes = model.loops.size() > 1;
    const Settings settings = samples::settingsFor(PatchType::CurvedDomainGBS, 8);
    const auto base = Evaluator().evaluate(model, settings);
    const double size = sizeOf(*base);
    CHECK(base->domainShape == Settings::DomainShape::Curved);
    CHECK(base->domainShapeProblem.empty());
    CHECK(base->domainPolygon.empty());
    const auto same = [&](const Evaluation& a, const Evaluation& b) {
      return a.surface.points.size() == b.surface.points.size() &&
             samples::distance(a.surface.points, b.surface.points) < 1e-9 * size;
    };
    for (const Shape& shape : shapes) {
      INFO(std::string(shape.name));
      Settings changed = settings;
      changed.domainShape = shape.shape;
      CHECK(changed != settings);
      const auto e = Evaluator().evaluate(model, changed);
      // The patch is the one the library makes with its parameter.
      SurfGBS::InputParams params;
      params.domain_type = shape.type;
      const Reference expected = reference(samples::path(file), settings.resolution, params, {});
      REQUIRE(e->surface.points.size() == expected.points.size());
      CHECK(samples::distance(e->surface.points, expected.points) < 1e-9 * size);
      if (holes) {
        // No polygon for a patch with holes: the curved domain, and why.
        CHECK(e->domainShape == Settings::DomainShape::Curved);
        CHECK(e->domainShapeProblem.find("holes") != std::string::npos);
        CHECK(e->warning.find("not a polygon") != std::string::npos);
        CHECK(e->domainPolygon.empty());
        CHECK(same(*e, *base));
        continue;
      }
      CHECK(e->domainShape == shape.shape);
      CHECK(e->domainShapeProblem.empty());
      CHECK(e->warning.find("not a polygon") == std::string::npos);
      CHECK(!same(*e, *base));
      // The outline is the polygon: every side straight, from corner to corner.
      // (To the single precision of the domain mesh, whose vertices the outline has.)
      const std::size_t n = model.loops[0].size();
      REQUIRE(e->domainPolygon.size() == n);
      REQUIRE(e->outline.size() == n);
      for (std::size_t side = 0; side < n; ++side) {
        const af::Vec2 a = e->domainPolygon[side], b = e->domainPolygon[(side + 1) % n];
        REQUIRE(e->outline[side].size() >= 2);
        CHECK((e->outline[side].front() - a).norm() < 1e-6 * size);
        CHECK((e->outline[side].back() - b).norm() < 1e-6 * size);
        double off = 0, last = 0;
        bool ordered = true;
        for (const af::Vec2& p : e->outline[side]) {
          const af::Vec2 d = b - a, r = p - a;
          off = std::max(off, std::abs(d.x() * r.y() - d.y() * r.x()) / d.norm());
          const double along = r.dot(d) / d.squaredNorm();
          ordered = ordered && along >= last - 1e-6;
          last = along;
        }
        CHECK(off < 1e-6 * size);
        CHECK(ordered);
        if (shape.shape == Settings::DomainShape::Regular)
          CHECK((b - a).norm() == doctest::Approx((e->domainPolygon[1] - e->domainPolygon[0]).norm()).epsilon(1e-9));
      }
      // The same evaluator, given the changed setting, makes the domain anew -- and back.
      Evaluator again;
      again.evaluate(model, settings);
      CHECK(same(*again.evaluate(model, changed), *e));
      CHECK(same(*again.evaluate(model, settings), *base));
      // The simplified domain of a polygon is the polygon; the implicit parameters work over it.
      Settings implicit = changed;
      implicit.localParameters = Settings::LocalParameters::Implicit;
      const auto i = Evaluator().evaluate(model, implicit);
      CHECK(i->domainShape == shape.shape);
      REQUIRE(i->simpleDomain.has_value());
      CHECK(i->simpleDomain->applied);
      REQUIRE(i->simpleDomain->sides.size() == n);
      for (std::size_t side = 0; side < n; ++side) {
        CHECK(!i->simpleDomain->sides[side].parabola);
        CHECK((i->simpleDomain->sides[side].points[0] - i->domainPolygon[side]).norm() < 1e-9 * size);
      }
      REQUIRE(i->implicitParameters.has_value());
      CHECK(i->implicitParameters->applied);
      for (const af::Vec3& p : i->surface.points) REQUIRE(p.allFinite());
      // The template patches are built over it like over any domain.
      for (const PatchType type : {PatchType::TemplateGBS, PatchType::HybridGBS}) {
        Settings templated = samples::settingsFor(type, 8);
        templated.domainShape = shape.shape;
        const auto t = Evaluator().evaluate(model, templated);
        CHECK(t->domainShape == shape.shape);
        for (const af::Vec3& p : t->surface.points) REQUIRE(p.allFinite());
      }
    }
  }
}

TEST_CASE("the fit of the parabolas and the parameter along a side are those of libcdgbs") {
  using S = Settings::ImplicitS;
  using Fit = Settings::ParabolaFit;
  using LibS = libcdgbs::SimpleDomain::SideParameter;
  using LibFit = libcdgbs::SimpleDomain::Options::Fit;
  // The defaults are the library's.
  {
    const Settings s;
    const SurfGBS::InputParams p;
    CHECK(s.implicitS == S::Blended);
    CHECK(p.implicit_side_parameter == LibS::Blended);
    CHECK(s.implicitArcLength == p.implicit_arc_length);
    CHECK(s.implicitBlendPower == p.implicit_blend_power);
    CHECK(s.implicitShepardPower == p.implicit_shepard_power);
    CHECK(s.implicitShepardPower == 2.0);
    CHECK(s.implicitDeviationThreshold == p.implicit_deviation_threshold);
    CHECK(s.implicitDeviationThreshold == 0.2);
    CHECK(s.simpleDomainFit == Fit::Parameter);
    CHECK(p.simple_domain_fit == LibFit::Parameter);
    CHECK(s.simpleDomainArcSamples == p.simple_domain_arc_samples);
  }
  struct Case {
    const char* name;
    void (*set)(Settings&);
    void (*library)(SurfGBS::InputParams&);
  };
  const Case cases[] = {
      {"confocal", [](Settings& s) { s.implicitS = S::Confocal; },
       [](SurfGBS::InputParams& p) { p.implicit_side_parameter = LibS::Confocal; }},
      {"confocal (Bezier), on every side",
       [](Settings& s) {
         s.implicitS = S::ConfocalBezier;
         s.implicitDeviationThreshold = 0.0;
       },
       [](SurfGBS::InputParams& p) {
         p.implicit_side_parameter = LibS::ConfocalBezier;
         p.implicit_deviation_threshold = 0.0;
       }},
      {"confocal (Bezier), above a deviation of 0.05",
       [](Settings& s) {
         s.implicitS = S::ConfocalBezier;
         s.implicitDeviationThreshold = 0.05;
       },
       [](SurfGBS::InputParams& p) {
         p.implicit_side_parameter = LibS::ConfocalBezier;
         p.implicit_deviation_threshold = 0.05;
       }},
      {"confocal (Shepard), on every side",
       [](Settings& s) {
         s.implicitS = S::ConfocalShepard;
         s.implicitDeviationThreshold = 0.0;
       },
       [](SurfGBS::InputParams& p) {
         p.implicit_side_parameter = LibS::ConfocalShepard;
         p.implicit_deviation_threshold = 0.0;
       }},
      {"confocal (Shepard) by arc length, exponent 1, above a deviation of 0.05",
       [](Settings& s) {
         s.implicitS = S::ConfocalShepard;
         s.implicitArcLength = true;
         s.implicitShepardPower = 1.0;
         s.implicitDeviationThreshold = 0.05;
       },
       [](SurfGBS::InputParams& p) {
         p.implicit_side_parameter = LibS::ConfocalShepard;
         p.implicit_arc_length = true;
         p.implicit_shepard_power = 1.0;
         p.implicit_deviation_threshold = 0.05;
       }},
      {"confocal by arc length",
       [](Settings& s) {
         s.implicitS = S::Confocal;
         s.implicitArcLength = true;
       },
       [](SurfGBS::InputParams& p) {
         p.implicit_side_parameter = LibS::Confocal;
         p.implicit_arc_length = true;
       }},
      {"foot by arc length, blend power 2",
       [](Settings& s) {
         s.implicitS = S::Foot;
         s.implicitArcLength = true;
         s.implicitBlendPower = 2.0;
       },
       [](SurfGBS::InputParams& p) {
         p.implicit_side_parameter = LibS::Foot;
         p.implicit_arc_length = true;
         p.implicit_blend_power = 2.0;
       }},
      {"fitted by distance", [](Settings& s) { s.simpleDomainFit = Fit::Distance; },
       [](SurfGBS::InputParams& p) { p.simple_domain_fit = LibFit::Distance; }},
      {"samples by arc length", [](Settings& s) { s.simpleDomainArcSamples = true; },
       [](SurfGBS::InputParams& p) { p.simple_domain_arc_samples = true; }},
      {"all of it",
       [](Settings& s) {
         s.implicitS = S::Confocal;
         s.implicitArcLength = true;
         s.implicitBlendPower = 0.5;
         s.simpleDomainFit = Fit::Distance;
         s.simpleDomainArcSamples = true;
       },
       [](SurfGBS::InputParams& p) {
         p.implicit_side_parameter = LibS::Confocal;
         p.implicit_arc_length = true;
         p.implicit_blend_power = 0.5;
         p.simple_domain_fit = LibFit::Distance;
         p.simple_domain_arc_samples = true;
       }},
  };
  // (Both have parabolic sides; the algebraic distance is defined everywhere.)
  for (const char* file : {"DoubleVB.gbs", "Pocket.cgb"}) {
    INFO(std::string(file));
    const PatchModel model = samples::load(file);
    Settings settings = samples::settingsFor(PatchType::CurvedDomainGBS, 8);
    settings.localParameters = Settings::LocalParameters::Implicit;
    settings.implicitDistance = Settings::ImplicitDistance::Algebraic;
    const auto base = Evaluator().evaluate(model, settings);
    REQUIRE(base->implicitParameters.has_value());
    REQUIRE(base->implicitParameters->applied);
    const double size = sizeOf(*base);
    SurfGBS::InputParams implicit;
    implicit.implicit_parameters = true;
    implicit.implicit_distance = libcdgbs::SimpleDomain::Distance::Algebraic;
    CHECK(samples::distance(base->surface.points, reference(samples::path(file), settings.resolution, implicit, {}).points) <
          1e-9 * size);
    for (const Case& c : cases) {
      INFO(std::string(c.name));
      Settings changed = settings;
      c.set(changed);
      CHECK(changed != settings);
      const auto e = Evaluator().evaluate(model, changed);
      REQUIRE(e->implicitParameters.has_value());
      CHECK(e->implicitParameters->applied);
      SurfGBS::InputParams params = implicit;
      c.library(params);
      const Reference expected = reference(samples::path(file), settings.resolution, params, {});
      REQUIRE(e->surface.points.size() == expected.points.size());
      CHECK(samples::distance(e->surface.points, expected.points) < 1e-9 * size);
      // ... which is another patch.
      CHECK((e->surface.points.size() != base->surface.points.size() ||
             samples::distance(e->surface.points, base->surface.points) > 1e-9 * size));
      // The patch is on its boundary curves all the same.
      CHECK(e->warning.find("boundary") == std::string::npos);
    }
    // The arc length and the blend power are for a parameter along the side: not for the blended s.
    {
      Settings changed = settings;
      changed.implicitArcLength = true;
      changed.implicitBlendPower = 3.0;
      CHECK(samples::distance(Evaluator().evaluate(model, changed)->surface.points, base->surface.points) == 0.0);
    }
    // Confocal (Bezier): the deviations of the sides are told; with the limit 1 no side is
    // above it and the patch is the one of the blended s; a limit beyond [0, 1] is the nearest
    // end of it, and one that is no number an error.
    {
      CHECK(base->implicitParameters->sideDeviations.empty());
      Settings bezier = settings;
      bezier.implicitS = S::ConfocalBezier;
      const auto byDefault = Evaluator().evaluate(model, bezier);
      REQUIRE(byDefault->implicitParameters.has_value());
      const std::vector<double>& deviations = byDefault->implicitParameters->sideDeviations;
      CHECK(deviations.size() == std::size_t(byDefault->sides(0)));
      double largest = 0.0;
      for (const double delta : deviations) {
        CHECK(delta >= 0.0);
        CHECK(delta < 1.0);
        largest = std::max(largest, delta);
      }
      CHECK(largest > 0.0);
      // (Whether a side is above the limit of the note decides whether the patch is another.)
      const bool above = largest > bezier.implicitDeviationThreshold;
      CHECK((samples::distance(byDefault->surface.points, base->surface.points) > 1e-9 * size) == above);
      bezier.implicitDeviationThreshold = 1.0;
      const auto none = Evaluator().evaluate(model, bezier);
      CHECK(samples::distance(none->surface.points, base->surface.points) == 0.0);
      CHECK(none->implicitParameters->sideDeviations == deviations);
      Settings a = bezier, b = bezier;
      a.implicitDeviationThreshold = -3.0;
      b.implicitDeviationThreshold = 0.0;
      CHECK(samples::distance(Evaluator().evaluate(model, a)->surface.points, Evaluator().evaluate(model, b)->surface.points) == 0.0);
      a.implicitDeviationThreshold = 7.0;
      CHECK(samples::distance(Evaluator().evaluate(model, a)->surface.points, base->surface.points) == 0.0);
      a.implicitDeviationThreshold = std::numeric_limits<double>::quiet_NaN();
      CHECK_THROWS_AS(Evaluator().evaluate(model, a), af::Error);
      // The arc length, the blend power and the softness are not for it.
      Settings other = b;
      other.implicitArcLength = true;
      other.implicitBlendPower = 3.0;
      other.implicitFootSoftness = 1.5;
      CHECK(samples::distance(Evaluator().evaluate(model, other)->surface.points, Evaluator().evaluate(model, b)->surface.points) == 0.0);
    }
    // Confocal (Shepard): another patch than the blended s and the confocal one give, with the
    // same boundary as the confocal one; its exponent changes it, beyond its range is the nearest
    // end of it, and one that is no number is an error; the blend power is not for it.
    {
      Settings shepard = settings, confocal = settings;
      shepard.implicitS = S::ConfocalShepard;
      confocal.implicitS = S::Confocal;
      // The sides are chosen as for Confocal (Bezier): the deviations are told; with the limit 1
      // no side is above it and the patch is the one of the blended s.
      {
        Settings bezier = settings;
        bezier.implicitS = S::ConfocalBezier;
        const auto chosen = Evaluator().evaluate(model, shepard);
        REQUIRE(chosen->implicitParameters.has_value());
        CHECK(chosen->implicitParameters->sideDeviations == Evaluator().evaluate(model, bezier)->implicitParameters->sideDeviations);
        double largest = 0.0;
        for (const double delta : chosen->implicitParameters->sideDeviations) largest = std::max(largest, delta);
        const bool above = largest > shepard.implicitDeviationThreshold;
        CHECK((samples::distance(chosen->surface.points, base->surface.points) > 1e-9 * size) == above);
        Settings none = shepard;
        none.implicitDeviationThreshold = 1.0;
        CHECK(samples::distance(Evaluator().evaluate(model, none)->surface.points, base->surface.points) == 0.0);
      }
      // On every side (the limit 0):
      shepard.implicitDeviationThreshold = 0.0;
      const auto byDefault = Evaluator().evaluate(model, shepard);
      const auto other = Evaluator().evaluate(model, confocal);
      REQUIRE(byDefault->implicitParameters.has_value());
      CHECK(byDefault->implicitParameters->applied);
      CHECK(samples::distance(byDefault->surface.points, base->surface.points) > 1e-6 * size);
      CHECK(samples::distance(byDefault->surface.points, other->surface.points) > 1e-6 * size);
      REQUIRE(byDefault->domain == other->domain);
      double moved = 0;
      std::size_t on_boundary = 0;
      for (std::size_t v = 0; v < byDefault->domain.size(); ++v) {
        bool on = false;
        for (const auto& side : byDefault->outline)
          for (const af::Vec2& q : side) on = on || q == byDefault->domain[v];
        if (!on) continue;
        ++on_boundary;
        moved = std::max(moved, double((byDefault->surface.points[v] - other->surface.points[v]).norm()));
      }
      CHECK(on_boundary > 20);
      CHECK(moved < 1e-9 * size);
      Settings a = shepard, b = shepard;
      a.implicitShepardPower = 1.0;
      CHECK(samples::distance(Evaluator().evaluate(model, a)->surface.points, byDefault->surface.points) > 1e-6 * size);
      a.implicitShepardPower = 100.0;
      b.implicitShepardPower = Settings::kMaxShepardPower;
      CHECK(samples::distance(Evaluator().evaluate(model, a)->surface.points, Evaluator().evaluate(model, b)->surface.points) == 0.0);
      a.implicitShepardPower = 0.0;
      b.implicitShepardPower = Settings::kMinShepardPower;
      CHECK(samples::distance(Evaluator().evaluate(model, a)->surface.points, Evaluator().evaluate(model, b)->surface.points) == 0.0);
      a.implicitShepardPower = std::numeric_limits<double>::quiet_NaN();
      CHECK_THROWS_AS(Evaluator().evaluate(model, a), af::Error);
      // (The blend power and the softness are not for it: the confocal parameter is taken as it is.)
      Settings powered = shepard;
      powered.implicitBlendPower = 3.0;
      powered.implicitFootSoftness = 1.5;
      CHECK(samples::distance(Evaluator().evaluate(model, powered)->surface.points, byDefault->surface.points) == 0.0);
      Settings byArc = shepard;
      byArc.implicitArcLength = true;
      CHECK(Evaluator().evaluate(model, byArc)->implicitParameters->applied);
      // (The exponent is not looked at with another s.)
      Settings blendedS = settings;
      blendedS.implicitShepardPower = 5.0;
      CHECK(samples::distance(Evaluator().evaluate(model, blendedS)->surface.points, base->surface.points) == 0.0);
    }
    // A blend power beyond its range is the nearest end of it; one that is no number is an error.
    {
      Settings a = settings, b = settings;
      a.implicitS = b.implicitS = S::Confocal;
      a.implicitBlendPower = 100.0;
      b.implicitBlendPower = Settings::kMaxBlendPower;
      CHECK(samples::distance(Evaluator().evaluate(model, a)->surface.points, Evaluator().evaluate(model, b)->surface.points) == 0.0);
      a.implicitBlendPower = std::numeric_limits<double>::quiet_NaN();
      CHECK_THROWS_AS(Evaluator().evaluate(model, a), af::Error);
    }
    // The fit and the samples are of the simplified domain, with harmonic parameters too.
    {
      Settings harmonic = samples::settingsFor(PatchType::CurvedDomainGBS, 8);
      harmonic.simpleDomain = true;
      const auto plain = Evaluator().evaluate(model, harmonic);
      harmonic.simpleDomainFit = Fit::Distance;
      harmonic.simpleDomainArcSamples = true;
      const auto fitted = Evaluator().evaluate(model, harmonic);
      REQUIRE(plain->simpleDomain.has_value());
      REQUIRE(fitted->simpleDomain.has_value());
      CHECK(fitted->simpleDomain->applied);
      REQUIRE(plain->simpleDomain->sides.size() == fitted->simpleDomain->sides.size());
      bool moved = false;
      for (std::size_t i = 0; i < plain->simpleDomain->sides.size(); ++i) {
        const auto& before = plain->simpleDomain->sides[i];
        const auto& after = fitted->simpleDomain->sides[i];
        CHECK(before.parabola == after.parabola);  // which sides are parabolas is the same
        CHECK(before.points[0] == after.points[0]);
        CHECK(before.points[2] == after.points[2]);
        if (before.parabola) moved = moved || (before.points[1] - after.points[1]).norm() > 1e-9 * size;
        else CHECK(before.points[1] == after.points[1]);
      }
      CHECK(moved);
      SurfGBS::InputParams params;
      params.simple_domain = true;
      params.simple_domain_fit = LibFit::Distance;
      params.simple_domain_arc_samples = true;
      CHECK(samples::distance(fitted->surface.points, reference(samples::path(file), harmonic.resolution, params, {}).points) <
            1e-9 * size);
    }
  }
}

TEST_CASE("the fade of the h-widths of the implicit parameters is that of libcdgbs") {
  CHECK(Settings().implicitCutFade == SurfGBS::InputParams().implicit_cut_fade);
  CHECK(Settings().implicitCutFade == 0.0);
  for (const char* file : {"DoubleVB.gbs", "Pocket.cgb"}) {
    INFO(std::string(file));
    const PatchModel model = samples::load(file);
    Settings settings = samples::settingsFor(PatchType::CurvedDomainGBS, 8);
    settings.localParameters = Settings::LocalParameters::Implicit;
    settings.implicitDistance = Settings::ImplicitDistance::Algebraic;
    const auto automatic = Evaluator().evaluate(model, settings);
    REQUIRE(automatic->implicitParameters.has_value());
    REQUIRE(automatic->implicitParameters->applied);
    const double size = sizeOf(*automatic);
    const std::size_t sides = automatic->hWidths.size();
    // Manual widths: all 1, or all just below, or all well below.
    settings.hWidths = HWidths::Manual;
    const auto with = [&](double width, double fade) {
      Settings changed = settings;
      changed.hWidthValues.assign(sides, {width, width});
      changed.implicitCutFade = fade;
      return Evaluator().evaluate(model, changed);
    };
    const auto whole = with(1.0, 0.0);
    // Without the fade the patch jumps as the widths drop below 1; with it, it does not.
    const double jump = samples::distance(with(0.9999, 0.0)->surface.points, whole->surface.points);
    const double faded = samples::distance(with(0.9999, 0.2)->surface.points, whole->surface.points);
    CAPTURE(jump / size);
    CAPTURE(faded / size);
    CHECK(jump > 1e-4 * size);
    // (What is left is the ordinary change with a width that is 0.0001 less.)
    CHECK(faded < 1e-5 * size);
    CHECK(faded < 1e-3 * jump);
    // At full widths there is nothing to fade; from 1 - fade on it is as without.
    CHECK(samples::distance(with(1.0, 0.2)->surface.points, whole->surface.points) == 0.0);
    CHECK(samples::distance(with(0.7, 0.2)->surface.points, with(0.7, 0.0)->surface.points) == 0.0);
    // In between it is another patch than either, and the library's.
    const auto between = with(0.9, 0.2);
    CHECK(samples::distance(between->surface.points, with(0.9, 0.0)->surface.points) > 1e-6 * size);
    CHECK(samples::distance(between->surface.points, whole->surface.points) > 1e-6 * size);
    // A fade beyond its range is the nearest end of it; one that is no number is an error.
    CHECK(samples::distance(with(0.9, 7.0)->surface.points, with(0.9, 1.0)->surface.points) == 0.0);
    CHECK(samples::distance(with(0.9, -1.0)->surface.points, with(0.9, 0.0)->surface.points) == 0.0);
    CHECK_THROWS_AS(with(0.9, std::numeric_limits<double>::quiet_NaN()), af::Error);
    // With the automatic widths: the patch libcdgbs makes with its parameter.
    {
      Settings changed = samples::settingsFor(PatchType::CurvedDomainGBS, 8);
      changed.localParameters = Settings::LocalParameters::Implicit;
      changed.implicitDistance = Settings::ImplicitDistance::Algebraic;
      changed.implicitCutFade = 0.5;
      SurfGBS::InputParams params;
      params.implicit_parameters = true;
      params.implicit_distance = libcdgbs::SimpleDomain::Distance::Algebraic;
      params.implicit_cut_fade = 0.5;
      const auto e = Evaluator().evaluate(model, changed);
      CHECK(samples::distance(e->surface.points, reference(samples::path(file), changed.resolution, params, {}).points) < 1e-9 * size);
      bool narrowed = false;
      for (const auto& w : automatic->hWidths) narrowed = narrowed || (w[0] < 1 && w[0] > 0.5) || (w[1] < 1 && w[1] > 0.5);
      if (narrowed) CHECK(samples::distance(e->surface.points, automatic->surface.points) > 1e-9 * size);
    }
  }
  // The harmonic parameters know nothing of it.
  {
    const PatchModel model = samples::load("DoubleVB.gbs");
    Settings settings = samples::settingsFor(PatchType::CurvedDomainGBS, 8);
    const auto plain = Evaluator().evaluate(model, settings);
    settings.implicitCutFade = 0.5;
    CHECK(samples::distance(Evaluator().evaluate(model, settings)->surface.points, plain->surface.points) == 0.0);
  }
}

TEST_CASE("the re-parameterization of the implicit s is that of libcdgbs") {
  using R = Settings::ImplicitReparameterization;
  using LibR = libcdgbs::SimpleDomain::Reparameterization;
  CHECK(Settings().implicitReparameterization == R::None);
  CHECK(SurfGBS::InputParams().implicit_reparameterization == LibR::None);
  for (const char* file : {"DoubleVB.gbs", "Pocket.cgb"}) {
    INFO(std::string(file));
    const PatchModel model = samples::load(file);
    Settings settings = samples::settingsFor(PatchType::CurvedDomainGBS, 8);
    settings.localParameters = Settings::LocalParameters::Implicit;
    const auto plain = Evaluator().evaluate(model, settings);
    REQUIRE(plain->implicitParameters.has_value());
    REQUIRE(plain->implicitParameters->applied);
    CHECK(plain->implicitParameters->sideSplines.empty());
    const double size = sizeOf(*plain);
    const std::pair<R, LibR> kinds[] = {{R::Parabola, LibR::Parabola}, {R::ArcLength, LibR::ArcLength}, {R::Ribbon, LibR::Ribbon}};
    for (const auto& [kind, library] : kinds) {
      CAPTURE(int(kind));
      Settings changed = settings;
      changed.implicitReparameterization = kind;
      const auto e = Evaluator().evaluate(model, changed);
      REQUIRE(e->implicitParameters.has_value());
      CHECK(e->implicitParameters->applied);
      // One entry per side; the sides that have a function are fitted closely.
      REQUIRE(e->implicitParameters->sideSplines.size() == std::size_t(e->sides(0)));
      std::size_t applied = 0;
      for (const auto& spline : e->implicitParameters->sideSplines) {
        if (!spline.applied) continue;
        ++applied;
        CHECK(spline.residual >= 0.0);
        CHECK(spline.residual < 0.02);
      }
      CHECK(applied > 0);
      // Another patch on the same domain, and the one libcdgbs makes with its parameter.
      CHECK(e->domain == plain->domain);
      CHECK(samples::distance(e->surface.points, plain->surface.points) > 1e-6 * size);
      SurfGBS::InputParams params;
      params.implicit_parameters = true;
      params.implicit_reparameterization = library;
      CHECK(samples::distance(e->surface.points, reference(samples::path(file), changed.resolution, params, {}).points) < 1e-9 * size);
    }
    // To the ribbon: on a side s is the parameter of its boundary curve, as the harmonic s is:
    // the boundary of the patch is, within the fits, where the harmonic parameters have it.
    {
      Settings ribbon = settings, harmonic = samples::settingsFor(PatchType::CurvedDomainGBS, 8);
      ribbon.implicitReparameterization = R::Ribbon;
      harmonic.simpleDomain = true;
      const auto e = Evaluator().evaluate(model, ribbon);
      const auto h = Evaluator().evaluate(model, harmonic);
      REQUIRE(e->domain == h->domain);
      double moved = 0, movedPlain = 0;
      std::size_t on_boundary = 0;
      for (std::size_t v = 0; v < e->domain.size(); ++v) {
        bool on = false;
        for (const auto& side : e->outline)
          for (const af::Vec2& q : side) on = on || q == e->domain[v];
        if (!on) continue;
        ++on_boundary;
        moved = std::max(moved, double((e->surface.points[v] - h->surface.points[v]).norm()));
        movedPlain = std::max(movedPlain, double((plain->surface.points[v] - h->surface.points[v]).norm()));
      }
      CAPTURE(moved / size);
      CAPTURE(movedPlain / size);
      CHECK(on_boundary > 20);
      CHECK(moved < 0.02 * size);
      CHECK(moved < 0.5 * movedPlain);
    }
  }
  // The harmonic parameters know nothing of it.
  {
    const PatchModel model = samples::load("DoubleVB.gbs");
    Settings settings = samples::settingsFor(PatchType::CurvedDomainGBS, 8);
    const auto plain = Evaluator().evaluate(model, settings);
    settings.implicitReparameterization = R::Ribbon;
    CHECK(samples::distance(Evaluator().evaluate(model, settings)->surface.points, plain->surface.points) == 0.0);
  }
}

TEST_CASE("the corners of the implicit h counted by angle are those of libcdgbs") {
  CHECK(Settings().implicitCornerAngles == SurfGBS::InputParams().implicit_angle_weighted_corners);
  CHECK(!Settings().implicitCornerAngles);
  for (const char* file : {"DoubleVB.gbs", "VShape_hole.mgbs"}) {
    INFO(std::string(file));
    const PatchModel model = samples::load(file);
    Settings settings = samples::settingsFor(PatchType::CurvedDomainGBS, 8);
    settings.localParameters = Settings::LocalParameters::Implicit;
    const auto plain = Evaluator().evaluate(model, settings);
    REQUIRE(plain->implicitParameters.has_value());
    REQUIRE(plain->implicitParameters->applied);
    const double size = sizeOf(*plain);
    settings.implicitCornerAngles = true;
    const auto angled = Evaluator().evaluate(model, settings);
    REQUIRE(angled->implicitParameters.has_value());
    CHECK(angled->implicitParameters->applied);
    // Another patch on the same domain mesh, and the one libcdgbs makes with its parameter.
    REQUIRE(angled->surface.points.size() == plain->surface.points.size());
    CHECK(angled->domain == plain->domain);
    CHECK(samples::distance(angled->surface.points, plain->surface.points) > 1e-5 * size);
    SurfGBS::InputParams params;
    params.implicit_parameters = true;
    params.implicit_angle_weighted_corners = true;
    CHECK(samples::distance(angled->surface.points, reference(samples::path(file), settings.resolution, params, {}).points) < 1e-9 * size);
    // The boundary of the patch is where it was: h on the boundary does not change.
    double moved = 0;
    std::size_t on_boundary = 0;
    for (std::size_t v = 0; v < angled->domain.size(); ++v) {
      bool on = false;
      for (const auto& side : angled->outline)
        for (const af::Vec2& q : side) on = on || q == angled->domain[v];
      if (!on) continue;
      ++on_boundary;
      moved = std::max(moved, double((angled->surface.points[v] - plain->surface.points[v]).norm()));
    }
    CAPTURE(moved / size);
    CHECK(on_boundary > 20);
    CHECK(moved < 1e-12 * size);
  }
  // The harmonic parameters know nothing of it.
  {
    const PatchModel model = samples::load("DoubleVB.gbs");
    Settings settings = samples::settingsFor(PatchType::CurvedDomainGBS, 8);
    const auto plain = Evaluator().evaluate(model, settings);
    settings.implicitCornerAngles = true;
    CHECK(samples::distance(Evaluator().evaluate(model, settings)->surface.points, plain->surface.points) == 0.0);
  }
}

TEST_CASE("constraints: sides merged at smooth corners") {
  // Smooth corners are merged when the file is read: the model has the
  // merged sides, and the constraints are theirs.
  const PatchModel raw = samples::loadRaw("pd-pocket.mgbs");
  const PatchModel original = samples::load("pd-pocket.mgbs");
  REQUIRE(raw.loops[0].size() == 8);
  REQUIRE(original.loops[0].size() == 6);
  CHECK(original.loops[0][1].segments == 3);  // sides 1, 2 and 3 of the file
  CHECK(original.loops[0][1].columns() == 8);  // three cubic pieces, C1 at the joints
  CHECK(original.constraints.empty());
  Settings settings = samples::settingsFor(PatchType::CurvedDomainGBS, 8);
  Evaluator evaluator;
  const auto before = evaluator.evaluate(original, settings);
  const double size = sizeOf(*before);
  REQUIRE(before->constraints.size() == 6);
  CHECK(before->constraintStructure == sideStructure(original));
  const Evaluation::Constraint& merged = before->constraints[1];
  CHECK(merged.ribbon == 1);
  CHECK(before->constraints[2].ribbon == 2);
  // (The default scalar functions are cubic with simple knots where the side
  // is smooth: C1 merging leaves no kink at the joints.)
  REQUIRE(merged.vectors.size() == 6);
  // The patch is the one libcdgbs makes of the file, merging by itself.
  CHECK(samples::distance(before->surface.points, reference(samples::path("pd-pocket.mgbs"), settings.resolution, {}, {}).points) <
        1e-9 * size);

  // Merged C0 instead (every column of the file kept): likewise the patch
  // libcdgbs makes that way, and another one.
  {
    PatchModel kept = raw;
    CHECK(mergeSmoothCorners(kept, nullptr, kMergeAngleDefault, 0) == 2);
    const auto c0 = Evaluator().evaluate(kept, settings);
    REQUIRE(c0->constraints.size() == 6);
    CHECK(c0->constraints[1].vectors.size() == 10);  // the scalars may have a kink where the side has one
    const Reference expected = reference(samples::path("pd-pocket.mgbs"), settings.resolution, [] {
      SurfGBS::InputParams params;
      params.merge_continuity = 0;
      return params;
    }(), {});
    CHECK(samples::distance(c0->surface.points, expected.points) < 1e-9 * size);
    CHECK(samples::distance(c0->surface.points, before->surface.points) > 1e-6 * size);
  }

  SUBCASE("its control vectors, and its ribbon") {
    PatchModel model = original;
    // The vector at the first joint.
    const Evaluation::ControlVector& v = merged.vectors[2];
    CHECK(v.s == doctest::Approx(1.0 / 3));
    const af::Vec3 target = scaled(v, 1.5);
    moveControlVector(model, *before, 1, 2, target);
    REQUIRE(model.constraints.size() == 6);  // per side of the model, which is the merged one
    CHECK(model.constraintStructure == sideStructure(model));
    for (std::size_t side = 0; side < 6; ++side) CHECK(model.constraints[side].empty() == (side != 1));
    const auto after = evaluator.evaluate(model, settings, Change::Interior);
    CHECK(after->warning.empty());
    CHECK((after->constraints[1].vectors[2].tip - target).norm() < 1e-9 * size);
    const Reference expected = reference(samples::path("pd-pocket.mgbs"), settings.resolution, {}, constraintsOf(model));
    CHECK(samples::distance(after->surface.points, expected.points) < 1e-9 * size);
    // One ribbon per side of the model, through the moved vector.
    const int along = 28;
    const auto strips = after->ribbonSurfaces(1.0, along, 2);
    const auto plain = before->ribbonSurfaces(1.0, along, 2);
    REQUIRE(strips.size() == 6);
    CHECK(samples::distance(strips[1].points, plain[1].points) > 1e-3 * size);
    for (std::size_t ribbon : {0u, 2u, 3u, 4u, 5u})
      CHECK(samples::distance(strips[ribbon].points, plain[ribbon].points) == 0);
  }
  SUBCASE("constraints of the file's sides are joined when the corners are merged") {
    // Bezier functions on the sides of the file, as an .ngbs file gives them.
    const auto bezier = [](std::vector<double> alpha) {
      Scalars scalars;
      scalars.knots = {0, 0, 0, 0, 1, 1, 1, 1};
      scalars.alpha = std::move(alpha);
      scalars.beta.assign(4, 0.0);
      return scalars;
    };
    PatchModel file = raw;
    file.constraints.resize(8);
    file.constraints[2] = bezier({1.0, 1.3, 1.3, 1.0});  // the middle one of the three that merge
    file.constraints[5] = bezier({1.0, 0.8, 0.8, 1.0});  // a side by itself: side 3 of the merged model
    file.constraintStructure = sideStructure(file);
    PatchModel model = file;
    std::string note;
    CHECK(mergeSmoothCorners(model, &note) == 2);
    CHECK(note.empty());
    REQUIRE(model.loops[0].size() == 6);
    REQUIRE(model.constraints.size() == 6);
    CHECK(model.constraintStructure == sideStructure(model));
    for (std::size_t side = 0; side < 6; ++side) CHECK(model.constraints[side].empty() == (side != 1 && side != 3));
    CHECK(model.constraints[1].alpha == std::vector<double>{1, 1, 1, 1, 1.3, 1.3, 1, 1, 1, 1});
    CHECK(model.constraints[3] == file.constraints[5]);
    const auto e = evaluator.evaluate(model, settings);
    CHECK(e->warning.empty());
    REQUIRE(e->constraints.size() == 6);
    for (std::size_t side = 0; side < 6; ++side) CHECK(e->constraints[side].constrained == (side == 1 || side == 3));
    CHECK(e->constraints[1].scalars == model.constraints[1]);
    // As the library joins them.
    const Reference expected = reference(samples::path("pd-pocket.mgbs"), settings.resolution, {}, [&](SurfGBS& surf) {
      libcdgbs::RibbonScalars joined;
      const libcdgbs::RibbonScalars one = toLib(bezier({1, 1, 1, 1}));
      REQUIRE(libcdgbs::joinScalars({one, toLib(file.constraints[2]), one}, joined));
      REQUIRE(surf.set_constraint(0, 1, joined));
      REQUIRE(surf.set_constraint(0, 3, toLib(file.constraints[5])));
    });
    CHECK(samples::distance(e->surface.points, expected.points) < 1e-9 * size);
    // Not merged, each side of the file has its own.
    const auto unmerged = evaluator.evaluate(file, settings);
    CHECK(unmerged->warning.empty());
    REQUIRE(unmerged->constraints.size() == 8);
    for (std::size_t side = 0; side < 8; ++side) {
      CHECK(unmerged->constraints[side].constrained == (side == 2 || side == 5));
      if (side == 2 || side == 5) CHECK(unmerged->constraints[side].scalars == file.constraints[side]);
    }
    const Reference separate = reference(samples::path("pd-pocket.mgbs"), settings.resolution, [] {
      SurfGBS::InputParams params;
      params.merge_smooth_corners = false;
      return params;
    }(), constraintsOf(file));
    CHECK(samples::distance(unmerged->surface.points, separate.points) < 1e-9 * size);

    SUBCASE("an edit of another side leaves them as they are") {
      PatchModel edited = model;
      setControlValues(edited, *e, 0, 0.5, 1.2, 0.0);
      CHECK(edited.constraintStructure == sideStructure(edited));
      REQUIRE(edited.constraints.size() == 6);
      CHECK_FALSE(edited.constraints[0].empty());
      CHECK(edited.constraints[1] == model.constraints[1]);
      CHECK(edited.constraints[3] == model.constraints[3]);
      const auto after = evaluator.evaluate(edited, settings, Change::Interior);
      CHECK(after->warning.empty());
      CHECK(after->constraints[0].constrained);
      CHECK(after->constraints[1].scalars == e->constraints[1].scalars);
    }
    SUBCASE("an edit of the merged side changes its own functions") {
      PatchModel edited = model;
      const Evaluation::ControlVector& v = e->constraints[1].vectors[7];  // in the third part
      moveControlVector(edited, *e, 1, 7, scaled(v, 1.4));
      REQUIRE(edited.constraints.size() == 6);
      CHECK(edited.constraints[3] == model.constraints[3]);
      const auto after = evaluator.evaluate(edited, settings, Change::Interior);
      CHECK(after->warning.empty());
      CHECK((after->constraints[1].vectors[7].tip - scaled(v, 1.4)).norm() < 1e-9 * size);
      const libcdgbs::RibbonScalars was = toLib(e->constraints[1].scalars), is = toLib(after->constraints[1].scalars);
      for (int i = 0; i <= 20; ++i) CHECK(is.alphaAt(i / 60.0 + 1.0 / 3) == doctest::Approx(was.alphaAt(i / 60.0 + 1.0 / 3)));  // the middle part
      const Reference expected2 = reference(samples::path("pd-pocket.mgbs"), settings.resolution, {}, constraintsOf(edited));
      CHECK(samples::distance(after->surface.points, expected2.points) < 1e-9 * size);
    }
    SUBCASE("functions with interior knots are joined as well") {
      file.constraints[2].knots = {0, 0, 0, 0, 0.5, 1, 1, 1, 1};
      file.constraints[2].alpha = {1.0, 1.3, 1.3, 1.3, 1.0};
      file.constraints[2].beta.assign(5, 0.0);
      PatchModel knotted = file;
      CHECK(mergeSmoothCorners(knotted, &note) == 2);
      CHECK(note.empty());
      REQUIRE(knotted.constraints.size() == 6);
      CHECK(toLib(knotted.constraints[1]).alphaAt(0.5) == doctest::Approx(toLib(file.constraints[2]).alphaAt(0.5)));
      const auto shown = evaluator.evaluate(knotted, settings);
      CHECK(shown->warning.empty());
      CHECK(shown->constraints[1].constrained);
    }
    SUBCASE("functions of different degrees cannot be joined: the side has its ribbons as they are, with a note") {
      file.constraints[1] = bezier({1.0, 1.1, 1.1, 1.0});
      file.constraints[2].degree = 2;
      file.constraints[2].knots = {0, 0, 0, 1, 1, 1};
      file.constraints[2].alpha = {1.0, 1.3, 1.0};
      file.constraints[2].beta.assign(3, 0.0);
      PatchModel refused = file;
      CHECK(mergeSmoothCorners(refused, &note) == 2);
      CHECK(note.find("cannot be joined") != std::string::npos);
      REQUIRE(refused.constraints.size() == 6);
      CHECK(refused.constraints[1].empty());
      CHECK(refused.constraints[3] == file.constraints[5]);  // the other side keeps its own
      const auto shown = evaluator.evaluate(refused, settings);
      CHECK_FALSE(shown->constraints[1].constrained);
      CHECK(shown->constraints[3].constrained);
    }
  }
  SUBCASE("constraints that belong to other sides are not carried over") {
    PatchModel file = raw;
    file.constraints.resize(8);
    file.constraints[2].knots = {0, 0, 0, 0, 1, 1, 1, 1};
    file.constraints[2].alpha = {1.0, 1.3, 1.3, 1.0};
    file.constraints[2].beta.assign(4, 0.0);
    file.constraintStructure = sideStructure(file) + 1;
    CHECK(mergeSmoothCorners(file) == 2);
    CHECK(file.constraints.empty());
  }
}

TEST_CASE("constraints: invalid scalar functions") {
  PatchModel model = samples::load("patch-1.mgbs");
  const Settings settings = samples::settingsFor(PatchType::CurvedDomainGBS, 8);
  const auto plain = Evaluator().evaluate(model, settings);
  model.constraints.resize(4);
  model.constraintStructure = sideStructure(model);
  model.constraints[1].knots = {0, 0, 0, 0, 1, 1, 1, 1};
  model.constraints[1].alpha = {1, 2, 2, 1};
  model.constraints[1].beta = {0, 0, 0, 0};
  SUBCASE("inconsistent arrays are a defect of the model") {
    model.constraints[1].beta = {0, 0, 0};
    CHECK_THROWS_AS(Evaluator().evaluate(model, settings), af::Error);
    CHECK(availableTypes(model).empty());
    model.constraints[1].beta = {0, 0, 0, std::numeric_limits<double>::infinity()};
    CHECK_THROWS_AS(Evaluator().evaluate(model, settings), af::Error);
  }
  SUBCASE("functions the library refuses leave the side unconstrained, with a note") {
    model.constraints[1].periodic = true;  // on an open side
    const auto e = Evaluator().evaluate(model, settings);
    CHECK(e->warning.find("keeps its ribbon") != std::string::npos);
    CHECK_FALSE(e->constraints[1].constrained);
    CHECK(samples::distance(e->surface.points, plain->surface.points) == 0);
  }
  SUBCASE("constraints of unknown sides are left out, with a note") {
    model.constraintStructure = 12345;
    const auto e = Evaluator().evaluate(model, settings);
    CHECK(e->warning.find("other sides") != std::string::npos);
    CHECK(samples::distance(e->surface.points, plain->surface.points) == 0);
  }
  SUBCASE("a negative alpha is evaluated, with a note") {
    model.constraints[1].alpha = {1, -1, -1, 1};
    const auto e = Evaluator().evaluate(model, settings);
    CHECK(e->warning.find("not positive") != std::string::npos);
    CHECK(e->constraints[1].constrained);
    CHECK(e->constraints[1].alphaRange[0] < 0.0);
  }
  SUBCASE("fewer entries than sides: the rest is unconstrained") {
    model.constraints.resize(2);
    const auto e = Evaluator().evaluate(model, settings);
    CHECK(e->warning.empty());
    for (std::size_t side = 0; side < 4; ++side) CHECK(e->constraints[side].constrained == (side == 1));
  }
}

TEST_CASE("constraints: the initial placement is libcdgbs's") {
  for (const char* file : {"patch-1.mgbs", "pd-pocket.mgbs", "DoubleVB.gbs", "Pocket.cgb", "threeloops.mlp",
                           "VShape_hole.mgbs", "VShape.ngbs"}) {
    for (const bool alphaOnly : {false, true}) {
      INFO(std::string(file));
      CAPTURE(alphaOnly);
      PatchModel model = samples::load(file);
      const Settings settings = samples::settingsFor(PatchType::CurvedDomainGBS, 8);
      Evaluator evaluator;
      const auto plain = evaluator.evaluate(model, settings);
      const double size = sizeOf(*plain);
      const std::vector<Placement> placed = evaluator.placeRibbons(model, settings, alphaOnly);
      REQUIRE(placed.size() == plain->constraints.size());
      CHECK(model.constraints.size() == sideCount(model));
      CHECK(model.constraintStructure == sideStructure(model));
      const auto e = evaluator.evaluate(model, settings, Change::Interior);

      // The library, asked to place the ribbons while it computes the parameters.
      SurfGBS::InputParams params;
      params.ribbon_init_placement = true;
      params.init_placement_alpha_only = alphaOnly;
      const Reference expected = reference(samples::path(file), settings.resolution, params, nullptr);
      CHECK(samples::distance(e->surface.points, expected.points) < 1e-9 * size);
      std::size_t index = 0, sides = 0;
      for (const auto& loop : expected.constraints)
        for (const libcdgbs::RibbonScalars& scalars : loop) {
          const Placement& p = placed[index];
          const Evaluation::Constraint& c = e->constraints[index];
          // (The model has them per side of its own; the evaluation, joined
          // again where sides are merged, has the library's functions.)
          if (!scalars.empty())
            for (int i = 0; i <= 32; ++i) {
              const libcdgbs::RibbonScalars ours = toLib(c.scalars);
              CHECK(ours.alphaAt(i / 32.0) == doctest::Approx(scalars.alphaAt(i / 32.0)).epsilon(1e-9));
              CHECK(std::abs(ours.betaAt(i / 32.0) - scalars.betaAt(i / 32.0)) < 1e-9);
            }
          CHECK(p.placed == !scalars.empty());
          if (p.placed) {
            ++sides;
            CHECK(p.note.empty());
            CHECK(p.samples > 0);
            CHECK(p.minAlpha > 0.0);
            CHECK(p.minAlpha <= p.meanAlpha);
            CHECK(p.meanAlpha <= p.maxAlpha);
            CHECK(c.given);
            CHECK(c.built);
            if (alphaOnly) CHECK(c.betaRange == std::array{0.0, 0.0});
          } else {
            CHECK_FALSE(p.note.empty());
            CHECK_FALSE(c.given);
          }
          ++index;
        }
      CHECK(index == placed.size());
      CHECK(sides > 0);
      // The scalars keep their knots: those of the default basis, however
      // often the ribbons are placed.
      const auto sizes = [](const PatchModel& m) {
        std::vector<std::size_t> counts;
        for (const Scalars& scalars : m.constraints) counts.push_back(scalars.alpha.size());
        return counts;
      };
      for (std::size_t i = 0; i < placed.size(); ++i)
        if (placed[i].placed) CHECK(e->constraints[i].scalars.knots.size() == plain->constraints[i].scalars.knots.size());
      PatchModel again = model;
      for (int repeat = 0; repeat < 3; ++repeat) evaluator.placeRibbons(again, settings, alphaOnly);
      CHECK(sizes(again) == sizes(model));
      CHECK(samples::distance(e->surface.points, plain->surface.points) > 1e-6 * size);
    }
  }
}

TEST_CASE("constraints: pinned ends, for the edits and for the initial placement") {
  const Settings settings = samples::settingsFor(PatchType::CurvedDomainGBS, 8);
  SUBCASE("edits leave the pinned coefficients alone") {
    PatchModel model = samples::load("patch-1.mgbs");
    Evaluator evaluator;
    auto e = evaluator.evaluate(model, settings);
    const auto& vectors = e->constraints[0].vectors;  // four: cubic Bezier scalars
    REQUIRE(vectors.size() == 4);
    CHECK(vectors[0].fromEnd == 0);
    CHECK(vectors[1].fromEnd == 1);
    CHECK(vectors[2].fromEnd == 1);
    CHECK(vectors[3].fromEnd == 0);
    // The corner: only with nothing pinned.
    CHECK_THROWS_AS(moveControlVector(model, *e, 0, 0, scaled(vectors[0], 1.3), 2), af::Error);
    CHECK_THROWS_AS(moveControlVector(model, *e, 0, 0, scaled(vectors[0], 1.3), 1), af::Error);
    // Next to it: not with the twists pinned, which leaves these scalars no freedom at all.
    CHECK_THROWS_AS(moveControlVector(model, *e, 0, 1, scaled(vectors[1], 1.3), 2), af::Error);
    CHECK_THROWS_AS(setControlValues(model, *e, 0, 0.5, 1.2, 0.0, 2), af::Error);
    for (int bad : {-1, 3}) {
      CHECK_THROWS_AS(moveControlVector(model, *e, 0, 1, scaled(vectors[1], 1.3), bad), af::Error);
      CHECK_THROWS_AS(setControlValues(model, *e, 0, 0.5, 1.2, 0.0, bad), af::Error);
      CHECK_THROWS_AS(evaluator.placeRibbons(model, settings, false, bad), af::Error);
    }
    CHECK(model.constraints.empty());
    CHECK_NOTHROW(moveControlVector(model, *e, 0, 1, scaled(vectors[1], 1.3), 1));
    CHECK_NOTHROW(moveControlVector(model, *e, 0, 0, scaled(vectors[0], 1.3), 0));
    // More freedom: the middle one of five moves with the twists pinned, and they stay.
    PatchModel freer = samples::load("patch-1.mgbs");
    elevateScalars(freer, *e, 0);
    e = evaluator.evaluate(freer, settings, Change::Interior);
    REQUIRE(e->constraints[0].vectors.size() == 5);
    CHECK(e->constraints[0].vectors[2].fromEnd == 2);
    const Scalars before = freer.constraints[0];
    moveControlVector(freer, *e, 0, 2, scaled(e->constraints[0].vectors[2], 1.3), 2);
    for (std::size_t i : {0u, 1u, 3u, 4u}) CHECK(freer.constraints[0].alpha[i] == before.alpha[i]);
    CHECK(freer.constraints[0].alpha[2] > before.alpha[2]);
    CHECK_THROWS_AS(moveControlVector(freer, *e, 0, 1, scaled(e->constraints[0].vectors[1], 1.3), 2), af::Error);
  }
  SUBCASE("the placement with pinned ends is libcdgbs's") {
    for (const char* file : {"patch-1.mgbs", "DoubleVB.gbs", "VShape_hole.mgbs"}) {
      for (int pinned : {1, 2}) {
        INFO(std::string(file));
        CAPTURE(pinned);
        PatchModel model = samples::load(file);
        Evaluator evaluator;
        const auto plain = evaluator.evaluate(model, settings);
        const double size = sizeOf(*plain);
        const std::vector<Placement> placed = evaluator.placeRibbons(model, settings, false, pinned);
        const auto e = evaluator.evaluate(model, settings, Change::Interior);
        SurfGBS::InputParams params;
        params.ribbon_init_placement = true;
        params.init_placement_pinned_ends = std::size_t(pinned);
        const Reference expected = reference(samples::path(file), settings.resolution, params, nullptr);
        CHECK(samples::distance(e->surface.points, expected.points) < 1e-9 * size);
        std::size_t index = 0;
        for (const auto& loop : expected.constraints)
          for (const libcdgbs::RibbonScalars& scalars : loop) {
            const Evaluation::Constraint& c = e->constraints[index];
            CHECK(placed[index].placed == !scalars.empty());
            if (!placed[index].placed) CHECK_FALSE(placed[index].note.empty());
            // What is pinned is as it was: alpha = 1, beta = 0 at the ends of an open side.
            if (placed[index].placed && !c.scalars.periodic) {
              for (int k = 0; k < pinned; ++k) {
                CHECK(c.scalars.alpha[std::size_t(k)] == 1.0);
                CHECK(c.scalars.beta[std::size_t(k)] == 0.0);
                CHECK(c.scalars.alpha[c.scalars.alpha.size() - 1 - std::size_t(k)] == 1.0);
              }
              CHECK(c.vectors.front().alpha == doctest::Approx(1.0));
            }
            ++index;
          }
        // Cubic Bezier scalars have no freedom left with the twists pinned: not placed.
        if (std::string(file) == "patch-1.mgbs" && pinned == 2)
          for (const Placement& p : placed) CHECK_FALSE(p.placed);
      }
    }
  }
}

TEST_CASE("constraints: the initial placement keeps what it does not set, and the state of the evaluator") {
  PatchModel model = samples::load("patch-1.mgbs");
  const Settings settings = samples::settingsFor(PatchType::CurvedDomainGBS, 8);
  Evaluator evaluator;
  auto e = evaluator.evaluate(model, settings);
  const double size = sizeOf(*e);
  // Alpha only: a shear set before stays.
  setControlValues(model, *e, 2, 0.5, 1.0, 0.03);
  const Scalars sheared = model.constraints[2];
  const auto report = evaluator.placeRibbons(model, settings, true);
  REQUIRE(report[2].placed);
  CHECK(model.constraints[2].beta == sheared.beta);
  CHECK(model.constraints[2].alpha != sheared.alpha);
  // The evaluator was left with the constraints it had been given: an
  // interior update with the new ones is a full evaluation of them.
  const auto placed = evaluator.evaluate(model, settings, Change::Interior);
  CHECK(samples::distance(placed->surface.points, Evaluator().evaluate(model, settings)->surface.points) < 1e-12 * size);
  // Placing again finds the same: the domain does not depend on the constraints.
  PatchModel again = model;
  evaluator.placeRibbons(again, settings, true);
  for (std::size_t side = 0; side < 4; ++side) {
    REQUIRE(again.constraints[side].alpha.size() == model.constraints[side].alpha.size());
    for (std::size_t i = 0; i < again.constraints[side].alpha.size(); ++i)
      CHECK(again.constraints[side].alpha[i] == doctest::Approx(model.constraints[side].alpha[i]).epsilon(1e-9));
  }
  // With the template types too.
  for (PatchType type : {PatchType::TemplateGBS, PatchType::HybridGBS}) {
    CAPTURE(int(type));
    PatchModel other = samples::load("patch-1.mgbs");
    const Settings s = samples::settingsFor(type, 8);
    const auto plain = evaluator.evaluate(other, s);
    CHECK(evaluator.placeRibbons(other, s).size() == 4);
    const auto after = evaluator.evaluate(other, s, Change::Interior);
    CHECK(after->warning.empty());
    CHECK(samples::distance(after->surface.points, plain->surface.points) > 1e-6 * size);
    for (const auto& c : after->constraints) CHECK(c.constrained);
  }
}

TEST_CASE("constraints: .ngbs files") {
  const std::string text = samples::read("VShape.ngbs");
  SUBCASE("the sample: ribbons as libcdgbs reads them, no constraints") {
    const PatchModel model = load(text, "ngbs");
    CHECK(model.constraints.empty());
    const Quiet quiet;
    SurfGBS::InputParams params;
    params.merge_smooth_corners = false;
    SurfGBS surf;
    REQUIRE(surf.readNGBS(samples::path("VShape.ngbs"), params));
    REQUIRE(surf.ribbons.size() == model.loops.size());
    for (std::size_t loop = 0; loop < model.loops.size(); ++loop) {
      REQUIRE(surf.ribbons[loop].size() == model.loops[loop].size());
      for (std::size_t i = 0; i < model.loops[loop].size(); ++i) {
        const Side& side = model.loops[loop][i];
        const SurfGBS::Ribbon& ribbon = surf.ribbons[loop][i];
        CHECK(std::size_t(side.degree) == ribbon.basisU().degree());
        CHECK(side.knots == ribbon.basisU().knots());
        CHECK(std::size_t(crossDegreeOf(side)) == surf.input_cross_degree(loop, i));
        REQUIRE(side.rows.size() == ribbon.numControlPoints()[1]);
        REQUIRE(std::size_t(side.columns()) == ribbon.numControlPoints()[0]);
        for (std::size_t row = 0; row < side.rows.size(); ++row)
          for (std::size_t column = 0; column < side.rows[row].size(); ++column)
            CHECK(side.rows[row][column] == samples::vec(ribbon.controlPoint(column, row)));
      }
    }
  }
  SUBCASE("... and the patch as libcdgbs evaluates the file") {
    const PatchModel model = load(text, "ngbs");
    const Settings settings = samples::settingsFor(PatchType::CurvedDomainGBS, 10);
    const auto e = Evaluator().evaluate(model, settings);
    const Reference expected = reference(samples::path("VShape.ngbs"), settings.resolution, {}, nullptr);
    CHECK(samples::distance(e->surface.points, expected.points) < 1e-9 * sizeOf(*e));
  }
  SUBCASE("stored alpha and beta become the constraints of the sides") {
    // Side 0 has seven coefficients: a bump of alpha and a little shear in
    // the middle; side 1 (five) a constant scaling.
    const std::string edited = withScalars(text, [](int k) -> std::string {
      if (k >= 2 && k <= 4) return "1.25000000 0.01000000 0.00000000";
      if (k >= 7 && k < 12) return "0.80000000 0.00000000 0.00000000";
      return "";
    });
    REQUIRE(edited != text);
    const PatchModel model = load(edited, "ngbs");
    REQUIRE(model.constraints.size() == 6);
    CHECK(model.constraintStructure == sideStructure(model));
    CHECK(model.constraints[0].alpha == std::vector<double>{1, 1, 1.25, 1.25, 1.25, 1, 1});
    CHECK(model.constraints[0].beta == std::vector<double>{0, 0, 0.01, 0.01, 0.01, 0, 0});
    CHECK(model.constraints[0].degree == 3);
    CHECK(model.constraints[0].knots.size() == 11);
    CHECK_FALSE(model.constraints[0].periodic);
    CHECK(model.constraints[1].alpha == std::vector<double>(5, 0.8));
    // The other sides keep their functions as stored: 1 and 0.
    for (std::size_t side = 2; side < 6; ++side) {
      CHECK(toLib(model.constraints[side]).isIdentity());
      CHECK_FALSE(model.constraints[side].empty());
    }
    // The ribbons are those of the plain file.
    CHECK(model.loops[0][0].rows == load(text, "ngbs").loops[0][0].rows);

    // The library reads the same functions from the file ...
    const TemporaryFile file("patchcore-test-constrained.ngbs", edited);
    {
      const Quiet quiet;
      SurfGBS surf;
      REQUIRE(surf.readNGBS(file.path, {}));
      REQUIRE(surf.constraints.size() == 1);
      REQUIRE(surf.constraints[0].size() == 6);
      // (It leaves a side whose functions are 1 and 0 without a constraint.)
      for (std::size_t side = 0; side < 6; ++side)
        CHECK(same(surf.constraints[0][side], side < 2 ? model.constraints[side] : Scalars{}));
    }
    // ... and evaluates them to the same patch once they are applied where
    // patchcore applies them: after the domain has been built.
    const Settings settings = samples::settingsFor(PatchType::CurvedDomainGBS, 10);
    const auto e = Evaluator().evaluate(model, settings);
    const double size = sizeOf(*e);
    CHECK(e->warning.empty());
    CHECK(e->constraints[0].constrained);
    CHECK(e->constraints[0].alphaRange[1] > 1.2);
    CHECK(e->constraints[1].alphaRange[0] == doctest::Approx(0.8));
    CHECK(e->constraints[1].alphaRange[1] == doctest::Approx(0.8));
    CHECK_FALSE(e->constraints[2].constrained);
    const Reference expected =
        reference(samples::path("VShape.ngbs"), settings.resolution, {}, [&](SurfGBS& surf) {
          REQUIRE(surf.set_constraint(0, 0, toLib(model.constraints[0])));
          REQUIRE(surf.set_constraint(0, 1, toLib(model.constraints[1])));
        });
    CHECK(samples::distance(e->surface.points, expected.points) < 1e-9 * size);
    // The library's reader applies them before: the same patch, the domain
    // of a patch without holes being that of the tangent planes.
    CHECK(samples::distance(e->surface.points, reference(file.path, settings.resolution, {}, nullptr).points) <
          1e-9 * size);
    CHECK(samples::distance(e->surface.points, Evaluator().evaluate(load(text, "ngbs"), settings)->surface.points) >
          1e-4 * size);
  }
  SUBCASE("broken files are reported") {
    CHECK_THROWS_AS(load("", "ngbs"), af::Error);
    CHECK_THROWS_AS(load("# only a comment\n", "ngbs"), af::Error);
    CHECK_THROWS_AS(load(text.substr(0, text.size() / 2), "ngbs"), af::Error);
    // Too few knots for the degree of the alpha/beta functions.
    const std::string header = "\n0 1.00000000 3\n3\n";
    const std::size_t at = text.find(header);
    REQUIRE(at != std::string::npos);
    std::string broken = text;
    broken.replace(at, header.size(), "\n0 1.00000000 3\n9\n");
    CHECK_THROWS_AS(load(broken, "ngbs"), af::Error);
  }
}

// --- Desktop build = WebAssembly build -----------------------------------------
// As in test_reference.cc: the vertices of patches with placed ribbons, in
// both forms, computed by the desktop build on arm64 macOS.  To regenerate:
//   patchcore_tests --no-skip -tc="print the digests of constrained patches"

namespace {

struct Digest {
  const char* file;
  bool exact;
  std::size_t vertices;
  af::Vec3 sum;
};

Digest digestOf(const char* file, bool exact) {
  PatchModel model = samples::load(file);
  Settings settings = samples::settingsFor(PatchType::CurvedDomainGBS);
  settings.constraintForm = exact ? Settings::ConstraintForm::ExactG1 : Settings::ConstraintForm::ApproxNG1;
  Evaluator evaluator;
  evaluator.placeRibbons(model, settings);
  const auto evaluation = evaluator.evaluate(model, settings, Change::Interior);
  af::Vec3 sum = af::Vec3::Zero();
  const auto& points = evaluation->surface.points;
  for (std::size_t i = 0; i < points.size(); ++i) sum += std::cos(double(i)) * points[i];
  return {file, exact, points.size(), sum};
}

// (Domains without holes: see test_reference.cc.)
const char* const kDigestFiles[] = {"patch-1.mgbs", "pd-pocket.mgbs", "DoubleVB.gbs", "Pocket.cgb", "VShape.ngbs"};

const std::vector<Digest> kDigests{
#include "digests_constrained.inc"
};

}  // namespace

TEST_CASE("print the digests of constrained patches" * doctest::skip()) {
  for (const char* file : kDigestFiles)
    for (const bool exact : {true, false}) {
      const Digest d = digestOf(file, exact);
      std::printf("    {\"%s\", %s, %zu, {%.15g, %.15g, %.15g}},\n", file, exact ? "true" : "false", d.vertices,
                  d.sum.x(), d.sum.y(), d.sum.z());
      // Marked on stderr if it is not what the table has (see test_reference.cc).
      const auto known = std::find_if(kDigests.begin(), kDigests.end(), [&](const Digest& k) {
        return std::string(k.file) == file && k.exact == exact;
      });
      const double size = samples::load(file).loops[0][0].rows[0][0].norm() + 1;
      if (known == kDigests.end() || known->vertices != d.vertices || !((known->sum - d.sum).norm() < 1e-9 * size))
        std::fprintf(stderr, "CHANGED: %s %s%s\n", file, exact ? "exact" : "approximate",
                     known == kDigests.end() ? " (new)" : "");
    }
}

TEST_CASE("constraints: the desktop and the WebAssembly build give the same vertices") {
  std::size_t checked = 0;
  for (const char* file : kDigestFiles)
    for (const bool exact : {true, false}) {
      INFO(std::string(file));
      CAPTURE(exact);
      const auto expected = std::find_if(kDigests.begin(), kDigests.end(), [&](const Digest& d) {
        return std::string(d.file) == file && d.exact == exact;
      });
      REQUIRE(expected != kDigests.end());
      const Digest actual = digestOf(file, exact);
      CHECK(actual.vertices == expected->vertices);
      const double size = samples::load(file).loops[0][0].rows[0][0].norm() + 1;  // scale of the coordinates
      CHECK((actual.sum - expected->sum).norm() < 1e-9 * size);
      ++checked;
    }
  CHECK(checked == kDigests.size());
}

// ---- Ribbon multipliers: a constant alpha, beta = 0 ----------------------------

namespace {

std::shared_ptr<const Evaluation> evaluated(const PatchModel& model, const Settings& settings) {
  return Evaluator().evaluate(model, settings);
}

// `model` with the multiplier `m` on side `side` of the patch it evaluates to.
PatchModel multiplied(PatchModel model, const Settings& settings, std::size_t side, double m) {
  const auto e = evaluated(model, settings);
  std::vector<std::optional<double>> values(e->constraints.size());
  values.at(side) = m;
  setMultipliers(model, *e, values);
  return model;
}

}  // namespace

TEST_CASE("ribbon multipliers: a side keeps the degree and knots of its ribbon, with the second row scaled") {
  // Bezier sides; a side merged from three at smooth corners; B-spline sides
  // of several spans; a closed side (the hole).
  struct Case {
    const char* file;
    std::size_t side;
  };
  for (const Case& c : {Case{"patch-1.mgbs", 1}, Case{"pd-pocket.mgbs", 1}, Case{"DoubleVB.gbs", 0},
                        Case{"VShape.ngbs", 2}, Case{"VShape_hole.mgbs", 0}, Case{"VShape_hole.mgbs", 6}})
    for (const auto form : {Settings::ConstraintForm::ExactG1, Settings::ConstraintForm::ApproxNG1}) {
      INFO(std::string(c.file));
      CAPTURE(c.side);
      CAPTURE(int(form));
      const PatchModel model = samples::load(c.file);
      Settings settings = samples::settingsFor(PatchType::CurvedDomainGBS);
      settings.constraintForm = form;
      const auto plain = evaluated(model, settings);
      REQUIRE(c.side < plain->constraints.size());
      REQUIRE(plain->constraints[c.side].ribbons.size() == 1);  // (the sides of the model are those of the patch)
      CHECK(multiplier(plain->constraints[c.side]) == 1.0);
      const double m = 1.5;
      const PatchModel scaled = multiplied(model, settings, c.side, m);
      const auto e = evaluated(scaled, settings);
      const double size = sizeOf(*e);

      // Which side of the model it is.
      const Side* side = nullptr;
      int ribbon = 0;
      for (const auto& loop : scaled.loops)
        for (const Side& s : loop)
          if (ribbon++ == plain->constraints[c.side].ribbon) side = &s;
      REQUIRE(side != nullptr);
      REQUIRE(side->rows.size() == 2);

      const Evaluation::Constraint& k = e->constraints[c.side];
      CHECK(multiplier(k) == m);
      CHECK(k.constrained);
      CHECK(k.built);
      CHECK(k.exact);  // in either form
      CHECK(k.maxAngle == 0.0);
      CHECK(k.refinements == 0);
      // (The ranges are evaluated: m up to rounding.)
      CHECK(std::abs(k.alphaRange[0] - m) < 1e-12);
      CHECK(std::abs(k.alphaRange[1] - m) < 1e-12);
      CHECK(k.betaRange == std::array<double, 2>{0.0, 0.0});
      // The ribbon the side is blended from has the degree of the model's
      // side and its control columns (a closed side: with the first
      // `degree` ones repeated) ...
      CHECK(k.degree == side->degree);
      const std::size_t columns = std::size_t(side->columns());
      REQUIRE(k.net[0].size() == columns + (side->closed ? std::size_t(side->degree) : 0));
      CHECK(k.columns == int(k.net[0].size()));
      // ... the boundary row as it is, and the second row scaled.
      double boundary = 0, second = 0;
      for (std::size_t j = 0; j < k.net[0].size(); ++j) {
        // (A closed side as libcdgbs wraps it: column j of its ribbon is the
        // model's column j - degree / 2, cyclically.)
        std::size_t best = 0;
        for (std::size_t q = 0; q < columns; ++q)
          if ((side->rows[0][q] - k.net[0][j]).norm() < (side->rows[0][best] - k.net[0][j]).norm()) best = q;
        boundary = std::max(boundary, (k.net[0][j] - side->rows[0][best]).norm());
        second = std::max(second, (k.net[1][j] - (side->rows[0][best] + m * (side->rows[1][best] - side->rows[0][best]))).norm());
      }
      CHECK(boundary < 1e-12 * size);
      CHECK(second < 1e-12 * size);
      // The other sides are as they were.
      for (std::size_t other = 0; other < e->constraints.size(); ++other)
        if (other != c.side) {
          CHECK(multiplier(e->constraints[other]) == 1.0);
          CHECK(!e->constraints[other].constrained);
        }
      // The domain does not follow the constraints: the same mesh, the same
      // boundary, another surface.
      REQUIRE(e->surface.points.size() == plain->surface.points.size());
      CHECK(e->domain == plain->domain);
      double onBoundary = 0, inside = 0;
      std::vector<bool> edge(e->surface.points.size(), false);
      for (const auto& segment : samples::boundaryEdges(e->surface))
        for (const af::Index v : segment) edge[std::size_t(v)] = true;
      for (std::size_t v = 0; v < edge.size(); ++v) {
        const double moved = (e->surface.points[v] - plain->surface.points[v]).norm();
        (edge[v] ? onBoundary : inside) = std::max(edge[v] ? onBoundary : inside, moved);
      }
      CHECK(onBoundary < 1e-9 * size);
      CHECK(inside > 1e-4 * size);
    }
}

TEST_CASE("ribbon multipliers: the patch is that of the ribbon with its second row scaled by hand") {
  // (Single loops: with holes the domain follows the ribbons as given — a
  // patch of rows scaled by hand has its holes elsewhere, one with a
  // multiplier has not.)
  for (const char* file : {"patch-1.mgbs", "pd-pocket.mgbs", "DoubleVB.gbs", "Pocket.cgb"})
    for (const PatchType type : {PatchType::CurvedDomainGBS, PatchType::CurvedDomainBiharmonic})
      for (const auto form : {Settings::ConstraintForm::ExactG1, Settings::ConstraintForm::ApproxNG1}) {
        INFO(std::string(file));
        CAPTURE(int(type));
        CAPTURE(int(form));
        const PatchModel model = samples::load(file);
        Settings settings = samples::settingsFor(type);
        settings.constraintForm = form;
        const auto plain = evaluated(model, settings);
        std::vector<std::optional<double>> values(plain->constraints.size());
        values[0] = 1.6;
        values[2] = 0.5;
        PatchModel scaled = model;
        setMultipliers(scaled, *plain, values);
        PatchModel byHand = model;
        for (const std::size_t side : {std::size_t(0), std::size_t(2)}) {
          REQUIRE(plain->constraints[side].ribbons.size() == 1);
          Side& s = byHand.loops[0][std::size_t(plain->constraints[side].ribbon)];
          REQUIRE(s.rows.size() == 2);
          for (std::size_t j = 0; j < s.rows[0].size(); ++j)
            s.rows[1][j] = s.rows[0][j] + *values[side] * (s.rows[1][j] - s.rows[0][j]);
        }
        const auto a = evaluated(scaled, settings);
        const auto b = evaluated(byHand, settings);
        const double size = sizeOf(*a);
        CHECK(samples::distance(a->surface.points, b->surface.points) < 1e-9 * size);
        CHECK(samples::distance(a->surface.points, plain->surface.points) > 1e-4 * size);
        // The ribbon surfaces are those of the scaled ribbons, too.
        const auto strips = a->ribbonSurfaces(0.5, 7, 3), expected = b->ribbonSurfaces(0.5, 7, 3);
        REQUIRE(strips.size() == expected.size());
        for (std::size_t k = 0; k < strips.size(); ++k)
          CHECK(samples::distance(strips[k].points, expected[k].points) < 1e-9 * size);
      }
}

TEST_CASE("ribbon multipliers: 1 is the ribbon as given, and what a side had is replaced") {
  const PatchModel model = samples::load("patch-1.mgbs");
  const Settings settings = samples::settingsFor(PatchType::CurvedDomainGBS);
  const auto plain = evaluated(model, settings);
  // Scaled and back.
  PatchModel scaled = multiplied(model, settings, 1, 2.0);
  scaled = multiplied(scaled, settings, 1, 1.0);
  const auto back = evaluated(scaled, settings);
  CHECK(multiplier(back->constraints[1]) == 1.0);
  CHECK(!back->constraints[1].constrained);
  CHECK(back->constraints[1].net[0].empty());  // blended from its given ribbon
  CHECK(samples::distance(back->surface.points, plain->surface.points) == 0.0);

  // A side whose alpha varies, or that is sheared, has no multiplier ...
  PatchModel varying = model;
  setControlValues(varying, *plain, 1, 0.5, 1.4, 0.0, 0);
  const auto v = evaluated(varying, settings);
  CHECK(!multiplier(v->constraints[1]).has_value());
  CHECK(multiplier(v->constraints[0]) == 1.0);
  PatchModel sheared = model;
  setConstantScalars(sheared, *plain, 1.2, 0.05);
  const auto s = evaluated(sheared, settings);
  for (const Evaluation::Constraint& c : s->constraints) CHECK(!multiplier(c).has_value());
  // ... until it is given one, which replaces what it had.
  std::vector<std::optional<double>> values(4);
  values[1] = 0.8;
  setMultipliers(varying, *v, values);
  const auto replaced = evaluated(varying, settings);
  CHECK(multiplier(replaced->constraints[1]) == 0.8);
  CHECK(replaced->constraints[1].betaRange == std::array<double, 2>{0.0, 0.0});

  // "alpha (all)" without shear is the same multiplier on every side.
  PatchModel all = model, each = model;
  setConstantScalars(all, *plain, 1.3, 0.0);
  setMultipliers(each, *plain, {1.3, 1.3, 1.3, 1.3});
  CHECK(all.constraints == each.constraints);
  const auto everywhere = evaluated(all, settings);
  for (const Evaluation::Constraint& c : everywhere->constraints) CHECK(multiplier(c) == 1.3);
}

TEST_CASE("ribbon multipliers: what cannot be set is an error that changes nothing") {
  PatchModel model = samples::load("patch-1.mgbs");
  const Settings settings = samples::settingsFor(PatchType::CurvedDomainGBS);
  const auto e = evaluated(model, settings);
  const PatchModel before = model;
  using Values = std::vector<std::optional<double>>;
  for (const Values& values : {Values{1.5, 1.5, 1.5}, Values{1.5, 1.5, 1.5, 1.5, 1.5}, Values{1.5, 0.0, 1.5, 1.5},
                               Values{1.5, -2.0, std::nullopt, std::nullopt},
                               Values{1.5, std::nan(""), std::nullopt, std::nullopt},
                               Values{1.5, std::numeric_limits<double>::infinity(), std::nullopt, std::nullopt}}) {
    CHECK_THROWS_AS(setMultipliers(model, *e, values), af::Error);
    CHECK(model.constraints == before.constraints);
    CHECK(model.constraintStructure == before.constraintStructure);
  }
  // Nothing to set is no error, and no change of the functions.
  setMultipliers(model, *e, Values(4));
  CHECK(evaluated(model, settings)->surface.points == e->surface.points);

  // Ribbons of three rows cannot be constrained, and have no multiplier.
  PatchModel rows3 = samples::load("cagd86.gbp");
  REQUIRE(rows3.loops[0][0].rows.size() == 3);
  const auto unavailable = evaluated(rows3, settings);
  REQUIRE(!unavailable->constraints.empty());
  for (const Evaluation::Constraint& c : unavailable->constraints) {
    CHECK(!c.unavailable.empty());
    CHECK(!multiplier(c).has_value());
  }
  Values first(unavailable->constraints.size());
  first[0] = 1.5;
  CHECK_THROWS_AS(setMultipliers(rows3, *unavailable, first), af::Error);
  // The types over a polygonal domain have none.
  const auto polygonal = evaluated(model, samples::settingsFor(PatchType::SideBased));
  CHECK_THROWS_AS(setMultipliers(model, *polygonal, Values(4)), af::Error);
}

TEST_CASE("implicit parameters: the caps of a reversed parabola, blended or the note's") {
  // The default is the library's: blended.
  CHECK(Settings().implicitReversedCap == Settings::ImplicitReversedCap::Blend);
  CHECK(SurfGBS::InputParams().implicit_reversed_cap == libcdgbs::SimpleDomain::ReversedCap::Blend);
  // (All have sides that curve out of the domain.)
  for (const char* file : {"patch-1.mgbs", "pd-pocket.mgbs", "DoubleVB.gbs"}) {
    INFO(std::string(file));
    const PatchModel model = samples::load(file);
    Settings settings = samples::settingsFor(PatchType::CurvedDomainGBS, 8);
    settings.localParameters = Settings::LocalParameters::Implicit;
    const auto blend = Evaluator().evaluate(model, settings);
    REQUIRE(blend->implicitParameters.has_value());
    REQUIRE(blend->implicitParameters->applied);
    REQUIRE(blend->simpleDomain.has_value());
    const auto& sides = blend->simpleDomain->sides;
    CHECK(std::any_of(sides.begin(), sides.end(), [](const auto& side) { return side.reversed; }));
    const double size = sizeOf(*blend);
    Settings changed = settings;
    changed.implicitReversedCap = Settings::ImplicitReversedCap::Sinus;
    CHECK(changed != settings);
    const auto sinus = Evaluator().evaluate(model, changed);
    REQUIRE(sinus->implicitParameters.has_value());
    CHECK(sinus->implicitParameters->applied);
    // Each is the library's patch with that cap, and they are two patches over one domain.
    SurfGBS::InputParams params;
    params.implicit_parameters = true;
    CHECK(samples::distance(blend->surface.points, reference(samples::path(file), settings.resolution, params, {}).points) < 1e-9 * size);
    params.implicit_reversed_cap = libcdgbs::SimpleDomain::ReversedCap::Sinus;
    CHECK(samples::distance(sinus->surface.points, reference(samples::path(file), settings.resolution, params, {}).points) < 1e-9 * size);
    REQUIRE(sinus->surface.points.size() == blend->surface.points.size());
    CHECK(samples::distance(sinus->surface.points, blend->surface.points) > 1e-6 * size);
    CHECK(sinus->domain == blend->domain);
    // Without reversed parabolas the cap has nothing to say; nor has it with the harmonic parameters.
    Settings straight = settings, straightSinus = changed;
    straight.simpleDomainMinReverseBulge = straightSinus.simpleDomainMinReverseBulge = Settings::kMaxMinBulge;
    CHECK(samples::distance(Evaluator().evaluate(model, straight)->surface.points, Evaluator().evaluate(model, straightSinus)->surface.points) == 0);
    Settings harmonic = samples::settingsFor(PatchType::CurvedDomainGBS, 8), harmonicSinus = harmonic;
    harmonicSinus.implicitReversedCap = Settings::ImplicitReversedCap::Sinus;
    CHECK(samples::distance(Evaluator().evaluate(model, harmonic)->surface.points, Evaluator().evaluate(model, harmonicSinus)->surface.points) == 0);
  }
}

TEST_CASE("implicit parameters: the overlap of the caps of a reversed parabola, and the seam of its distance") {
  using Overlap = Settings::ImplicitReversedOverlap;
  using Seam = Settings::ImplicitReversedSeam;
  using LibSeam = libcdgbs::SimpleDomain::ReversedSeam;
  // The defaults are the library's: by the normals; a band of 6 degrees; the power, where it is chosen, 4.
  CHECK(Settings().implicitReversedOverlap == Overlap::Normals);
  CHECK(SurfGBS::InputParams().implicit_reversed_overlap == libcdgbs::SimpleDomain::ReversedOverlap::Normals);
  CHECK(Settings().implicitReversedSeam == Seam::Band);
  CHECK(SurfGBS::InputParams().implicit_reversed_seam == LibSeam::Band);
  CHECK(Settings().implicitSeamBand == 6.0);
  CHECK(SurfGBS::InputParams().implicit_reversed_band == 6.0);
  CHECK(Settings().implicitDeltaPower == 4);
  CHECK(SurfGBS::InputParams().implicit_reversed_delta_power == 4);
  for (const char* file : {"patch-1.mgbs", "pd-pocket.mgbs", "DoubleVB.gbs"}) {
    INFO(std::string(file));
    const PatchModel model = samples::load(file);
    Settings settings = samples::settingsFor(PatchType::CurvedDomainGBS, 8);
    settings.localParameters = Settings::LocalParameters::Implicit;
    const auto base = Evaluator().evaluate(model, settings);
    REQUIRE(base->implicitParameters.has_value());
    REQUIRE(base->implicitParameters->applied);
    const double size = sizeOf(*base);
    // Each setting gives the patch the library makes with its parameter.
    struct Case {
      const char* name;
      void (*set)(Settings&);
      void (*library)(SurfGBS::InputParams&);
    };
    const Case cases[] = {
        {"overlap by quarters", [](Settings& s) { s.implicitReversedOverlap = Overlap::Quarters; },
         [](SurfGBS::InputParams& p) { p.implicit_reversed_overlap = libcdgbs::SimpleDomain::ReversedOverlap::Quarters; }},
        {"a band of 40 degrees", [](Settings& s) { s.implicitSeamBand = 40; }, [](SurfGBS::InputParams& p) { p.implicit_reversed_band = 40; }},
        // (Beyond the range: the nearer end of it.)
        {"a band of 300 degrees, taken as 90", [](Settings& s) { s.implicitSeamBand = 300; }, [](SurfGBS::InputParams& p) { p.implicit_reversed_band = 90; }},
        {"power 4",
         [](Settings& s) { s.implicitReversedSeam = Seam::Power; },
         [](SurfGBS::InputParams& p) { p.implicit_reversed_seam = LibSeam::Power; }},
        {"power 2",
         [](Settings& s) {
           s.implicitReversedSeam = Seam::Power;
           s.implicitDeltaPower = 2;
         },
         [](SurfGBS::InputParams& p) {
           p.implicit_reversed_seam = LibSeam::Power;
           p.implicit_reversed_delta_power = 2;
         }},
        // (Beyond the range, and odd: the nearest of 2, 4, 6, 8, the even one above.)
        {"power 11, taken as 8",
         [](Settings& s) {
           s.implicitReversedSeam = Seam::Power;
           s.implicitDeltaPower = 11;
         },
         [](SurfGBS::InputParams& p) {
           p.implicit_reversed_seam = LibSeam::Power;
           p.implicit_reversed_delta_power = 8;
         }},
        {"power 5, taken as 6",
         [](Settings& s) {
           s.implicitReversedSeam = Seam::Power;
           s.implicitDeltaPower = 5;
         },
         [](SurfGBS::InputParams& p) {
           p.implicit_reversed_seam = LibSeam::Power;
           p.implicit_reversed_delta_power = 6;
         }},
        {"the note's: sinus caps, by quarters, power 2",
         [](Settings& s) {
           s.implicitReversedCap = Settings::ImplicitReversedCap::Sinus;
           s.implicitReversedOverlap = Overlap::Quarters;
           s.implicitReversedSeam = Seam::Power;
           s.implicitDeltaPower = 2;
         },
         [](SurfGBS::InputParams& p) {
           p.implicit_reversed_cap = libcdgbs::SimpleDomain::ReversedCap::Sinus;
           p.implicit_reversed_overlap = libcdgbs::SimpleDomain::ReversedOverlap::Quarters;
           p.implicit_reversed_seam = LibSeam::Power;
           p.implicit_reversed_delta_power = 2;
         }},
    };
    for (const Case& c : cases) {
      INFO(std::string(c.name));
      Settings changed = settings;
      c.set(changed);
      CHECK(changed != settings);
      const auto e = Evaluator().evaluate(model, changed);
      REQUIRE(e->implicitParameters.has_value());
      CHECK(e->implicitParameters->applied);
      SurfGBS::InputParams params;
      params.implicit_parameters = true;
      c.library(params);
      const Reference expected = reference(samples::path(file), settings.resolution, params, {});
      REQUIRE(e->surface.points.size() == expected.points.size());
      CHECK(samples::distance(e->surface.points, expected.points) < 1e-9 * size);
    }
    // The note's distance (the power 2) is another patch than the band's: the caps of these sides
    // reach into the domain. With the band the power has nothing to say, nor the band with the power.
    Settings two = settings, idle = settings;
    two.implicitReversedSeam = Seam::Power;
    two.implicitDeltaPower = 2;
    CHECK(samples::distance(Evaluator().evaluate(model, two)->surface.points, base->surface.points) > 1e-7 * size);
    idle.implicitDeltaPower = 8;
    CHECK(samples::distance(Evaluator().evaluate(model, idle)->surface.points, base->surface.points) == 0);
    Settings wide = two;
    wide.implicitSeamBand = 60;
    CHECK(samples::distance(Evaluator().evaluate(model, wide)->surface.points, Evaluator().evaluate(model, two)->surface.points) == 0);
    // Without reversed parabolas neither has anything to say.
    Settings straight = settings, other = settings;
    straight.simpleDomainMinReverseBulge = other.simpleDomainMinReverseBulge = Settings::kMaxMinBulge;
    other.implicitReversedOverlap = Overlap::Quarters;
    other.implicitReversedSeam = Seam::Power;
    other.implicitDeltaPower = 2;
    CHECK(samples::distance(Evaluator().evaluate(model, straight)->surface.points, Evaluator().evaluate(model, other)->surface.points) == 0);
  }
}

TEST_CASE("implicit parameters: the reversed parabolas straightened") {
  using Reversed = Settings::ImplicitReversedDistance;
  using LibReversed = libcdgbs::SimpleDomain::ReversedDistance;
  // The defaults are the library's: the capped distance; a reach of 0.75.
  CHECK(Settings().implicitReversedDistance == Reversed::Capped);
  CHECK(SurfGBS::InputParams().implicit_reversed_distance == LibReversed::Capped);
  CHECK(Settings().implicitReversedReach == 0.75);
  CHECK(SurfGBS::InputParams().implicit_reversed_reach == 0.75);
  for (const char* file : {"patch-1.mgbs", "pd-pocket.mgbs", "DoubleVB.gbs"}) {
    INFO(std::string(file));
    const PatchModel model = samples::load(file);
    Settings settings = samples::settingsFor(PatchType::CurvedDomainGBS, 8);
    settings.localParameters = Settings::LocalParameters::Implicit;
    const auto base = Evaluator().evaluate(model, settings);
    REQUIRE(base->implicitParameters.has_value());
    REQUIRE(base->implicitParameters->applied);
    const double size = sizeOf(*base);
    // Each setting gives the patch the library makes with its parameter.
    struct Case {
      const char* name;
      void (*set)(Settings&);
      void (*library)(SurfGBS::InputParams&);
    };
    const Case cases[] = {
        {"straightened", [](Settings& s) { s.implicitReversedDistance = Reversed::Straightened; },
         [](SurfGBS::InputParams& p) { p.implicit_reversed_distance = LibReversed::Straightened; }},
        {"a reach of 0.3",
         [](Settings& s) {
           s.implicitReversedDistance = Reversed::Straightened;
           s.implicitReversedReach = 0.3;
         },
         [](SurfGBS::InputParams& p) {
           p.implicit_reversed_distance = LibReversed::Straightened;
           p.implicit_reversed_reach = 0.3;
         }},
        {"continued with the curvature faded",
         [](Settings& s) {
           s.implicitReversedDistance = Reversed::Straightened;
           s.implicitReversedContinuation = Settings::ImplicitReversedContinuation::Faded;
         },
         [](SurfGBS::InputParams& p) {
           p.implicit_reversed_distance = LibReversed::Straightened;
           p.implicit_reversed_continuation = libcdgbs::SimpleDomain::ReversedContinuation::Faded;
         }},
        // (Beyond the range: the nearer end of it.)
        {"a reach of 100, taken as 10",
         [](Settings& s) {
           s.implicitReversedDistance = Reversed::Straightened;
           s.implicitReversedReach = 100;
         },
         [](SurfGBS::InputParams& p) {
           p.implicit_reversed_distance = LibReversed::Straightened;
           p.implicit_reversed_reach = 10;
         }},
    };
    std::shared_ptr<const Evaluation> straightened;
    for (const Case& c : cases) {
      INFO(std::string(c.name));
      Settings changed = settings;
      c.set(changed);
      CHECK(changed != settings);
      const auto e = Evaluator().evaluate(model, changed);
      REQUIRE(e->implicitParameters.has_value());
      CHECK(e->implicitParameters->applied);
      if (!straightened) straightened = e;
      SurfGBS::InputParams params;
      params.implicit_parameters = true;
      c.library(params);
      const Reference expected = reference(samples::path(file), settings.resolution, params, {});
      REQUIRE(e->surface.points.size() == expected.points.size());
      CHECK(samples::distance(e->surface.points, expected.points) < 1e-9 * size);
    }
    REQUIRE(straightened);
    // Another patch than with the capped distance, and than with another reach.
    CHECK(samples::distance(straightened->surface.points, base->surface.points) > 1e-7 * size);
    Settings on = settings;
    on.implicitReversedDistance = Reversed::Straightened;
    Settings near = on;
    near.implicitReversedReach = 0.3;
    Settings faded = settings;
    faded.implicitReversedDistance = Reversed::Straightened;
    faded.implicitReversedContinuation = Settings::ImplicitReversedContinuation::Faded;
    CHECK(Settings().implicitReversedContinuation == Settings::ImplicitReversedContinuation::Tangent);
    CHECK(samples::distance(Evaluator().evaluate(model, faded)->surface.points, straightened->surface.points) > 1e-9 * size);
    CHECK(samples::distance(Evaluator().evaluate(model, near)->surface.points, straightened->surface.points) > 1e-7 * size);
    // With the capped distance the reach has nothing to say; nor have the options of the capped
    // distance with the straightened one (nor is the domain repaired for zone nodes then).
    Settings idle = settings;
    idle.implicitReversedReach = 2.0;
    CHECK(samples::distance(Evaluator().evaluate(model, idle)->surface.points, base->surface.points) == 0);
    Settings note = on;
    note.implicitReversedCap = Settings::ImplicitReversedCap::Sinus;
    note.implicitReversedOverlap = Settings::ImplicitReversedOverlap::Quarters;
    note.implicitReversedSeam = Settings::ImplicitReversedSeam::Power;
    note.implicitDeltaPower = 2;
    note.implicitSeamBand = 40;
    const auto noted = Evaluator().evaluate(model, note);
    CHECK(samples::distance(noted->surface.points, straightened->surface.points) == 0);
    REQUIRE(noted->simpleDomain.has_value());
    CHECK(noted->simpleDomain->repairs.size() == straightened->simpleDomain->repairs.size());
    // Without reversed parabolas it has nothing to say.
    Settings straight = settings, other = on;
    straight.simpleDomainMinReverseBulge = other.simpleDomainMinReverseBulge = Settings::kMaxMinBulge;
    CHECK(samples::distance(Evaluator().evaluate(model, straight)->surface.points, Evaluator().evaluate(model, other)->surface.points) == 0);
    // The sectors: a parabola has the arc and the two caps (one that bulges in, what is behind
    // its chord as well), and none of the sectors of the capped distance; a reversed one has its
    // borders as polygons.
    {
      using Zone = Evaluation::DistanceZone;
      REQUIRE(straightened->simpleDomain.has_value());
      std::vector<af::Vec2> at = straightened->domain;
      af::Vec2 low = at.front(), high = at.front();
      for (const af::Vec2& p : at) {
        low = low.cwiseMin(p);
        high = high.cwiseMax(p);
      }
      for (int k = 0; k < 24; ++k) {
        const double angle = 2 * M_PI * (k + 0.5) / 24;
        at.push_back((low + high) / 2 + 0.9 * af::Vec2((high - low).x() * std::cos(angle), (high - low).y() * std::sin(angle)));
      }
      std::size_t strange = 0, polygons = 0, capped = 0;
      for (int i = 0; i < straightened->sides(0); ++i) {
        if (!straightened->simpleDomain->sides[std::size_t(i)].parabola) continue;
        for (const Zone zone : straightened->distanceZones(0, i, at))
          strange += !(zone == Zone::Arc || zone == Zone::StartCap || zone == Zone::EndCap || zone == Zone::Behind);
        for (const Zone zone : base->distanceZones(0, i, at))
          capped += zone == Zone::StartInner || zone == Zone::StartOuter || zone == Zone::EndInner || zone == Zone::EndOuter || zone == Zone::Overlap;
        std::size_t segments = 0;
        for (const auto& separator : straightened->zoneSeparators(0, i)) {
          segments += separator.kind == Evaluation::ZoneSeparator::Kind::Segment;
          CHECK(separator.direction.norm() == doctest::Approx(1.0));
        }
        polygons += segments > 100;
      }
      CHECK(strange == 0);
      CHECK(capped > 0);
      CHECK(polygons > 0);
    }
  }
}

TEST_CASE("implicit parameters: the distance from a straight side, smooth or from the segment") {
  // The default is the library's: the smooth one.
  CHECK(Settings().implicitSmoothLines);
  CHECK(SurfGBS::InputParams().implicit_line_distance == libcdgbs::SimpleDomain::LineDistance::Smooth);
  // (All have straight sides and corners of more than a quarter turn.)
  for (const char* file : {"patch-1.mgbs", "pd-pocket.mgbs", "DoubleVB.gbs", "VShape_hole.mgbs"}) {
    INFO(std::string(file));
    const PatchModel model = samples::load(file);
    Settings settings = samples::settingsFor(PatchType::CurvedDomainGBS, 8);
    settings.localParameters = Settings::LocalParameters::Implicit;
    // (The sides that curve out a little as the straight lines they nearly are: it is those this is about.)
    settings.simpleDomainMinReverseBulge = Settings::kMaxMinBulge;
    const auto smooth = Evaluator().evaluate(model, settings);
    REQUIRE(smooth->implicitParameters.has_value());
    REQUIRE(smooth->implicitParameters->applied);
    const double size = sizeOf(*smooth);
    Settings changed = settings;
    changed.implicitSmoothLines = false;
    CHECK(changed != settings);
    const auto segment = Evaluator().evaluate(model, changed);
    REQUIRE(segment->implicitParameters.has_value());
    CHECK(segment->implicitParameters->applied);
    // Each is the library's patch with that distance ...
    SurfGBS::InputParams params;
    params.implicit_parameters = true;
    params.simple_domain_min_reverse_bulge = Settings::kMaxMinBulge;
    CHECK(samples::distance(smooth->surface.points, reference(samples::path(file), settings.resolution, params, {}).points) <
          1e-9 * size);
    params.implicit_line_distance = libcdgbs::SimpleDomain::LineDistance::Segment;
    CHECK(samples::distance(segment->surface.points, reference(samples::path(file), settings.resolution, params, {}).points) <
          1e-9 * size);
    // ... and they are two patches, over the same domain.
    REQUIRE(segment->surface.points.size() == smooth->surface.points.size());
    CHECK(samples::distance(segment->surface.points, smooth->surface.points) > 1e-6 * size);
    CHECK(segment->domain == smooth->domain);
    // The same evaluator, given the changed setting, computes the parameters anew.
    Evaluator again;
    again.evaluate(model, settings);
    CHECK(samples::distance(again.evaluate(model, changed)->surface.points, segment->surface.points) < 1e-12 * size);
    // With the harmonic parameters the setting changes nothing.
    Settings harmonic = samples::settingsFor(PatchType::CurvedDomainGBS, 8), other = harmonic;
    other.implicitSmoothLines = false;
    CHECK(samples::distance(Evaluator().evaluate(model, harmonic)->surface.points,
                            Evaluator().evaluate(model, other)->surface.points) == 0.0);
  }
}

TEST_CASE("implicit parameters: the smoothness orders of the blends") {
  // The defaults are the library's.
  {
    const Settings s;
    const SurfGBS::InputParams p;
    CHECK(s.implicitLineOrder == p.implicit_line_blend_order);
    CHECK(s.implicitParabolaOrder == p.implicit_parabola_blend_order);
    CHECK(s.implicitCutFadeOrder == p.implicit_cut_fade_order);
    CHECK(s.implicitLineOrder == 2);
    CHECK(s.implicitParabolaOrder == 2);
    CHECK(s.implicitCutFadeOrder == 1);
  }
  struct Case {
    const char* name;
    void (*set)(Settings&);
    void (*library)(SurfGBS::InputParams&);
  };
  const Case cases[] = {
      {"line order 1", [](Settings& s) { s.implicitLineOrder = 1; }, [](SurfGBS::InputParams& p) { p.implicit_line_blend_order = 1; }},
      {"line order 4", [](Settings& s) { s.implicitLineOrder = 4; }, [](SurfGBS::InputParams& p) { p.implicit_line_blend_order = 4; }},
      {"parabola order 1", [](Settings& s) { s.implicitParabolaOrder = 1; },
       [](SurfGBS::InputParams& p) { p.implicit_parabola_blend_order = 1; }},
      {"parabola order 5", [](Settings& s) { s.implicitParabolaOrder = 5; },
       [](SurfGBS::InputParams& p) { p.implicit_parabola_blend_order = 5; }},
      {"cut fade order 3",
       [](Settings& s) {
         s.implicitCutFade = 0.9;
         s.implicitCutFadeOrder = 3;
       },
       [](SurfGBS::InputParams& p) {
         p.implicit_cut_fade = 0.9;
         p.implicit_cut_fade_order = 3;
       }},
      {"corners by angle", [](Settings& s) { s.implicitCornerAngles = true; },
       [](SurfGBS::InputParams& p) { p.implicit_angle_weighted_corners = true; }},
      // (Beyond the range: the nearest end of it.)
      {"line order 9, taken as 6", [](Settings& s) { s.implicitLineOrder = 9; },
       [](SurfGBS::InputParams& p) { p.implicit_line_blend_order = 6; }},
      {"cut fade order 0, taken as 1",
       [](Settings& s) {
         s.implicitCutFade = 0.9;
         s.implicitCutFadeOrder = 0;
       },
       [](SurfGBS::InputParams& p) { p.implicit_cut_fade = 0.9; }},
  };
  for (const char* file : {"patch-1.mgbs", "pd-pocket.mgbs", "DoubleVB.gbs"}) {
    INFO(std::string(file));
    const PatchModel model = samples::load(file);
    Settings settings = samples::settingsFor(PatchType::CurvedDomainGBS, 8);
    settings.localParameters = Settings::LocalParameters::Implicit;
    // (The sides that curve out a little as the straight lines they nearly are: it is those this is about.)
    settings.simpleDomainMinReverseBulge = Settings::kMaxMinBulge;
    const auto base = Evaluator().evaluate(model, settings);
    REQUIRE(base->implicitParameters.has_value());
    REQUIRE(base->implicitParameters->applied);
    const double size = sizeOf(*base);
    for (const Case& c : cases) {
      INFO(std::string(c.name));
      Settings changed = settings;
      c.set(changed);
      CHECK(changed != settings);
      const auto e = Evaluator().evaluate(model, changed);
      REQUIRE(e->implicitParameters.has_value());
      CHECK(e->implicitParameters->applied);
      SurfGBS::InputParams params;
      params.implicit_parameters = true;
      params.simple_domain_min_reverse_bulge = Settings::kMaxMinBulge;
      c.library(params);
      const Reference expected = reference(samples::path(file), settings.resolution, params, {});
      REQUIRE(e->surface.points.size() == expected.points.size());
      CHECK(samples::distance(e->surface.points, expected.points) < 1e-9 * size);
    }
    // The line order makes another patch where the domain reaches beyond the ends of straight sides.
    Settings other = settings;
    other.implicitLineOrder = 4;
    CHECK(samples::distance(Evaluator().evaluate(model, other)->surface.points, base->surface.points) > 1e-7 * size);
    // With the harmonic parameters no order changes anything.
    Settings harmonic = samples::settingsFor(PatchType::CurvedDomainGBS, 8), orders = harmonic;
    orders.implicitLineOrder = 5;
    orders.implicitParabolaOrder = 1;
    orders.implicitCutFadeOrder = 4;
    CHECK(samples::distance(Evaluator().evaluate(model, harmonic)->surface.points,
                            Evaluator().evaluate(model, orders)->surface.points) == 0.0);
  }
}

TEST_CASE("sides merged C2 are evaluated like any others") {
  for (const char* file : {"pd-pocket.mgbs", "threeloops.mlp"}) {
    INFO(std::string(file));
    PatchModel c1 = samples::loadRaw(file), c2 = c1;
    REQUIRE(mergeSmoothCorners(c1, nullptr, kMergeAngleDefault, 1) > 0);
    REQUIRE(mergeSmoothCorners(c2, nullptr, kMergeAngleDefault, 2) > 0);
    REQUIRE(c1.loops.size() == c2.loops.size());
    for (const bool implicit : {false, true}) {
      CAPTURE(implicit);
      Settings settings = samples::settingsFor(PatchType::CurvedDomainGBS, 8);
      if (implicit) settings.localParameters = Settings::LocalParameters::Implicit;
      const auto first = Evaluator().evaluate(c1, settings);
      const auto second = Evaluator().evaluate(c2, settings);
      REQUIRE(first->surface.points.size() > 30);
      REQUIRE(second->surface.points.size() > 30);
      const double size = sizeOf(*first);
      bool finite = true;
      for (const af::Vec3& p : second->surface.points) finite = finite && std::isfinite(p.x()) && std::isfinite(p.y()) && std::isfinite(p.z());
      CHECK(finite);
      CHECK(second->warning.find("failed") == std::string::npos);
      // The same patch but for the joints: near the C1 one, and not it.
      // (Point by point from the nearest point of the other: the two
      // domains are meshed apart, their vertices do not correspond.)
      double apart = 0.0;
      for (const af::Vec3& p : second->surface.points) {
        double nearest = std::numeric_limits<double>::max();
        for (const af::Vec3& q : first->surface.points) nearest = std::min(nearest, (p - q).norm());
        apart = std::max(apart, nearest);
      }
      CAPTURE(apart);
      CHECK(apart < 0.05 * size);
      // And it is the patch libcdgbs makes of the file with C2 joints.  (As
      // direct::prepare does it, but for the edge length: the resolution
      // stands for the mean length of the sides as they are merged, per
      // side of the file, and the C2 form has moved them a little.)
      {
        const Quiet quiet;
        SurfGBS::InputParams params;
        params.merge_continuity = 2;
        params.implicit_parameters = implicit;
        params.deform_value = 0.5;
        params.global_inner_loop_scale = 0.0;
        SurfGBS merged, plain;
        REQUIRE(direct::read(merged, samples::path(file), params));
        SurfGBS::InputParams unmerged;
        unmerged.merge_smooth_corners = false;
        REQUIRE(direct::read(plain, samples::path(file), unmerged));
        double length = 0;
        std::size_t count = 0;
        for (const auto& loop : merged.ribbons)
          for (const auto& ribbon : loop) {
            Geometry::PointVector row;
            for (std::size_t c = 0; c < ribbon.numControlPoints()[0]; ++c) row.push_back(ribbon.controlPoint(c, 0));
            length += Geometry::BSCurve(ribbon.basisU().degree(), ribbon.basisU().knots(), row).arcLength(0, 1);
          }
        for (const auto& loop : plain.ribbons) count += loop.size();
        params.target_length = length / double(count) / settings.resolution;
        SurfGBS surf;
        REQUIRE(direct::read(surf, samples::path(file), params));
        surf.compute_domain_boundary();
        for (auto& loop : surf.domain_boundary_curves)
          for (auto& side : loop)
            for (Eigen::Vector3d& p : side) p = p.cast<float>().cast<double>();
        surf.compute_domain_mesh();
        REQUIRE(surf.compute_local_parameters());
        surf.compute_blend_functions();
        REQUIRE(surf.evaluate_mesh(surf.meshSurface, true, SurfGBS::GBS));
        const std::vector<af::Vec3> expected = direct::surfacePoints(surf);
        REQUIRE(second->surface.points.size() == expected.size());
        CHECK(samples::distance(second->surface.points, expected) < 1e-9 * size);
      }
      CHECK((second->surface.points.size() != first->surface.points.size() ||
             samples::distance(first->surface.points, second->surface.points) > 1e-9 * size));
    }
  }
}

TEST_CASE("a patch whose ribbons were made compatible at the corners is evaluated like any other") {
  for (const char* file : {"patch-1.mgbs", "pd-pocket.mgbs", "DoubleVB.gbs"}) {
    INFO(std::string(file));
    const PatchModel given = samples::load(file);
    Settings settings = samples::settingsFor(PatchType::CurvedDomainGBS, 8);
    const auto before = Evaluator().evaluate(given, settings);
    for (const bool derivatives : {false, true}) {
      CAPTURE(derivatives);
      PatchModel model = given;
      const CornerReport done = compatibleCorners(model, true, derivatives);
      const auto after = Evaluator().evaluate(model, settings);
      REQUIRE(after->surface.points.size() > 30);
      bool finite = true;
      for (const af::Vec3& p : after->surface.points) finite = finite && p.allFinite();
      CHECK(finite);
      if (after->surface.points.size() != before->surface.points.size()) continue;
      const double apart = samples::distance(after->surface.points, before->surface.points);
      // Near the patch of the file; and the file's own patch where its ribbons agreed already
      // (DoubleVB, to the digits it is written with).
      CHECK(apart < 0.1 * sizeOf(*before));
      if (done.twistGap > 1e-3 || (derivatives && done.derivativeGap > 1e-3)) CHECK(apart > 1e-9 * sizeOf(*before));
      else CHECK(apart < 1e-5 * sizeOf(*before));
    }
  }
}

// --- Writing files ---------------------------------------------------------------

namespace {

// `model` as a file reads: the cross-degree in effect where none is stored,
// and nothing of what the formats do not hold.
PatchModel asWritten(PatchModel model) {
  for (auto& loop : model.loops)
    for (Side& side : loop) {
      side.crossDegree = crossDegreeOf(side);
      side.segments = 1;
      side.multiplier = 1.0;
      side.handler.reset();
    }
  model.net.reset();
  model.spatch.reset();
  model.midpoint.reset();
  model.templatePoints.clear();
  model.templateStructure = 0;
  return model;
}

// The numbers of the lines of a text.
std::vector<std::vector<double>> numberLines(const std::string& text) {
  std::vector<std::vector<double>> lines;
  std::istringstream in(text);
  for (std::string line; std::getline(in, line);) {
    std::istringstream numbers(line);
    auto& values = lines.emplace_back();
    for (double x; numbers >> x;) values.push_back(x);
  }
  return lines;
}

}  // namespace

TEST_CASE("writing: the formats, and what they cannot hold") {
  for (const char* format : {"gbs", "mgbs", "ngbs"}) CHECK(isSaveFormat(format));
  for (const char* format : {"", "lop", "gbp", "cgb", "mlp", "dom", "MGBS", ".mgbs"}) CHECK_FALSE(isSaveFormat(format));
  const PatchModel ribbons = samples::load("patch-1.mgbs");
  CHECK_THROWS_AS(save(ribbons, "cgb"), af::Error);
  // Boundary curves without ribbons; an S-patch.
  for (const char* file : {"cagd86.lop", "cagd86.sp"})
    for (const char* format : {"gbs", "mgbs", "ngbs"}) CHECK_THROWS_AS(save(samples::load(file), format), af::Error);
  // Holes, for the format of one loop; a closed side, for the formats without.
  CHECK_THROWS_AS(save(samples::loadRaw("threeloops.mlp"), "gbs"), af::Error);
  const PatchModel closed = samples::load("VShape_hole.mgbs");
  REQUIRE(closed.loops[1].size() == 1);
  REQUIRE(closed.loops[1][0].closed);
  CHECK_THROWS_AS(save(closed, "ngbs"), af::Error);
  CHECK_THROWS_AS(save(closed, "gbs"), af::Error);
  CHECK_NOTHROW(save(closed, "mgbs"));
  // A model that is not one.
  PatchModel broken = ribbons;
  broken.loops[0][1].rows[1].pop_back();
  for (const char* format : {"gbs", "mgbs", "ngbs"}) CHECK_THROWS_AS(save(broken, format), af::Error);
}

TEST_CASE("writing: a file reads as the model it was written from, here and in libcdgbs") {
  for (const char* file : kTwoRowFiles)
    for (const bool merge : {false, true})
      for (const char* format : {"mgbs", "gbs", "ngbs"}) {
        INFO(std::string(file));
        CAPTURE(merge);
        CAPTURE(std::string(format));
        const PatchModel model = merge ? samples::load(file) : samples::loadRaw(file);
        bool closed = false;
        for (const auto& loop : model.loops) closed = closed || loop[0].closed;
        if ((std::string(format) == "gbs" && model.loops.size() > 1) || (std::string(format) != "mgbs" && closed)) {
          CHECK_THROWS_AS(save(model, format), af::Error);
          continue;
        }
        const std::string text = save(model, format);
        const PatchModel back = load(text, format);
        CHECK(back == asWritten(model));
        // (Nothing is merged in what was written: the merged sides are B-splines.)
        PatchModel again = back;
        if (merge) CHECK(mergeSmoothCorners(again) == 0);

        // libcdgbs reads the same ribbons.
        const TemporaryFile temporary(std::string("patch-export-test.") + format, text);
        const Quiet quiet;
        SurfGBS::InputParams params;
        params.merge_smooth_corners = false;
        SurfGBS surf;
        const std::string name = format;
        REQUIRE((name == "mgbs" ? surf.readMGBS(temporary.path, params)
                 : name == "gbs" ? surf.readGBS(temporary.path, params) : surf.readNGBS(temporary.path, params)));
        REQUIRE(surf.ribbons.size() == model.loops.size());
        for (std::size_t loop = 0; loop < model.loops.size(); ++loop) {
          REQUIRE(surf.ribbons[loop].size() == model.loops[loop].size());
          for (std::size_t i = 0; i < model.loops[loop].size(); ++i) {
            const Side& side = model.loops[loop][i];
            const SurfGBS::Ribbon& ribbon = surf.ribbons[loop][i];
            CHECK(std::size_t(side.degree) == ribbon.basisU().degree());
            CHECK(std::size_t(crossDegreeOf(side)) == surf.input_cross_degree(loop, i));
            REQUIRE(side.rows.size() == ribbon.numControlPoints()[1]);
            CHECK(surf.periodic_ribbon[loop] == side.closed);
            if (side.closed) {
              Geometry::DoubleVector knots;
              Geometry::PointVector points;
              SurfGBS::periodicRibbonData(ribbon, knots, points);
              REQUIRE(points.size() == side.rows.size() * side.rows[0].size());
              REQUIRE(knots.size() == side.knots.size());
              // (The reader brings the period to 1.)
              const double period = side.knots.back() - side.knots.front();
              for (std::size_t k = 0; k < knots.size(); ++k)
                CHECK((knots[k] - knots[0]) == doctest::Approx((side.knots[k] - side.knots[0]) / period).epsilon(1e-12));
              for (std::size_t row = 0; row < side.rows.size(); ++row)
                for (std::size_t column = 0; column < side.rows[row].size(); ++column)
                  CHECK((side.rows[row][column] - samples::vec(points[column * side.rows.size() + row])).norm() < 1e-9);
              continue;
            }
            CHECK(side.knots == ribbon.basisU().knots());
            REQUIRE(std::size_t(side.columns()) == ribbon.numControlPoints()[0]);
            for (std::size_t row = 0; row < side.rows.size(); ++row)
              for (std::size_t column = 0; column < side.rows[row].size(); ++column)
                CHECK(side.rows[row][column] == samples::vec(ribbon.controlPoint(column, row)));
          }
        }
      }
}

TEST_CASE("writing: a Generalized Bezier net keeps its central point in .gbs, other models get a mean") {
  const PatchModel net = samples::load("cagd86.gbp");
  REQUIRE(net.net.has_value());
  const auto lines = numberLines(save(net, "gbs"));
  REQUIRE(lines.size() > 6);
  CHECK(lines[4] == std::vector<double>{double(net.loops[0].size())});
  CHECK(lines[5] == std::vector<double>{net.net->center.x(), net.net->center.y(), net.net->center.z()});
  const PatchModel ribbons = samples::load("patch-1.mgbs");
  af::Vec3 mean = af::Vec3::Zero();
  std::size_t count = 0;
  for (const Side& side : ribbons.loops[0])
    for (const af::Vec3& p : side.rows.back()) {
      mean += p;
      ++count;
    }
  mean /= double(count);
  const auto other = numberLines(save(ribbons, "gbs"));
  REQUIRE(other.size() > 6);
  REQUIRE(other[5].size() == 3);
  CHECK((af::Vec3(other[5][0], other[5][1], other[5][2]) - mean).norm() < 1e-12 * mean.norm());
}

TEST_CASE("writing: .ngbs holds the scalar functions; .gbs and .mgbs the ribbons the patch is blended with") {
  for (const char* file : {"patch-1.mgbs", "pd-pocket.mgbs", "DoubleVB.gbs", "Pocket.cgb", "VShape.ngbs"})
    for (const auto form : {Settings::ConstraintForm::ExactG1, Settings::ConstraintForm::ApproxNG1}) {
      INFO(std::string(file));
      CAPTURE(int(form));
      PatchModel model = samples::load(file);
      Settings settings = samples::settingsFor(PatchType::CurvedDomainGBS, 8);
      settings.constraintForm = form;
      settings.ng1Refinements = 3;
      Evaluator evaluator;
      auto e = evaluator.evaluate(model, settings);
      const double size = sizeOf(*e);

      // Without scalar functions: the model itself, whatever the evaluation.
      CHECK(blendedModel(model, *e) == model);
      CHECK(blendedModel(model, Evaluation()) == model);

      // A multiplier on side 0, more freedom and other functions on side 1; the rest as given.
      std::vector<std::optional<double>> values(e->constraints.size());
      values[0] = 1.4;
      setMultipliers(model, *e, values);
      e = evaluator.evaluate(model, settings, Change::Interior);
      refineScalars(model, *e, 1);
      e = evaluator.evaluate(model, settings, Change::Interior);
      {
        const Evaluation::Constraint& c = e->constraints[1];
        const std::size_t index = innerVector(c);
        moveControlVector(model, *e, 1, index, scaled(c.vectors[index], 0.75));
        const bool merged = c.scalars.alpha.size() > 9 && std::string(file) == "pd-pocket.mgbs";
        setControlValues(model, *e, 1, 0.52, 1.15, merged ? 0.0 : 0.03);
      }
      e = evaluator.evaluate(model, settings, Change::Interior);
      REQUIRE(e->constraints.size() == sideCount(model));
      REQUIRE(e->constraints[0].constrained);
      REQUIRE(e->constraints[1].constrained);

      // .ngbs: the sides as they are, with the functions.
      {
        const std::string text = save(model, "ngbs");
        const PatchModel back = load(text, "ngbs");
        PatchModel sides = asWritten(model), backSides = back;
        sides.constraints.clear();
        backSides.constraints.clear();
        sides.constraintStructure = backSides.constraintStructure = 0;
        CHECK(backSides == sides);
        REQUIRE(back.constraints.size() == sideCount(model));
        CHECK(back.constraintStructure == sideStructure(back));
        for (std::size_t i = 0; i < back.constraints.size(); ++i) {
          CAPTURE(i);
          const bool given = i < model.constraints.size() && !model.constraints[i].empty();
          if (given) {
            CHECK(back.constraints[i] == model.constraints[i]);
            continue;
          }
          // alpha = 1, beta = 0, cubic, clamped on [0, 1].
          const Scalars& identity = back.constraints[i];
          CHECK(identity.degree == 3);
          REQUIRE(identity.knots.size() == identity.alpha.size() + 4);
          CHECK(identity.knots[3] == 0.0);
          CHECK(identity.knots[identity.alpha.size()] == 1.0);
          CHECK(std::all_of(identity.alpha.begin(), identity.alpha.end(), [](double a) { return a == 1.0; }));
          CHECK(std::all_of(identity.beta.begin(), identity.beta.end(), [](double b) { return b == 0.0; }));
        }
        // The same patch.  (Of sides merged at smooth corners a file does not say what they were
        // merged from -- Side::segments, by which their boundary is sampled --: the patch of
        // the model without that.)
        PatchModel unsegmented = model;
        for (auto& loop : unsegmented.loops)
          for (Side& side : loop) side.segments = 1;
        const auto expected = Evaluator().evaluate(unsegmented, settings);
        const auto again = Evaluator().evaluate(back, settings);
        CHECK(samples::distance(again->surface.points, expected->surface.points) < 1e-9 * size);
      }

      // The ribbons the patch is blended with, as a model without functions.
      const PatchModel blended = blendedModel(model, *e);
      CHECK(blended.constraints.empty());
      CHECK(blended.constraintStructure == 0);
      REQUIRE(blended.loops.size() == model.loops.size());
      std::size_t index = 0;
      for (std::size_t loop = 0; loop < model.loops.size(); ++loop) {
        REQUIRE(blended.loops[loop].size() == model.loops[loop].size());
        for (std::size_t i = 0; i < model.loops[loop].size(); ++i, ++index) {
          CAPTURE(index);
          const Side &given = model.loops[loop][i], &side = blended.loops[loop][i];
          const Evaluation::Constraint& c = e->constraints[index];
          if (!(c.constrained && c.built)) {
            CHECK_FALSE(c.blended.has_value());
            CHECK(side == given);
            continue;
          }
          REQUIRE(c.blended.has_value());
          CHECK(side.degree == c.degree);
          CHECK(side.columns() == c.columns);
          CHECK(side.crossDegree == crossDegreeOf(given));
          CHECK(side.rows.size() == 2);
          CHECK(side.rows[0] == c.net[0]);
          CHECK(side.rows[1] == c.net[1]);
          CHECK(side.segments == given.segments);
          // Its cross-derivative is alpha D + beta R_s of the given ribbon (exactly, in the exact form).
          const libcdgbs::RibbonScalars scalars = toLib(c.scalars);
          double worst = 0.0, boundary = 0.0;
          for (int k = 0; k <= 40; ++k) {
            const double s = k / 40.0;
            const RibbonFrame was = frameOf(given, s), is = frameOf(side, s);
            const af::Vec3 expected = scalars.alphaAt(s) * was.difference + scalars.betaAt(s) / crossDegreeOf(given) * was.derivative;
            worst = std::max(worst, (is.difference - expected).norm());
            boundary = std::max(boundary, (is.point - was.point).norm());
          }
          CHECK(boundary < 1e-10 * size);
          if (form == Settings::ConstraintForm::ExactG1) CHECK(worst < 1e-10 * size);
          else CHECK(worst < 2e-2 * size);
          if (index == 0) {
            // A multiplier: the degree and the knots of the ribbon, the second row scaled.
            CHECK(side.degree == given.degree);
            CHECK(side.knots == given.knots);
            for (std::size_t j = 0; j < side.rows[0].size(); ++j)
              CHECK((side.rows[1][j] - (given.rows[0][j] + 1.4 * (given.rows[1][j] - given.rows[0][j]))).norm() < 1e-10 * size);
          }
        }
      }
      // Evaluated without constraints it is blended with the same ribbons.  (The patch is the
      // same up to the mesh of its domain, which is made anew from the boundary curves as they
      // are now, with other knots: the vertices are not the same ones.)
      const auto plain = Evaluator().evaluate(blended, settings);
      CHECK(plain->constraints[0].constrained == false);
      const auto strips = plain->ribbonSurfaces(0.5, 9, 3), expectedStrips = e->ribbonSurfaces(0.5, 9, 3);
      REQUIRE(strips.size() == expectedStrips.size());
      for (std::size_t k = 0; k < strips.size(); ++k) {
        CAPTURE(k);
        CHECK(samples::distance(strips[k].points, expectedStrips[k].points) < 1e-9 * size);
      }
      double apart = 0.0;
      for (const af::Vec3& p : plain->surface.points) {
        double nearest = std::numeric_limits<double>::infinity();
        for (const af::Vec3& q : e->surface.points) nearest = std::min(nearest, (p - q).norm());
        apart = std::max(apart, nearest);
      }
      CHECK(apart < 0.1 * size);

      // ... and the files of it.
      for (const char* format : {"mgbs", "gbs"}) {
        CAPTURE(std::string(format));
        CHECK(load(save(blended, format), format) == asWritten(blended));
      }
      // The model as it is has the given ribbons in those formats.
      PatchModel given = asWritten(model);
      given.constraints.clear();
      given.constraintStructure = 0;
      CHECK(load(save(model, "mgbs"), "mgbs") == given);

      // An evaluation that is not of these sides as a patch over the curved domain.
      CHECK_THROWS_AS(blendedModel(model, Evaluation()), af::Error);
      if (const auto types = availableTypes(model); std::find(types.begin(), types.end(), PatchType::SideBased) != types.end()) {
        const auto other = Evaluator().evaluate(model, samples::settingsFor(PatchType::SideBased, 8));
        CHECK_THROWS_AS(blendedModel(model, *other), af::Error);
      }
    }
}

TEST_CASE("writing: the h-splits of an .ngbs file are the h-widths of the sides") {
  const PatchModel model = samples::load("DoubleVB.gbs");
  const std::size_t sides = sideCount(model);
  // Without them: 0 0, which stands for automatic; the header as automatic, 30 degrees, ratio 2.
  {
    const auto lines = numberLines(save(model, "ngbs"));
    REQUIRE(lines.size() > 12);
    CHECK(lines[4] == std::vector<double>{1, 30, 2});
    CHECK(lines[11] == std::vector<double>{0, 0});
  }
  for (const HWidths mode : {HWidths::Automatic, HWidths::Off, HWidths::KnotSpans, HWidths::Manual}) {
    CAPTURE(int(mode));
    Settings settings = samples::settingsFor(PatchType::CurvedDomainGBS, 8);
    settings.hWidths = mode;
    settings.hWidthAngle = 24.0;
    settings.hWidthRatio = 1.5;
    if (mode == HWidths::Manual) settings.hWidthValues = {{0.3, 0.45}, {0.625, 1.0}};
    const auto e = Evaluator().evaluate(model, settings);
    REQUIRE(e->hWidths.size() == sides);
    if (mode == HWidths::Manual) {
      CHECK(e->hWidths[0] == std::array<double, 2>{0.3, 0.45});
      CHECK(e->hWidths[1] == std::array<double, 2>{0.625, 1.0});
    }
    SaveOptions options;
    options.hWidths = e->hWidths;
    options.automaticHWidths = mode == HWidths::Automatic || mode == HWidths::Manual;
    options.hWidthAngle = settings.hWidthAngle;
    options.hWidthRatio = settings.hWidthRatio;
    const std::string text = save(model, "ngbs", options);
    const auto lines = numberLines(text);
    CHECK(lines[4] == std::vector<double>{options.automaticHWidths ? 1.0 : 0.0, 24, 1.5});
    // Every side: its header "s-degree h-degree layers", its knots, then its two h-splits.
    std::size_t at = 9, side = 0;
    for (const Side& s : model.loops[0]) {
      CAPTURE(side);
      REQUIRE(at + 2 < lines.size());
      CHECK(lines[at] == std::vector<double>{double(s.degree), double(crossDegreeOf(s)), double(s.rows.size())});
      CHECK(lines[at + 1] == s.knots);
      CHECK(lines[at + 2] == std::vector<double>{e->hWidths[side][0], e->hWidths[side][1]});
      // rows, "0 1 3", the degree of the scalars, their knots, their coefficients, "0".
      const std::size_t coefficients = lines[at + 3 + s.rows.size() * std::size_t(s.columns()) + 2].size() - 4;
      at += 3 + s.rows.size() * std::size_t(s.columns()) + 3 + coefficients + 1;
      ++side;
    }
    CHECK(side == sides);
    if (mode == HWidths::Off) CHECK(lines[11] == std::vector<double>{1, 1});
    // The readers take the file as before: the same sides, here and in libcdgbs.
    CHECK(load(text, "ngbs") == asWritten(model));
    const TemporaryFile temporary("patch-export-widths.ngbs", text);
    const Quiet quiet;
    SurfGBS surf;
    SurfGBS::InputParams params;
    params.merge_smooth_corners = false;
    CHECK(surf.readNGBS(temporary.path, params));
  }
  // Fewer entries than sides: the rest 0 0.  Numbers that are none: refused.
  SaveOptions some;
  some.hWidths = {{0.25, 0.5}};
  const auto lines = numberLines(save(model, "ngbs", some));
  CHECK(lines[11] == std::vector<double>{0.25, 0.5});
  some.hWidths[0][1] = std::numeric_limits<double>::quiet_NaN();
  CHECK_THROWS_AS(save(model, "ngbs", some), af::Error);
  some.hWidths.clear();
  some.hWidthRatio = std::numeric_limits<double>::infinity();
  CHECK_THROWS_AS(save(model, "ngbs", some), af::Error);
  // The other formats have no such thing.
  SaveOptions widths;
  widths.hWidths.assign(sides, {0.5, 0.5});
  CHECK(save(model, "mgbs", widths) == save(model, "mgbs"));
  CHECK(save(model, "gbs", widths) == save(model, "gbs"));
}

TEST_CASE("writing: a closed side with its constrained ribbon, in .mgbs") {
  PatchModel model = samples::load("VShape_hole.mgbs");
  const Settings settings = samples::settingsFor(PatchType::CurvedDomainGBS, 8);
  Evaluator evaluator;
  auto e = evaluator.evaluate(model, settings);
  std::size_t hole = e->constraints.size();
  for (std::size_t i = 0; i < e->constraints.size(); ++i)
    if (e->constraints[i].loop == 1) hole = i;
  REQUIRE(hole < e->constraints.size());
  REQUIRE(e->constraints[hole].unavailable.empty());
  setControlValues(model, *e, int(hole), 0.3, 1.3, 0.0);
  e = evaluator.evaluate(model, settings, Change::Interior);
  REQUIRE(e->constraints[hole].constrained);
  REQUIRE(e->constraints[hole].blended.has_value());
  const PatchModel blended = blendedModel(model, *e);
  const Side& side = blended.loops[1][0];
  CHECK(side.closed);
  CHECK(int(side.knots.size()) == side.columns() + 1);
  const PatchModel back = load(save(blended, "mgbs"), "mgbs");
  CHECK(back == asWritten(blended));
  // It evaluates, as a patch without constraints.  (Its holes are placed by the ribbons as they
  // are now, so it is not the same patch point for point.)
  const auto plain = Evaluator().evaluate(back, settings);
  CHECK(plain->surface.points.size() > 0);
  CHECK_FALSE(plain->constraints[hole].constrained);
}

TEST_CASE("writing: the domain as a .dom file") {
  const PatchModel model = samples::load("VShape_hole.mgbs");
  Settings settings = samples::settingsFor(PatchType::CurvedDomainGBS, 8);
  // The curved domain is no such domain.
  CHECK_THROWS_AS(domainFile(*Evaluator().evaluate(model, settings)), af::Error);
  CHECK_THROWS_AS(domainFile(Evaluation()), af::Error);

  for (const double minEllipse : {Settings::kMaxMinEllipse, 0.0}) {
    CAPTURE(minEllipse);
    settings.simpleDomain = true;
    settings.simpleDomainMinEllipse = minEllipse;
    const auto e = Evaluator().evaluate(model, settings);
    REQUIRE(e->simpleDomain.has_value());
    REQUIRE(e->simpleDomain->applied);
    const Evaluation::SimpleDomain& shape = *e->simpleDomain;
    const std::string text = domainFile(*e);
    CHECK(text.back() == '\n');
    const auto lines = numberLines(text);
    REQUIRE(lines.size() == 1 + shape.sides.size() + shape.holes.size());
    CHECK(lines[0] == std::vector<double>{double(shape.sides.size()), double(shape.holes.size())});
    bool parabola = false, ellipse = false;
    for (std::size_t i = 0; i < shape.sides.size(); ++i) {
      const auto& side = shape.sides[i];
      parabola = parabola || side.parabola;
      std::vector<double> expected{side.parabola ? 2.0 : 1.0, side.points[0].x(), side.points[0].y()};
      if (side.parabola) expected.insert(expected.end(), {side.points[1].x(), side.points[1].y()});
      expected.insert(expected.end(), {side.points[2].x(), side.points[2].y()});
      CHECK(lines[1 + i] == expected);
    }
    CHECK(parabola);
    for (std::size_t k = 0; k < shape.holes.size(); ++k) {
      const auto& hole = shape.holes[k];
      const auto& line = lines[1 + shape.sides.size() + k];
      ellipse = ellipse || hole.ellipse;
      if (!hole.ellipse) {
        CHECK(line == std::vector<double>{1.0, hole.center.x(), hole.center.y(), hole.radius});
        continue;
      }
      REQUIRE(line.size() == 6);
      CHECK(line[0] == 2.0);
      CHECK(line[5] == 2.0 * hole.major);
      const af::Vec2 f1(line[1], line[2]), f2(line[3], line[4]);
      const double focal = std::sqrt(hole.major * hole.major - hole.minor * hole.minor);
      CHECK(((f1 + f2) / 2 - hole.center).norm() < 1e-12 * hole.major);
      CHECK((f1 - f2).norm() == doctest::Approx(2 * focal).epsilon(1e-12));
      CHECK(((f1 - f2).normalized() - af::Vec2(std::cos(hole.axisAngle), std::sin(hole.axisAngle))).norm() < 1e-9);
    }
    CHECK(ellipse == (minEllipse == 0.0));
  }

  // A polygonal domain: its sides, as lines.
  {
    const PatchModel single = samples::load("patch-1.mgbs");
    Settings polygonal = samples::settingsFor(PatchType::CurvedDomainGBS, 8);
    polygonal.domainShape = Settings::DomainShape::Polygonal;
    const auto e = Evaluator().evaluate(single, polygonal);
    REQUIRE(e->domainShape == Settings::DomainShape::Polygonal);
    const auto& corners = e->domainPolygon;
    REQUIRE(corners.size() == single.loops[0].size());
    const auto lines = numberLines(domainFile(*e));
    REQUIRE(lines.size() == 1 + corners.size());
    CHECK(lines[0] == std::vector<double>{double(corners.size()), 0.0});
    for (std::size_t i = 0; i < corners.size(); ++i) {
      const af::Vec2 &a = corners[i], &b = corners[(i + 1) % corners.size()];
      CHECK(lines[1 + i] == std::vector<double>{1.0, a.x(), a.y(), b.x(), b.y()});
    }
  }
}

TEST_CASE("setScalars: the scalar functions of a patch put back on its file give the same patch") {
  for (const char* file : {"DoubleVB.gbs", "VShape_hole.mgbs"}) {
    CAPTURE(file);
    PatchModel model = samples::load(file);
    mergeSmoothCorners(model);  // (the hole of VShape_hole becomes a closed side)
    const PatchModel asRead = model;
    const Settings settings = samples::settingsFor(PatchType::CurvedDomainGBS, 8);
    Evaluator evaluator;
    auto e = evaluator.evaluate(model, settings);
    const int last = int(e->constraints.size()) - 1;
    // Some edits: values on the first side, on the last one - closed, for the file with a hole -
    // after its functions were refined and their degree raised; the sides between as given.
    setControlValues(model, *e, 0, 0.5, 1.5, 0.1, 1);
    e = evaluator.evaluate(model, settings, Change::Interior);
    refineScalars(model, *e, last);
    e = evaluator.evaluate(model, settings, Change::Interior);
    elevateScalars(model, *e, last);
    e = evaluator.evaluate(model, settings, Change::Interior);
    setControlValues(model, *e, last, 0.3, 0.8, -0.05, 0);
    e = evaluator.evaluate(model, settings);

    std::vector<Scalars> taken;
    bool periodic = false;
    for (const auto& c : e->constraints) {
      taken.push_back(c.given ? c.scalars : Scalars{});
      periodic = periodic || taken.back().periodic;
    }
    CHECK(periodic == (std::string(file) == "VShape_hole.mgbs"));
    CHECK(!taken.front().empty());
    CHECK(!taken.back().empty());
    CHECK(taken.back().degree == 4);

    // On the file as read: the same constraints, number for number, and the same patch.
    PatchModel fresh = asRead;
    Evaluator other;
    auto f = other.evaluate(fresh, settings);
    CHECK(setScalars(fresh, *f, taken) == Change::Interior);
    CHECK(fresh.constraints == model.constraints);
    CHECK(fresh.constraintStructure == model.constraintStructure);
    CHECK(fresh == model);
    f = other.evaluate(fresh, settings);
    REQUIRE(f->surface.points.size() == e->surface.points.size());
    double gap = 0;
    for (std::size_t i = 0; i < f->surface.points.size(); ++i) gap = std::max(gap, (f->surface.points[i] - e->surface.points[i]).norm());
    CHECK(gap == 0.0);
    for (std::size_t side = 0; side < taken.size(); ++side) {
      CHECK(f->constraints[side].given == e->constraints[side].given);
      CHECK(f->constraints[side].scalars == e->constraints[side].scalars);
    }

    // What is refused leaves the model alone.
    const PatchModel before = fresh;
    const auto refused = [&](std::vector<Scalars> scalars, const char* why) {
      CAPTURE(why);
      CHECK_THROWS_AS(setScalars(fresh, *f, scalars), af::Error);
      CHECK(fresh == before);
    };
    {
      auto s = taken;
      s.pop_back();
      refused(s, "one entry too few");
    }
    {
      auto s = taken;
      s[0].knots.back() = 2.0;
      refused(s, "knots not over [0, 1]");
    }
    {
      auto s = taken;
      s[0].alpha.pop_back();
      refused(s, "a coefficient missing");
    }
    {
      auto s = taken;
      s[0].beta[1] = std::numeric_limits<double>::quiet_NaN();
      refused(s, "a coefficient that is not a number");
    }
    {
      auto s = taken;
      s[0].knots[s[0].knots.size() / 2] = std::numeric_limits<double>::quiet_NaN();
      refused(s, "a knot that is not a number");
    }
    {
      auto s = taken;
      s[0].periodic = !s[0].periodic;
      refused(s, "periodic functions on an open side");
    }
    {
      auto s = taken;
      s[0].degree = 8;
      s[0].knots.assign(18, 0.0);
      for (std::size_t i = 9; i < 18; ++i) s[0].knots[i] = 1.0;
      s[0].alpha.assign(9, 1.0);
      s[0].beta.assign(9, 0.0);
      refused(s, "a degree above the highest offered");
    }
    {
      auto s = taken;
      s[0].alpha.clear();
      refused(s, "knots and a beta without an alpha");
    }

    // Nothing for any side: the ribbons as given, as after a reset.
    CHECK(setScalars(fresh, *f, std::vector<Scalars>(taken.size())) == Change::Interior);
    CHECK(fresh.constraints.empty());
    CHECK(fresh.constraintStructure == 0);
    CHECK(fresh == asRead);
  }
  // A patch type without constrained ribbons.
  PatchModel loop = samples::load("cagd86.lop");
  const auto e = Evaluator().evaluate(loop, defaults(loop));
  CHECK_THROWS_AS(setScalars(loop, *e, {}), af::Error);
}
