// Display groups: ribbon numbers, net classes, boundary curves, template classes.
#include "samples.hh"

#include <patch/evaluator.hh>

using namespace patch;

TEST_CASE("ribbons are numbered through all loops") {
  const PatchModel model = samples::load("threeloops.mlp");
  REQUIRE(model.loops.size() == 3);
  CHECK(ribbonIndex(model, 0, 0) == 0);
  CHECK(ribbonIndex(model, 1, 0) == int(model.loops[0].size()));
  CHECK(ribbonIndex(model, 2, 1) == int(model.loops[0].size() + model.loops[1].size()) + 1);
}

TEST_CASE("independent ribbons are grouped by side") {
  const PatchModel model = samples::load("patch-1.mgbs");
  for (PatchType type : {PatchType::SideBased, PatchType::GeneralizedCoons, PatchType::Midpoint,
                         PatchType::CurvedDomainGBS}) {
    CHECK(grouping(type) == Grouping::Ribbon);
    // Every handle belongs to the side it is named after ...
    for (const Handle& handle : handles(model, type)) CHECK(group(model, type, handle) == handle.side);
    // ... and every edge of the control net to one side, the sides in order.
    const std::vector<int> groups = controlNetGroups(model, type);
    CHECK(groups.size() * 2 == controlNet(model, type).size());
    CHECK(std::is_sorted(groups.begin(), groups.end()));
    CHECK(groups.front() == 0);
    CHECK(groups.back() == int(model.loops[0].size()) - 1);
  }
  // The midpoint belongs to no side.
  PatchModel withMidpoint = model;
  withMidpoint.midpoint = af::Vec3(0, 0, 0);
  CHECK(group(withMidpoint, PatchType::Midpoint, Handle{Handle::Midpoint}) == -1);
}

TEST_CASE("a Generalized Bezier net is grouped by class") {
  CHECK(grouping(PatchType::GeneralizedBezier) == Grouping::Class);
  const auto cls = [](const PatchModel& model, int column, int layer) {
    return NetClass(group(model, PatchType::GeneralizedBezier, Handle{Handle::Control, 0, 0, layer, column}));
  };

  // Quintic: three layers; the centre lies beyond them.
  const PatchModel quintic = samples::load("cagd86.gbp");
  REQUIRE(quintic.net->degree == 5);
  CHECK(cls(quintic, 0, 0) == NetClass::Corner);    // the corner itself
  CHECK(cls(quintic, 1, 1) == NetClass::Corner);    // the 2 x 2 block around it
  CHECK(cls(quintic, 4, 1) == NetClass::Corner);    // ... and around the next corner
  CHECK(cls(quintic, 2, 0) == NetClass::Outer);     // on the boundary, between the corners
  CHECK(cls(quintic, 3, 1) == NetClass::Outer);     // second row
  CHECK(cls(quintic, 0, 2) == NetClass::Outer);     // third layer, but second row of the previous side
  CHECK(cls(quintic, 2, 2) == NetClass::Interior);  // third layer, away from every side
  CHECK(NetClass(group(quintic, PatchType::GeneralizedBezier, Handle{Handle::Center})) == NetClass::Interior);

  // A point near a corner is stored in two sides, as (side, column j, layer k)
  // and (side - 1, d - k, j): both names give the same class.
  for (int j = 0; j < 3; ++j)
    for (int k = 0; k < 3; ++k) CHECK(cls(quintic, j, k) == cls(quintic, 5 - k, j));

  // Even degree: the central point is the middle of the net.
  PatchModel even = quintic;
  even.net->degree = 4;
  CHECK(NetClass(group(even, PatchType::GeneralizedBezier, Handle{Handle::Center})) == NetClass::Middle);

  // Edges take the higher class of their ends: Corner < Outer < Interior < Middle.
  CHECK(edgeClass(NetClass::Corner, NetClass::Outer) == NetClass::Outer);
  CHECK(edgeClass(NetClass::Interior, NetClass::Outer) == NetClass::Interior);
  CHECK(edgeClass(NetClass::Middle, NetClass::Interior) == NetClass::Middle);
  const std::vector<int> groups = controlNetGroups(quintic, PatchType::GeneralizedBezier);
  CHECK(groups.size() * 2 == controlNet(quintic, PatchType::GeneralizedBezier).size());
  CHECK(std::all_of(groups.begin(), groups.end(), [](int g) { return g >= 0 && g <= 3; }));
  // The first edge of the net runs along the boundary from a corner: (0,0)-(1,0), both Corner.
  CHECK(NetClass(groups.front()) == NetClass::Corner);
}

TEST_CASE("boundary curves start and end at the corners") {
  for (const char* name : {"cagd86.lop", "cagd86.gbp", "DoubleVB.gbs", "VShape_hole.mgbs"}) {
    CAPTURE(name);
    const PatchModel model = samples::load(name);
    const auto curves = boundaryCurves(model, 33);
    std::size_t index = 0;
    for (const auto& loop : model.loops)
      for (const Side& side : loop) {
        const auto& curve = curves[index++];
        REQUIRE(curve.size() == 33);
        if (side.closed) {
          CHECK((curve.front() - curve.back()).norm() < 1e-9);  // a closed side returns to its start
        } else {
          CHECK((curve.front() - side.rows[0].front()).norm() < 1e-9);
          CHECK((curve.back() - side.rows[0].back()).norm() < 1e-9);
        }
      }
    CHECK(index == curves.size());
  }
}

TEST_CASE("the medial template comes with classes") {
  const PatchModel model = samples::load("cagd86.gbp");
  Settings settings = defaults(model);
  settings.type = PatchType::CurvedDomainGBS;
  for (int depth : {3, 4}) {
    CAPTURE(depth);
    settings.templateDepth = depth;
    Evaluator evaluator;
    const auto evaluation = evaluator.evaluate(model, settings);
    REQUIRE(evaluation->medialTemplate);
    const auto& t = *evaluation->medialTemplate;
    CHECK(t.segmentClasses.size() * 2 == t.surfaceSegments.size());
    CHECK(t.domainSegments.size() == t.surfaceSegments.size());
    CHECK(t.vertexClasses.size() == t.surfaceVertices.size());
    CHECK(t.vertexClasses.size() == t.domainVertices.size());
    const auto count = [&](NetClass c) { return std::count(t.vertexClasses.begin(), t.vertexClasses.end(), c); };
    // Five corners with a 2 x 2 block each; rows of outer points between them.
    CHECK(count(NetClass::Corner) == 5 * 4);
    CHECK(count(NetClass::Outer) > 0);
    // Only a template of even depth has a middle row.
    CHECK((count(NetClass::Middle) > 0) == (depth % 2 == 0));
  }
}
