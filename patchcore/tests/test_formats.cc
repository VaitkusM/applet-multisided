// File formats: the samples load with the expected structure, and broken
// input is reported with af::Error.
#include "samples.hh"

#include <io.hh>  // transfinite's readers

using namespace patch;

TEST_CASE("the formats are known by their extension") {
  for (const char* format : {"lop", "gbp", "mgbs", "gbs", "ngbs", "cgb", "mlp"}) CHECK(isPatchFormat(format));
  for (const char* format : {"", "obj", "LOP", ".lop", "nbs"}) CHECK_FALSE(isPatchFormat(format));
  CHECK_THROWS_AS(load("3", "obj"), af::Error);
}

TEST_CASE("every sample loads with its structure") {
  for (const auto& sample : samples::kSamples) {
    INFO(std::string(sample.file));
    const PatchModel model = samples::loadRaw(sample.file);  // (as it is in the file)
    CHECK(int(model.loops.size()) == sample.loops);
    CHECK(int(model.loops[0].size()) == sample.outerSides);
    CHECK(availableTypes(model) == sample.types);
    for (const auto& loop : model.loops)
      for (std::size_t i = 0; i < loop.size(); ++i) {
        const Side& side = loop[i];
        CHECK(side.columns() >= 2);
        if (side.closed) continue;
        // The loop is closed: a side starts where the previous one ends.
        const Side& previous = loop[(i + loop.size() - 1) % loop.size()];
        CHECK((side.rows[0].front() - previous.rows[0].back()).norm() < 1e-4);  // to the digits of the file
      }
  }
}

TEST_CASE("smooth corners are merged in the model, once, when a file is read") {
  for (const auto& sample : samples::kSamples) {
    INFO(std::string(sample.file));
    const PatchModel raw = samples::loadRaw(sample.file);
    PatchModel model = raw;
    std::string note = "?";
    const int merged = mergeSmoothCorners(model, &note);
    CHECK(note.empty());
    std::size_t before = 0, after = 0;
    for (const auto& loop : raw.loops) before += loop.size();
    for (const auto& loop : model.loops) after += loop.size();
    CHECK(merged == int(before - after));
    REQUIRE(model.loops.size() == raw.loops.size());
    if (merged == 0) {
      // Untouched, to the last bit.
      for (std::size_t l = 0; l < raw.loops.size(); ++l) {
        REQUIRE(model.loops[l].size() == raw.loops[l].size());
        for (std::size_t i = 0; i < raw.loops[l].size(); ++i) {
          CHECK(model.loops[l][i].rows == raw.loops[l][i].rows);
          CHECK(model.loops[l][i].knots == raw.loops[l][i].knots);
          CHECK(model.loops[l][i].segments == 1);
        }
      }
      continue;
    }
    // A model with a net of its own is never merged.
    CHECK_FALSE(raw.net.has_value());
    CHECK_FALSE(raw.spatch.has_value());
    // Again: nothing more to merge.
    PatchModel again = model;
    CHECK(mergeSmoothCorners(again) == 0);
    // The merged sides: as many parts as the sides of the file, the same
    // boundary curves, and a loop that is still closed.
    for (std::size_t l = 0; l < model.loops.size(); ++l) {
      int parts = 0;
      for (const Side& side : model.loops[l]) {
        parts += side.segments;
        CHECK(side.rows.size() == raw.loops[l][0].rows.size());
        // (C1: the column at a joint is dropped, the two next to it stay.)
        if (!side.closed) CHECK(side.columns() == side.segments * (side.degree - 1) + 2);
        else CHECK(side.columns() == side.segments * (side.degree - 1));
      }
      CHECK(parts == int(raw.loops[l].size()));
      // A loop that keeps a corner keeps sides enough for its parameters.
      if (!model.loops[l][0].closed) CHECK(model.loops[l].size() >= (l == 0 ? 2u : 3u));
    }
    const auto curvesBefore = boundaryCurves(raw, 9), curvesAfter = boundaryCurves(model, 9);
    double size = 0;
    for (const auto& curve : curvesBefore)
      for (const af::Vec3& p : curve) size = std::max(size, (p - curvesBefore[0][0]).norm());
    // (Every corner of the file is still a point of the merged boundary.)
    for (const auto& curve : curvesBefore) {
      double nearest = std::numeric_limits<double>::infinity();
      for (const auto& merged_ : boundaryCurves(model, 200))
        for (const af::Vec3& p : merged_) nearest = std::min(nearest, (p - curve.front()).norm());
      CHECK(nearest < 2e-2 * size);
    }
    CHECK(curvesAfter.size() == after);
  }
  // The holes of threeloops.mlp: four ribbons each that join smoothly, one closed side each.
  PatchModel holes = samples::loadRaw("threeloops.mlp");
  REQUIRE(holes.loops.size() == 3);
  CHECK(holes.loops[1].size() == 4);
  CHECK(mergeSmoothCorners(holes) == 6);
  for (std::size_t l = 1; l < 3; ++l) {
    REQUIRE(holes.loops[l].size() == 1);
    CHECK(holes.loops[l][0].closed);
    CHECK(holes.loops[l][0].segments == 4);
    CHECK(holes.loops[l][0].knots.size() == std::size_t(holes.loops[l][0].columns()) + 1);
  }
  CHECK(holes.loops[0].size() == 4);  // the perimeter has corners
  const auto types = availableTypes(holes);
  CHECK(std::find(types.begin(), types.end(), PatchType::CurvedDomainGBS) != types.end());
  // The tolerance: a corner is smooth if the boundary turns by less.  One
  // joint of the first hole gets a kink of two degrees (the second control
  // column of a ribbon moved across its end tangent).
  {
    PatchModel kinked = samples::loadRaw("threeloops.mlp");
    Side& side = kinked.loops[1][1];
    const af::Vec3 tangent = side.rows[0][1] - side.rows[0][0];
    af::Vec3 across = tangent.cross(af::Vec3(0, 0, 1));
    if (across.norm() < 1e-6 * tangent.norm()) across = tangent.cross(af::Vec3(1, 0, 0));
    const af::Vec3 shift = across.normalized() * tangent.norm() * std::tan(2.0 * 3.14159265358979323846 / 180.0);
    for (auto& row : side.rows) row[1] += shift;
    // Within the default of five degrees: all as before, and the kink stays.
    PatchModel within = kinked;
    CHECK(kMergeAngleDefault == 5.0);
    CHECK(mergeSmoothCorners(within) == 6);
    REQUIRE(within.loops[1].size() == 1);
    CHECK(within.loops[1][0].closed);
    double nearest = 1e300;
    for (const af::Vec3& p : within.loops[1][0].rows[0]) nearest = std::min(nearest, (p - side.rows[0][1]).norm());
    CHECK(nearest < 1e-9);
    // Below it the joint is a corner: that hole keeps three sides, the other closes.
    PatchModel below = kinked;
    CHECK(mergeSmoothCorners(below, nullptr, 1.0) == 4);
    CHECK(below.loops[1].size() == 3);
    CHECK(!below.loops[1][0].closed);
    REQUIRE(below.loops[2].size() == 1);
    CHECK(below.loops[2][0].closed);
    // Just above it, smooth again; with no tolerance nothing is merged.
    PatchModel above = kinked;
    CHECK(mergeSmoothCorners(above, nullptr, 2.5) == 6);
    PatchModel none = samples::loadRaw("threeloops.mlp");
    CHECK(mergeSmoothCorners(none, nullptr, 0.0) == 0);
    CHECK(none.loops[1].size() == 4);
  }
  // pd-pocket.mgbs: sides 1, 2 and 3 of the file are one side.
  PatchModel pocket = samples::loadRaw("pd-pocket.mgbs");
  CHECK(mergeSmoothCorners(pocket) == 2);
  REQUIRE(pocket.loops[0].size() == 6);
  CHECK(pocket.loops[0][1].segments == 3);
  CHECK(pocket.loops[0][1].knots == std::vector<double>{0, 0, 0, 0, 1.0 / 3, 1.0 / 3, 2.0 / 3, 2.0 / 3, 1, 1, 1, 1});
  CHECK(pocket.loops[0][1].columns() == 8);
  // Merged C0 instead: every column of the file is kept, and the joints are
  // knots of full multiplicity.
  {
    const PatchModel raw = samples::loadRaw("pd-pocket.mgbs");
    PatchModel kept = raw;
    CHECK(mergeSmoothCorners(kept, nullptr, kMergeAngleDefault, false) == 2);
    REQUIRE(kept.loops[0].size() == 6);
    const Side& side = kept.loops[0][1];
    CHECK(side.segments == 3);
    CHECK(side.knots == std::vector<double>{0, 0, 0, 0, 1.0 / 3, 1.0 / 3, 1.0 / 3, 2.0 / 3, 2.0 / 3, 2.0 / 3, 1, 1, 1, 1});
    REQUIRE(side.columns() == 10);
    for (int piece = 0; piece < 3; ++piece)
      for (std::size_t r = 0; r < side.rows.size(); ++r)
        for (int c = 0; c < 4; ++c)
          CHECK((side.rows[r][std::size_t(3 * piece + c)] - raw.loops[0][std::size_t(1 + piece)].rows[r][std::size_t(c)]).norm() < 1e-12);
    // And the C1 side has the columns of the file but those at the joints.
    const Side& smooth = pocket.loops[0][1];
    for (int piece = 0; piece < 3; ++piece)
      for (std::size_t r = 0; r < smooth.rows.size(); ++r)
        for (int c = 1; c < 3; ++c)
          CHECK((smooth.rows[r][std::size_t(2 * piece + c)] - raw.loops[0][std::size_t(1 + piece)].rows[r][std::size_t(c)]).norm() < 1e-12);
    PatchModel holes = samples::loadRaw("threeloops.mlp");
    CHECK(mergeSmoothCorners(holes, nullptr, kMergeAngleDefault, false) == 6);
    for (std::size_t l = 1; l < 3; ++l) {
      REQUIRE(holes.loops[l].size() == 1);
      CHECK(holes.loops[l][0].closed);
      CHECK(holes.loops[l][0].columns() == 4 * holes.loops[l][0].degree);
    }
  }
  // Merged C2: the two columns next to a joint become one, the mean of what
  // the removal of the joint's knot gives from either side -- for these
  // cubics at equal speeds, of 2 a2 - a1 and 2 b1 - b2.
  {
    const PatchModel raw = samples::loadRaw("pd-pocket.mgbs");
    PatchModel twice = raw;
    CHECK(mergeSmoothCorners(twice, nullptr, kMergeAngleDefault, 2) == 2);
    REQUIRE(twice.loops[0].size() == 6);
    const Side& side = twice.loops[0][1];
    CHECK(side.segments == 3);
    CHECK(side.degree == 3);
    CHECK(side.knots == std::vector<double>{0, 0, 0, 0, 1.0 / 3, 2.0 / 3, 1, 1, 1, 1});
    REQUIRE(side.columns() == 6);
    const auto& a = raw.loops[0][1].rows;
    const auto& b = raw.loops[0][2].rows;
    const auto& c = raw.loops[0][3].rows;
    for (std::size_t r = 0; r < side.rows.size(); ++r) {
      CHECK((side.rows[r][0] - a[r][0]).norm() < 1e-12);
      CHECK((side.rows[r][1] - a[r][1]).norm() < 1e-12);
      CHECK((side.rows[r][2] - ((2 * a[r][2] - a[r][1]) + (2 * b[r][1] - b[r][2])) / 2).norm() < 1e-12);
      CHECK((side.rows[r][3] - ((2 * b[r][2] - b[r][1]) + (2 * c[r][1] - c[r][2])) / 2).norm() < 1e-12);
      CHECK((side.rows[r][4] - c[r][2]).norm() < 1e-12);
      CHECK((side.rows[r][5] - c[r][3]).norm() < 1e-12);
    }
    // The other sides are those of the C1 form.
    for (std::size_t s = 0; s < 6; ++s) {
      if (s == 1) continue;
      CHECK(twice.loops[0][s].knots == pocket.loops[0][s].knots);
      CHECK(twice.loops[0][s].columns() == pocket.loops[0][s].columns());
    }
    // Holes that become closed sides: two columns for every joint fewer than with C0.
    PatchModel holes = samples::loadRaw("threeloops.mlp");
    CHECK(mergeSmoothCorners(holes, nullptr, kMergeAngleDefault, 2) == 6);
    for (std::size_t l = 1; l < 3; ++l) {
      REQUIRE(holes.loops[l].size() == 1);
      CHECK(holes.loops[l][0].closed);
      REQUIRE(holes.loops[l][0].degree >= 3);
      CHECK(holes.loops[l][0].columns() == 4 * (holes.loops[l][0].degree - 2));
    }
    // A continuity beyond the range counts as the nearer end of it.
    PatchModel beyond = raw, below = raw;
    CHECK(mergeSmoothCorners(beyond, nullptr, kMergeAngleDefault, 5) == 2);
    CHECK(beyond.loops[0][1].knots == side.knots);
    CHECK(mergeSmoothCorners(below, nullptr, kMergeAngleDefault, -1) == 2);
    CHECK(below.loops[0][1].columns() == 10);
  }
  // Template points placed by hand belonged to the sides of the file.
  PatchModel placed = samples::loadRaw("pd-pocket.mgbs");
  placed.templatePoints[{0, 2, 1}] = af::Vec3(1, 2, 3);
  placed.templateStructure = 7;
  CHECK(mergeSmoothCorners(placed) == 2);
  CHECK(placed.templatePoints.empty());
  // Curve loops (one row) and control nets are left as they are.
  PatchModel curves = samples::loadRaw("cagd86.lop");
  CHECK(mergeSmoothCorners(curves) == 0);
  PatchModel net = samples::loadRaw("cagd86.gbp");
  CHECK(mergeSmoothCorners(net) == 0);
}

TEST_CASE("format details") {
  SUBCASE("a curve loop has one row per side") {
    const PatchModel model = samples::load("cagd86.lop");
    for (const Side& side : model.loops[0]) CHECK(side.rows.size() == 1);
  }
  SUBCASE("a GB net: Bezier ribbons of its degree, read as transfinite reads it") {
    for (const char* file : {"cagd86.gbp", "Pocket6.gbp"}) {
      const PatchModel model = samples::load(file);
      REQUIRE(model.net);
      Transfinite::SurfaceGeneralizedBezier reference;
      loadBezier(samples::path(file), &reference);
      CHECK(model.net->degree == int(reference.degree()));
      CHECK(model.net->center == samples::vec(reference.centralControlPoint()));
      for (std::size_t i = 0; i < model.loops[0].size(); ++i) {
        const Side& side = model.loops[0][i];
        CHECK(side.rows.size() == reference.layers());
        CHECK(side.crossDegree == model.net->degree);
        for (std::size_t k = 0; k < side.rows.size(); ++k)
          for (std::size_t j = 0; j < side.rows[k].size(); ++j)
            CHECK(side.rows[k][j] == samples::vec(reference.controlPoint(i, j, k)));
      }
    }
  }
  SUBCASE("mgbs: cross-degrees and closed hole loops") {
    const PatchModel plain = samples::load("patch-1.mgbs");
    CHECK(plain.loops[0][0].crossDegree == 3);
    CHECK(plain.loops[0][0].rows.size() == 2);
    const PatchModel holed = samples::load("VShape_hole.mgbs");
    REQUIRE(holed.loops[1].size() == 1);
    const Side& hole = holed.loops[1][0];
    CHECK(hole.closed);
    CHECK(int(hole.knots.size()) == hole.columns() + 1);  // the repeated column is dropped
  }
  SUBCASE("gbs: knots as given") {
    const PatchModel model = samples::load("DoubleVB.gbs");
    for (const Side& side : model.loops[0])
      CHECK(int(side.knots.size()) == side.columns() + side.degree + 1);
  }
  SUBCASE("cgb: the cross-degree is the degree") {
    const PatchModel model = samples::load("Pocket.cgb");
    for (const Side& side : model.loops[0]) {
      CHECK(side.crossDegree == side.degree);
      CHECK(side.columns() == side.degree + 1);
    }
  }
  SUBCASE("mlp: two rows") {
    const PatchModel model = samples::load("threeloops.mlp");
    for (const auto& loop : model.loops)
      for (const Side& side : loop) CHECK(side.rows.size() == 2);
  }
}

TEST_CASE("a curve loop is turned head to tail and normalized") {
  // A triangle of lines; the second runs backwards and has knots in [0, 2].
  const char* text = "3\n"
                     "1 4 0 0 1 1  2 0 0 0  1 0 0\n"
                     "1 4 0 0 2 2  2 0 1 0  1 0 0\n"
                     "1 4 0 0 1 1  2 0 1 0  0 0 0\n";
  const PatchModel model = load(text, "lop");
  const auto& loop = model.loops[0];
  CHECK(loop[1].rows[0].front() == af::Vec3(1, 0, 0));
  CHECK(loop[1].rows[0].back() == af::Vec3(0, 1, 0));
  CHECK(loop[1].knots == std::vector<double>{0, 0, 1, 1});
  CHECK(loop[2].rows[0].back() == loop[0].rows[0].front());
}

TEST_CASE("malformed files are reported") {
  const std::string lop = samples::read("cagd86.lop");
  CHECK_THROWS_AS(load("", "lop"), af::Error);
  CHECK_THROWS_AS(load(lop.substr(0, lop.size() / 2), "lop"), af::Error);  // truncated
  CHECK_THROWS_AS(load("5 x", "lop"), af::Error);                          // not a number
  CHECK_THROWS_AS(load("2\n", "lop"), af::Error);                          // too few sides
  CHECK_THROWS_AS(load("3\n3\n1000000000\n", "lop"), af::Error);           // absurd count
  CHECK_THROWS_AS(load("3\n3\n8 0 0 0 0 1 1 1 1\n5 0 0 0", "lop"), af::Error);  // counts disagree
  CHECK_THROWS_AS(load(samples::read("cagd86.gbp").substr(0, 200), "gbp"), af::Error);
  CHECK_THROWS_AS(load(samples::read("patch-1.mgbs").substr(0, 300), "mgbs"), af::Error);
  CHECK_THROWS_AS(load(lop, "mgbs"), af::Error);  // another format's data
  // The message names the line.
  try {
    load("3\n3\nx", "lop");
    FAIL("no exception");
  } catch (const af::Error& e) {
    CHECK(std::string(e.what()).find("line 3") != std::string::npos);
  }
}

TEST_CASE("compatible corners: the ribbons of a file made to agree where sides meet") {
  // Measured only: nothing changes.
  {
    PatchModel model = samples::load("patch-1.mgbs");
    const PatchModel given = model;
    const CornerReport found = compatibleCorners(model, false, false);
    CHECK(found.corners == 4);
    CHECK(found.changed == 0);
    CHECK(found.moved == 0.0);
    CHECK(found.derivativeGap < 1e-12);  // the ends of the second rows are the neighbours' control points
    CHECK(found.rateMin == doctest::Approx(1.0).epsilon(1e-9));
    CHECK(found.rateMax == doctest::Approx(1.0).epsilon(1e-9));
    CHECK(found.twistGap == doctest::Approx(0.170069).epsilon(1e-4));
    for (std::size_t s = 0; s < 4; ++s) {
      CHECK(model.loops[0][s].rows == given.loops[0][s].rows);
      const Side &b = given.loops[0][s], &a = given.loops[0][(s + 3) % 4];
      CHECK((b.rows[1].front() - a.rows[0][a.rows[0].size() - 2]).norm() < 1e-12);
      CHECK((a.rows[1].back() - b.rows[0][1]).norm() < 1e-12);
    }
  }
  // The twists: the twist points of the two ribbons at a corner become one point, the middle.
  {
    PatchModel model = samples::load("patch-1.mgbs");
    const PatchModel given = model;
    const CornerReport done = compatibleCorners(model, true, false);
    CHECK(done.corners == 4);
    CHECK(done.changed == 4);
    CHECK(done.moved > 1e-3);
    const CornerReport after = compatibleCorners(model, false, false);
    CHECK(after.twistGap < 1e-12);
    CHECK(after.derivativeGap < 1e-12);
    for (std::size_t s = 0; s < 4; ++s) {
      const Side &now = model.loops[0][s], &was = given.loops[0][s];
      CHECK(now.rows[0] == was.rows[0]);  // the boundary curve
      REQUIRE(now.rows[1].size() == 4);
      CHECK(now.rows[1].front() == was.rows[1].front());  // the cross-derivatives at the corners
      CHECK(now.rows[1].back() == was.rows[1].back());
      CHECK((now.rows[1][1] - was.rows[1][1]).norm() > 1e-6);
      CHECK((now.rows[1][2] - was.rows[1][2]).norm() > 1e-6);
      CHECK(now.knots == was.knots);
      CHECK(now.crossDegree == was.crossDegree);
      const Side &before = model.loops[0][(s + 3) % 4], &beforeWas = given.loops[0][(s + 3) % 4];
      CHECK((now.rows[1][1] - before.rows[1][2]).norm() < 1e-12);
      CHECK((now.rows[1][1] - (was.rows[1][1] + beforeWas.rows[1][2]) / 2).norm() < 1e-12);
    }
    // Again: nothing left to do.
    CHECK(compatibleCorners(model, true, false).moved == 0.0);
  }
  // Sides of several knot spans: the conditions are those of the end spans, and this file has
  // them (to its digits): both options leave it as it is.
  {
    PatchModel model = samples::load("DoubleVB.gbs");
    const PatchModel given = model;
    const CornerReport found = compatibleCorners(model, true, true);
    CHECK(found.corners == 8);
    CHECK(found.derivativeGap < 1e-5);
    CHECK(found.twistGap < 1e-4);
    CHECK(found.rateMin == doctest::Approx(1.0).epsilon(1e-5));
    CHECK(found.rateMax == doctest::Approx(1.0).epsilon(1e-5));
    double extent = 0.0, moved = 0.0;
    bool spans = false;
    for (std::size_t s = 0; s < 8; ++s) {
      spans = spans || given.loops[0][s].rows[0].size() > 4;
      for (std::size_t c = 0; c < given.loops[0][s].rows[1].size(); ++c) {
        extent = std::max(extent, (given.loops[0][s].rows[0][c] - given.loops[0][0].rows[0][0]).norm());
        moved = std::max(moved, (model.loops[0][s].rows[1][c] - given.loops[0][s].rows[1][c]).norm());
      }
    }
    CHECK(spans);
    CHECK(moved < 1e-6 * extent);
    CHECK(found.moved < 1e-6 * extent);
  }
  // Derivatives and twists, on a file that has neither.
  {
    PatchModel model = samples::load("pd-pocket.mgbs");
    const PatchModel given = model;
    const CornerReport found = compatibleCorners(model, true, true);
    CHECK(found.corners == int(model.loops[0].size()));
    CHECK(found.changed == found.corners);
    CHECK(found.derivativeGap > 0.1);
    CHECK(found.twistGap > 0.1);
    const CornerReport after = compatibleCorners(model, false, false);
    CHECK(after.derivativeGap < 1e-12);
    CHECK(after.twistGap < 1e-11);
    CHECK(after.rateMin == doctest::Approx(1.0).epsilon(1e-12));
    CHECK(after.rateMax == doctest::Approx(1.0).epsilon(1e-12));
    const std::size_t n = model.loops[0].size();
    for (std::size_t s = 0; s < n; ++s) {
      const Side &now = model.loops[0][s], &was = given.loops[0][s];
      CHECK(now.rows[0] == was.rows[0]);
      // Two cubic Bezier sides that meet share their control points at the corner.
      const Side& before = model.loops[0][(s + n - 1) % n];
      if (now.rows[0].size() != 4 || before.rows[0].size() != 4 || now.crossDegree != 3 || before.crossDegree != 3) continue;
      CHECK((now.rows[1].front() - before.rows[0][2]).norm() < 1e-12);
      CHECK((before.rows[1].back() - now.rows[0][1]).norm() < 1e-12);
      CHECK((now.rows[1][1] - before.rows[1][2]).norm() < 1e-12);
    }
    // Again: nothing left to do.
    CHECK(compatibleCorners(model, true, true).changed == 0);
  }
  // A file whose ribbons agree is left as it is.
  {
    PatchModel model = samples::load("Pocket6.gbp");
    const PatchModel given = model;
    const CornerReport found = compatibleCorners(model, true, true);
    CHECK(found.corners == 6);
    CHECK(found.derivativeGap < 1e-12);
    CHECK(found.twistGap < 1e-12);
    CHECK(found.moved == 0.0);
    for (std::size_t s = 0; s < 6; ++s) CHECK(model.loops[0][s].rows == given.loops[0][s].rows);
  }
  // Holes that became closed sides have no corners; the perimeter has: its twists agree, its
  // ribbons are shorter than their neighbours' control points ask (quartic curves, cross-degree 3).
  {
    PatchModel model = samples::load("threeloops.mlp");
    const PatchModel given = model;
    const CornerReport found = compatibleCorners(model, true, false);
    CHECK(found.corners == 4);
    CHECK(found.changed == 0);
    CHECK(found.twistGap < 1e-12);
    CHECK(found.derivativeGap > 0.1);
    CHECK(found.rateMax == doctest::Approx(0.75).epsilon(1e-9));
    for (std::size_t loop = 0; loop < model.loops.size(); ++loop)
      for (std::size_t s = 0; s < model.loops[loop].size(); ++s) CHECK(model.loops[loop][s].rows == given.loops[loop][s].rows);
    const CornerReport both = compatibleCorners(model, true, true);
    CHECK(both.changed == 4);
    CHECK(compatibleCorners(model, false, false).derivativeGap < 1e-12);
    for (std::size_t loop = 1; loop < model.loops.size(); ++loop)
      for (std::size_t s = 0; s < model.loops[loop].size(); ++s) CHECK(model.loops[loop][s].rows == given.loops[loop][s].rows);
  }
  // Curves alone: no ribbons, nothing.
  {
    PatchModel curves = samples::load("cagd86.lop");
    const CornerReport found = compatibleCorners(curves, true, true);
    CHECK(found.corners == 0);
    CHECK(found.changed == 0);
  }
}
