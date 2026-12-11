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
    const PatchModel model = samples::load(sample.file);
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
