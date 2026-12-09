#include "matchers.hpp"
#include <catch2/catch_test_macros.hpp>
#include <stdexcept>
#include <taylorflow/Flowpipe.hpp>
#include <taylorflow/Settings.hpp>
#include <vector>

using namespace std;
using namespace taylorflow;

namespace {

ReachSet reach_set(size_t dimension, double start, double end) {
  vector<Interval> domain{Interval(0.0, end - start)};
  vector<Model> models(dimension, Model::zero(domain, 2));
  return ReachSet{models, Interval(start, end)};
}

} // namespace

TEST_CASE("Test settings accept valid values", "[settings]") {
  REQUIRE_NOTHROW(Settings{}.validate());
  REQUIRE_NOTHROW(Settings{1, 1, 1e-3, 1}.validate());
}

TEST_CASE("Test settings reject invalid values", "[settings]") {
  REQUIRE_THROWS_AS((Settings{0, 2, 1e-10, 2000}.validate()), invalid_argument);
  REQUIRE_THROWS_AS((Settings{8, 0, 1e-10, 2000}.validate()), invalid_argument);
  REQUIRE_THROWS_AS((Settings{8, 2, 0.0, 2000}.validate()), invalid_argument);
  REQUIRE_THROWS_AS((Settings{8, 2, -1e-10, 2000}.validate()),
                    invalid_argument);
  REQUIRE_THROWS_AS((Settings{8, 2, 1e-10, 0}.validate()), invalid_argument);
}

TEST_CASE("Test empty flowpipe", "[flowpipe]") {
  Flowpipe flowpipe;
  REQUIRE(flowpipe.empty());
  REQUIRE(flowpipe.size() == 0);
  REQUIRE_THROWS_AS(flowpipe.time_span(), out_of_range);
}

TEST_CASE("Test flowpipe appends contiguous reach sets", "[flowpipe]") {
  Flowpipe flowpipe;
  flowpipe.push_back(reach_set(2, 0.0, 0.1));
  flowpipe.push_back(reach_set(2, 0.1, 0.3));
  REQUIRE(flowpipe.size() == 2);
  REQUIRE_THAT(flowpipe[0].time, Eq(Interval(0.0, 0.1)));
  REQUIRE_THAT(flowpipe.back().time, Eq(Interval(0.1, 0.3)));
  REQUIRE_THAT(flowpipe.time_span(), Eq(Interval(0.0, 0.3)));
}

TEST_CASE("Test flowpipe rejects invalid reach sets", "[flowpipe]") {
  Flowpipe flowpipe;
  REQUIRE_THROWS_AS(flowpipe.push_back(reach_set(0, 0.0, 0.1)),
                    invalid_argument);
  flowpipe.push_back(reach_set(2, 0.0, 0.1));
  REQUIRE_THROWS_AS(flowpipe.push_back(reach_set(2, 0.2, 0.3)),
                    invalid_argument);
  REQUIRE_THROWS_AS(flowpipe.push_back(reach_set(3, 0.1, 0.2)),
                    invalid_argument);
  REQUIRE(flowpipe.size() == 1);
}
