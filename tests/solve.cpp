#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <taylorflow/Hyperrectangle.hpp>
#include <taylorflow/Solve.hpp>
#include <vector>

using namespace std;
using namespace taylorflow;

namespace {

auto exponential_decay = [](const auto &x) { return vector{-x[0]}; };

vector<Model> initial(unsigned int order) {
  return Hyperrectangle::from_bounds({0.9}, {1.1}).to_models(order);
}

} // namespace

TEST_CASE("Test solve encloses exponential decay", "[solve]") {
  Settings settings;
  Flowpipe flowpipe =
      solve(exponential_decay, initial(settings.order), 1.0, 0.1, settings);

  REQUIRE(flowpipe.size() == 10);
  REQUIRE(flowpipe.time_span().lower() == 0.0);
  REQUIRE(flowpipe.time_span().upper() == 1.0);

  for (const ReachSet &set : flowpipe) {
    Interval bound = set.models[0].bound();
    for (double x0 : {0.9, 1.0, 1.1})
      for (double t : {set.time.lower(), set.time.upper()})
        REQUIRE(bound.contains(Interval(x0 * exp(-t))));
  }

  const ReachSet &last = flowpipe.back();
  Interval end =
      last.models[0].evaluate_last(Interval(last.time.width())).bound();
  REQUIRE(end.contains(Interval(0.9 * exp(-1.0), 1.1 * exp(-1.0))));
  REQUIRE(end.width() < 0.2 * exp(-1.0) + 1e-4);
}

TEST_CASE("Test solve halves rejected steps", "[solve]") {
  Settings settings;
  Flowpipe flowpipe =
      solve(exponential_decay, initial(settings.order), 1.0, 1.5, settings);
  REQUIRE(flowpipe.size() > 1);
  for (const ReachSet &set : flowpipe)
    REQUIRE(set.time.width() < 1.0);
}

TEST_CASE("Test solve stops at max steps", "[solve]") {
  Settings settings;
  settings.max_steps = 3;
  Flowpipe flowpipe =
      solve(exponential_decay, initial(settings.order), 1.0, 0.1, settings);
  REQUIRE(flowpipe.size() == 3);
}
