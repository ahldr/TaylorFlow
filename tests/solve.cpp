#include <algorithm>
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
  settings.abstol = 1e-6;
  Flowpipe flowpipe =
      solve(exponential_decay, initial(settings.order_q), 1.0, settings);

  REQUIRE(flowpipe.size() > 1);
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
      last.models[0]
          .evaluate_last(Interval(last.models[0].domain().back().upper()))
          .bound();
  REQUIRE(end.contains(Interval(0.9 * exp(-1.0), 1.1 * exp(-1.0))));
  REQUIRE(end.width() < 0.2 * exp(-1.0) + 1e-4);
}

TEST_CASE("Test solve halves rejected steps", "[solve]") {
  Settings settings;
  settings.abstol = 1.0;
  Flowpipe flowpipe =
      solve(exponential_decay, initial(settings.order_q), 3.0, settings);
  REQUIRE(flowpipe.size() > 1);
  for (const ReachSet &set : flowpipe)
    REQUIRE(set.time.width() < 1.0);
}

TEST_CASE("Test solve stops at max steps", "[solve]") {
  Settings settings;
  settings.max_steps = 3;
  Flowpipe flowpipe =
      solve(exponential_decay, initial(settings.order_q), 1.0, settings);
  REQUIRE(flowpipe.size() == 3);
}

TEST_CASE("Test propose step follows abstol", "[solve]") {
  const unsigned int order = 4;
  vector<Model> lifted;
  for (const Model &m : initial(order))
    lifted.push_back(m.append_variable(Interval(0.0, 1.0)));
  vector<Model> p = picard_polynomial(exponential_decay, lifted, 1, order);

  const double abstol = 1e-6;
  double expected = 0.9 * min(pow(abstol * 6.0 / 1.1, 1.0 / 3.0),
                              pow(abstol * 24.0, 1.0 / 4.0));
  REQUIRE(std::abs(propose_step(p, 1, order, abstol) - expected) <
          1e-9 * expected);
  REQUIRE(propose_step(p, 1, order, 1e-10) < propose_step(p, 1, order, abstol));
}

TEST_CASE("Test propose step keeps spatial terms of high time order",
          "[solve]") {
  vector<Model> lifted;
  for (const Model &m : initial(1))
    lifted.push_back(m.append_time(Interval(0.0, 1.0), 4));
  vector<Model> p = picard_polynomial(exponential_decay, lifted, 1, 4);

  const double abstol = 1e-6;
  double expected = 0.9 * min(pow(abstol * 6.0 / 1.1, 1.0 / 3.0),
                              pow(abstol * 24.0 / 1.1, 1.0 / 4.0));
  REQUIRE(std::abs(propose_step(p, 1, 4, abstol) - expected) < 1e-9 * expected);
}

TEST_CASE("Test solve separates time and spatial order", "[solve]") {
  Settings settings;
  settings.order_t = 4;
  settings.order_q = 1;
  settings.abstol = 1e-6;
  Flowpipe flowpipe =
      solve(exponential_decay, initial(settings.order_q), 3.0, settings);

  const ReachSet &last = flowpipe.back();
  Interval end =
      last.models[0]
          .evaluate_last(Interval(last.models[0].domain().back().upper()))
          .bound();
  REQUIRE(end.contains(Interval(0.9 * exp(-3.0), 1.1 * exp(-3.0))));
  REQUIRE(end.width() < 1.01 * 0.2 * exp(-3.0));
}
