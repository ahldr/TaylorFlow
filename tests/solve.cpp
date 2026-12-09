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

auto lotka_volterra = [](const auto &x) {
  return vector{1.5 * x[0] - x[0] * x[1], x[0] * x[1] - 3.0 * x[1]};
};

vector<double> lotka_volterra_rk4(vector<double> x, double duration) {
  auto f = [](const vector<double> &v) {
    return vector<double>{1.5 * v[0] - v[0] * v[1], v[0] * v[1] - 3.0 * v[1]};
  };
  auto shift = [](const vector<double> &v, const vector<double> &k, double s) {
    return vector<double>{v[0] + s * k[0], v[1] + s * k[1]};
  };
  size_t n = max<size_t>(1, static_cast<size_t>(ceil(duration / 1e-4)));
  double dt = duration / n;
  for (size_t i = 0; i < n; i++) {
    vector<double> k1 = f(x);
    vector<double> k2 = f(shift(x, k1, dt / 2));
    vector<double> k3 = f(shift(x, k2, dt / 2));
    vector<double> k4 = f(shift(x, k3, dt));
    for (size_t j = 0; j < 2; j++)
      x[j] += dt / 6 * (k1[j] + 2 * k2[j] + 2 * k3[j] + k4[j]);
  }
  return x;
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

TEST_CASE("Test solve encloses lotka volterra", "[solve]") {
  Settings settings;
  settings.abstol = 1e-8;
  Hyperrectangle box = Hyperrectangle::from_bounds({4.95, 1.95}, {5.05, 2.05});
  Flowpipe flowpipe =
      solve(lotka_volterra, box.to_models(settings.order_q), 3.0, settings);

  REQUIRE(flowpipe.time_span().upper() == 3.0);

  vector<vector<double>> samples;
  for (double x : {4.95, 5.0, 5.05})
    for (double y : {1.95, 2.0, 2.05})
      samples.push_back({x, y});

  for (const ReachSet &set : flowpipe) {
    vector<Interval> bounds;
    for (const Model &m : set.models)
      bounds.push_back(m.bound());
    double h = set.time.upper() - set.time.lower();
    for (vector<double> &sample : samples) {
      for (double fraction : {0.0, 0.5, 1.0}) {
        vector<double> x = lotka_volterra_rk4(sample, fraction * h);
        for (size_t i = 0; i < 2; i++)
          REQUIRE(bounds[i].contains(Interval(x[i])));
      }
      sample = lotka_volterra_rk4(sample, h);
    }
  }

  const ReachSet &last = flowpipe.back();
  for (size_t i = 0; i < 2; i++) {
    const Model &m = last.models[i];
    Interval end = m.evaluate_last(Interval(m.domain().back().upper())).bound();
    for (const vector<double> &sample : samples)
      REQUIRE(end.contains(Interval(sample[i])));
    REQUIRE(end.width() < 0.5);
  }
}
