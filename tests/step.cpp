#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <string>
#include <taylorflow/Step.hpp>
#include <vector>

using namespace std;
using namespace taylorflow;

namespace {

auto exponential_decay = [](const auto &x) { return vector{-x[0]}; };

vector<Model> initial(double h, unsigned int order) {
  const vector<Interval> domain{Interval(-1.0, 1.0), Interval(0.0, h)};
  return {
      Model(Multivariate::parse("1 + 0.1*a", {"a", "t"}), 0.0, domain, order)};
}

} // namespace

TEST_CASE("Test validated step encloses exponential exponential_decay",
          "[step]") {
  const double h = 0.1;
  Step step = validated_step(exponential_decay, initial(h, 4), 1, 4);
  REQUIRE(step.validated);

  const Model &x = step.models[0];
  REQUIRE(x.remainder().width() < 1e-5);
  for (double a : {-1.0, 0.0, 1.0})
    for (double t : {0.0, 0.05, 0.1}) {
      Interval p = x.polynomial().evaluate({Interval(a), Interval(t)});
      Interval exact = Interval((1.0 + 0.1 * a) * exp(-t));
      REQUIRE((p + x.remainder()).contains(exact));
    }
}

TEST_CASE("Test validated step refines remainder", "[step]") {
  Step coarse = validated_step(exponential_decay, initial(0.1, 4), 1, 4, 10, 0);
  Step fine = validated_step(exponential_decay, initial(0.1, 4), 1, 4, 10, 3);
  REQUIRE(coarse.validated);
  REQUIRE(fine.validated);
  REQUIRE(coarse.models[0].remainder().contains(fine.models[0].remainder()));
  REQUIRE(fine.models[0].remainder().width() <
          coarse.models[0].remainder().width());
}

TEST_CASE("Test validated step encloses square root growth", "[step]") {
  auto growth = [](const auto &x) { return vector{sqrt(x[0])}; };
  const double h = 0.1;
  Step step = validated_step(growth, initial(h, 4), 1, 4);
  REQUIRE(step.validated);

  const Model &x = step.models[0];
  REQUIRE(x.remainder().width() < 1e-5);
  for (double a : {-1.0, 0.0, 1.0})
    for (double t : {0.0, 0.05, 0.1}) {
      Interval p = x.polynomial().evaluate({Interval(a), Interval(t)});
      double root = std::sqrt(1.0 + 0.1 * a) + t / 2.0;
      REQUIRE((p + x.remainder()).contains(Interval(root * root)));
    }
}

TEST_CASE("Test validated step rejects too long step", "[step]") {
  Step step = validated_step(exponential_decay, initial(1.5, 4), 1, 4);
  REQUIRE_FALSE(step.validated);
}
