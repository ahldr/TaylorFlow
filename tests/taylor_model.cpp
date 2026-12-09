#include "matchers.hpp"
#include <catch2/catch_test_macros.hpp>
#include <stdexcept>
#include <taylorflow/TaylorModel.hpp>
#include <taylorflow/VectorField.hpp>
#include <vector>

using namespace std;
using namespace taylorflow;

namespace {

const vector<Interval> box{Interval(-1.0, 1.0), Interval(-1.0, 1.0),
                           Interval(-1.0, 1.0)};

Model variable(size_t index, unsigned int order,
               Interval remainder = Interval(0.0)) {
  return Model(Multivariate::variable(3, index), remainder, box, order);
}

auto robertson = [](const auto &x) {
  const Interval alpha = 0.4_iv, beta = 1e4_iv, gamma = 3e7_iv;
  return vector{-alpha * x[0] + beta * x[1] * x[2],
                alpha * x[0] - beta * x[1] * x[2] - gamma * x[1] * x[1],
                gamma * x[1] * x[1]};
};

} // namespace

TEST_CASE("Test taylor model construction truncates into remainder",
          "[taylormodel]") {
  Multivariate p(3, {{{1, 0, 0}, 1.0}, {{3, 0, 0}, 2.0}});
  Model m(p, Interval(0.0), box, 2);
  REQUIRE_THAT(m.polynomial(), Eq(Multivariate::variable(3, 0)));
  REQUIRE_THAT(m.remainder(), Eq(Interval(-2.0, 2.0)));
}

TEST_CASE("Test taylor model construction rejects wrong domain size",
          "[taylormodel]") {
  REQUIRE_THROWS_AS(
      Model(Multivariate::variable(2, 0), Interval(0.0), box, 2),
      invalid_argument);
}

TEST_CASE("Test taylor model addition and subtraction", "[taylormodel]") {
  Model x = variable(0, 2, Interval(-0.1, 0.1));
  Model y = variable(1, 2, Interval(0.0, 0.2));
  Model sum = x + y;
  REQUIRE_THAT(sum.polynomial(),
               Eq(Multivariate(3, {{{1, 0, 0}, 1.0}, {{0, 1, 0}, 1.0}})));
  REQUIRE_THAT(sum.remainder(), Eq(Interval(-0.1, 0.3)));

  Model difference = x - y;
  REQUIRE_THAT(difference.polynomial(),
               Eq(Multivariate(3, {{{1, 0, 0}, 1.0}, {{0, 1, 0}, -1.0}})));
  REQUIRE_THAT(difference.remainder(), Eq(Interval(-0.3, 0.1)));

  x += y;
  REQUIRE_THAT(x.polynomial(), Eq(sum.polynomial()));
  REQUIRE_THAT(x.remainder(), Eq(sum.remainder()));
}

TEST_CASE("Test taylor model constants", "[taylormodel]") {
  Model x = variable(0, 2, Interval(-0.1, 0.1));
  Model m = 2.0 - 3.0 * x + 1.0;
  REQUIRE_THAT(m.polynomial(),
               Eq(Multivariate(3, {{{0, 0, 0}, 3.0}, {{1, 0, 0}, -3.0}})));
  REQUIRE_THAT(m.remainder(), Eq(Interval(-0.3, 0.3)));

  Model n = -x;
  REQUIRE_THAT(n.polynomial(), Eq(Multivariate(3, {{{1, 0, 0}, -1.0}})));
  REQUIRE_THAT(n.remainder(), Eq(Interval(-0.1, 0.1)));
}

TEST_CASE("Test taylor model multiplication propagates remainders",
          "[taylormodel]") {
  Model x = variable(0, 3, Interval(-0.1, 0.1));
  Model m = x * x;
  REQUIRE_THAT(m.polynomial(), Eq(Multivariate(3, {{{2, 0, 0}, 1.0}})));
  REQUIRE_THAT(m.remainder(), Eq(Interval(-0.21, 0.21)));
}

TEST_CASE("Test taylor model multiplication truncates by order",
          "[taylormodel]") {
  Model x = variable(0, 2);
  Model y = variable(1, 2);
  Model m = x * x * y;
  REQUIRE(m.polynomial().terms() == 0);
  REQUIRE_THAT(m.remainder(), Eq(Interval(-1.0, 1.0)));
  REQUIRE_THAT(m.bound(), Eq(Interval(-1.0, 1.0)));

  x *= y;
  REQUIRE_THAT(x.polynomial(), Eq(Multivariate(3, {{{1, 1, 0}, 1.0}})));
  REQUIRE_THAT(x.remainder(), Eq(Interval(0.0)));
}

TEST_CASE("Test taylor model integration", "[taylormodel]") {
  vector<Interval> domain{Interval(-1.0, 1.0), Interval(0.0, 0.5)};
  Model m(Multivariate(2, {{{1, 0}, 1.0}, {{0, 1}, 2.0}}), Interval(-0.1, 0.1),
          domain, 2);
  Model integrated = m.integrate(1);
  REQUIRE_THAT(integrated.polynomial(),
               Eq(Multivariate(2, {{{1, 1}, 1.0}, {{0, 2}, 1.0}})));
  REQUIRE_THAT(integrated.remainder(), Eq(Interval(-0.05, 0.05)));

  m.integrate_inplace(1);
  REQUIRE_THAT(m.polynomial(), Eq(integrated.polynomial()));
  REQUIRE_THAT(m.remainder(), Eq(integrated.remainder()));
}

TEST_CASE("Test taylor model integration truncates into remainder",
          "[taylormodel]") {
  vector<Interval> domain{Interval(-1.0, 1.0), Interval(0.0, 0.5)};
  Model m(Multivariate(2, {{{1, 0}, 1.0}, {{0, 1}, 2.0}}), Interval(-0.1, 0.1),
          domain, 1);
  Model integrated = m.integrate(1);
  REQUIRE(integrated.polynomial().terms() == 0);
  REQUIRE_THAT(integrated.remainder(), Eq(Interval(-0.55, 0.8)));
}

TEST_CASE("Test taylor model integration rejects invalid variables",
          "[taylormodel]") {
  Model m(Multivariate::variable(1, 0), Interval(0.0), {Interval(1.0, 2.0)},
          2);
  REQUIRE_THROWS_AS(m.integrate(0), invalid_argument);
  REQUIRE_THROWS_AS(m.integrate(1), out_of_range);
}

TEST_CASE("Test taylor model operations reject mismatched models",
          "[taylormodel]") {
  Model x = variable(0, 2);
  REQUIRE_THROWS_AS(x + variable(1, 3), invalid_argument);
  Model narrow(Multivariate::variable(3, 1), Interval(0.0),
               {Interval(0.0, 1.0), Interval(0.0, 1.0), Interval(0.0, 1.0)},
               2);
  REQUIRE_THROWS_AS(x * narrow, invalid_argument);
}

TEST_CASE("Test vector field on multivariate and taylor models",
          "[taylormodel][vectorfield]") {
  STATIC_REQUIRE(VectorField<decltype(robertson)>);
  STATIC_REQUIRE(VectorField<decltype(robertson), Multivariate>);

  vector<Multivariate> polynomials;
  vector<Model> models;
  for (size_t i = 0; i < 3; i++) {
    polynomials.push_back(Multivariate::variable(3, i));
    models.push_back(variable(i, 2));
  }

  vector<Multivariate> expected = robertson(polynomials);
  vector<Model> result = robertson(models);
  REQUIRE(result.size() == 3);
  for (size_t i = 0; i < 3; i++) {
    REQUIRE_THAT(result[i].polynomial(), Eq(expected[i]));
    REQUIRE_THAT(result[i].remainder(), Eq(Interval(0.0)));
  }
}

TEST_CASE("Test vector field truncation moves terms into remainder",
          "[taylormodel][vectorfield]") {
  vector<Model> models;
  for (size_t i = 0; i < 3; i++)
    models.push_back(variable(i, 1));

  vector<Model> result = robertson(models);
  REQUIRE_THAT(result[2].polynomial(), Eq(Multivariate(3)));
  REQUIRE_THAT(result[2].remainder(), Eq(Interval(0.0, 3e7)));
  REQUIRE_THAT(result[0].polynomial(),
               Eq(Multivariate(3, {{{1, 0, 0}, -0.4}})));
  REQUIRE_THAT(result[0].remainder(), Eq(Interval(-1e4, 1e4)));
}

TEST_CASE("Test zero taylor model", "[taylormodel]") {
  Model zero = Model::zero(box, 2);
  REQUIRE(zero.polynomial().terms() == 0);
  REQUIRE(zero.polynomial().variables() == 3);
  REQUIRE_THAT(zero.remainder(), Eq(Interval(0.0)));
  REQUIRE(zero.domain() == box);
  REQUIRE(zero.order() == 2);
  REQUIRE_THAT(zero.bound(), Eq(Interval(0.0)));

  Model x = variable(0, 2, Interval(-0.1, 0.1));
  Model sum = x + zero;
  REQUIRE_THAT(sum.polynomial(), Eq(x.polynomial()));
  REQUIRE_THAT(sum.remainder(), Eq(x.remainder()));
  Model product = x * zero;
  REQUIRE_THAT(product.polynomial(), Eq(Multivariate(3)));
  REQUIRE_THAT(product.remainder(), Eq(Interval(0.0)));
}

TEST_CASE("Test vector field with uncertain parameter state",
          "[taylormodel][vectorfield]") {
  auto decay = [](const vector<Model> &x) {
    return vector{-(x[1] * x[0]), Model::zero(x[0].domain(), x[0].order())};
  };
  STATIC_REQUIRE(VectorField<decltype(decay)>);

  vector<Model> result = decay({variable(0, 2), variable(1, 2)});
  REQUIRE(result.size() == 2);
  REQUIRE_THAT(result[0].polynomial(),
               Eq(Multivariate(3, {{{1, 1, 0}, -1.0}})));
  REQUIRE_THAT(result[0].remainder(), Eq(Interval(0.0)));
  REQUIRE_THAT(result[1].polynomial(), Eq(Multivariate(3)));
  REQUIRE_THAT(result[1].remainder(), Eq(Interval(0.0)));
}

TEST_CASE("Test vector field with time state", "[taylormodel][vectorfield]") {
  auto forced = [](const vector<Model> &x) {
    Model one = Model::zero(x[0].domain(), x[0].order()) + Interval(1.0);
    return vector{x[1] * x[0], one};
  };
  STATIC_REQUIRE(VectorField<decltype(forced)>);

  vector<Model> result = forced({variable(0, 2), variable(1, 2)});
  REQUIRE(result.size() == 2);
  REQUIRE_THAT(result[0].polynomial(),
               Eq(Multivariate(3, {{{1, 1, 0}, 1.0}})));
  REQUIRE_THAT(result[0].remainder(), Eq(Interval(0.0)));
  REQUIRE_THAT(result[1].polynomial(), Eq(Multivariate::constant(3, 1.0)));
  REQUIRE_THAT(result[1].remainder(), Eq(Interval(0.0)));
}

TEST_CASE("Test taylor model append variable", "[taylormodel]") {
  Model m = variable(0, 3, Interval(-0.1, 0.1)) * variable(1, 3);
  Model appended = m.append_variable(Interval(0.0, 0.5));
  REQUIRE_THAT(appended.polynomial(),
               Eq(Multivariate(4, {{{1, 1, 0, 0}, 1.0}})));
  REQUIRE_THAT(appended.remainder(), Eq(m.remainder()));
  REQUIRE(appended.domain().size() == 4);
  REQUIRE(appended.domain().back() == Interval(0.0, 0.5));
  REQUIRE(appended.order() == 3);
  REQUIRE_THAT(appended.bound(), Eq(m.bound()));

  Model integrated = appended.integrate(3);
  REQUIRE_THAT(integrated.polynomial(),
               Eq(Multivariate(4, {{{1, 1, 0, 1}, 1.0}})));
  REQUIRE_THAT(integrated.remainder(), Eq(Interval(-0.05, 0.05)));
  REQUIRE_NOTHROW(appended + Model::zero(appended.domain(), 3));
}

TEST_CASE("Test taylor model evaluate last variable", "[taylormodel]") {
  Model m = variable(0, 3, Interval(-0.1, 0.1)).append_variable(
      Interval(0.0, 0.5));
  Model x = m + m.integrate(3);
  Model evaluated = x.evaluate_last(Interval(0.5));
  REQUIRE_THAT(evaluated.polynomial(),
               Eq(Multivariate(3, {{{1, 0, 0}, 1.5}})));
  REQUIRE_THAT(evaluated.remainder(), Eq(x.remainder()));
  REQUIRE(evaluated.domain().size() == 3);
  REQUIRE(evaluated.order() == 3);
  REQUIRE_THROWS_AS(x.evaluate_last(Interval(1.0)), invalid_argument);
}

TEST_CASE("Test taylor model append time truncates by time order",
          "[taylormodel]") {
  Model x = variable(0, 1);
  Model lifted = x.append_time(Interval(0.0, 0.5), 3);
  REQUIRE(lifted.order() == Order(1, 3, 3));

  Model t(Multivariate::variable(4, 3), Interval(0.0), lifted.domain(),
          lifted.order());
  Model kept = lifted * t * t * t;
  REQUIRE_THAT(kept.polynomial(), Eq(Multivariate(4, {{{1, 0, 0, 3}, 1.0}})));
  REQUIRE_THAT(kept.remainder(), Eq(Interval(0.0)));

  Model dropped = kept.integrate(3);
  REQUIRE(dropped.polynomial().terms() == 0);
  REQUIRE_THAT(dropped.remainder(), Eq(Interval(-0.015625, 0.015625)));

  Model squared = lifted * lifted;
  REQUIRE(squared.polynomial().terms() == 0);

  REQUIRE(kept.evaluate_last(Interval(0.5)).order() == Order(1));
  REQUIRE_THROWS_AS(lifted.append_time(Interval(0.0, 1.0), 3),
                    invalid_argument);
}
