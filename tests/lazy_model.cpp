#include "matchers.hpp"
#include <catch2/catch_test_macros.hpp>
#include <stdexcept>
#include <string>
#include <taylorflow/LazyModel.hpp>
#include <taylorflow/TaylorModel.hpp>
#include <taylorflow/VectorField.hpp>
#include <vector>

using namespace std;
using namespace taylorflow;

namespace {

const vector<Interval> box{Interval(-1.0, 1.0), Interval(-1.0, 1.0),
                           Interval(0.0, 0.5)};

Model variable(size_t index, unsigned int order,
               Interval remainder = Interval(0.0)) {
  return Model(Multivariate::variable(3, index), remainder, box, order);
}

void require_same(const LazyModel &lazy, const Model &eager) {
  REQUIRE_THAT(lazy.polynomial().get(), Eq(eager.polynomial()));
  REQUIRE_THAT(lazy.remainder().get(), Eq(eager.remainder()));
}

auto robertson = [](const auto &x) {
  const Interval alpha = 0.4_iv, beta = 1e4_iv, gamma = 3e7_iv;
  return vector{-alpha * x[0] + beta * x[1] * x[2],
                alpha * x[0] - beta * x[1] * x[2] - gamma * x[1] * x[1],
                gamma * x[1] * x[1]};
};

auto lotka_volterra = [](const auto &x) {
  return vector{2.0 * x[1] - x[0] * x[1], 0.5 * x[0] * x[1] - x[1]};
};

template <typename T>
vector<T> picard(const vector<T> &initial, const vector<T> &current) {
  vector<T> derivative = lotka_volterra(current);
  vector<T> next;
  for (size_t i = 0; i < current.size(); i++)
    next.push_back(initial[i] + derivative[i].integrate(2));
  return next;
}

} // namespace

TEST_CASE("Test lazy taylor model matches eager arithmetic",
          "[lazymodel]") {
  Model x = variable(0, 3, Interval(-0.1, 0.1));
  Model y = variable(1, 3, Interval(0.0, 0.2));
  Model t = variable(2, 3);
  auto expression = [](const auto &a, const auto &b, const auto &c) {
    return (2.0 - a * b * a + b * 3.0 - (-a)) * c + 1.0;
  };

  LazyModel lazy = expression(LazyModel(x), LazyModel(y), LazyModel(t));
  Model eager = expression(x, y, t);
  require_same(lazy, eager);
  REQUIRE_THAT(lazy.bound(), Eq(eager.bound()));
  require_same(lazy.integrate(2), eager.integrate(2));

  Model forced = lazy.get();
  REQUIRE_THAT(forced.polynomial(), Eq(eager.polynomial()));
  REQUIRE_THAT(forced.remainder(), Eq(eager.remainder()));
}

TEST_CASE("Test lazy taylor model compound operators", "[lazymodel]") {
  Model x = variable(0, 2, Interval(-0.1, 0.1));
  Model y = variable(1, 2);
  LazyModel lazy(x);
  lazy *= LazyModel(y);
  lazy += LazyModel(x);
  lazy -= Interval(1.0);
  lazy *= 2.0;
  require_same(lazy, (x * y + x - 1.0) * 2.0);
}

TEST_CASE("Test lazy taylor model rejects mismatched models",
          "[lazymodel]") {
  LazyModel x(variable(0, 2));
  REQUIRE_THROWS_AS(x + LazyModel(variable(1, 3)), invalid_argument);
  REQUIRE_THROWS_AS(x.integrate(3), out_of_range);
  LazyModel shifted(Model(Multivariate::variable(1, 0), Interval(0.0),
                          {Interval(1.0, 2.0)}, 2));
  REQUIRE_THROWS_AS(shifted.integrate(0), invalid_argument);
}

TEST_CASE("Test vector field on lazy taylor models",
          "[lazymodel][vectorfield]") {
  STATIC_REQUIRE(VectorField<decltype(robertson), LazyModel>);
  for (unsigned int order : {1u, 2u}) {
    vector<Model> eager;
    vector<LazyModel> lazy;
    for (size_t i = 0; i < 3; i++) {
      eager.push_back(variable(i, order, Interval(-0.01, 0.01)));
      lazy.emplace_back(eager.back());
    }
    vector<Model> expected = robertson(eager);
    vector<LazyModel> result = robertson(lazy);
    for (size_t i = 0; i < 3; i++)
      require_same(result[i], expected[i]);
  }
}

TEST_CASE("Test changing a remainder only recomputes remainder nodes",
          "[lazymodel]") {
  LazyModel x(variable(0, 3, Interval(-0.1, 0.1)));
  LazyModel y(variable(1, 3));
  LazyModel z = x * y * x;
  z.get();
  size_t polynomial_evaluations = z.polynomial().evaluations();
  size_t remainder_evaluations = z.remainder().evaluations();

  x.remainder().set(Interval(-0.2, 0.2));
  Model x_wide = variable(0, 3, Interval(-0.2, 0.2));
  require_same(z, x_wide * variable(1, 3) * x_wide);
  REQUIRE(z.polynomial().evaluations() == polynomial_evaluations);
  REQUIRE(z.remainder().evaluations() - remainder_evaluations == 4);
}

TEST_CASE("Test partial picard iteration only refines remainders",
          "[lazymodel][picard]") {
  const vector<string> names{"dx", "dy", "t"};
  const vector<Interval> domain{Interval(-1.0, 1.0), Interval(-1.0, 1.0),
                                Interval(0.0, 0.02)};
  const unsigned int order = 4;
  vector<Model> initial{
      Model(Multivariate::parse("1 + 0.1*dx", names), 0.0, domain, order),
      Model(Multivariate::parse("2 + 0.1*dy", names), 0.0, domain, order)};

  vector<Model> current = initial;
  for (unsigned int i = 0; i <= order + 1; i++) {
    vector<Model> iterate;
    for (const Model &m : picard(initial, current))
      iterate.push_back(Model(m.polynomial(), 0.0, domain, order));
    current = iterate;
  }

  vector<LazyModel> lazy_initial, lazy_current;
  for (size_t i = 0; i < 2; i++) {
    lazy_initial.emplace_back(initial[i]);
    lazy_current.emplace_back(current[i]);
  }
  vector<LazyModel> next = picard(lazy_initial, lazy_current);
  auto polynomial_evaluations = [&next]() {
    return next[0].polynomial().evaluations() +
           next[1].polynomial().evaluations();
  };

  Interval candidate(-1e-12, 1e-12);
  bool contained = false;
  size_t evaluations_after_first = 0;
  for (int attempt = 0; attempt < 60 && !contained; attempt++) {
    for (LazyModel &m : lazy_current)
      m.remainder().set(candidate);
    contained = true;
    for (size_t i = 0; i < 2; i++) {
      Interval excess =
          (next[i].polynomial().get() - current[i].polynomial())
              .evaluate(domain) +
          next[i].remainder().get();
      contained = contained && candidate.contains(excess);
    }
    if (attempt == 0)
      evaluations_after_first = polynomial_evaluations();
    if (!contained)
      candidate = candidate * 2.0;
  }

  REQUIRE(contained);
  REQUIRE(candidate.width() < 1e-3);
  REQUIRE(polynomial_evaluations() == evaluations_after_first);

  vector<Model> eager_current;
  for (const Model &m : current)
    eager_current.push_back(Model(m.polynomial(), candidate, domain, order));
  vector<Model> eager_next = picard(initial, eager_current);
  for (size_t i = 0; i < 2; i++)
    require_same(next[i], eager_next[i]);
}
