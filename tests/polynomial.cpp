#include "matchers.hpp"
#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <taylorflow/Polynomial.hpp>
#include <utility>

using namespace std;
using namespace taylorflow;

TEST_CASE("Test point-polynomial evaluation at point", "[polynomial]") {
  vector<Interval> p_coefs = {1.0, 2.0, 3.0};
  Polynomial p(p_coefs);
  Interval result = p.evaluate(2.0);
  REQUIRE(result.lower() == result.upper());
  REQUIRE_THAT(result.lower(), Eq(17.0));
}

TEST_CASE("Test point-polynomial evaluation on interval", "[polynomial]") {}

TEST_CASE("Test interval-polynomial evaluation at point", "[polynomial]") {
  vector<pair<double, double>> coefs = {{-1.0, 2.0}, {0.0, 3.0}, {6.0, 10.0}};
  Polynomial p(coefs);
  Interval result = p.evaluate(2.0);
  REQUIRE_THAT(result.lower(), Eq(23.0));
  REQUIRE_THAT(result.upper(), Eq(48.0));

  result = p.evaluate(-3.0);
  REQUIRE_THAT(result.lower(), Eq(44.0));
  REQUIRE_THAT(result.upper(), Eq(92.0));
}

TEST_CASE("Test interval-polynomial evaluation on interval", "[polynomial]") {
  vector<pair<double, double>> coefs = {{-1.0, 2.0}, {0.0, 3.0}, {6.0, 10.0}};
  Polynomial p(coefs);
  Interval result = p.evaluate(make_pair(-2.0, 3.0));
  REQUIRE_THAT(result.lower(), Eq(-67.0));
  REQUIRE_THAT(result.upper(), Eq(101.0));

  result = p.evaluate(make_pair(-37.0, 410.0));
  REQUIRE_THAT(result.lower(), Eq(-151812.0));
  REQUIRE_THAT(result.upper(), Eq(1682232.0));
}

TEST_CASE("Test polynomial once-integration inplace", "[polynomial]") {
  vector<pair<double, double>> p_coefs = {
      {-1.0, -1.0}, {7.0, 7.0}, {10.0, 10.0}};
  vector<pair<double, double>> p_int_coefs = {
      {0.0, 0.0}, {-1.0, -1.0}, {3.5, 3.5}, {3.333333, 3.333333}};

  Polynomial p(p_coefs);
  p.integrate_inplace();
  REQUIRE_THAT(p, Eq(Polynomial(p_int_coefs)));
}

TEST_CASE("Test polynomial twice-integration inplace", "[polynomial]") {
  vector<pair<double, double>> p_coefs = {
      {-1.0, -1.0}, {7.0, 7.0}, {10.0, 10.0}};
  vector<pair<double, double>> p_tint_coefs = {
      {0.0, 0.0}, {0.0, 0.0}, {-0.5, -0.5}, {2.333333, 2.333333}, {2.5, 2.5}};

  Polynomial p(p_coefs);
  p.integrate_inplace(2);
  REQUIRE_THAT(p, Eq(Polynomial(p_tint_coefs)));
}

TEST_CASE("Test polynomial once-integretion", "[polynomial]") {
  vector<pair<double, double>> p_coefs = {
      {-1.0, -1.0}, {7.0, 7.0}, {10.0, 10.0}};
  vector<pair<double, double>> p_int_coefs = {
      {0.0, 0.0}, {-1.0, -1.0}, {3.5, 3.5}, {3.333333, 3.333333}};
  Polynomial p_int = Polynomial(p_coefs).integrate();
  REQUIRE_THAT(p_int, Eq(Polynomial(p_int_coefs)));
}

TEST_CASE("Test polynomial twice-integretion", "[polynomial]") {
  vector<pair<double, double>> p_coefs = {
      {-1.0, -1.0}, {7.0, 7.0}, {10.0, 10.0}};
  vector<pair<double, double>> p_tint_coefs = {
      {0.0, 0.0}, {0.0, 0.0}, {-0.5, -0.5}, {2.333333, 2.333333}, {2.5, 2.5}};

  Polynomial p_int = Polynomial(p_coefs).integrate(2);
  REQUIRE_THAT(p_int, Eq(Polynomial(p_tint_coefs)));
}

TEST_CASE("Test point polynomial composition", "[polynomial]") {
  Polynomial p(vector<double>{1.0, 0.0, 1.0});
  Polynomial g(vector<double>{1.0, 0.0, 1.0});
  Polynomial expected(vector<double>{2, 0, 2, 0, 1});
  Polynomial comp = g.compose(p);
  REQUIRE_THAT(comp, Eq(expected));
}

TEST_CASE("Test polynomial truncation keeps degree + 1 coefficients",
          "[polynomial]") {
  vector<pair<double, double>> p_coefs = {
      {1.0, 1.0}, {2.0, 2.0}, {3.0, 3.0}, {4.0, 4.0}};
  vector<pair<double, double>> p_trunc_coefs = {{1.0, 1.0}, {2.0, 2.0}};

  Polynomial p(p_coefs);
  Polynomial p_trunc = p.truncate(1);
  REQUIRE(p_trunc.degree() == 2);
  REQUIRE_THAT(p_trunc, Eq(Polynomial(p_trunc_coefs)));
  REQUIRE(p.degree() == 4);

  p.truncate_inplace(1);
  REQUIRE(p.degree() == 2);
  REQUIRE_THAT(p, Eq(Polynomial(p_trunc_coefs)));
}

TEST_CASE("Test polynomial evaluation at point outward rounding",
          "[polynomial]") {
  Polynomial p(vector<Interval>{0.0, 0.0, 1.0});
  Interval result = p.evaluate(nextafter(1.0, 2.0));
  REQUIRE(result.lower() < result.upper());
}

TEST_CASE("Test polynomial integration outward rounding", "[polynomial]") {
  Polynomial p(vector<Interval>{1.0, 1.0, 1.0});
  Interval third = p.integrate().coef(3);
  REQUIRE(third.lower() < third.upper());

  p.integrate_inplace();
  third = p.coef(3);
  REQUIRE(third.lower() < third.upper());
}
