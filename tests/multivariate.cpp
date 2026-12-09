#include "matchers.hpp"
#include <catch2/catch_test_macros.hpp>
#include <stdexcept>
#include <string>
#include <taylorflow/Multivariate.hpp>
#include <vector>

using namespace std;
using namespace taylorflow;

TEST_CASE("Test multivariate terms are in graded lexicographic order",
          "[multivariate]") {
  Multivariate p(2,
                 {{{2, 0}, 1.0}, {{0, 0}, 2.0}, {{0, 1}, 3.0}, {{1, 1}, 4.0}});
  vector<Monomial> order;
  for (const auto &[m, c] : p)
    order.push_back(m);
  REQUIRE(order == vector<Monomial>{{0, 0}, {0, 1}, {1, 1}, {2, 0}});
  REQUIRE(p.degree() == 2);
  REQUIRE(p.terms() == 4);
}

TEST_CASE("Test multivariate construction merges and drops zero terms",
          "[multivariate]") {
  Multivariate p(2, {{{1, 0}, 1.0}, {{1, 0}, 2.0}, {{0, 1}, 0.0}});
  REQUIRE(p.terms() == 1);
  REQUIRE_THAT(p.coef({1, 0}), Eq(Interval(3.0)));
  REQUIRE_THAT(p.coef({0, 1}), Eq(Interval(0.0)));
}

TEST_CASE("Test multivariate construction rejects wrong monomial size",
          "[multivariate]") {
  REQUIRE_THROWS_AS(Multivariate(2, {{{1, 0, 0}, 1.0}}), invalid_argument);
}

TEST_CASE("Test multivariate addition and subtraction", "[multivariate]") {
  Multivariate p(2, {{{1, 0}, 1.0}, {{0, 1}, 2.0}});
  Multivariate q(2, {{{0, 1}, 3.0}, {{2, 0}, 4.0}});
  REQUIRE_THAT(p + q, Eq(Multivariate(
                          2, {{{1, 0}, 1.0}, {{0, 1}, 5.0}, {{2, 0}, 4.0}})));
  REQUIRE_THAT(p - q, Eq(Multivariate(
                          2, {{{1, 0}, 1.0}, {{0, 1}, -1.0}, {{2, 0}, -4.0}})));

  p += q;
  REQUIRE_THAT(
      p, Eq(Multivariate(2, {{{1, 0}, 1.0}, {{0, 1}, 5.0}, {{2, 0}, 4.0}})));
}

TEST_CASE("Test multivariate subtraction cancels terms", "[multivariate]") {
  Multivariate p(2, {{{1, 0}, 1.0}, {{0, 1}, 2.0}});
  REQUIRE((p - p).terms() == 0);
}

TEST_CASE("Test multivariate operations reject mismatched variables",
          "[multivariate]") {
  Multivariate p = Multivariate::variable(2, 0);
  Multivariate q = Multivariate::variable(3, 0);
  REQUIRE_THROWS_AS(p + q, invalid_argument);
  REQUIRE_THROWS_AS(p * q, invalid_argument);
}

TEST_CASE("Test multivariate multiplication", "[multivariate]") {
  Multivariate x = Multivariate::variable(2, 0);
  Multivariate y = Multivariate::variable(2, 1);
  Multivariate expected(2, {{{2, 0}, 1.0}, {{1, 1}, 2.0}, {{0, 2}, 1.0}});
  REQUIRE_THAT((x + y) * (x + y), Eq(expected));
  REQUIRE_THAT((x + y).pow(2), Eq(expected));
  REQUIRE_THAT((x + y).pow(0), Eq(Multivariate::constant(2, 1.0)));
}

TEST_CASE("Test multivariate scalar multiplication", "[multivariate]") {
  Multivariate p(2, {{{1, 0}, 2.0}, {{0, 1}, -3.0}});
  Multivariate expected(
      2, {{{1, 0}, Interval(2.0, 4.0)}, {{0, 1}, Interval(-6.0, -3.0)}});
  REQUIRE_THAT(p * Interval(1.0, 2.0), Eq(expected));

  p *= Interval(1.0, 2.0);
  REQUIRE_THAT(p, Eq(expected));
}

TEST_CASE("Test multivariate negation", "[multivariate]") {
  Multivariate p(2, {{{0, 0}, Interval(1.0, 2.0)}, {{1, 0}, -3.0}});
  Multivariate expected(2, {{{0, 0}, Interval(-2.0, -1.0)}, {{1, 0}, 3.0}});
  REQUIRE_THAT(-p, Eq(expected));
  REQUIRE_THAT(-(-p), Eq(p));
}

TEST_CASE("Test multivariate constant addition and subtraction",
          "[multivariate]") {
  Multivariate x = Multivariate::variable(2, 0);
  REQUIRE_THAT(x + 2.0, Eq(Multivariate(2, {{{0, 0}, 2.0}, {{1, 0}, 1.0}})));
  REQUIRE_THAT(x - 2.0, Eq(Multivariate(2, {{{0, 0}, -2.0}, {{1, 0}, 1.0}})));
  REQUIRE_THAT(2.0 + x, Eq(Multivariate(2, {{{0, 0}, 2.0}, {{1, 0}, 1.0}})));
  REQUIRE_THAT(2.0 - x, Eq(Multivariate(2, {{{0, 0}, 2.0}, {{1, 0}, -1.0}})));
  REQUIRE((x + 2.0 - 2.0).terms() == 1);

  Multivariate p = x;
  p += Interval(-1.0, 1.0);
  REQUIRE_THAT(p, Eq(Multivariate(
                      2, {{{0, 0}, Interval(-1.0, 1.0)}, {{1, 0}, 1.0}})));
  p -= Interval(-1.0, 1.0);
  REQUIRE_THAT(p, Eq(Multivariate(
                      2, {{{0, 0}, Interval(-2.0, 2.0)}, {{1, 0}, 1.0}})));
}

TEST_CASE("Test multivariate left scalar multiplication", "[multivariate]") {
  Multivariate p(2, {{{1, 0}, 2.0}, {{0, 1}, -3.0}});
  REQUIRE_THAT(Interval(1.0, 2.0) * p, Eq(p * Interval(1.0, 2.0)));
  REQUIRE_THAT(-2.0 * p, Eq(Multivariate(2, {{{1, 0}, -4.0}, {{0, 1}, 6.0}})));
}

TEST_CASE("Test multivariate vector field from operators", "[multivariate]") {
  const double alpha = 0.4, beta = 1e4, gamma = 3e7;
  Multivariate x = Multivariate::variable(3, 0);
  Multivariate y = Multivariate::variable(3, 1);
  Multivariate z = Multivariate::variable(3, 2);
  vector<Multivariate> f{-alpha * x + beta * y * z,
                         alpha * x - beta * y * z - gamma * y * y,
                         gamma * y * y};
  vector<Interval> point{1.0, 0.0, 0.0};
  REQUIRE_THAT(f[0].evaluate(point), Eq(Interval(-0.4)));
  REQUIRE_THAT(f[1].evaluate(point), Eq(Interval(0.4)));
  REQUIRE_THAT(f[2].evaluate(point), Eq(Interval(0.0)));
  REQUIRE((f[0] + f[1] + f[2]).terms() == 0);
}

TEST_CASE("Test multivariate evaluation at point", "[multivariate]") {
  Multivariate p(2, {{{2, 1}, 3.0}, {{2, 2}, 7.0}, {{2, 3}, 14.0}});
  Interval result = p.evaluate({2.0, 1.0});
  REQUIRE_THAT(result, Eq(Interval(96.0)));
}

TEST_CASE("Test multivariate evaluation over box", "[multivariate]") {
  Multivariate p(2, {{{0, 0}, Interval(-1.0, 1.0)}, {{1, 1}, 1.0}});
  Interval result = p.evaluate({Interval(-1.0, 1.0), Interval(0.0, 2.0)});
  REQUIRE_THAT(result, Eq(Interval(-3.0, 3.0)));
}

TEST_CASE("Test multivariate evaluation rejects wrong point size",
          "[multivariate]") {
  Multivariate p = Multivariate::variable(2, 0);
  REQUIRE_THROWS_AS(p.evaluate({1.0}), invalid_argument);
}

TEST_CASE("Test multivariate partial evaluation", "[multivariate]") {
  Multivariate p(2, {{{2, 1}, 3.0}, {{2, 2}, 7.0}, {{2, 3}, 14.0}});
  Multivariate expected(2, {{{0, 1}, 12.0}, {{0, 2}, 28.0}, {{0, 3}, 56.0}});
  REQUIRE_THAT(p.evaluate(0, 2.0), Eq(expected));
}

TEST_CASE("Test multivariate substitution", "[multivariate]") {
  Multivariate x = Multivariate::variable(2, 0);
  Multivariate y = Multivariate::variable(2, 1);
  Multivariate p = x * x * y;
  Multivariate expected(2, {{{0, 1}, 1.0}, {{0, 2}, 2.0}, {{0, 3}, 1.0}});
  REQUIRE_THAT(p.substitute(0, y + Multivariate::constant(2, 1.0)),
               Eq(expected));
}

TEST_CASE("Test multivariate integration", "[multivariate]") {
  Multivariate p(2, {{{1, 1}, 2.0}, {{0, 2}, 3.0}});
  Multivariate expected(2, {{{2, 1}, 1.0}, {{1, 2}, 3.0}});
  REQUIRE_THAT(p.integrate(0), Eq(expected));

  p.integrate_inplace(0);
  REQUIRE_THAT(p, Eq(expected));
}

TEST_CASE("Test multivariate definite integration with variable bound",
          "[multivariate]") {
  Multivariate s = Multivariate::variable(2, 0);
  Multivariate t = Multivariate::variable(2, 1);
  Multivariate zero(2);
  Multivariate expected(2, {{{0, 2}, 0.5}});
  REQUIRE_THAT(s.integrate(0, zero, t), Eq(expected));
}

TEST_CASE("Test multivariate integration outward rounding", "[multivariate]") {
  Multivariate p(1, {{{2}, 1.0}});
  Interval third = p.integrate(0).coef({3});
  REQUIRE(third.lower() < third.upper());
}

TEST_CASE("Test multivariate truncation by total degree", "[multivariate]") {
  Multivariate p(2,
                 {{{0, 0}, 1.0}, {{1, 0}, 2.0}, {{1, 1}, 3.0}, {{0, 3}, 4.0}});
  Multivariate expected(2, {{{0, 0}, 1.0}, {{1, 0}, 2.0}, {{1, 1}, 3.0}});
  REQUIRE_THAT(p.truncate(2), Eq(expected));
  REQUIRE(p.degree() == 3);

  p.truncate_inplace(2);
  REQUIRE_THAT(p, Eq(expected));
  REQUIRE(p.degree() == 2);
}

TEST_CASE("Test multivariate split by total degree", "[multivariate]") {
  Multivariate p(2,
                 {{{0, 0}, 1.0}, {{1, 0}, 2.0}, {{1, 1}, 3.0}, {{0, 3}, 4.0}});
  auto [low, high] = p.split(1);
  REQUIRE_THAT(low, Eq(Multivariate(2, {{{0, 0}, 1.0}, {{1, 0}, 2.0}})));
  REQUIRE_THAT(high, Eq(Multivariate(2, {{{1, 1}, 3.0}, {{0, 3}, 4.0}})));
  REQUIRE(low + high == p);
}

TEST_CASE("Test multivariate evaluation uses tight even powers",
          "[multivariate]") {
  Multivariate p(1, {{{2}, 1.0}});
  REQUIRE_THAT(p.evaluate({Interval(-1.0, 2.0)}), Eq(Interval(0.0, 4.0)));
  REQUIRE_THAT(p.evaluate(0, Interval(-1.0, 2.0)),
               Eq(Multivariate::constant(1, Interval(0.0, 4.0))));
}

TEST_CASE("Test multivariate parsing", "[multivariate][parse]") {
  vector<string> names{"x", "y"};
  REQUIRE_THAT(Multivariate::parse("2.0*y + -1.0*x*y", names),
               Eq(Multivariate(2, {{{0, 1}, 2.0}, {{1, 1}, -1.0}})));
  REQUIRE_THAT(
      Multivariate::parse("1 - x^2*y + 3 * x * x", names),
      Eq(Multivariate(2, {{{0, 0}, 1.0}, {{2, 1}, -1.0}, {{2, 0}, 3.0}})));
  REQUIRE_THAT(Multivariate::parse("[-1, 1]*x + 1e-3", names),
               Eq(Multivariate(
                   2, {{{1, 0}, Interval(-1.0, 1.0)}, {{0, 0}, 1e-3}})));
  REQUIRE_THAT(Multivariate::parse("-x + x", names), Eq(Multivariate(2)));
  REQUIRE_THAT(Multivariate::parse("y^0", names),
               Eq(Multivariate::constant(2, 1.0)));
}

TEST_CASE("Test multivariate parsing rejects invalid input",
          "[multivariate][parse]") {
  vector<string> names{"x", "y"};
  REQUIRE_THROWS_AS(Multivariate::parse("", names), invalid_argument);
  REQUIRE_THROWS_AS(Multivariate::parse("x + z", names), invalid_argument);
  REQUIRE_THROWS_AS(Multivariate::parse("2x", names), invalid_argument);
  REQUIRE_THROWS_AS(Multivariate::parse("x^", names), invalid_argument);
  REQUIRE_THROWS_AS(Multivariate::parse("x +", names), invalid_argument);
  REQUIRE_THROWS_AS(Multivariate::parse("[2, 1]", names), invalid_argument);
  REQUIRE_THROWS_AS(Multivariate::parse("[1, 2", names), invalid_argument);
}

TEST_CASE("Test multivariate picard iteration for TMFC paper example",
          "[multivariate][picard]") {
  Multivariate one = Multivariate::constant(1, 1.0);
  Multivariate g(1);
  for (int i = 0; i < 4; i++) {
    g = (one + g * g).integrate(0).truncate(3);
  }
  Multivariate expected(1, {{{1}, 1.0}, {{3}, 1.0 / 3.0}});
  REQUIRE_THAT(g, Eq(expected));
}

TEST_CASE("Test multivariate parsing encloses decimal constants",
          "[multivariate][parse]") {
  vector<string> names{"x", "y"};
  Interval tenth = Multivariate::parse("0.1*x", names).coef({1, 0});
  REQUIRE(tenth.lower() < 0.1);
  REQUIRE(0.1 < tenth.upper());

  Interval range = Multivariate::parse("[0.1, 0.3]*y", names).coef({0, 1});
  REQUIRE(range.lower() < 0.1);
  REQUIRE(0.3 < range.upper());

  REQUIRE(Multivariate::parse("2*x", names).coef({1, 0}) == Interval(2.0));
}

TEST_CASE("Test multivariate append variable", "[multivariate]") {
  Multivariate p = Multivariate::parse("1 + 2*x - x*y^2", {"x", "y"});
  Multivariate appended = p.append_variable();
  REQUIRE(appended.variables() == 3);
  REQUIRE(appended.terms() == p.terms());
  REQUIRE_THAT(appended,
               Eq(Multivariate::parse("1 + 2*x - x*y^2", {"x", "y", "t"})));
  REQUIRE_THAT(appended * Multivariate::variable(3, 2),
               Eq(Multivariate::parse("t + 2*x*t - x*y^2*t", {"x", "y", "t"})));

  Multivariate zero = Multivariate(0).append_variable();
  REQUIRE(zero.variables() == 1);
  REQUIRE(zero.terms() == 0);
}

TEST_CASE("Test multivariate drop variable", "[multivariate]") {
  Multivariate p = Multivariate::parse("1 + 2*x - x*y^2", {"x", "y"});
  REQUIRE_THAT(p.append_variable().drop_variable(), Eq(p));
  REQUIRE_THROWS_AS(Multivariate::parse("x*t", {"x", "t"}).drop_variable(),
                    invalid_argument);
  REQUIRE_THROWS_AS(Multivariate(0).drop_variable(), out_of_range);
}

TEST_CASE("Test multivariate split by time and spatial order",
          "[multivariate]") {
  const vector<string> names{"x", "y", "t"};
  Multivariate p =
      Multivariate::parse("1 + x + x*y + x*t^3 + x*y*t + t^4", names);

  REQUIRE_THAT(p.split(Order(2)).first,
               Eq(Multivariate::parse("1 + x + x*y", names)));

  auto [low, high] = p.split(Order(1, 3, 2));
  REQUIRE_THAT(low, Eq(Multivariate::parse("1 + x + x*t^3", names)));
  REQUIRE_THAT(high, Eq(Multivariate::parse("x*y + x*y*t + t^4", names)));

  REQUIRE(Order(1, 3, 2).keeps({1, 0, 3}));
  REQUIRE_FALSE(Order(1, 3, 2).keeps({0, 0, 4}));
  REQUIRE_FALSE(Order(1, 3, 2).keeps({1, 1, 0}));
  REQUIRE(Order(4).keeps({1, 0, 3}));
  REQUIRE_FALSE(Order(3).keeps({1, 0, 3}));
}
