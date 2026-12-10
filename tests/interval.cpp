#include "matchers.hpp"
#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <stdexcept>
#include <taylorflow/Interval.hpp>

using namespace std;
using namespace taylorflow;

TEST_CASE("Test interval multiplication", "[interval]") {
  Interval i1(make_pair(-7.0, 33.0));
  Interval i2(make_pair(14.0, 107.0));
  Interval i3(make_pair(-749.0, 3531.0));
  Interval result = i1 * i2;

  REQUIRE_THAT(result, Eq(i3));
  i1 *= i2;
  REQUIRE_THAT(i1, Eq(i3));
}

TEST_CASE("Test interval scalar multiplication", "[interval]") {
  Interval i1(make_pair(1.0, 2.0));
  REQUIRE_THAT(i1 * 3.0, Eq(Interval(make_pair(3.0, 6.0))));
  REQUIRE_THAT(i1 * -1.0, Eq(Interval(make_pair(-2.0, -1.0))));

  Interval i2(make_pair(-7.0, 33.0));
  REQUIRE_THAT(i2 * -2.0, Eq(Interval(make_pair(-66.0, 14.0))));

  i1 *= -1.0;
  REQUIRE_THAT(i1, Eq(Interval(make_pair(-2.0, -1.0))));
  i2 *= -2.0;
  REQUIRE_THAT(i2, Eq(Interval(make_pair(-66.0, 14.0))));
}

TEST_CASE("Test interval scalar division", "[interval]") {
  Interval i1(make_pair(1.0, 2.0));
  REQUIRE(ieq(i1 / 2.0, Interval(make_pair(0.5, 1.0))));
  REQUIRE(ieq(i1 / -2.0, Interval(make_pair(-1.0, -0.5))));
}

TEST_CASE("Test interval addition", "[interval]") {
  Interval i1(make_pair(-7.0, 33.0));
  Interval i2(make_pair(14.0, 107.0));
  Interval i3(make_pair(7.0, 140.0));
  Interval result = i1 + i2;

  REQUIRE_THAT(result, Eq(i3));
  i1 += i2;
  REQUIRE_THAT(i1, Eq(i3));
}

TEST_CASE("Test interval subtraction", "[interval]") {
  Interval i1(make_pair(-7.0, 33.0));
  Interval i2(make_pair(14.0, 107.0));
  Interval i3(make_pair(-114.0, 19.0));
  Interval result = i1 - i2;

  REQUIRE_THAT(result, Eq(i3));
  i1 -= i2;
  REQUIRE_THAT(i1, Eq(i3));

  Interval i4(make_pair(1.0, 2.0));
  Interval i5(make_pair(0.0, 5.0));
  REQUIRE_THAT(i4 - i5, Eq(Interval(make_pair(-4.0, 2.0))));
  i4 -= i4;
  REQUIRE_THAT(i4, Eq(Interval(make_pair(-1.0, 1.0))));
}

TEST_CASE("Test interval equality, width and containment", "[interval]") {
  REQUIRE(Interval(1.0, 2.0) == Interval(1.0, 2.0));
  REQUIRE(Interval(1.0, 2.0) != Interval(1.0, 3.0));
  REQUIRE(deq(Interval(-1.0, 2.0).width(), 3.0));
  REQUIRE(Interval(-1.0, 2.0).contains(Interval(0.0, 1.0)));
  REQUIRE(Interval(-1.0, 2.0).contains(Interval(-1.0, 2.0)));
  REQUIRE(Interval(-1.0, 2.0).contains(0.0));
  REQUIRE_FALSE(Interval(-1.0, 2.0).contains(Interval(0.0, 3.0)));
}

TEST_CASE("Test interval powers", "[interval]") {
  REQUIRE_THAT(Interval::pow(Interval(-1.0, 2.0), 0), Eq(Interval(1.0)));
  REQUIRE_THAT(Interval::pow(Interval(-1.0, 2.0), 1),
               Eq(Interval(-1.0, 2.0)));
  REQUIRE_THAT(Interval::pow(Interval(-1.0, 2.0), 2), Eq(Interval(0.0, 4.0)));
  REQUIRE_THAT(Interval::pow(Interval(-3.0, -1.0), 2), Eq(Interval(1.0, 9.0)));
  REQUIRE_THAT(Interval::pow(Interval(1.0, 2.0), 3), Eq(Interval(1.0, 8.0)));
  REQUIRE_THAT(Interval::pow(Interval(-2.0, 1.0), 3), Eq(Interval(-8.0, 1.0)));
}

TEST_CASE("Test interval power outward rounding", "[interval]") {
  Interval tenth = Interval::pow(Interval(0.1), 3);
  REQUIRE(tenth.lower() < tenth.upper());
}

TEST_CASE("Test interval negation", "[interval]") {
  Interval i1(make_pair(-7.0, 33.0));
  REQUIRE_THAT(-i1, Eq(Interval(make_pair(-33.0, 7.0))));
  REQUIRE_THAT(-Interval(2.0), Eq(Interval(-2.0)));
}

TEST_CASE("Test interval outward rounding", "[interval]") {
  const double below_one = nextafter(1.0, 0.0);
  const double above_one = nextafter(1.0, 2.0);

  Interval sum = Interval(1.0) + Interval(1e-20);
  REQUIRE(sum.lower() == 1.0);
  REQUIRE(sum.upper() == above_one);

  Interval difference = Interval(1.0) - Interval(1e-20);
  REQUIRE(difference.lower() == below_one);
  REQUIRE(difference.upper() == 1.0);

  Interval product = Interval(above_one) * Interval(above_one);
  REQUIRE(product.lower() < product.upper());

  Interval scaled = Interval(above_one) * above_one;
  REQUIRE(scaled.lower() < scaled.upper());

  Interval extended = Interval(1.0).extend(1e-20);
  REQUIRE(extended.lower() == below_one);
  REQUIRE(extended.upper() == above_one);

  Interval i1(1.0);
  i1 += Interval(1e-20);
  REQUIRE(i1.lower() < i1.upper());

  Interval i2(1.0);
  i2 -= Interval(1e-20);
  REQUIRE(i2.lower() < i2.upper());

  Interval i3(above_one);
  i3 *= Interval(above_one);
  REQUIRE(i3.lower() < i3.upper());

  Interval i4(1.0);
  i4.extendInPlace(1e-20);
  REQUIRE(i4.lower() < i4.upper());
}

TEST_CASE("Test interval scalar division outward rounding", "[interval]") {
  Interval quotient = Interval(1.0) / 3.0;
  REQUIRE(quotient.lower() < quotient.upper());
}

TEST_CASE("Test interval division", "[interval]") {
  REQUIRE_THAT(Interval(1.0, 2.0) / Interval(4.0, 8.0),
               Eq(Interval(0.125, 0.5)));
  REQUIRE_THAT(Interval(-1.0, 2.0) / Interval(-4.0, -2.0),
               Eq(Interval(-1.0, 0.5)));

  Interval third = Interval(1.0) / Interval(3.0);
  REQUIRE(third.lower() < third.upper());

  Interval i1(1.0, 2.0);
  i1 /= Interval(-2.0, -1.0);
  REQUIRE_THAT(i1, Eq(Interval(-2.0, -0.5)));

  REQUIRE_THROWS_AS(Interval(1.0) / Interval(-1.0, 1.0), domain_error);
  REQUIRE_THROWS_AS(Interval(1.0) / Interval(0.0, 1.0), domain_error);
}

TEST_CASE("Test interval pi encloses pi", "[interval]") {
  Interval pi = Interval::pi();
  REQUIRE(pi.lower() < pi.upper());
  REQUIRE(pi.lower() <= 3.14159265358979323846);
  REQUIRE(3.14159265358979323846 <= pi.upper());
  REQUIRE(pi.width() < 1e-15);
}

TEST_CASE("Test interval square and square root", "[interval]") {
  REQUIRE_THAT(sqr(Interval(-1.0, 2.0)), Eq(Interval(0.0, 4.0)));
  REQUIRE_THAT(sqrt(Interval(4.0, 9.0)), Eq(Interval(2.0, 3.0)));
  REQUIRE(sqrt(Interval(4.0)) == Interval(2.0));

  Interval root = sqrt(Interval(2.0));
  REQUIRE(root.lower() < root.upper());
  REQUIRE(root.lower() * root.lower() <= 2.0);
  REQUIRE(2.0 <= root.upper() * root.upper());

  REQUIRE_THROWS_AS(sqrt(Interval(-1.0, 1.0)), domain_error);
}

TEST_CASE("Test interval sine and cosine", "[interval]") {
  REQUIRE_THAT(sin(Interval(-1.0, 1.0)),
               Eq(Interval(-std::sin(1.0), std::sin(1.0))));
  REQUIRE_THAT(sin(Interval(0.0, 4.0)), Eq(Interval(std::sin(4.0), 1.0)));
  REQUIRE_THAT(sin(Interval(4.0, 5.0)), Eq(Interval(-1.0, std::sin(4.0))));
  REQUIRE_THAT(sin(Interval(0.0, 7.0)), Eq(Interval(-1.0, 1.0)));
  REQUIRE_THAT(sin(Interval(100.0, 100.0 + 7.0)), Eq(Interval(-1.0, 1.0)));

  REQUIRE_THAT(cos(Interval(-1.0, 1.0)), Eq(Interval(std::cos(1.0), 1.0)));
  REQUIRE_THAT(cos(Interval(2.0, 4.0)), Eq(Interval(-1.0, std::cos(2.0))));
  REQUIRE_THAT(cos(Interval(0.5, 1.0)),
               Eq(Interval(std::cos(1.0), std::cos(0.5))));
  REQUIRE_THAT(cos(Interval(-INFINITY, 0.0)), Eq(Interval(-1.0, 1.0)));

  Interval s = sin(Interval(1.0));
  REQUIRE(s.lower() < std::sin(1.0));
  REQUIRE(std::sin(1.0) < s.upper());

  Interval peak = sin(Interval::pi() / 2.0);
  REQUIRE(peak.upper() == 1.0);
  REQUIRE(peak.lower() < 1.0);
}

TEST_CASE("Test interval tangent", "[interval]") {
  REQUIRE_THAT(tan(Interval(-1.0, 1.0)),
               Eq(Interval(-std::tan(1.0), std::tan(1.0))));
  REQUIRE_THAT(tan(Interval(2.0, 3.0)),
               Eq(Interval(std::tan(2.0), std::tan(3.0))));
  REQUIRE_THROWS_AS(tan(Interval(1.0, 2.0)), domain_error);
  REQUIRE_THROWS_AS(tan(Interval(-2.0, -1.0)), domain_error);
}

TEST_CASE("Test interval parsing encloses decimal constants",
          "[interval][parse]") {
  Interval tenth = Interval::parse("0.1");
  REQUIRE(tenth.lower() == nextafter(0.1, 0.0));
  REQUIRE(tenth.upper() == nextafter(0.1, 1.0));

  Interval near_one = Interval::parse("1.0000000000000000001");
  REQUIRE(near_one.lower() < 1.0);
  REQUIRE(1.0 < near_one.upper());

  Interval past_exact = Interval::parse("9007199254740993");
  REQUIRE(past_exact.lower() < past_exact.upper());

  REQUIRE(Interval::parse("3") == Interval(3.0));
  REQUIRE(Interval::parse("-2.00") == Interval(-2.0));

  REQUIRE_THROWS_AS(Interval::parse(""), invalid_argument);
  REQUIRE_THROWS_AS(Interval::parse("0.1x"), invalid_argument);
  REQUIRE_THROWS_AS(Interval::parse("inf"), invalid_argument);
  REQUIRE_THROWS_AS(Interval::parse("1e999"), invalid_argument);
}

TEST_CASE("Test interval literal encloses decimal constants", "[interval]") {
  Interval alpha = 0.4_iv;
  REQUIRE(alpha.lower() < 0.4);
  REQUIRE(0.4 < alpha.upper());
  REQUIRE(3_iv == Interval(3.0));
}
