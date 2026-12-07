#include "matchers.hpp"
#include <catch2/catch_test_macros.hpp>
#include <cmath>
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
