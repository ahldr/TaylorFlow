#include "matchers.hpp"
#include <catch2/catch_test_macros.hpp>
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
