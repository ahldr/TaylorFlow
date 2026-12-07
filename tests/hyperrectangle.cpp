#include "matchers.hpp"
#include <catch2/catch_test_macros.hpp>
#include <stdexcept>
#include <taylorflow/Hyperrectangle.hpp>
#include <vector>

using namespace std;
using namespace taylorflow;

TEST_CASE("Test hyperrectangle from bounds", "[hyperrectangle]") {
  Hyperrectangle box = Hyperrectangle::from_bounds({0.0, 2.0}, {1.0, 2.0});
  REQUIRE(box.intervals().size() == 2);
  REQUIRE_THAT(box.intervals()[0], Eq(Interval(0.0, 1.0)));
  REQUIRE_THAT(box.intervals()[1], Eq(Interval(2.0)));
}

TEST_CASE("Test hyperrectangle from center and radius", "[hyperrectangle]") {
  Hyperrectangle box = Hyperrectangle::from_center({1.0, 2.0}, {0.5, 0.0});
  REQUIRE(box.intervals().size() == 2);
  REQUIRE_THAT(box.intervals()[0], Eq(Interval(0.5, 1.5)));
  REQUIRE_THAT(box.intervals()[1], Eq(Interval(2.0)));
}

TEST_CASE("Test hyperrectangle rejects invalid input", "[hyperrectangle]") {
  REQUIRE_THROWS_AS(Hyperrectangle({Interval(1.0, 0.0)}), invalid_argument);
  REQUIRE_THROWS_AS(Hyperrectangle::from_bounds({0.0}, {1.0, 2.0}),
                    invalid_argument);
  REQUIRE_THROWS_AS(Hyperrectangle::from_center({0.0}, {-1.0}),
                    invalid_argument);
  REQUIRE_THROWS_AS(Hyperrectangle::from_center({0.0, 1.0}, {1.0}),
                    invalid_argument);
}
