#include "matchers.hpp"
#include <catch2/catch_test_macros.hpp>
#include <stdexcept>
#include <string>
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

TEST_CASE("Test hyperrectangle dimension", "[hyperrectangle]") {
  REQUIRE(Hyperrectangle::from_bounds({0.0, 2.0}, {1.0, 2.0}).dimension() == 2);
  REQUIRE(Hyperrectangle({}).dimension() == 0);
}

TEST_CASE("Test hyperrectangle center", "[hyperrectangle]") {
  Hyperrectangle box =
      Hyperrectangle::from_bounds({0.0, 2.0, -1.0}, {4.0, 2.0, 5.0});
  vector<double> center = box.center();
  REQUIRE(center.size() == 3);
  REQUIRE_THAT(center[0], Eq(2.0));
  REQUIRE_THAT(center[1], Eq(2.0));
  REQUIRE_THAT(center[2], Eq(2.0));
}

TEST_CASE("Test hyperrectangle radius", "[hyperrectangle]") {
  Hyperrectangle box =
      Hyperrectangle::from_bounds({0.0, 2.0, -1.0}, {4.0, 2.0, 5.0});
  vector<double> radius = box.radius();
  REQUIRE(radius.size() == 3);
  REQUIRE_THAT(radius[0], Eq(2.0));
  REQUIRE_THAT(radius[1], Eq(0.0));
  REQUIRE_THAT(radius[2], Eq(3.0));
}

TEST_CASE("Test hyperrectangle contains", "[hyperrectangle]") {
  Hyperrectangle box = Hyperrectangle::from_bounds({0.0, 2.0}, {4.0, 2.0});
  REQUIRE(box.contains({1.0, 2.0}));
  REQUIRE(box.contains({0.0, 2.0}));
  REQUIRE(box.contains({4.0, 2.0}));
  REQUIRE_FALSE(box.contains({5.0, 2.0}));
  REQUIRE_FALSE(box.contains({1.0, 2.5}));
  REQUIRE_THROWS_AS(box.contains({1.0}), invalid_argument);
}

TEST_CASE("Test hyperrectangle degenerate dimensions", "[hyperrectangle]") {
  Hyperrectangle box =
      Hyperrectangle::from_bounds({0.0, 2.0, -1.0, 3.0}, {4.0, 2.0, 5.0, 3.0});
  REQUIRE(box.degenerate() == vector<size_t>{1, 3});
  REQUIRE(Hyperrectangle::from_bounds({0.0}, {1.0}).degenerate().empty());
}

TEST_CASE("Test hyperrectangle to taylor models", "[hyperrectangle]") {
  Hyperrectangle box =
      Hyperrectangle::from_bounds({0.0, 2.0, -1.0}, {4.0, 2.0, 5.0});
  vector<string> names{"a", "b"};
  vector<Interval> domain{Interval(-1.0, 1.0), Interval(-1.0, 1.0)};

  vector<Model> models = box.to_models(3);
  REQUIRE(models.size() == 3);
  REQUIRE_THAT(models[0].polynomial(),
               Eq(Multivariate::parse("2 + 2*a", names)));
  REQUIRE_THAT(models[1].polynomial(), Eq(Multivariate::parse("2", names)));
  REQUIRE_THAT(models[2].polynomial(),
               Eq(Multivariate::parse("2 + 3*b", names)));
  for (const Model &model : models) {
    REQUIRE_THAT(model.remainder(), Eq(Interval(0.0)));
    REQUIRE(model.domain() == domain);
    REQUIRE(model.order() == 3);
  }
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
