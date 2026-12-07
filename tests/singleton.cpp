#include "matchers.hpp"
#include <catch2/catch_test_macros.hpp>
#include <taylorflow/Singleton.hpp>
#include <vector>

using namespace std;
using namespace taylorflow;

TEST_CASE("Test singleton construction", "[singleton]") {
  Singleton point({1.0, 0.0, -2.5});
  REQUIRE(point.dimension() == 3);
  REQUIRE(point.point() == vector<double>{1.0, 0.0, -2.5});
}

TEST_CASE("Test singleton to hyperrectangle", "[singleton]") {
  Hyperrectangle box = Singleton({1.0, -2.5}).to_hyperrectangle();
  REQUIRE(box.dimension() == 2);
  REQUIRE_THAT(box.intervals()[0], Eq(Interval(1.0)));
  REQUIRE_THAT(box.intervals()[1], Eq(Interval(-2.5)));
  REQUIRE(box.degenerate() == vector<size_t>{0, 1});
}

TEST_CASE("Test singleton to taylor models", "[singleton]") {
  vector<Model> models = Singleton({1.0, 0.0, -2.5}).to_models(3);
  REQUIRE(models.size() == 3);
  REQUIRE_THAT(models[0].polynomial(),
               Eq(Multivariate::constant(0, Interval(1.0))));
  REQUIRE_THAT(models[1].polynomial(),
               Eq(Multivariate::constant(0, Interval(0.0))));
  REQUIRE_THAT(models[2].polynomial(),
               Eq(Multivariate::constant(0, Interval(-2.5))));
  for (const Model &model : models) {
    REQUIRE_THAT(model.remainder(), Eq(Interval(0.0)));
    REQUIRE(model.domain().empty());
    REQUIRE(model.order() == 3);
  }
  REQUIRE_THAT(models[2].bound(), Eq(Interval(-2.5)));
}
