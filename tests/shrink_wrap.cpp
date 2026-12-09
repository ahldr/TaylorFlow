#include "matchers.hpp"
#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <string>
#include <taylorflow/Hyperrectangle.hpp>
#include <taylorflow/ShrinkWrap.hpp>
#include <taylorflow/Solve.hpp>
#include <vector>

using namespace std;
using namespace taylorflow;

namespace {

const vector<string> names{"a", "b"};
const vector<Interval> unit{Interval(-1.0, 1.0), Interval(-1.0, 1.0)};

Model model(const string &text, Interval remainder,
            const vector<Interval> &domain = unit) {
  vector<string> used(names.begin(), names.begin() + domain.size());
  return Model(Multivariate::parse(text, used), remainder, domain, 4);
}

void require_unchanged(const vector<Model> &before,
                       const vector<Model> &after) {
  REQUIRE(after.size() == before.size());
  for (size_t i = 0; i < before.size(); i++) {
    REQUIRE(after[i].polynomial() == before[i].polynomial());
    REQUIRE(after[i].remainder() == before[i].remainder());
  }
}

auto exponential_decay = [](const auto &x) { return vector{-x[0]}; };
auto rotation = [](const auto &x) { return vector{x[1], -x[0]}; };

double final_width(const Flowpipe &flowpipe, size_t component) {
  const ReachSet &last = flowpipe.back();
  return last.models[component]
      .evaluate_last(Interval(last.models[component].domain().back().upper()))
      .bound()
      .width();
}

} // namespace

TEST_CASE("Test shrink wrap absorbs remainder in one dimension",
          "[shrinkwrap]") {
  const vector<Interval> line{Interval(-1.0, 1.0)};
  vector<Model> wrapped =
      shrink_wrap({model("1 + 0.1*a", Interval(-0.01, 0.03), line)});
  REQUIRE_THAT(wrapped[0].polynomial(),
               Eq(Multivariate::parse("1.01 + 0.12*a", {"a"})));
  REQUIRE(wrapped[0].remainder() == Interval(0.0));
}

TEST_CASE("Test shrink wrap covers sheared remainder", "[shrinkwrap]") {
  vector<Model> wrapped =
      shrink_wrap({model("a + 0.5*b", Interval(-0.01, 0.01)),
                   model("0.2*b", Interval(-0.02, 0.02))});
  REQUIRE_THAT(wrapped[0].polynomial(),
               Eq(Multivariate::parse("1.1*a + 0.55*b", names)));
  REQUIRE_THAT(wrapped[1].polynomial(),
               Eq(Multivariate::parse("0.22*b", names)));
  REQUIRE(wrapped[0].remainder() == Interval(0.0));
  REQUIRE(wrapped[1].remainder() == Interval(0.0));

  for (double a : {-1.0, 0.0, 1.0})
    for (double b : {-1.0, 0.0, 1.0})
      for (double e0 : {-0.01, 0.01})
        for (double e1 : {-0.02, 0.02}) {
          double x = a + 0.5 * b + e0, y = 0.2 * b + e1;
          double b2 = y / 0.22, a2 = (x - 0.55 * b2) / 1.1;
          REQUIRE(std::abs(a2) <= 1.0 + 1e-12);
          REQUIRE(std::abs(b2) <= 1.0 + 1e-12);
        }
}

TEST_CASE("Test shrink wrap covers nonlinear remainder", "[shrinkwrap]") {
  vector<Model> wrapped =
      shrink_wrap({model("a + 0.1*a^2", Interval(-0.01, 0.01)),
                   model("b - 0.1*a*b", Interval(-0.01, 0.01))});
  REQUIRE(wrapped[0].remainder() == Interval(0.0));
  REQUIRE(wrapped[1].remainder() == Interval(0.0));

  Multivariate x = wrapped[0].polynomial();
  REQUIRE(x.evaluate({Interval(-1.0), Interval(0.0)}).upper() <= -0.91);
  REQUIRE(x.evaluate({Interval(1.0), Interval(0.0)}).lower() >= 1.11);
  REQUIRE(x.coef({2, 0}).lower() > 0.1);
}

TEST_CASE("Test shrink wrap falls back to carrying the remainder",
          "[shrinkwrap]") {
  vector<Model> nonlinear{model("0.1*a + a^2", Interval(-0.01, 0.01)),
                          model("b", Interval(-0.01, 0.01))};
  require_unchanged(nonlinear, shrink_wrap(nonlinear));

  vector<Model> singular{model("a + b", Interval(-0.01, 0.01)),
                         model("a + b", Interval(-0.01, 0.01))};
  require_unchanged(singular, shrink_wrap(singular));

  const vector<Interval> line{Interval(-1.0, 1.0)};
  vector<Model> degenerate{model("a", Interval(-0.01, 0.01), line),
                           model("2*a", Interval(-0.01, 0.01), line)};
  require_unchanged(degenerate, shrink_wrap(degenerate));

  const vector<Interval> shifted{Interval(0.0, 1.0), Interval(-1.0, 1.0)};
  vector<Model> domain{model("a", Interval(-0.01, 0.01), shifted),
                       model("b", Interval(-0.01, 0.01), shifted)};
  require_unchanged(domain, shrink_wrap(domain));
}

TEST_CASE("Test shrink wrap tightens exponential decay", "[shrinkwrap]") {
  Settings settings;
  settings.abstol = 1e-4;
  vector<Model> initial =
      Hyperrectangle::from_bounds({0.9}, {1.1}).to_models(settings.order_q);

  Flowpipe wrapped = solve(exponential_decay, initial, 10.0, settings);
  settings.shrink_wrap = false;
  Flowpipe carried = solve(exponential_decay, initial, 10.0, settings);

  const double exact = 0.2 * exp(-10.0);
  REQUIRE(final_width(wrapped, 0) >= exact);
  REQUIRE(final_width(wrapped, 0) < 1.2 * exact);
  REQUIRE(final_width(wrapped, 0) < final_width(carried, 0));
}

TEST_CASE("Test shrink wrap keeps rotation from growing", "[shrinkwrap]") {
  Settings settings;
  settings.order_t = 3;
  settings.abstol = 1e-4;
  vector<Model> initial = Hyperrectangle::from_bounds({0.9, -0.1}, {1.1, 0.1})
                              .to_models(settings.order_q);

  Flowpipe wrapped = solve(rotation, initial, 6.0, settings);
  settings.shrink_wrap = false;
  Flowpipe carried = solve(rotation, initial, 6.0, settings);

  for (size_t i = 0; i < 2; i++) {
    REQUIRE(final_width(wrapped, i) < final_width(carried, i));
    REQUIRE(final_width(wrapped, i) < 0.4);
  }
}
