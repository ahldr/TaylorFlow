#include "matchers.hpp"
#include <catch2/catch_test_macros.hpp>
#include <memory>
#include <stdexcept>
#include <taylorflow/Lazy.hpp>
#include <taylorflow/Multivariate.hpp>

using namespace std;
using namespace taylorflow;

TEST_CASE("Test lazy values are computed on demand and cached", "[lazy]") {
  Lazy<Interval> a(Interval(1.0, 2.0));
  Lazy<Interval> b(Interval(3.0));
  auto c = a + b;
  REQUIRE_FALSE(c.node()->cached());
  REQUIRE(c.evaluations() == 0);

  REQUIRE_THAT(c.get(), Eq(Interval(4.0, 5.0)));
  REQUIRE(c.evaluations() == 1);
  c.get();
  REQUIRE(c.evaluations() == 1);
}

TEST_CASE("Test lazy set invalidates every dependent", "[lazy]") {
  Lazy<Interval> a(Interval(1.0));
  auto b = a * 2.0;
  auto c = b + 1.0;
  auto d = -c;
  Lazy<Interval> other(Interval(5.0));
  auto e = other * 3.0;
  REQUIRE_THAT(d.get(), Eq(Interval(-3.0)));
  REQUIRE_THAT(e.get(), Eq(Interval(15.0)));

  a.set(Interval(2.0));
  REQUIRE_FALSE(b.node()->cached());
  REQUIRE_FALSE(c.node()->cached());
  REQUIRE_FALSE(d.node()->cached());
  REQUIRE(e.node()->cached());
  REQUIRE_THAT(d.get(), Eq(Interval(-5.0)));
  REQUIRE(d.evaluations() == 6);
}

TEST_CASE("Test lazy set invalidates long chains", "[lazy]") {
  Lazy<Interval> a(Interval(0.0));
  Lazy<Interval> x = a;
  for (int i = 0; i < 100; i++)
    x = x + 1.0;
  REQUIRE_THAT(x.get(), Eq(Interval(100.0)));

  a.set(Interval(1.0));
  REQUIRE_THAT(x.get(), Eq(Interval(101.0)));
  REQUIRE(x.evaluations() == 200);
}

TEST_CASE("Test lazy set with an equal value keeps the cache", "[lazy]") {
  Lazy<Interval> a(Interval(1.0, 2.0));
  auto b = a * a;
  b.get();
  a.set(Interval(1.0, 2.0));
  REQUIRE(b.node()->cached());
  REQUIRE(b.evaluations() == 1);
}

TEST_CASE("Test lazy set rejects derived nodes", "[lazy]") {
  Lazy<Interval> a(Interval(1.0));
  auto b = a + a;
  REQUIRE_THROWS_AS(b.set(Interval(0.0)), logic_error);
}

TEST_CASE("Test lazy defer mixes value types", "[lazy]") {
  Lazy<Multivariate> p(Multivariate::variable(1, 0));
  Lazy<Interval> x(Interval(0.0, 2.0));
  auto q = 2.0 * p * p + Interval(1.0);
  auto value = defer(
      "evaluate",
      [](const Multivariate &poly, const Interval &point) {
        return poly.evaluate({point});
      },
      q, x);
  REQUIRE_THAT(value.get(), Eq(Interval(1.0, 9.0)));

  x.set(Interval(-1.0, 0.0));
  REQUIRE_THAT(value.get(), Eq(Interval(1.0, 3.0)));
  REQUIRE(q.node()->evaluations() == 1);
}

TEST_CASE("Test lazy nodes are freed with their handles", "[lazy]") {
  Lazy<Interval> a(Interval(1.0));
  weak_ptr<LazyNode> weak;
  {
    auto b = a * 2.0;
    b.get();
    weak = b.node();
  }
  REQUIRE(weak.expired());
  a.set(Interval(3.0));
  REQUIRE_THAT(a.get(), Eq(Interval(3.0)));
}

TEST_CASE("Test lazy graph as mermaid", "[lazy]") {
  Lazy<Interval> a(Interval(1.0));
  auto b = a + a;
  REQUIRE(b.mermaid() == "graph TD;\n"
                         "  n0[\"+\"];\n"
                         "  n1[\"input\"];\n"
                         "  n1 --> n0;\n");
}
