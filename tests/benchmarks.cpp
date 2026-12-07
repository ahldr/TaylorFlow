#include <catch2/benchmark/catch_benchmark.hpp>
#include <catch2/catch_test_macros.hpp>
#include <string>
#include <taylorflow/LazyModel.hpp>
#include <taylorflow/TaylorModel.hpp>
#include <vector>

using namespace std;
using namespace taylorflow;

namespace {

const vector<string> names{"x", "y"};
const vector<Interval> domain{Interval(0.0, 1.0), Interval(0.0, 1.0)};
const unsigned int order = 10;

Model model(const string &text, const Interval &remainder) {
  return Model(Multivariate::parse(text, names), remainder, domain, order);
}

const Model x = model("1 + x^2 + 3*x^4 - 7*x^5 + 1475*x^6*y^2 + 3*x^7*y^3",
                      Interval(-1.0, 1.0));
const Model y = model("71 - 3*y^2 + 2*y^3 + 5*y^4 - 7*y^5 + 11*y^6 + 13*y^7",
                      Interval(-0.5, 0.5));
const Interval remainders[] = {Interval(-1.0, 1.0), Interval(-2.0, 3.0)};

} // namespace

TEST_CASE("Benchmark lazy taylor model multiplication", "[.][benchmark]") {
  LazyModel lazy_x(x);
  LazyModel lazy_y(y);

  BENCHMARK("Eager multiplication") { return x * y; };
  BENCHMARK("Lazy multiplication, polynomial only") {
    LazyModel z = lazy_x * lazy_y;
    return z.polynomial().get();
  };
  BENCHMARK("Lazy multiplication, remainder only") {
    LazyModel z = lazy_x * lazy_y;
    return z.remainder().get();
  };
}

TEST_CASE("Benchmark partial taylor model multiplication", "[.][benchmark]") {
  LazyModel lazy_x(x);
  LazyModel lazy_y(y);
  LazyModel z = lazy_x * lazy_y;
  z.get();
  size_t run = 0;

  BENCHMARK("Eager multiplication, remainder changed") {
    Model changed(x.polynomial(), remainders[run++ % 2], domain, order);
    return changed * y;
  };
  BENCHMARK("Partial multiplication, remainder changed") {
    lazy_x.remainder().set(remainders[run++ % 2]);
    return z.remainder().get();
  };
}
