#include <taylorflow/Settings.hpp>

#include <cassert>
#include <stdexcept>
using namespace std;

namespace taylorflow {

void Settings::validate() const {
  if (order_t == 0) {
    throw invalid_argument("order_t must be positive");
  }
  if (order_q == 0) {
    throw invalid_argument("order_q must be positive");
  }
  if (!(abstol > 0.0)) {
    throw invalid_argument("abstol must be positive");
  }
  if (max_steps == 0) {
    throw invalid_argument("max_steps must be positive");
  }
}

} // namespace taylorflow
