#include <cassert>
#include <stdexcept>
#include <taylorflow/Settings.hpp>
using namespace std;

namespace taylorflow {

void Settings::validate() const {
  if (order == 0) {
    throw invalid_argument("order must be positive");
  }
  if (!(abstol > 0.0)) {
    throw invalid_argument("abstol must be positive");
  }
  if (max_steps == 0) {
    throw invalid_argument("max_steps must be positive");
  }
}

} // namespace taylorflow
