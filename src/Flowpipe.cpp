#include <taylorflow/Flowpipe.hpp>

#include <taylorflow/Interval.hpp>

#include <stdexcept>
#include <utility>
using namespace std;

namespace taylorflow {

void Flowpipe::push_back(ReachSet set) {
  if (set.models.size() == 0) {
    throw invalid_argument("set cannot be empty");
  }
  if (!empty()) {
    if (set.models.size() != back().models.size()) {
      throw invalid_argument("dimension does not match");
    }
    if (set.time.lower() != back().time.upper()) {
      throw invalid_argument("time does not match");
    }
  }
  m_sets.push_back(std::move(set));
}

Interval Flowpipe::time_span() const {
  if (m_sets.size() == 0) {
    throw out_of_range("flowpipe is empty");
  }
  return Interval(m_sets.front().time.lower(), back().time.upper());
}

} // namespace taylorflow
