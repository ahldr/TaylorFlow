#include <stdexcept>
#include <taylorflow/Hyperrectangle.hpp>
#include <utility>
#include <vector>
using namespace std;

namespace taylorflow {

Hyperrectangle::Hyperrectangle(vector<Interval> intervals)
    : m_intervals(std::move(intervals)) {
  for (const Interval &interval : m_intervals)
    if (interval.lower() > interval.upper())
      throw invalid_argument("interval has lower bound above upper bound");
}

Hyperrectangle Hyperrectangle::from_bounds(const vector<double> &low,
                                           const vector<double> &high) {
  if (low.size() != high.size())
    throw invalid_argument("bounds have different dimensions");
  vector<Interval> intervals;
  intervals.reserve(low.size());
  for (size_t i = 0; i < low.size(); i++)
    intervals.emplace_back(low[i], high[i]);
  return Hyperrectangle(std::move(intervals));
}

Hyperrectangle Hyperrectangle::from_center(const vector<double> &center,
                                           const vector<double> &radius) {
  if (center.size() != radius.size())
    throw invalid_argument("center and radius have different dimensions");
  vector<Interval> intervals;
  intervals.reserve(center.size());
  for (size_t i = 0; i < center.size(); i++) {
    if (radius[i] < 0.0)
      throw invalid_argument("radius is negative");
    intervals.push_back(Interval(center[i]) + Interval(-radius[i], radius[i]));
  }
  return Hyperrectangle(std::move(intervals));
}

} // namespace taylorflow
