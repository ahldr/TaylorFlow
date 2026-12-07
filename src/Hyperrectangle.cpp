#include <algorithm>
#include <cstddef>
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

size_t Hyperrectangle::dimension() const { return m_intervals.size(); }

vector<double> Hyperrectangle::center() const {
  vector<double> result(m_intervals.size());
  for (size_t i = 0; i < m_intervals.size(); i++) {
    result[i] = (m_intervals[i].upper() + m_intervals[i].lower()) / 2.0;
  }
  return result;
}

vector<double> Hyperrectangle::radius() const {
  vector<double> result(m_intervals.size());
  for (size_t i = 0; i < m_intervals.size(); i++) {
    result[i] = m_intervals[i].width() / 2.0;
  }
  return result;
}

bool Hyperrectangle::contains(const vector<double> &point) const {
  if (point.size() != m_intervals.size()) {
    throw invalid_argument("point has wrong dimension");
  }
  for (size_t i = 0; i < m_intervals.size(); i++) {
    if (!m_intervals[i].contains(point[i])) {
      return false;
    }
  }
  return true;
}

vector<size_t> Hyperrectangle::degenerate() const {
  vector<size_t> result;
  result.reserve(m_intervals.size());
  for (size_t i = 0; i < m_intervals.size(); i++) {
    if (m_intervals[i].width() == 0.0) {
      result.push_back(i);
    }
  }
  return result;
}

vector<Model> Hyperrectangle::to_models(unsigned int order) const {
  size_t variables = dimension() - degenerate().size();
  vector<Interval> domain(variables, Interval(-1.0, 1.0));
  vector<double> center = this->center();
  vector<Model> models;
  models.reserve(dimension());
  size_t variable = 0;
  for (size_t i = 0; i < m_intervals.size(); i++) {
    const Interval &side = m_intervals[i];
    if (side.width() == 0.0) {
      models.emplace_back(Multivariate::constant(variables, side.lower()),
                          Interval(0.0), domain, order);
      continue;
    }
    Interval c(center[i]);
    double r = max((Interval(side.upper()) - c).upper(),
                   (c - Interval(side.lower())).upper());
    Multivariate p =
        Multivariate::variable(variables, variable++) * Interval(r) + c;
    models.emplace_back(p, Interval(0.0), domain, order);
  }
  return models;
}

} // namespace taylorflow
