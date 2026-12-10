#ifndef TAYLORFLOW_HYPERRECTANGLE_H_
#define TAYLORFLOW_HYPERRECTANGLE_H_

#include <taylorflow/Interval.hpp>
#include <taylorflow/TaylorModel.hpp>

#include <cstddef>
#include <vector>

namespace taylorflow {

class Hyperrectangle {
public:
  explicit Hyperrectangle(std::vector<Interval> intervals);

  static Hyperrectangle from_bounds(const std::vector<double> &low,
                                    const std::vector<double> &high);
  static Hyperrectangle from_center(const std::vector<double> &center,
                                    const std::vector<double> &radius);

  const std::vector<Interval> &intervals() const { return m_intervals; }

  size_t dimension() const;
  std::vector<double> center() const;
  std::vector<double> radius() const;
  bool contains(const std::vector<double> &point) const;
  std::vector<size_t> degenerate() const;

  std::vector<Model> to_models(unsigned int order) const;

private:
  std::vector<Interval> m_intervals;
};

} // namespace taylorflow

#endif // TAYLORFLOW_HYPERRECTANGLE_H_
