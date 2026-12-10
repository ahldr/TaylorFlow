#ifndef TAYLORFLOW_SINGLETON_H_
#define TAYLORFLOW_SINGLETON_H_

#include <taylorflow/Hyperrectangle.hpp>
#include <taylorflow/TaylorModel.hpp>

#include <cstddef>
#include <utility>
#include <vector>

namespace taylorflow {

class Singleton {
public:
  explicit Singleton(std::vector<double> point) : m_point(std::move(point)) {}

  const std::vector<double> &point() const { return m_point; }
  size_t dimension() const { return m_point.size(); }

  Hyperrectangle to_hyperrectangle() const;
  std::vector<Model> to_models(unsigned int order) const;

private:
  std::vector<double> m_point;
};

} // namespace taylorflow

#endif // TAYLORFLOW_SINGLETON_H_
