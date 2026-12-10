#ifndef TAYLORFLOW_INTEGRATOR_H_
#define TAYLORFLOW_INTEGRATOR_H_

#include <taylorflow/VectorField.hpp>

#include <cstddef>
#include <stdexcept>
#include <vector>

namespace taylorflow {

template <typename T, VectorField<T> F>
std::vector<T> picard(const F &f, const std::vector<T> &initial, const std::vector<T> &current,
                      size_t time) {
  std::vector<T> derivative = f(current);
  if (initial.size() != current.size() || derivative.size() != current.size()) {
    throw std::invalid_argument("picard dimensions do not match");
  }
  std::vector<T> next;
  next.reserve(current.size());
  for (size_t i = 0; i < current.size(); i++) {
    next.push_back(initial[i] + derivative[i].integrate(time));
  }
  return next;
}

} // namespace taylorflow

#endif // TAYLORFLOW_INTEGRATOR_H_
