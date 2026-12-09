#ifndef TAYLORFLOW_STEP_H_
#define TAYLORFLOW_STEP_H_

#include "taylorflow/Integrator.hpp"
#include "taylorflow/Interval.hpp"
#include "taylorflow/TaylorModel.hpp"
#include "taylorflow/VectorField.hpp"
#include <cstddef>
#include <vector>

namespace taylorflow {

struct Step {
  std::vector<Model> models;
  bool validated;
};

std::vector<Model> with_remainders(const std::vector<Model> &models,
                                   const std::vector<Interval> &remainders);

std::vector<Interval> excess(const std::vector<Model> &next,
                             const std::vector<Model> &current);

std::vector<Interval> inflate(const std::vector<Interval> &remainders);

bool contains(const std::vector<Interval> &outer,
              const std::vector<Interval> &inner);

std::vector<Interval> intersect(const std::vector<Interval> &lhs,
                                const std::vector<Interval> &rhs);

double propose_step(const std::vector<Model> &polynomials, size_t time,
                    unsigned int order, double abstol);

template <VectorField F>
std::vector<Model> picard_polynomial(const F &f,
                                     const std::vector<Model> &initial,
                                     size_t time, unsigned int order) {
  const std::vector<Interval> zero(initial.size(), Interval(0.0));
  std::vector<Model> p = with_remainders(initial, zero);
  for (unsigned int i = 0; i < order; i++)
    p = with_remainders(picard(f, initial, p, time), zero);
  return p;
}

template <VectorField F>
Step validated_step(const F &f, const std::vector<Model> &initial, size_t time,
                    unsigned int order, unsigned int attempts = 10,
                    unsigned int refinements = 3) {
  std::vector<Model> p = picard_polynomial(f, initial, time, order);

  std::vector<Interval> remainders =
      inflate(excess(picard(f, initial, p, time), p));
  bool validated = false;
  for (unsigned int i = 0; i < attempts && !validated; i++) {
    std::vector<Interval> next =
        excess(picard(f, initial, with_remainders(p, remainders), time), p);
    validated = contains(remainders, next);
    if (!validated)
      remainders = inflate(remainders);
  }
  if (!validated)
    return {p, false};

  for (unsigned int i = 0; i < refinements; i++)
    remainders = intersect(
        excess(picard(f, initial, with_remainders(p, remainders), time), p),
        remainders);

  return {with_remainders(p, remainders), true};
}

} // namespace taylorflow

#endif // TAYLORFLOW_STEP_H_
