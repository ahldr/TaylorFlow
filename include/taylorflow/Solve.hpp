#ifndef TAYLORFLOW_SOLVE_H_
#define TAYLORFLOW_SOLVE_H_

#include "taylorflow/Flowpipe.hpp"
#include "taylorflow/Interval.hpp"
#include "taylorflow/Settings.hpp"
#include "taylorflow/Step.hpp"
#include "taylorflow/TaylorModel.hpp"
#include "taylorflow/VectorField.hpp"
#include <cstddef>
#include <stdexcept>
#include <vector>

namespace taylorflow {

template <VectorField F>
Flowpipe solve(const F &f, const std::vector<Model> &initial, double horizon,
               double step, const Settings &settings,
               unsigned int halvings = 20) {
  settings.validate();
  if (initial.empty())
    throw std::invalid_argument("initial set cannot be empty");
  if (!(horizon > 0.0) || !(step > 0.0))
    throw std::invalid_argument("horizon and step must be positive");

  Flowpipe flowpipe;
  std::vector<Model> current = initial;
  const size_t time = initial[0].domain().size();
  double t = 0.0;

  while (t < horizon && flowpipe.size() < settings.max_steps) {
    const double remaining = horizon - t;
    double h = remaining <= step * (1.0 + 1e-9) ? remaining : step;
    Step result{{}, false};
    for (unsigned int i = 0; i <= halvings && !result.validated; i++) {
      std::vector<Model> lifted;
      for (const Model &m : current)
        lifted.push_back(m.append_variable(Interval(0.0, h)));
      result = validated_step(f, lifted, time, settings.order);
      if (!result.validated)
        h /= 2.0;
    }
    if (!result.validated)
      throw std::runtime_error("step size underflow");

    const double next = t + h;
    flowpipe.push_back({result.models, Interval(t, next)});
    current.clear();
    for (const Model &m : result.models)
      current.push_back(m.evaluate_last(Interval(h)));
    t = next;
  }
  return flowpipe;
}

} // namespace taylorflow

#endif // TAYLORFLOW_SOLVE_H_
