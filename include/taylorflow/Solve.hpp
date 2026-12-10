#ifndef TAYLORFLOW_SOLVE_H_
#define TAYLORFLOW_SOLVE_H_

#include <taylorflow/Flowpipe.hpp>
#include <taylorflow/Interval.hpp>
#include <taylorflow/Settings.hpp>
#include <taylorflow/ShrinkWrap.hpp>
#include <taylorflow/Step.hpp>
#include <taylorflow/TaylorModel.hpp>
#include <taylorflow/VectorField.hpp>

#include <cstddef>
#include <stdexcept>
#include <vector>

namespace taylorflow {

template <VectorField F>
Flowpipe solve(const F &f, const std::vector<Model> &initial, double horizon,
               const Settings &settings, unsigned int halvings = 20) {
  settings.validate();
  if (initial.empty()) {
    throw std::invalid_argument("initial set cannot be empty");
  }
  if (!(horizon > 0.0)) {
    throw std::invalid_argument("horizon must be positive");
  }

  Flowpipe flowpipe;
  std::vector<Model> current;
  current.reserve(initial.size());
  for (const Model &m : initial) {
    current.emplace_back(m.polynomial(), m.remainder(), m.domain(), Order(settings.order_q));
  }
  const size_t time = initial[0].domain().size();
  double t = 0.0;

  while (t < horizon && flowpipe.size() < settings.max_steps) {
    std::vector<Model> probe;
    probe.reserve(current.size());
    for (const Model &m : current) {
      probe.push_back(m.append_time(Interval(0.0, 1.0), settings.order_t));
    }
    const double step = propose_step(picard_polynomial(f, probe, time, settings.order_t), time,
                                     settings.order_t, settings.abstol);
    const double remaining = horizon - t;
    double h = remaining <= step * (1.0 + 1e-9) ? remaining : step;
    Step result{{}, false};
    for (unsigned int i = 0; i <= halvings && !result.validated; i++) {
      std::vector<Model> lifted;
      lifted.reserve(current.size());
      for (const Model &m : current) {
        lifted.push_back(m.append_time(Interval(0.0, h), settings.order_t));
      }
      result = validated_step(f, lifted, time, settings.order_t);
      if (!result.validated) {
        h /= 2.0;
      }
    }
    if (!result.validated) {
      throw std::runtime_error("step size underflow");
    }

    const double next = t + h;
    flowpipe.push_back({result.models, Interval(t, next)});
    current.clear();
    for (const Model &m : result.models) {
      current.push_back(m.evaluate_last(Interval(h)));
    }
    if (settings.shrink_wrap) {
      current = shrink_wrap(current);
    }
    t = next;
  }
  return flowpipe;
}

} // namespace taylorflow

#endif // TAYLORFLOW_SOLVE_H_
