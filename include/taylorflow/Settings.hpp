#ifndef TAYLORFLOW_SETTINGS_H_
#define TAYLORFLOW_SETTINGS_H_

#include <cstddef>

namespace taylorflow {

struct Settings {
  unsigned int order = 4;
  double abstol = 1e-10;
  size_t max_steps = 2000;
  bool shrink_wrap = true;

  void validate() const;
};

} // namespace taylorflow

#endif // TAYLORFLOW_SETTINGS_H_
