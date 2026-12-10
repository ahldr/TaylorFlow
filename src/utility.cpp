#include "utility.hpp"

#include <taylorflow/Interval.hpp>
#include <taylorflow/Multivariate.hpp>
#include <taylorflow/Polynomial.hpp>

#include <cmath>

namespace taylorflow {

bool deq(double a, double b) { return std::abs(a - b) < EPSILON; }

bool ieq(const Interval &a, const Interval &b) {
  return deq(a.lower(), b.lower()) && deq(a.upper(), b.upper());
}

bool peq(const Polynomial &a, const Polynomial &b) {
  if (a.degree() != b.degree()) {
    return false;
  }
  for (size_t i = 0; i < a.degree(); i++) {
    if (!ieq(a.coef(i), b.coef(i))) {
      return false;
    }
  }
  return true;
}

bool meq(const Multivariate &a, const Multivariate &b) {
  if (a.variables() != b.variables()) {
    return false;
  }
  for (const auto &[m, c] : a) {
    if (!ieq(c, b.coef(m))) {
      return false;
    }
  }
  for (const auto &[m, c] : b) {
    if (!ieq(a.coef(m), c)) {
      return false;
    }
  }
  return true;
}

} // namespace taylorflow
