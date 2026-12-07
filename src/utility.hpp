#ifndef UTILITY_H_
#define UTILITY_H_

#include <taylorflow/Interval.hpp>
#include <taylorflow/Multivariate.hpp>
#include <taylorflow/Polynomial.hpp>

#define EPSILON 0.0001

namespace taylorflow {

bool deq(double a, double b);
bool ieq(const Interval &a, const Interval &b);
bool peq(const Polynomial &a, const Polynomial &b);
bool meq(const Multivariate &a, const Multivariate &b);

} // namespace taylorflow

#endif // UTILITY_H_
