#ifndef TAYLORFLOW_LAZYMODEL_H_
#define TAYLORFLOW_LAZYMODEL_H_

#include "Interval.hpp"
#include "Lazy.hpp"
#include "Multivariate.hpp"
#include "TaylorModel.hpp"
#include <vector>

namespace taylorflow {

class LazyModel {
public:
  explicit LazyModel(const Model &model);

  const Lazy<Multivariate> &polynomial() const { return m_polynomial; }
  const Lazy<Interval> &remainder() const { return m_remainder; }
  const std::vector<Interval> &domain() const { return m_domain; }
  unsigned int order() const { return m_order; }

  Model get() const;
  Interval bound() const;

  LazyModel integrate(size_t variable) const;

  void operator+=(const LazyModel &other);
  void operator-=(const LazyModel &other);
  void operator*=(const LazyModel &other);
  void operator+=(const Interval &scalar);
  void operator-=(const Interval &scalar);
  void operator*=(const Interval &scalar);
  LazyModel operator-() const;
  LazyModel operator+(const LazyModel &rhs) const;
  LazyModel operator-(const LazyModel &rhs) const;
  LazyModel operator*(const LazyModel &rhs) const;
  LazyModel operator+(const Interval &scalar) const;
  LazyModel operator-(const Interval &scalar) const;
  LazyModel operator*(const Interval &scalar) const;

private:
  explicit LazyModel(Lazy<Multivariate> polynomial, Lazy<Interval> remainder,
                     std::vector<Interval> domain, unsigned int order);

  void check_compatible(const LazyModel &other) const;
  LazyModel truncated(const Lazy<Multivariate> &polynomial,
                      const Lazy<Interval> &remainder) const;

  std::vector<Interval> m_domain;
  unsigned int m_order;
  Lazy<Multivariate> m_polynomial;
  Lazy<Interval> m_remainder;
  Lazy<Interval> m_polynomial_bound;
};

LazyModel operator+(const Interval &lhs, const LazyModel &rhs);
LazyModel operator-(const Interval &lhs, const LazyModel &rhs);
LazyModel operator*(const Interval &lhs, const LazyModel &rhs);

} // namespace taylorflow

#endif // TAYLORFLOW_LAZYMODEL_H_
