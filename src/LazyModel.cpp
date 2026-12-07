#include <stdexcept>
#include <taylorflow/LazyModel.hpp>
#include <utility>
#include <vector>
using namespace std;

namespace taylorflow {

LazyModel::LazyModel(const Model &model)
    : LazyModel(Lazy<Multivariate>(model.polynomial()),
                Lazy<Interval>(model.remainder()), model.domain(),
                model.order()) {}

LazyModel::LazyModel(Lazy<Multivariate> polynomial, Lazy<Interval> remainder,
                     vector<Interval> domain, unsigned int order)
    : m_domain(std::move(domain)), m_order(order),
      m_polynomial(std::move(polynomial)), m_remainder(std::move(remainder)),
      m_polynomial_bound(defer(
          "bound",
          [domain = m_domain](const Multivariate &p) {
            return p.evaluate(domain);
          },
          m_polynomial)) {}

Model LazyModel::get() const {
  return Model(m_polynomial.get(), m_remainder.get(), m_domain, m_order);
}

Interval LazyModel::bound() const {
  return m_polynomial_bound.get() + m_remainder.get();
}

void LazyModel::check_compatible(const LazyModel &other) const {
  if (other.m_order != m_order)
    throw invalid_argument("taylor models have different orders");
  if (other.m_domain != m_domain)
    throw invalid_argument("taylor models have different domains");
}

LazyModel LazyModel::truncated(const Lazy<Multivariate> &polynomial,
                               const Lazy<Interval> &remainder) const {
  auto parts = defer(
      "split",
      [order = m_order](const Multivariate &p) { return p.split(order); },
      polynomial);
  auto low = defer(
      "low",
      [](const pair<Multivariate, Multivariate> &split) {
        return split.first;
      },
      parts);
  auto dropped = defer(
      "bound",
      [domain = m_domain](const pair<Multivariate, Multivariate> &split) {
        return split.second.evaluate(domain);
      },
      parts);
  return LazyModel(low, remainder + dropped, m_domain, m_order);
}

LazyModel LazyModel::integrate(size_t variable) const {
  if (variable >= m_domain.size())
    throw out_of_range("variable index out of range");
  if (!m_domain[variable].contains(0.0))
    throw invalid_argument("integration domain must contain zero");
  auto polynomial = defer(
      "integrate",
      [variable](const Multivariate &p) { return p.integrate(variable); },
      m_polynomial);
  return truncated(polynomial, m_remainder * m_domain[variable]);
}

void LazyModel::operator+=(const LazyModel &other) { *this = *this + other; }
void LazyModel::operator-=(const LazyModel &other) { *this = *this - other; }
void LazyModel::operator*=(const LazyModel &other) { *this = *this * other; }
void LazyModel::operator+=(const Interval &scalar) { *this = *this + scalar; }
void LazyModel::operator-=(const Interval &scalar) { *this = *this - scalar; }
void LazyModel::operator*=(const Interval &scalar) { *this = *this * scalar; }

LazyModel LazyModel::operator-() const {
  return LazyModel(-m_polynomial, -m_remainder, m_domain, m_order);
}

LazyModel LazyModel::operator+(const LazyModel &rhs) const {
  check_compatible(rhs);
  return LazyModel(m_polynomial + rhs.m_polynomial,
                   m_remainder + rhs.m_remainder, m_domain, m_order);
}

LazyModel LazyModel::operator-(const LazyModel &rhs) const {
  check_compatible(rhs);
  return LazyModel(m_polynomial - rhs.m_polynomial,
                   m_remainder - rhs.m_remainder, m_domain, m_order);
}

LazyModel LazyModel::operator*(const LazyModel &rhs) const {
  check_compatible(rhs);
  auto remainder = defer(
      "remainder",
      [](const Interval &bound_a, const Interval &remainder_a,
         const Interval &bound_b, const Interval &remainder_b) {
        return bound_a * remainder_b + remainder_a * bound_b +
               remainder_a * remainder_b;
      },
      m_polynomial_bound, m_remainder, rhs.m_polynomial_bound,
      rhs.m_remainder);
  return truncated(m_polynomial * rhs.m_polynomial, remainder);
}

LazyModel LazyModel::operator+(const Interval &scalar) const {
  return LazyModel(m_polynomial + scalar, m_remainder, m_domain, m_order);
}

LazyModel LazyModel::operator-(const Interval &scalar) const {
  return LazyModel(m_polynomial - scalar, m_remainder, m_domain, m_order);
}

LazyModel LazyModel::operator*(const Interval &scalar) const {
  return LazyModel(m_polynomial * scalar, m_remainder * scalar, m_domain,
                   m_order);
}

LazyModel operator+(const Interval &lhs, const LazyModel &rhs) {
  return rhs + lhs;
}

LazyModel operator-(const Interval &lhs, const LazyModel &rhs) {
  return -rhs + lhs;
}

LazyModel operator*(const Interval &lhs, const LazyModel &rhs) {
  return rhs * lhs;
}

} // namespace taylorflow
