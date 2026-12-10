#include <taylorflow/TaylorModel.hpp>

#include <taylorflow/Interval.hpp>

#include <algorithm>
#include <iostream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
using namespace std;

namespace taylorflow {

namespace {

Interval factorial(unsigned int k) {
  Interval result(1.0);
  for (unsigned int i = 2; i <= k; i++) {
    result *= Interval(i);
  }
  return result;
}

// coefficient(x, k) encloses f^(k)(x) / k! for every point of x
template <typename F> Model expand(const Model &x, F coefficient) {
  const Order &order = x.order();
  unsigned int n = order.space + (order.time_variable ? order.time : 0);
  Interval constant = x.polynomial().coef(Monomial(x.domain().size(), 0));
  Interval center(0.5 * (constant.lower() + constant.upper()));
  Model delta = x - center;
  Interval range = delta.bound();

  Model result = Model::zero(x.domain(), order) + coefficient(center, n);
  for (unsigned int k = n; k-- > 0;) {
    result = result * delta + coefficient(center, k);
  }

  Interval xi = center + Interval(min(range.lower(), 0.0), max(range.upper(), 0.0));
  Interval remainder = coefficient(xi, n + 1) * Interval::pow(range, static_cast<int>(n + 1));
  return Model(result.polynomial(), result.remainder() + remainder, x.domain(), order);
}

Model reciprocal(const Model &x) {
  return expand(x, [](const Interval &c, unsigned int k) {
    Interval r = Interval(1.0) / Interval::pow(c, static_cast<int>(k + 1));
    return k % 2 == 0 ? r : -r;
  });
}

} // namespace

Model::Model(Multivariate polynomial, Interval remainder, vector<Interval> domain, Order order)
    : m_polynomial(std::move(polynomial)), m_remainder(remainder), m_domain(std::move(domain)),
      m_order(order) {
  if (m_domain.size() != m_polynomial.variables()) {
    throw invalid_argument("domain has the wrong number of variables");
  }
  truncate_inplace();
}

Model Model::zero(vector<Interval> domain, Order order) {
  size_t variables = domain.size();
  return Model(Multivariate(variables), Interval(0.0), std::move(domain), order);
}

Interval Model::bound() const { return m_polynomial.evaluate(m_domain) + m_remainder; }

void Model::print() const { cout << sprint() << '\n'; }

string Model::sprint() const { return m_polynomial.sprint() + " + " + m_remainder.str(); }

void Model::check_compatible(const Model &other) const {
  if (other.m_order != m_order) {
    throw invalid_argument("taylor models have different orders");
  }
  if (other.m_domain != m_domain) {
    throw invalid_argument("taylor models have different domains");
  }
}

void Model::truncate_inplace() {
  if (!m_order.time_variable && m_polynomial.degree() <= m_order.space) {
    return;
  }
  auto [low, high] = m_polynomial.split(m_order);
  m_remainder += high.evaluate(m_domain);
  m_polynomial = std::move(low);
}

Model Model::integrate(size_t variable) const {
  Model result(*this);
  result.integrate_inplace(variable);
  return result;
}

void Model::integrate_inplace(size_t variable) {
  if (variable >= m_domain.size()) {
    throw out_of_range("variable index out of range");
  }
  if (!m_domain[variable].contains(0.0)) {
    throw invalid_argument("integration domain must contain zero");
  }
  m_polynomial.integrate_inplace(variable);
  m_remainder *= m_domain[variable];
  truncate_inplace();
}

void Model::operator+=(const Model &other) {
  check_compatible(other);
  m_polynomial += other.m_polynomial;
  m_remainder += other.m_remainder;
}

void Model::operator-=(const Model &other) {
  check_compatible(other);
  m_polynomial -= other.m_polynomial;
  m_remainder -= other.m_remainder;
}

void Model::operator*=(const Model &other) {
  check_compatible(other);
  Interval remainder = m_polynomial.evaluate(m_domain) * other.m_remainder +
                       m_remainder * other.m_polynomial.evaluate(m_domain) +
                       m_remainder * other.m_remainder;
  m_polynomial *= other.m_polynomial;
  m_remainder = remainder;
  truncate_inplace();
}

void Model::operator/=(const Model &other) { *this *= reciprocal(other); }

void Model::operator+=(const Interval &scalar) { m_polynomial += scalar; }

void Model::operator-=(const Interval &scalar) { m_polynomial -= scalar; }

void Model::operator*=(const Interval &scalar) {
  m_polynomial *= scalar;
  m_remainder *= scalar;
}

void Model::operator/=(const Interval &scalar) { *this *= Interval(1.0) / scalar; }

Model Model::operator-() const {
  Model result(*this);
  result.m_polynomial = -m_polynomial;
  result.m_remainder = -m_remainder;
  return result;
}

Model Model::operator+(const Model &rhs) const {
  Model result(*this);
  result += rhs;
  return result;
}

Model Model::operator-(const Model &rhs) const {
  Model result(*this);
  result -= rhs;
  return result;
}

Model Model::operator*(const Model &rhs) const {
  Model result(*this);
  result *= rhs;
  return result;
}

Model Model::operator/(const Model &rhs) const {
  Model result(*this);
  result /= rhs;
  return result;
}

Model Model::operator+(const Interval &scalar) const {
  Model result(*this);
  result += scalar;
  return result;
}

Model Model::operator-(const Interval &scalar) const {
  Model result(*this);
  result -= scalar;
  return result;
}

Model Model::operator*(const Interval &scalar) const {
  Model result(*this);
  result *= scalar;
  return result;
}

Model Model::operator/(const Interval &scalar) const {
  Model result(*this);
  result /= scalar;
  return result;
}

Model Model::pow(unsigned int n) const {
  Model result = zero(m_domain, m_order) + Interval(1.0);
  for (unsigned int i = 0; i < n; i++) {
    result *= *this;
  }
  return result;
}

Model Model::append_variable(const Interval &interval) const {
  Model result(*this);
  result.m_polynomial = m_polynomial.append_variable();
  result.m_domain.push_back(interval);
  return result;
}

Model Model::append_time(const Interval &interval, unsigned int order) const {
  if (m_order.time_variable) {
    throw invalid_argument("taylor model already has a time variable");
  }
  Model result = append_variable(interval);
  result.m_order = Order(m_order.space, order, m_domain.size());
  result.truncate_inplace();
  return result;
}

Model Model::evaluate_last(const Interval &value) const {
  if (m_domain.empty()) {
    throw out_of_range("no variable to evaluate");
  }
  if (!m_domain.back().contains(value)) {
    throw invalid_argument("value outside of domain");
  }
  Model result(*this);
  result.m_polynomial = m_polynomial.evaluate(m_domain.size() - 1, value).drop_variable();
  result.m_domain.pop_back();
  if (m_order.time_variable == result.m_domain.size()) {
    result.m_order = Order(m_order.space);
  }
  return result;
}

Model operator+(const Interval &lhs, const Model &rhs) { return rhs + lhs; }

Model operator-(const Interval &lhs, const Model &rhs) { return -rhs + lhs; }

Model operator*(const Interval &lhs, const Model &rhs) { return rhs * lhs; }

Model operator/(const Interval &lhs, const Model &rhs) { return reciprocal(rhs) * lhs; }

Model sqr(const Model &x) { return x * x; }

Model sqrt(const Model &x) {
  return expand(x, [](const Interval &c, unsigned int k) {
    Interval binomial(1.0);
    for (unsigned int j = 0; j < k; j++) {
      binomial = binomial * Interval(0.5 - j) / Interval(j + 1.0);
    }
    return binomial * sqrt(c) / Interval::pow(c, static_cast<int>(k));
  });
}

Model sin(const Model &x) {
  return expand(x, [](const Interval &c, unsigned int k) {
    Interval derivative = k % 2 == 0 ? sin(c) : cos(c);
    return (k % 4 < 2 ? derivative : -derivative) / factorial(k);
  });
}

Model cos(const Model &x) {
  return expand(x, [](const Interval &c, unsigned int k) {
    Interval derivative = k % 2 == 0 ? cos(c) : sin(c);
    return (k % 4 == 0 || k % 4 == 3 ? derivative : -derivative) / factorial(k);
  });
}

Model tan(const Model &x) { return sin(x) / cos(x); }

} // namespace taylorflow
