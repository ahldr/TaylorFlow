#include "taylorflow/Interval.hpp"
#include <iostream>
#include <stdexcept>
#include <string>
#include <taylorflow/TaylorModel.hpp>
#include <utility>
#include <vector>
using namespace std;

namespace taylorflow {

Model::Model(Multivariate polynomial, Interval remainder,
             vector<Interval> domain, Order order)
    : m_polynomial(std::move(polynomial)), m_remainder(remainder),
      m_domain(std::move(domain)), m_order(order) {
  if (m_domain.size() != m_polynomial.variables())
    throw invalid_argument("domain has the wrong number of variables");
  truncate_inplace();
}

Model Model::zero(vector<Interval> domain, Order order) {
  size_t variables = domain.size();
  return Model(Multivariate(variables), Interval(0.0), std::move(domain),
               order);
}

Interval Model::bound() const {
  return m_polynomial.evaluate(m_domain) + m_remainder;
}

void Model::print() const { cout << sprint() << endl; }

string Model::sprint() const {
  return m_polynomial.sprint() + " + " + m_remainder.str();
}

void Model::check_compatible(const Model &other) const {
  if (other.m_order != m_order)
    throw invalid_argument("taylor models have different orders");
  if (other.m_domain != m_domain)
    throw invalid_argument("taylor models have different domains");
}

void Model::truncate_inplace() {
  if (!m_order.time_variable && m_polynomial.degree() <= m_order.space)
    return;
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
  if (variable >= m_domain.size())
    throw out_of_range("variable index out of range");
  if (!m_domain[variable].contains(0.0))
    throw invalid_argument("integration domain must contain zero");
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

void Model::operator+=(const Interval &scalar) { m_polynomial += scalar; }

void Model::operator-=(const Interval &scalar) { m_polynomial -= scalar; }

void Model::operator*=(const Interval &scalar) {
  m_polynomial *= scalar;
  m_remainder *= scalar;
}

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

Model Model::append_variable(const Interval &interval) const {
  Model result(*this);
  result.m_polynomial = m_polynomial.append_variable();
  result.m_domain.push_back(interval);
  return result;
}

Model Model::append_time(const Interval &interval, unsigned int order) const {
  if (m_order.time_variable)
    throw invalid_argument("taylor model already has a time variable");
  Model result = append_variable(interval);
  result.m_order = Order(m_order.space, order, m_domain.size());
  result.truncate_inplace();
  return result;
}

Model Model::evaluate_last(const Interval &value) const {
  if (m_domain.empty())
    throw out_of_range("no variable to evaluate");
  if (!m_domain.back().contains(value))
    throw invalid_argument("value outside of domain");
  Model result(*this);
  result.m_polynomial =
      m_polynomial.evaluate(m_domain.size() - 1, value).drop_variable();
  result.m_domain.pop_back();
  if (m_order.time_variable == result.m_domain.size())
    result.m_order = Order(m_order.space);
  return result;
}

Model operator+(const Interval &lhs, const Model &rhs) { return rhs + lhs; }

Model operator-(const Interval &lhs, const Model &rhs) { return -rhs + lhs; }

Model operator*(const Interval &lhs, const Model &rhs) { return rhs * lhs; }

} // namespace taylorflow
