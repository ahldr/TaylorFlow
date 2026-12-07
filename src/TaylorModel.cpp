#include <iostream>
#include <stdexcept>
#include <string>
#include <taylorflow/TaylorModel.hpp>
#include <utility>
#include <vector>
using namespace std;

namespace taylorflow {

Model::Model(Multivariate polynomial, Interval remainder,
             vector<Interval> domain, unsigned int order)
    : m_polynomial(std::move(polynomial)), m_remainder(remainder),
      m_domain(std::move(domain)), m_order(order) {
  if (m_domain.size() != m_polynomial.variables())
    throw invalid_argument("domain has the wrong number of variables");
  truncate_inplace();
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
  if (other.m_domain.size() != m_domain.size())
    throw invalid_argument("taylor models have different domains");
  for (size_t v = 0; v < m_domain.size(); v++) {
    if (other.m_domain[v].lower() != m_domain[v].lower() ||
        other.m_domain[v].upper() != m_domain[v].upper())
      throw invalid_argument("taylor models have different domains");
  }
}

void Model::truncate_inplace() {
  if (m_polynomial.degree() <= m_order)
    return;
  vector<pair<Monomial, Interval>> dropped;
  for (const auto &[m, c] : m_polynomial) {
    if (total_degree(m) > m_order)
      dropped.emplace_back(m, c);
  }
  m_remainder +=
      Multivariate(m_polynomial.variables(), dropped).evaluate(m_domain);
  m_polynomial.truncate_inplace(m_order);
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

Model operator+(const Interval &lhs, const Model &rhs) { return rhs + lhs; }

Model operator-(const Interval &lhs, const Model &rhs) { return -rhs + lhs; }

Model operator*(const Interval &lhs, const Model &rhs) { return rhs * lhs; }

} // namespace taylorflow
