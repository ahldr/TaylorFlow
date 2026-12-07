#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <taylorflow/Interval.hpp>
#include <taylorflow/Multivariate.hpp>
#include <utility>
using namespace std;

namespace taylorflow {

unsigned int total_degree(const Monomial &m) {
  return accumulate(m.cbegin(), m.cend(), 0u);
}

bool GradedLex::operator()(const Monomial &a, const Monomial &b) const {
  unsigned int degree_a = total_degree(a);
  unsigned int degree_b = total_degree(b);
  if (degree_a != degree_b)
    return degree_a < degree_b;
  return a < b;
}

Multivariate::Multivariate(size_t variables,
                           const vector<pair<Monomial, Interval>> &terms)
    : m_variables(variables) {
  for (const auto &[m, c] : terms) {
    if (m.size() != m_variables)
      throw invalid_argument("monomial has the wrong number of variables");
    add_term(m, c);
  }
}

Multivariate Multivariate::constant(size_t variables, const Interval &value) {
  return Multivariate(variables, {{Monomial(variables, 0), value}});
}

Multivariate Multivariate::variable(size_t variables, size_t index) {
  Monomial m(variables, 0);
  m.at(index) = 1;
  return Multivariate(variables, {{m, Interval(1.0)}});
}

unsigned int Multivariate::degree() const {
  if (m_terms.empty())
    return 0;
  return total_degree(m_terms.rbegin()->first);
}

Interval Multivariate::coef(const Monomial &m) const {
  auto it = m_terms.find(m);
  if (it == m_terms.end())
    return Interval(0.0);
  return it->second;
}

void Multivariate::add_term(const Monomial &m, const Interval &c) {
  auto [it, inserted] = m_terms.try_emplace(m, c);
  if (!inserted)
    it->second += c;
  if (it->second.lower() == 0.0 && it->second.upper() == 0.0)
    m_terms.erase(it);
}

void Multivariate::check_variables(const Multivariate &other) const {
  if (other.m_variables != m_variables)
    throw invalid_argument("polynomials have different numbers of variables");
}

void Multivariate::check_variable(size_t variable) const {
  if (variable >= m_variables)
    throw out_of_range("variable index out of range");
}

Interval Multivariate::evaluate(const vector<Interval> &point) const {
  if (point.size() != m_variables)
    throw invalid_argument("point has the wrong number of variables");
  vector<vector<Interval>> powers(m_variables, vector<Interval>{1.0});
  Interval acc(0.0);
  for (const auto &[m, c] : m_terms) {
    Interval term = c;
    for (size_t v = 0; v < m_variables; v++) {
      if (m[v] == 0)
        continue;
      while (powers[v].size() <= m[v])
        powers[v].push_back(powers[v].back() * point[v]);
      term *= powers[v][m[v]];
    }
    acc += term;
  }
  return acc;
}

Multivariate Multivariate::evaluate(size_t variable,
                                    const Interval &value) const {
  check_variable(variable);
  vector<Interval> powers{1.0};
  Multivariate result(m_variables);
  for (const auto &[m, c] : m_terms) {
    unsigned int e = m[variable];
    while (powers.size() <= e)
      powers.push_back(powers.back() * value);
    Monomial reduced = m;
    reduced[variable] = 0;
    result.add_term(reduced, c * powers[e]);
  }
  return result;
}

Multivariate Multivariate::substitute(size_t variable,
                                      const Multivariate &value) const {
  check_variable(variable);
  check_variables(value);
  vector<Multivariate> powers{constant(m_variables, 1.0)};
  Multivariate result(m_variables);
  for (const auto &[m, c] : m_terms) {
    unsigned int e = m[variable];
    while (powers.size() <= e)
      powers.push_back(powers.back() * value);
    Monomial reduced = m;
    reduced[variable] = 0;
    result += Multivariate(m_variables, {{reduced, c}}) * powers[e];
  }
  return result;
}

Multivariate Multivariate::integrate(size_t variable) const {
  Multivariate result(*this);
  result.integrate_inplace(variable);
  return result;
}

void Multivariate::integrate_inplace(size_t variable) {
  check_variable(variable);
  Terms integrated;
  for (const auto &[m, c] : m_terms) {
    Monomial raised = m;
    raised[variable]++;
    integrated.emplace(raised, c / raised[variable]);
  }
  m_terms = std::move(integrated);
}

Multivariate Multivariate::integrate(size_t variable, const Multivariate &lower,
                                     const Multivariate &upper) const {
  Multivariate antiderivative = integrate(variable);
  return antiderivative.substitute(variable, upper) -
         antiderivative.substitute(variable, lower);
}

Multivariate Multivariate::truncate(unsigned int order) const {
  Multivariate result(*this);
  result.truncate_inplace(order);
  return result;
}

void Multivariate::truncate_inplace(unsigned int order) {
  erase_if(m_terms, [order](const auto &term) {
    return total_degree(term.first) > order;
  });
}

Multivariate Multivariate::pow(unsigned int n) const {
  Multivariate result = constant(m_variables, 1.0);
  for (unsigned int i = 0; i < n; i++)
    result *= *this;
  return result;
}

void Multivariate::print() const { cout << sprint() << endl; }

string Multivariate::sprint() const {
  if (m_terms.empty())
    return "0";
  string result;
  for (const auto &[m, c] : m_terms) {
    if (!result.empty())
      result += " + ";
    result += c.str();
    for (size_t v = 0; v < m_variables; v++) {
      if (m[v] == 0)
        continue;
      result += " x" + to_string(v);
      if (m[v] > 1)
        result += "^" + to_string(m[v]);
    }
  }
  return result;
}

void Multivariate::operator+=(const Multivariate &other) {
  check_variables(other);
  for (const auto &[m, c] : other.m_terms)
    add_term(m, c);
}

void Multivariate::operator-=(const Multivariate &other) {
  check_variables(other);
  for (const auto &[m, c] : other.m_terms)
    add_term(m, Interval(0.0) - c);
}

void Multivariate::operator*=(const Multivariate &other) {
  *this = *this * other;
}

void Multivariate::operator*=(const Interval &scalar) {
  *this = *this * scalar;
}

Multivariate Multivariate::operator+(const Multivariate &rhs) const {
  Multivariate result(*this);
  result += rhs;
  return result;
}

Multivariate Multivariate::operator-(const Multivariate &rhs) const {
  Multivariate result(*this);
  result -= rhs;
  return result;
}

Multivariate Multivariate::operator*(const Multivariate &rhs) const {
  check_variables(rhs);
  Multivariate result(m_variables);
  for (const auto &[m1, c1] : m_terms) {
    for (const auto &[m2, c2] : rhs.m_terms) {
      Monomial product(m_variables);
      for (size_t v = 0; v < m_variables; v++)
        product[v] = m1[v] + m2[v];
      result.add_term(product, c1 * c2);
    }
  }
  return result;
}

Multivariate Multivariate::operator*(const Interval &scalar) const {
  Multivariate result(m_variables);
  for (const auto &[m, c] : m_terms)
    result.add_term(m, c * scalar);
  return result;
}

void Multivariate::operator+=(const Interval &scalar) {
  add_term(Monomial(m_variables, 0), scalar);
}

void Multivariate::operator-=(const Interval &scalar) {
  add_term(Monomial(m_variables, 0), -scalar);
}

Multivariate Multivariate::operator-() const {
  Multivariate result(m_variables);
  for (const auto &[m, c] : m_terms)
    result.add_term(m, -c);
  return result;
}

Multivariate Multivariate::operator+(const Interval &scalar) const {
  Multivariate result(*this);
  result += scalar;
  return result;
}

Multivariate Multivariate::operator-(const Interval &scalar) const {
  Multivariate result(*this);
  result -= scalar;
  return result;
}

Multivariate operator+(const Interval &lhs, const Multivariate &rhs) {
  return rhs + lhs;
}

Multivariate operator-(const Interval &lhs, const Multivariate &rhs) {
  return -rhs + lhs;
}

Multivariate operator*(const Interval &lhs, const Multivariate &rhs) {
  return rhs * lhs;
}

} // namespace taylorflow
