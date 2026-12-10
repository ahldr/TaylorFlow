#include <taylorflow/Multivariate.hpp>

#include <taylorflow/Interval.hpp>

#include <algorithm>
#include <cctype>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <utility>
using namespace std;

namespace {

using taylorflow::Interval;
using taylorflow::Multivariate;

class Parser {
public:
  Parser(const string &text, const vector<string> &names) : m_text(text), m_names(names) {}

  Multivariate polynomial() {
    Multivariate result(m_names.size());
    bool negative = accept('-');
    if (!negative) {
      accept('+');
    }
    while (true) {
      if (negative) {
        result -= term();
      } else {
        result += term();
      }
      if (accept('+')) {
        negative = false;
      } else if (accept('-')) {
        negative = true;
      } else {
        break;
      }
    }
    if (m_pos != m_text.size()) {
      fail("unexpected character");
    }
    return result;
  }

private:
  Multivariate term() {
    Multivariate result = factor();
    while (accept('*')) {
      result *= factor();
    }
    return result;
  }

  Multivariate factor() {
    skip_space();
    if (accept('[')) {
      Interval lower = number();
      expect(',');
      Interval upper = number();
      expect(']');
      if (lower.lower() > upper.upper()) {
        fail("empty interval");
      }
      return Multivariate::constant(m_names.size(), Interval(lower.lower(), upper.upper()));
    }
    if (m_pos < m_text.size() && (isalpha(peek()) || peek() == '_')) {
      return variable();
    }
    return Multivariate::constant(m_names.size(), number());
  }

  Multivariate variable() {
    size_t start = m_pos;
    while (m_pos < m_text.size() && (isalnum(peek()) || peek() == '_')) {
      m_pos++;
    }
    string name = m_text.substr(start, m_pos - start);
    auto it = find(m_names.begin(), m_names.end(), name);
    if (it == m_names.end()) {
      m_pos = start;
      fail("unknown variable '" + name + "'");
    }
    unsigned int exponent = accept('^') ? natural() : 1;
    return Multivariate::variable(m_names.size(), it - m_names.begin()).pow(exponent);
  }

  Interval number() {
    skip_space();
    const char *start = m_text.c_str() + m_pos;
    const char *end = nullptr;
    Interval value = Interval::parse(start, &end);
    if (end == start) {
      fail("expected a number");
    }
    m_pos += end - start;
    return value;
  }

  unsigned int natural() {
    skip_space();
    size_t start = m_pos;
    while (m_pos < m_text.size() && isdigit(peek())) {
      m_pos++;
    }
    if (m_pos == start) {
      fail("expected an exponent");
    }
    return stoul(m_text.substr(start, m_pos - start));
  }

  bool accept(char c) {
    skip_space();
    if (m_pos < m_text.size() && m_text[m_pos] == c) {
      m_pos++;
      return true;
    }
    return false;
  }

  void expect(char c) {
    if (!accept(c)) {
      fail(string("expected '") + c + "'");
    }
  }

  void skip_space() {
    while (m_pos < m_text.size() && isspace(peek())) {
      m_pos++;
    }
  }

  unsigned char peek() const { return m_text[m_pos]; }

  [[noreturn]] void fail(const string &message) const {
    throw invalid_argument(message + " at position " + to_string(m_pos));
  }

  const string &m_text;
  const vector<string> &m_names;
  size_t m_pos = 0;
};

} // namespace

namespace taylorflow {

Multivariate Multivariate::parse(const string &text, const vector<string> &names) {
  return Parser(text, names).polynomial();
}

unsigned int total_degree(const Monomial &m) { return accumulate(m.cbegin(), m.cend(), 0u); }

bool GradedLex::operator()(const Monomial &a, const Monomial &b) const {
  unsigned int degree_a = total_degree(a);
  unsigned int degree_b = total_degree(b);
  if (degree_a != degree_b) {
    return degree_a < degree_b;
  }
  return a < b;
}

Multivariate::Multivariate(size_t variables, const vector<pair<Monomial, Interval>> &terms)
    : m_variables(variables) {
  for (const auto &[m, c] : terms) {
    if (m.size() != m_variables) {
      throw invalid_argument("monomial has the wrong number of variables");
    }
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
  if (m_terms.empty()) {
    return 0;
  }
  return total_degree(m_terms.rbegin()->first);
}

Interval Multivariate::coef(const Monomial &m) const {
  auto it = m_terms.find(m);
  if (it == m_terms.end()) {
    return {0.0};
  }
  return it->second;
}

void Multivariate::add_term(const Monomial &m, const Interval &c) {
  auto [it, inserted] = m_terms.try_emplace(m, c);
  if (!inserted) {
    it->second += c;
  }
  if (it->second.lower() == 0.0 && it->second.upper() == 0.0) {
    m_terms.erase(it);
  }
}

void Multivariate::check_variables(const Multivariate &other) const {
  if (other.m_variables != m_variables) {
    throw invalid_argument("polynomials have different numbers of variables");
  }
}

void Multivariate::check_variable(size_t variable) const {
  if (variable >= m_variables) {
    throw out_of_range("variable index out of range");
  }
}

Interval Multivariate::evaluate(const vector<Interval> &point) const {
  if (point.size() != m_variables) {
    throw invalid_argument("point has the wrong number of variables");
  }
  vector<map<unsigned int, Interval>> powers(m_variables);
  Interval acc(0.0);
  for (const auto &[m, c] : m_terms) {
    Interval term = c;
    for (size_t v = 0; v < m_variables; v++) {
      if (m[v] == 0) {
        continue;
      }
      auto it = powers[v].find(m[v]);
      if (it == powers[v].end()) {
        it = powers[v].emplace(m[v], Interval::pow(point[v], m[v])).first;
      }
      term *= it->second;
    }
    acc += term;
  }
  return acc;
}

Multivariate Multivariate::evaluate(size_t variable, const Interval &value) const {
  check_variable(variable);
  map<unsigned int, Interval> powers;
  Multivariate result(m_variables);
  for (const auto &[m, c] : m_terms) {
    unsigned int e = m[variable];
    auto it = powers.find(e);
    if (it == powers.end()) {
      it = powers.emplace(e, Interval::pow(value, e)).first;
    }
    Monomial reduced = m;
    reduced[variable] = 0;
    result.add_term(reduced, c * it->second);
  }
  return result;
}

Multivariate Multivariate::substitute(size_t variable, const Multivariate &value) const {
  check_variable(variable);
  check_variables(value);
  vector<Multivariate> powers{constant(m_variables, 1.0)};
  Multivariate result(m_variables);
  for (const auto &[m, c] : m_terms) {
    unsigned int e = m[variable];
    while (powers.size() <= e) {
      powers.push_back(powers.back() * value);
    }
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
  return antiderivative.substitute(variable, upper) - antiderivative.substitute(variable, lower);
}

Multivariate Multivariate::truncate(unsigned int order) const {
  Multivariate result(*this);
  result.truncate_inplace(order);
  return result;
}

void Multivariate::truncate_inplace(unsigned int order) {
  erase_if(m_terms, [order](const auto &term) { return total_degree(term.first) > order; });
}

pair<Multivariate, Multivariate> Multivariate::split(unsigned int order) const {
  Multivariate low(m_variables);
  Multivariate high(m_variables);
  for (const auto &[m, c] : m_terms) {
    if (total_degree(m) > order) {
      high.m_terms.emplace_hint(high.m_terms.end(), m, c);
    } else {
      low.m_terms.emplace_hint(low.m_terms.end(), m, c);
    }
  }
  return {std::move(low), std::move(high)};
}

Multivariate Multivariate::pow(unsigned int n) const {
  Multivariate result = constant(m_variables, 1.0);
  for (unsigned int i = 0; i < n; i++) {
    result *= *this;
  }
  return result;
}

pair<Multivariate, Multivariate> Multivariate::split(const Order &order) const {
  Multivariate low(m_variables);
  Multivariate high(m_variables);
  for (const auto &[m, c] : m_terms) {
    if (order.keeps(m)) {
      low.m_terms.emplace_hint(low.m_terms.end(), m, c);
    } else {
      high.m_terms.emplace_hint(high.m_terms.end(), m, c);
    }
  }
  return {std::move(low), std::move(high)};
}

bool Order::keeps(const Monomial &m) const {
  unsigned int degree = total_degree(m);
  if (!time_variable) {
    return degree <= space;
  }
  unsigned int t = m[*time_variable];
  return t <= time && degree - t <= space;
}

Multivariate Multivariate::append_variable() const {
  Multivariate result = Multivariate(m_variables + 1);
  for (const auto &[m, c] : m_terms) {
    Monomial extended = m;
    extended.push_back(0);
    result.m_terms.emplace_hint(result.m_terms.end(), extended, c);
  }
  return result;
}

Multivariate Multivariate::drop_variable() const {
  if (m_variables == 0) {
    throw out_of_range("no variable to drop");
  }
  Multivariate result = Multivariate(m_variables - 1);
  for (const auto &[m, c] : m_terms) {
    if (m.back() != 0) {
      throw invalid_argument("dropped variable must not occur");
    }
    Monomial reduced(m.begin(), m.end() - 1);
    result.add_term(reduced, c);
  }
  return result;
}

void Multivariate::print() const { cout << sprint() << '\n'; }

string Multivariate::sprint() const {
  if (m_terms.empty()) {
    return "0";
  }
  string result;
  for (const auto &[m, c] : m_terms) {
    if (!result.empty()) {
      result += " + ";
    }
    result += c.str();
    for (size_t v = 0; v < m_variables; v++) {
      if (m[v] == 0) {
        continue;
      }
      result += " x" + to_string(v);
      if (m[v] > 1) {
        result += "^" + to_string(m[v]);
      }
    }
  }
  return result;
}

void Multivariate::operator+=(const Multivariate &other) {
  check_variables(other);
  for (const auto &[m, c] : other.m_terms) {
    add_term(m, c);
  }
}

void Multivariate::operator-=(const Multivariate &other) {
  check_variables(other);
  for (const auto &[m, c] : other.m_terms) {
    add_term(m, Interval(0.0) - c);
  }
}

void Multivariate::operator*=(const Multivariate &other) { *this = *this * other; }

void Multivariate::operator*=(const Interval &scalar) { *this = *this * scalar; }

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
      for (size_t v = 0; v < m_variables; v++) {
        product[v] = m1[v] + m2[v];
      }
      result.add_term(product, c1 * c2);
    }
  }
  return result;
}

Multivariate Multivariate::operator*(const Interval &scalar) const {
  Multivariate result(m_variables);
  for (const auto &[m, c] : m_terms) {
    result.add_term(m, c * scalar);
  }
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
  for (const auto &[m, c] : m_terms) {
    result.add_term(m, -c);
  }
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

Multivariate operator+(const Interval &lhs, const Multivariate &rhs) { return rhs + lhs; }

Multivariate operator-(const Interval &lhs, const Multivariate &rhs) { return -rhs + lhs; }

Multivariate operator*(const Interval &lhs, const Multivariate &rhs) { return rhs * lhs; }

} // namespace taylorflow
