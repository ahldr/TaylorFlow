#ifndef TAYLORFLOW_MULTIVARIATE_H_
#define TAYLORFLOW_MULTIVARIATE_H_

#include "Interval.hpp"
#include <cstddef>
#include <map>
#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace taylorflow {

using Monomial = std::vector<unsigned int>;

struct GradedLex {
  bool operator()(const Monomial &a, const Monomial &b) const;
};

unsigned int total_degree(const Monomial &m);

struct Order {
  Order(unsigned int space) : space(space) {}
  Order(unsigned int space, unsigned int time, size_t time_variable)
      : space(space), time(time), time_variable(time_variable) {}

  unsigned int space;
  unsigned int time = 0;
  std::optional<size_t> time_variable;

  bool keeps(const Monomial &m) const;
  bool operator==(const Order &other) const = default;
};

class Multivariate {
public:
  using Terms = std::map<Monomial, Interval, GradedLex>;

  explicit Multivariate(size_t variables) : m_variables(variables) {};
  explicit Multivariate(
      size_t variables,
      const std::vector<std::pair<Monomial, Interval>> &terms);

  static Multivariate constant(size_t variables, const Interval &value);
  static Multivariate variable(size_t variables, size_t index);
  static Multivariate parse(const std::string &text,
                            const std::vector<std::string> &names);

  bool operator==(const Multivariate &other) const = default;

  size_t variables() const { return m_variables; }
  size_t terms() const { return m_terms.size(); }
  unsigned int degree() const;
  Interval coef(const Monomial &m) const;

  Terms::const_iterator begin() const { return m_terms.begin(); }
  Terms::const_iterator end() const { return m_terms.end(); }

  Interval evaluate(const std::vector<Interval> &point) const;
  Multivariate evaluate(size_t variable, const Interval &value) const;
  Multivariate substitute(size_t variable, const Multivariate &value) const;

  Multivariate integrate(size_t variable) const;
  void integrate_inplace(size_t variable);
  Multivariate integrate(size_t variable, const Multivariate &lower,
                         const Multivariate &upper) const;

  Multivariate truncate(unsigned int order) const;
  void truncate_inplace(unsigned int order);
  std::pair<Multivariate, Multivariate> split(unsigned int order) const;
  std::pair<Multivariate, Multivariate> split(const Order &order) const;

  Multivariate pow(unsigned int n) const;

  Multivariate append_variable() const;
  Multivariate drop_variable() const;

  void print() const;
  std::string sprint() const;

  void operator+=(const Multivariate &other);
  void operator-=(const Multivariate &other);
  void operator*=(const Multivariate &other);
  void operator*=(const Interval &scalar);
  void operator+=(const Interval &scalar);
  void operator-=(const Interval &scalar);
  Multivariate operator-() const;
  Multivariate operator+(const Multivariate &rhs) const;
  Multivariate operator-(const Multivariate &rhs) const;
  Multivariate operator*(const Multivariate &rhs) const;
  Multivariate operator*(const Interval &scalar) const;
  Multivariate operator+(const Interval &scalar) const;
  Multivariate operator-(const Interval &scalar) const;

private:
  void add_term(const Monomial &m, const Interval &c);
  void check_variables(const Multivariate &other) const;
  void check_variable(size_t variable) const;

  size_t m_variables;
  Terms m_terms;
};

Multivariate operator+(const Interval &lhs, const Multivariate &rhs);
Multivariate operator-(const Interval &lhs, const Multivariate &rhs);
Multivariate operator*(const Interval &lhs, const Multivariate &rhs);

} // namespace taylorflow

#endif // TAYLORFLOW_MULTIVARIATE_H_
