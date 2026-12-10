#ifndef TAYLORFLOW_TAYLORMODEL_H_
#define TAYLORFLOW_TAYLORMODEL_H_

#include <taylorflow/Interval.hpp>
#include <taylorflow/Multivariate.hpp>

#include <string>
#include <vector>

namespace taylorflow {

class Model {
public:
  explicit Model(Multivariate polynomial, Interval remainder, std::vector<Interval> domain,
                 Order order);

  static Model zero(std::vector<Interval> domain, Order order);

  const Multivariate &polynomial() const { return m_polynomial; }
  const Interval &remainder() const { return m_remainder; }
  const std::vector<Interval> &domain() const { return m_domain; }
  const Order &order() const { return m_order; }

  Interval bound() const;

  Model integrate(size_t variable) const;
  void integrate_inplace(size_t variable);

  void print() const;
  std::string sprint() const;

  void operator+=(const Model &other);
  void operator-=(const Model &other);
  void operator*=(const Model &other);
  void operator/=(const Model &other);
  void operator+=(const Interval &scalar);
  void operator-=(const Interval &scalar);
  void operator*=(const Interval &scalar);
  void operator/=(const Interval &scalar);
  Model operator-() const;
  Model operator+(const Model &rhs) const;
  Model operator-(const Model &rhs) const;
  Model operator*(const Model &rhs) const;
  Model operator/(const Model &rhs) const;
  Model operator+(const Interval &scalar) const;
  Model operator-(const Interval &scalar) const;
  Model operator*(const Interval &scalar) const;
  Model operator/(const Interval &scalar) const;

  Model pow(unsigned int n) const;

  Model append_variable(const Interval &domain) const;
  Model append_time(const Interval &domain, unsigned int order) const;
  Model evaluate_last(const Interval &value) const;

private:
  void check_compatible(const Model &other) const;
  void truncate_inplace();

  Multivariate m_polynomial;
  Interval m_remainder;
  std::vector<Interval> m_domain;
  Order m_order;
};

Model operator+(const Interval &lhs, const Model &rhs);
Model operator-(const Interval &lhs, const Model &rhs);
Model operator*(const Interval &lhs, const Model &rhs);
Model operator/(const Interval &lhs, const Model &rhs);

Model sqr(const Model &x);
Model sqrt(const Model &x);
Model sin(const Model &x);
Model cos(const Model &x);
Model tan(const Model &x);

} // namespace taylorflow

#endif // TAYLORFLOW_TAYLORMODEL_H_
