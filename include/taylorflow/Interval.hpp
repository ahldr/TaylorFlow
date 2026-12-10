#ifndef TAYLORFLOW_INTERVAL_H_
#define TAYLORFLOW_INTERVAL_H_

#include <taylorflow/Types.h>

#include <cmath>
#include <limits>
#include <string>
#include <utility>

namespace taylorflow {

class Interval {
public:
  Interval(double single_bound) {
    this->m_lower_bound = single_bound;
    this->m_upper_bound = single_bound;
  }
  explicit Interval(double lower_bound, double upper_bound)
      : m_lower_bound(lower_bound), m_upper_bound(upper_bound) {}
  explicit Interval(std::pair<double, double> interval)
      : m_lower_bound(interval.first), m_upper_bound(interval.second) {}
  explicit Interval();

  Interval operator+(const Interval &other) const;
  Interval operator-(const Interval &other) const;
  Interval operator-() const;

  Interval operator*(const Interval &other) const;
  Interval operator*(const double scalar) const;
  Interval operator/(const double scalar) const;
  Interval operator/(const Interval &other) const;

  void operator*=(const double scalar);
  void operator*=(const Interval &other);
  void operator+=(const Interval &other);
  void operator-=(const Interval &other);
  void operator/=(const double scalar);
  void operator/=(const Interval &other);

  Interval extend(t_coef error) const;
  void extendInPlace(t_coef error);

  bool operator==(const Interval &other) const = default;

  const double lower() const { return m_lower_bound; }
  const double upper() const { return m_upper_bound; }
  double width() const;
  bool contains(const Interval &other) const;

  Interval flip() const;

  static Interval pow(Interval interval, int i);
  static Interval parse(const char *text, const char **end);
  static Interval parse(const std::string &text);
  static Interval identity;
  static Interval pi();

  void print() const;
  std::string str() const;

private:
  double m_lower_bound, m_upper_bound;
};

Interval sqr(const Interval &x);
Interval sqrt(const Interval &x);
Interval sin(const Interval &x);
Interval cos(const Interval &x);
Interval tan(const Interval &x);

// hack to allow parsing constants as quoted values for precision
Interval operator""_iv(const char *text);

} // namespace taylorflow

#endif // TAYLORFLOW_INTERVAL_H_
