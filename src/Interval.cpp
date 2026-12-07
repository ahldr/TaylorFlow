#include <algorithm>
#include <atomic>
#include <cctype>
#include <cfenv>
#include <cmath>
#include <cstdlib>
#include <stdexcept>
#include <stdio.h>
#include <taylorflow/Interval.hpp>
using namespace std;

#define MULT_IDENTITY_INTERVAL Interval(1.0)

// rounding helpers
// needed to access fsetround
#pragma STDC FENV_ACCESS ON
namespace {
class RoundingMode {
public:
  explicit RoundingMode(int mode) : m_previous(fegetround()) {
    fesetround(mode);
  }
  ~RoundingMode() { fesetround(this->m_previous); }

private:
  int m_previous;
};

double add_down(double a, double b) {
  RoundingMode mode(FE_DOWNWARD);
  return a + b;
}

double add_up(double a, double b) {
  RoundingMode mode(FE_UPWARD);
  return a + b;
}

double sub_down(double a, double b) {
  RoundingMode mode(FE_DOWNWARD);
  return a - b;
}

double sub_up(double a, double b) {
  RoundingMode mode(FE_UPWARD);
  return a - b;
}

double div_down(double a, double b) {
  RoundingMode mode(FE_DOWNWARD);
  return a / b;
}

double div_up(double a, double b) {
  RoundingMode mode(FE_UPWARD);
  return a / b;
}

// greedy digit parser
bool is_integer_literal(const char *begin, const char *end) {
  if (begin != end && (*begin == '+' || *begin == '-'))
    begin++;
  const char *point = find(begin, end, '.');
  return begin != point &&
         all_of(begin, point, [](unsigned char c) { return isdigit(c); }) &&
         (point == end ||
          all_of(point + 1, end, [](char c) { return c == '0'; }));
}

} // namespace

namespace taylorflow {

void Interval::print() const { printf("%s", str().c_str()); }
string Interval::str() const {
  if (m_lower_bound == m_upper_bound)
    return to_string(m_lower_bound);
  else
    return "[" + to_string(m_lower_bound) + ", " + to_string(m_upper_bound) +
           "]";
};

Interval::Interval() {
  m_lower_bound = 0.0;
  m_upper_bound = 0.0;
}

Interval Interval::operator+(const Interval &other) const {
  return Interval(add_down(m_lower_bound, other.m_lower_bound),
                  add_up(m_upper_bound, other.m_upper_bound));
}

Interval Interval::operator-(const Interval &other) const {
  return Interval(sub_down(m_lower_bound, other.m_upper_bound),
                  sub_up(m_upper_bound, other.m_lower_bound));
}

Interval Interval::operator-() const {
  return Interval(-m_upper_bound, -m_lower_bound);
}

Interval Interval::operator*(const Interval &other) const {
  double lower_bound, upper_bound;
  {
    RoundingMode mode(FE_DOWNWARD);
    lower_bound = min({m_lower_bound * other.m_lower_bound,
                       m_lower_bound * other.m_upper_bound,
                       m_upper_bound * other.m_lower_bound,
                       m_upper_bound * other.m_upper_bound});
  }
  {
    RoundingMode mode(FE_UPWARD);
    upper_bound = max({m_lower_bound * other.m_lower_bound,
                       m_lower_bound * other.m_upper_bound,
                       m_upper_bound * other.m_lower_bound,
                       m_upper_bound * other.m_upper_bound});
  }
  return Interval(lower_bound, upper_bound);
}

Interval Interval::operator*(const double scalar) const {
  return *this * Interval(scalar);
}

Interval Interval::operator/(const double scalar) const {
  if (scalar < 0.0)
    return Interval(div_down(m_upper_bound, scalar),
                    div_up(m_lower_bound, scalar));
  return Interval(div_down(m_lower_bound, scalar),
                  div_up(m_upper_bound, scalar));
};

void Interval::operator/=(const double scalar) { *this = *this / scalar; }

void Interval::operator*=(const double scalar) { *this = *this * scalar; }
void Interval::operator*=(const Interval &other) { *this = *this * other; }
void Interval::operator+=(const Interval &other) { *this = *this + other; }
void Interval::operator-=(const Interval &other) { *this = *this - other; }

Interval Interval::extend(t_coef error) const {
  return Interval(sub_down(m_lower_bound, error), add_up(m_upper_bound, error));
}
void Interval::extendInPlace(t_coef error) { *this = extend(error); }

double Interval::width() const { return sub_up(m_upper_bound, m_lower_bound); }

bool Interval::contains(const Interval &other) const {
  return m_lower_bound <= other.m_lower_bound &&
         other.m_upper_bound <= m_upper_bound;
}

Interval Interval::pow(Interval interval, int i) {
  if (i <= 0) {
    return MULT_IDENTITY_INTERVAL;
  }
  Interval lower_power = MULT_IDENTITY_INTERVAL;
  Interval upper_power = MULT_IDENTITY_INTERVAL;
  for (int k = 0; k < i; k++) {
    lower_power *= Interval(interval.m_lower_bound);
    upper_power *= Interval(interval.m_upper_bound);
  }
  if (i % 2 == 1 || interval.m_lower_bound >= 0.0)
    return Interval(lower_power.lower(), upper_power.upper());
  if (interval.m_upper_bound <= 0.0)
    return Interval(upper_power.lower(), lower_power.upper());
  return Interval(0.0, max(lower_power.upper(), upper_power.upper()));
}
Interval Interval::flip() const {
  return Interval(m_upper_bound, m_lower_bound);
}

Interval Interval::parse(const char *text, const char **end) {
  char *stop = nullptr;
  double value = strtod(text, &stop);
  if (stop == text || !isfinite(value)) {
    *end = text;
    return Interval();
  }
  *end = stop;
  if (is_integer_literal(text, stop) && fabs(value) < 0x1p53)
    return Interval(value);
  return Interval(nextafter(value, -INFINITY), nextafter(value, INFINITY));
}

Interval Interval::parse(const string &text) {
  const char *end = nullptr;
  Interval value = parse(text.c_str(), &end);
  if (end == text.c_str() || end != text.c_str() + text.size())
    throw invalid_argument("invalid number '" + text + "'");
  return value;
}

Interval operator""_iv(const char *text) { return Interval::parse(text); }

} // namespace taylorflow
