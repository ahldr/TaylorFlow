#ifndef TAYLORFLOW_TESTS_MATCHERS_H_
#define TAYLORFLOW_TESTS_MATCHERS_H_

#include "utility.hpp"
#include <catch2/catch_tostring.hpp>
#include <catch2/matchers/catch_matchers.hpp>
#include <string>

namespace taylorflow {

inline bool approx_equal(double a, double b) { return deq(a, b); }
inline bool approx_equal(const Interval &a, const Interval &b) {
  return ieq(a, b);
}
inline bool approx_equal(const Polynomial &a, const Polynomial &b) {
  return peq(a, b);
}
inline bool approx_equal(const Multivariate &a, const Multivariate &b) {
  return meq(a, b);
}

inline std::string show(double d) { return std::to_string(d); }
inline std::string show(const Interval &i) { return i.str(); }
inline std::string show(const Polynomial &p) { return p.sprint(); }
inline std::string show(const Multivariate &p) { return p.sprint(); }

template <typename T> class EqMatcher : public Catch::Matchers::MatcherBase<T> {
public:
  explicit EqMatcher(const T &want) : m_want(want) {}

  bool match(const T &got) const override {
    m_got = show(got);
    return approx_equal(got, m_want);
  }

  std::string describe() const override {
    return "\n- " + show(m_want) + "\n+ " + m_got;
  }

private:
  T m_want;
  mutable std::string m_got;
};

template <typename T> EqMatcher<T> Eq(const T &want) {
  return EqMatcher<T>(want);
}

} // namespace taylorflow

template <> struct Catch::StringMaker<taylorflow::Interval> {
  static std::string convert(const taylorflow::Interval &i) { return i.str(); }
};

template <> struct Catch::StringMaker<taylorflow::Polynomial> {
  static std::string convert(const taylorflow::Polynomial &p) {
    return p.sprint();
  }
};

template <> struct Catch::StringMaker<taylorflow::Multivariate> {
  static std::string convert(const taylorflow::Multivariate &p) {
    return p.sprint();
  }
};

#endif // TAYLORFLOW_TESTS_MATCHERS_H_
