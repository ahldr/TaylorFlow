#ifndef TAYLORFLOW_LAZY_H_
#define TAYLORFLOW_LAZY_H_

#include <concepts>
#include <cstddef>
#include <functional>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

namespace taylorflow {

class LazyNode : public std::enable_shared_from_this<LazyNode> {
public:
  explicit LazyNode(std::string label) : m_label(std::move(label)) {}
  virtual ~LazyNode() = default;
  LazyNode(const LazyNode &) = delete;
  LazyNode &operator=(const LazyNode &) = delete;

  const std::string &label() const { return m_label; }
  virtual bool cached() const = 0;
  size_t evaluations() const { return m_evaluations; }
  size_t total_evaluations() const;
  std::string mermaid() const;

  void attach(const std::vector<std::shared_ptr<LazyNode>> &dependencies);

protected:
  virtual void reset() = 0;
  void invalidate_dependents();

  size_t m_evaluations = 0;

private:
  std::vector<const LazyNode *> reachable() const;

  std::string m_label;
  std::vector<std::shared_ptr<LazyNode>> m_dependencies;
  std::vector<std::weak_ptr<LazyNode>> m_dependents;
};

template <typename T> class LazyValue final : public LazyNode {
public:
  explicit LazyValue(T value)
      : LazyNode("input"), m_value(std::move(value)) {}
  explicit LazyValue(std::string label, std::function<T()> compute)
      : LazyNode(std::move(label)), m_compute(std::move(compute)) {}

  bool cached() const override { return m_value.has_value(); }
  bool is_input() const { return !m_compute; }

  const T &get() {
    if (!m_value) {
      m_value = m_compute();
      m_evaluations++;
    }
    return *m_value;
  }

  void set(T value) {
    if (!is_input())
      throw std::logic_error("only input nodes can be set");
    if constexpr (std::equality_comparable<T>) {
      if (*m_value == value)
        return;
    }
    m_value = std::move(value);
    invalidate_dependents();
  }

protected:
  void reset() override { m_value.reset(); }

private:
  std::optional<T> m_value;
  std::function<T()> m_compute;
};

template <typename T> class Lazy {
public:
  explicit Lazy(T value)
      : m_node(std::make_shared<LazyValue<T>>(std::move(value))) {}
  explicit Lazy(std::shared_ptr<LazyValue<T>> node) : m_node(std::move(node)) {}

  const T &get() const { return m_node->get(); }
  void set(T value) const { m_node->set(std::move(value)); }

  const std::shared_ptr<LazyValue<T>> &node() const { return m_node; }
  size_t evaluations() const { return m_node->total_evaluations(); }
  std::string mermaid() const { return m_node->mermaid(); }

private:
  std::shared_ptr<LazyValue<T>> m_node;
};

template <typename T> struct is_lazy : std::false_type {};
template <typename T> struct is_lazy<Lazy<T>> : std::true_type {};
template <typename T>
concept NotLazy = !is_lazy<std::remove_cvref_t<T>>::value;

template <typename F, typename... Args>
auto defer(std::string label, F compute, const Lazy<Args> &...args) {
  using T = std::remove_cvref_t<std::invoke_result_t<F &, const Args &...>>;
  auto node = std::make_shared<LazyValue<T>>(
      std::move(label),
      std::function<T()>(
          [compute = std::move(compute), ... nodes = args.node()]() mutable {
            return compute(nodes->get()...);
          }));
  node->attach({args.node()...});
  return Lazy<T>(std::move(node));
}

template <typename A, typename B>
  requires requires(const A &a, const B &b) { a + b; }
auto operator+(const Lazy<A> &a, const Lazy<B> &b) {
  return defer("+", [](const A &x, const B &y) { return x + y; }, a, b);
}

template <typename A, typename B>
  requires requires(const A &a, const B &b) { a - b; }
auto operator-(const Lazy<A> &a, const Lazy<B> &b) {
  return defer("-", [](const A &x, const B &y) { return x - y; }, a, b);
}

template <typename A, typename B>
  requires requires(const A &a, const B &b) { a * b; }
auto operator*(const Lazy<A> &a, const Lazy<B> &b) {
  return defer("*", [](const A &x, const B &y) { return x * y; }, a, b);
}

template <typename A>
  requires requires(const A &a) { -a; }
auto operator-(const Lazy<A> &a) {
  return defer("neg", [](const A &x) { return -x; }, a);
}

template <typename A, NotLazy B>
  requires requires(const A &a, const B &b) { a + b; }
auto operator+(const Lazy<A> &a, B b) {
  return defer("+", [b = std::move(b)](const A &x) { return x + b; }, a);
}

template <typename A, NotLazy B>
  requires requires(const A &a, const B &b) { a - b; }
auto operator-(const Lazy<A> &a, B b) {
  return defer("-", [b = std::move(b)](const A &x) { return x - b; }, a);
}

template <typename A, NotLazy B>
  requires requires(const A &a, const B &b) { a * b; }
auto operator*(const Lazy<A> &a, B b) {
  return defer("*", [b = std::move(b)](const A &x) { return x * b; }, a);
}

template <NotLazy A, typename B>
  requires requires(const A &a, const B &b) { a + b; }
auto operator+(A a, const Lazy<B> &b) {
  return defer("+", [a = std::move(a)](const B &y) { return a + y; }, b);
}

template <NotLazy A, typename B>
  requires requires(const A &a, const B &b) { a - b; }
auto operator-(A a, const Lazy<B> &b) {
  return defer("-", [a = std::move(a)](const B &y) { return a - y; }, b);
}

template <NotLazy A, typename B>
  requires requires(const A &a, const B &b) { a * b; }
auto operator*(A a, const Lazy<B> &b) {
  return defer("*", [a = std::move(a)](const B &y) { return a * y; }, b);
}

} // namespace taylorflow

#endif // TAYLORFLOW_LAZY_H_
