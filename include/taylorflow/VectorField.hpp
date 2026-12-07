#ifndef TAYLORFLOW_VECTORFIELD_H_
#define TAYLORFLOW_VECTORFIELD_H_

#include "TaylorModel.hpp"
#include <concepts>
#include <type_traits>
#include <vector>

namespace taylorflow {

template <typename F, typename T = Model>
concept VectorField =
    std::invocable<const F &, const std::vector<T> &> &&
    std::convertible_to<std::invoke_result_t<const F &, const std::vector<T> &>,
                        std::vector<T>>;

} // namespace taylorflow

#endif // TAYLORFLOW_VECTORFIELD_H_
