#ifndef TAYLORFLOW_SHRINKWRAP_H_
#define TAYLORFLOW_SHRINKWRAP_H_

#include <taylorflow/TaylorModel.hpp>

#include <vector>

namespace taylorflow {

std::vector<Model> shrink_wrap(const std::vector<Model> &models);

} // namespace taylorflow

#endif // TAYLORFLOW_SHRINKWRAP_H_
