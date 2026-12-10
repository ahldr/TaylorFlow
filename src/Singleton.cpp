#include <taylorflow/Singleton.hpp>

#include <vector>
using namespace std;

namespace taylorflow {

Hyperrectangle Singleton::to_hyperrectangle() const {
  return Hyperrectangle::from_bounds(m_point, m_point);
}

vector<Model> Singleton::to_models(unsigned int order) const {
  return to_hyperrectangle().to_models(order);
}

} // namespace taylorflow
