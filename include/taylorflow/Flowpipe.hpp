#ifndef TAYLORFLOW_FLOWPIPE_H_
#define TAYLORFLOW_FLOWPIPE_H_

#include <taylorflow/Interval.hpp>
#include <taylorflow/TaylorModel.hpp>

#include <cstddef>
#include <vector>

namespace taylorflow {

struct ReachSet {
  std::vector<Model> models;
  Interval time;
};

class Flowpipe {
public:
  void push_back(ReachSet set);

  size_t size() const { return m_sets.size(); }
  bool empty() const { return m_sets.empty(); }
  const ReachSet &operator[](size_t index) const { return m_sets[index]; }
  const ReachSet &back() const { return m_sets.back(); }
  std::vector<ReachSet>::const_iterator begin() const { return m_sets.begin(); }
  std::vector<ReachSet>::const_iterator end() const { return m_sets.end(); }

  Interval time_span() const;

private:
  std::vector<ReachSet> m_sets;
};

} // namespace taylorflow

#endif // TAYLORFLOW_FLOWPIPE_H_
