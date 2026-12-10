#include <taylorflow/Lazy.hpp>

#include <algorithm>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <vector>
using namespace std;

namespace taylorflow {

void LazyNode::attach(const vector<shared_ptr<LazyNode>> &dependencies) {
  for (const auto &dependency : dependencies) {
    if (find(m_dependencies.begin(), m_dependencies.end(), dependency) != m_dependencies.end()) {
      continue;
    }
    m_dependencies.push_back(dependency);
    dependency->m_dependents.push_back(weak_from_this());
  }
}

void LazyNode::invalidate_dependents() {
  erase_if(m_dependents, [](const weak_ptr<LazyNode> &node) { return node.expired(); });
  for (const auto &weak : m_dependents) {
    auto dependent = weak.lock();
    if (dependent && dependent->cached()) {
      dependent->reset();
      dependent->invalidate_dependents();
    }
  }
}

vector<const LazyNode *> LazyNode::reachable() const {
  vector<const LazyNode *> order;
  set<const LazyNode *> seen;
  vector<const LazyNode *> stack{this};
  while (!stack.empty()) {
    const LazyNode *node = stack.back();
    stack.pop_back();
    if (!seen.insert(node).second) {
      continue;
    }
    order.push_back(node);
    for (const auto &dependency : node->m_dependencies) {
      stack.push_back(dependency.get());
    }
  }
  return order;
}

size_t LazyNode::total_evaluations() const {
  size_t total = 0;
  for (const LazyNode *node : reachable()) {
    total += node->m_evaluations;
  }
  return total;
}

string LazyNode::mermaid() const {
  vector<const LazyNode *> nodes = reachable();
  map<const LazyNode *, size_t> ids;
  for (const LazyNode *node : nodes) {
    ids.emplace(node, ids.size());
  }
  ostringstream out;
  out << "graph TD;\n";
  for (const LazyNode *node : nodes) {
    out << "  n" << ids[node] << "[\"" << node->m_label << "\"];\n";
  }
  for (const LazyNode *node : nodes) {
    for (const auto &dependency : node->m_dependencies) {
      out << "  n" << ids[dependency.get()] << " --> n" << ids[node] << ";\n";
    }
  }
  return out.str();
}

} // namespace taylorflow
