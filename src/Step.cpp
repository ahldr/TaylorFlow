#include <algorithm>
#include <taylorflow/Step.hpp>
using namespace std;

namespace taylorflow {

vector<Model> with_remainders(const vector<Model> &models,
                              const vector<Interval> &remainders) {
  vector<Model> result;
  result.reserve(models.size());
  for (size_t i = 0; i < models.size(); i++)
    result.emplace_back(models[i].polynomial(), remainders[i],
                        models[i].domain(), models[i].order());
  return result;
}

vector<Interval> excess(const vector<Model> &next,
                        const vector<Model> &current) {
  vector<Interval> result;
  result.reserve(current.size());
  for (size_t i = 0; i < current.size(); i++)
    result.push_back((next[i].polynomial() - current[i].polynomial())
                         .evaluate(current[i].domain()) +
                     next[i].remainder());
  return result;
}

vector<Interval> inflate(const vector<Interval> &remainders) {
  vector<Interval> result;
  result.reserve(remainders.size());
  for (const Interval &r : remainders)
    result.push_back(r * 2.0 + Interval(-1e-12, 1e-12));
  return result;
}

bool contains(const vector<Interval> &outer, const vector<Interval> &inner) {
  for (size_t i = 0; i < outer.size(); i++)
    if (!outer[i].contains(inner[i]))
      return false;
  return true;
}

vector<Interval> intersect(const vector<Interval> &lhs,
                           const vector<Interval> &rhs) {
  vector<Interval> result;
  result.reserve(lhs.size());
  for (size_t i = 0; i < lhs.size(); i++)
    result.push_back(Interval(max(lhs[i].lower(), rhs[i].lower()),
                              min(lhs[i].upper(), rhs[i].upper())));
  return result;
}

} // namespace taylorflow
