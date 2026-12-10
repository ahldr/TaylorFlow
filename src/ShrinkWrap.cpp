#include <taylorflow/ShrinkWrap.hpp>

#include <algorithm>
#include <cmath>
#include <optional>
#include <utility>
using namespace std;

namespace taylorflow {

namespace {

using Matrix = vector<vector<double>>;

double magnitude(const Interval &i) { return max(abs(i.lower()), abs(i.upper())); }

optional<Matrix> inverse(Matrix a) {
  size_t n = a.size();
  Matrix inv(n, vector<double>(n, 0.0));
  for (size_t i = 0; i < n; i++) {
    inv[i][i] = 1.0;
  }
  for (size_t col = 0; col < n; col++) {
    size_t pivot = col;
    for (size_t row = col + 1; row < n; row++) {
      if (abs(a[row][col]) > abs(a[pivot][col])) {
        pivot = row;
      }
    }
    if (a[pivot][col] == 0.0) {
      return nullopt;
    }
    swap(a[col], a[pivot]);
    swap(inv[col], inv[pivot]);
    double scale = a[col][col];
    for (size_t j = 0; j < n; j++) {
      a[col][j] /= scale;
      inv[col][j] /= scale;
    }
    for (size_t row = 0; row < n; row++) {
      if (row == col || a[row][col] == 0.0) {
        continue;
      }
      double factor = a[row][col];
      for (size_t j = 0; j < n; j++) {
        a[row][j] -= factor * a[col][j];
        inv[row][j] -= factor * inv[col][j];
      }
    }
  }
  return inv;
}

double nonlinear_sensitivity(const vector<Model> &models, const Matrix &inv, double rho) {
  size_t n = models.size();
  double extent = (Interval(1.0) + Interval(rho)).upper();
  Interval range(-extent, extent);
  vector<vector<Interval>> jacobian(n, vector<Interval>(n, Interval(0.0)));
  for (size_t i = 0; i < n; i++) {
    for (const auto &[m, c] : models[i].polynomial()) {
      if (total_degree(m) < 2) {
        continue;
      }
      for (size_t j = 0; j < n; j++) {
        if (m[j] == 0) {
          continue;
        }
        Interval term = c * Interval(static_cast<double>(m[j]));
        for (size_t k = 0; k < n; k++) {
          term *= Interval::pow(range, m[k] - (k == j ? 1 : 0));
        }
        jacobian[i][j] += term;
      }
    }
  }

  double norm = 0.0;
  for (size_t i = 0; i < n; i++) {
    Interval row(0.0);
    for (size_t j = 0; j < n; j++) {
      Interval entry(0.0);
      for (size_t k = 0; k < n; k++) {
        entry += Interval(abs(inv[i][k])) * Interval(magnitude(jacobian[k][j]));
      }
      row += entry;
    }
    norm = max(norm, row.upper());
  }
  return norm;
}

bool unit_box(const vector<Interval> &domain) {
  for (const Interval &d : domain) {
    if (d != Interval(-1.0, 1.0)) {
      return false;
    }
  }
  return true;
}

} // namespace

vector<Model> shrink_wrap(const vector<Model> &models) {
  size_t n = models.size();
  if (n == 0 || models[0].domain().size() != n || !unit_box(models[0].domain())) {
    return models;
  }
  for (const Model &m : models) {
    if (m.domain() != models[0].domain()) {
      return models;
    }
  }

  vector<vector<Interval>> linear(n, vector<Interval>(n, Interval(0.0)));
  Matrix center(n, vector<double>(n, 0.0));
  for (size_t i = 0; i < n; i++) {
    for (size_t j = 0; j < n; j++) {
      Monomial e(n, 0);
      e[j] = 1;
      linear[i][j] = models[i].polynomial().coef(e);
      center[i][j] = (linear[i][j].lower() + linear[i][j].upper()) / 2.0;
    }
  }

  optional<Matrix> approximate = inverse(center);
  if (!approximate) {
    return models;
  }
  const Matrix &inv = *approximate;

  Interval defect(0.0);
  for (size_t i = 0; i < n; i++) {
    Interval row(0.0);
    for (size_t j = 0; j < n; j++) {
      Interval product(i == j ? 1.0 : 0.0);
      for (size_t k = 0; k < n; k++) {
        product -= Interval(inv[i][k]) * linear[k][j];
      }
      row += Interval(magnitude(product));
    }
    defect = Interval(max(defect.upper(), row.upper()));
  }
  Interval contraction = Interval(1.0) - defect;
  if (!(contraction.lower() > 0.5)) {
    return models;
  }

  vector<double> mid(n);
  vector<Interval> radius(n);
  for (size_t i = 0; i < n; i++) {
    const Interval &r = models[i].remainder();
    mid[i] = (r.lower() + r.upper()) / 2.0;
    radius[i] = Interval(magnitude(r - Interval(mid[i])));
  }

  double spread = 0.0;
  for (size_t i = 0; i < n; i++) {
    Interval row(0.0);
    for (size_t j = 0; j < n; j++) {
      row += Interval(abs(inv[i][j])) * radius[j];
    }
    spread = max(spread, row.upper());
  }
  double epsilon = (Interval(spread) / contraction.lower()).upper();

  double rho = epsilon;
  bool contained = false;
  for (int attempt = 0; attempt < 10 && !contained; attempt++) {
    double kappa =
        (Interval(nonlinear_sensitivity(models, inv, rho)) / contraction.lower()).upper();
    if (!(kappa < 1.0)) {
      return models;
    }
    double needed = (Interval(epsilon) / (Interval(1.0) - Interval(kappa)).lower()).upper();
    if (needed <= rho) {
      contained = true;
    } else {
      rho = needed * 1.1;
    }
  }
  if (!contained) {
    return models;
  }
  Interval scale((Interval(1.0) + Interval(rho)).upper());

  vector<Model> result;
  result.reserve(n);
  for (size_t i = 0; i < n; i++) {
    vector<pair<Monomial, Interval>> terms;
    for (const auto &[m, c] : models[i].polynomial()) {
      terms.emplace_back(m, c * Interval::pow(scale, total_degree(m)));
    }
    Multivariate p = Multivariate(n, terms) + Multivariate::constant(n, Interval(mid[i]));
    result.emplace_back(p, Interval(0.0), models[i].domain(), models[i].order());
  }
  return result;
}

} // namespace taylorflow
