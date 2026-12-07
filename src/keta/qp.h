#pragma once
#include <vector>

#include "keta/core.h"

namespace keta {

struct QpResult {
  VecX x;
  VecX mult_eq;
  VecX mult_in;
  std::vector<int> active;
  double objective = 0;
  int iterations = 0;
};

QpResult solve_qp(const MatX& G, const VecX& a, const MatX& E, const VecX& e, const MatX& I, const VecX& d);

}
