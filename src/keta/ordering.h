#pragma once
#include <Eigen/OrderingMethods>

#include "keta/core.h"

namespace keta {

constexpr int kNestedDissectionMin = 10000;

Eigen::VectorXi nested_dissection_order(const SpMat& full_pattern);
struct SymbolicFill {
  double nnz = 0, work = 0;
};
SymbolicFill symbolic_fill(const SpMat& full_pattern, const Eigen::VectorXi& order);

struct KetaOrdering {
  using PermutationType = Eigen::PermutationMatrix<Eigen::Dynamic, Eigen::Dynamic, int>;
  template <typename MatrixType>
  void operator()(const MatrixType& mat, PermutationType& perm) {
    Eigen::AMDOrdering<int>()(mat, perm);
    if (mat.rows() < kNestedDissectionMin) return;
    const SpMat A = mat;
    const Eigen::VectorXi nd = nested_dissection_order(A);
    const Eigen::VectorXi amd = perm.indices();
    if (symbolic_fill(A, nd).work < 0.9 * symbolic_fill(A, amd).work) perm.indices() = nd;
  }
};

}
