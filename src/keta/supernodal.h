#pragma once
#include <vector>

#include "keta/core.h"

namespace keta {

constexpr int kSupernodalMin = 10000;

void set_solver_threads(int n);
int solver_threads();

class SupernodalLDLT {
 public:
  void analyze(const SpMat& A);
  bool factorize(const SpMat& A);
  VecX solve(const VecX& b) const;
  MatX solve(const MatX& B) const;
  const VecX& vectorD() const { return Dp_; }
  const Eigen::VectorXi& permutation() const { return perm_; }
  Eigen::Index rows() const { return n_; }

 private:
  Eigen::Index n_ = 0;
  Eigen::VectorXi perm_, iperm_;
  std::vector<int> sn_start_;
  std::vector<std::vector<int>> rows_;
  std::vector<int> sn_parent_;
  std::vector<MatX> L_;
  VecX Dp_;
  std::vector<std::vector<std::pair<int, int>>> colmap_;
  std::vector<std::pair<int, int>> origpos_;
};

}
