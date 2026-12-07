#pragma once
#include <map>
#include <set>

#include "keta/statics.h"

namespace keta {

struct WarpingSpec {
  std::map<Id, double> Iw;
  std::set<Id> warping_fixed;
  std::map<Id, Eigen::Vector2d> load_offset;
};

enum class WarpingTheory { First, Second };

struct WarpingOptions {
  WarpingTheory theory = WarpingTheory::First;
  int max_iterations = 50;
  double tol_rel = 1e-10;
};

struct WarpingBarResult {
  Id bar = 0;
  Eigen::Matrix<double, 14, 1> end_forces = Eigen::Matrix<double, 14, 1>::Zero();
  double N = 0;
  std::array<double, 2> MT{}, MT1{}, MT2{}, MT3{}, Mw{};
};

struct WarpingResults {
  std::vector<Eigen::Matrix<double, 7, 1>> node_disp;
  std::vector<WarpingBarResult> bars;
  std::vector<std::pair<Id, Eigen::Matrix<double, 7, 1>>> reactions;
  int iterations = 0;
};

WarpingResults solve_warping(const Model& model, Id case_id, const WarpingSpec& spec,
                             const WarpingOptions& opt = {});

struct WarpingBucklingResults {
  std::vector<double> load_factors;
  std::vector<std::vector<Eigen::Matrix<double, 7, 1>>> modes;
};
WarpingBucklingResults warping_buckling(const Model& model, Id case_id, const WarpingSpec& spec,
                                        int n_modes = 3);

}
