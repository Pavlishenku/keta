#pragma once
#include "keta/nonlinear.h"
#include "keta/warping.h"

namespace keta {

struct CorotWarpingResults {
  std::vector<Eigen::Matrix<double, 7, 1>> node_disp;
  std::vector<Vec12> bar_forces;
  std::vector<Eigen::Vector2d> bimoments;
  int iterations = 0;
};
CorotWarpingResults solve_corotational_warping(const Model& model, Id case_id, const WarpingSpec& spec,
                                               const CorotOptions& opt = {});

}
