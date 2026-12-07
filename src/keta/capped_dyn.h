#pragma once
#include "keta/dynamics.h"
#include "keta/statics.h"

namespace keta {

struct CappedBar {
  Id bar = 0;
  std::array<double, 6> cap{};
};

struct CappedHistoryOptions {
  double tol = 1e-10;
  int max_iterations = 500;
};

struct CappedHistory {
  TimeHistoryResults th;
  std::vector<std::vector<Vec6>> plastic;
  std::vector<std::vector<Vec12>> f0;
  std::vector<int> bar_index;
  int max_iterations_used = 0;
  bool converged = true;
  double worst_residual = 0;
};

Eigen::Matrix<double, 6, 12> natural_map(double L);
Mat6 natural_stiffness(const Mat12& k_local, double L);
void clamp_natural(const Mat6& kn, const Vec6& e, const Vec6& ep_old, const Vec6& cap_n, Vec6& q,
                   Vec6& ep_new);

CappedHistory time_integrate_capped(const Model& model, const std::vector<CappedBar>& bars, int n_steps,
                                    double dt, const std::function<VecX(int)>& force,
                                    const DampingSpec& damping = {}, const IntegrationScheme& scheme = {},
                                    bool lumped_mass = false, const CappedHistoryOptions& opt = {});

CaseLoads capped_state_loads(const Model& model, const Assembled& asm_, const CaseLoads& base,
                             const CappedHistory& h, std::size_t state);

}
