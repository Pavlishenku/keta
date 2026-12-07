#pragma once
#include <vector>

#include "keta/wind_buffeting.h"

namespace keta {

Eigen::VectorXd lrc_loads(const Eigen::MatrixXd& C_F, const Eigen::VectorXd& I, double g);
Eigen::VectorXd lrc_modal(const Eigen::MatrixXd& C_q, const Eigen::VectorXd& psi, double g);
LoadCase modal_inertia_case(const Model& model, const ModalResults& modal, const Eigen::VectorXd& q, Id case_id,
                            const std::string& name);

std::vector<Eigen::VectorXd> equiprobable_polyhedron(const Eigen::VectorXd& m, const Eigen::MatrixXd& Sigma, double g);

struct WindLoopResult {
  double sigma = 0, peak_factor = 0;
  double extreme = 0;
  int iterations = 0;
  bool converged = false;
  std::vector<double> axial;
  std::vector<double> frequencies_hz;
};
WindLoopResult wind_nonlinear_loop(const Model& model, Id permanent_case, const BuffetingSpec& spec,
                                   const BuffetingRequest& target, int n_modes = 6, int max_iterations = 20,
                                   double tol = 1e-6);

}
