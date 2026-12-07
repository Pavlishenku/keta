#pragma once
#include <functional>
#include <vector>

#include "keta/eigsolve.h"
#include "keta/wind_turbulence.h"

namespace keta {

struct AeroTable {
  std::vector<double> alpha, cd, cl, cm;
  static AeroTable from_section(const AeroSection& s);
  struct Value {
    double cd = 0, cl = 0, cm = 0, dcd = 0, dcl = 0, dcm = 0;
  };
  Value at(double a) const;
};

struct ModalSystem {
  std::vector<double> omega, zeta;
  Eigen::MatrixXd C_ae, K_ae;
};
struct ResponseStats {
  double sigma = 0, sigma_b = 0, sigma_r = 0, nu = 0, peak_factor = 0;
};
std::vector<double> buffeting_grid(const ModalSystem& sys, double n_min, double n_max, int n_log, int per_mode);
std::vector<ResponseStats> modal_response(const ModalSystem& sys, const std::vector<double>& grid,
                                          const std::function<Eigen::MatrixXd(double)>& S_Q,
                                          const std::vector<Eigen::VectorXd>& psi, double duration = 600);
Eigen::MatrixXd modal_covariance(const ModalSystem& sys, const std::vector<double>& grid,
                                 const std::function<Eigen::MatrixXd(double)>& S_Q);

struct BuffetingSpec {
  TurbulenceModel turb;
  Vec3 wind_dir = Vec3(1, 0, 0);
  double B = 1;
  AeroTable aero;
  double alpha0 = 0;
  std::array<Admittance, 3> chi;
  bool aeroelastic = false;
  DampingSpec damping;
  int n_log = 300, per_mode = 120;
  double duration = 600;
  int threads = 0;
};
struct Strip {
  WindPoint wp;
  double L = 0;
  std::vector<Vec3> phi;
};
std::vector<Strip> buffeting_strips(const Model& model, const ModalResults& modal, const BuffetingSpec& spec);
ModalSystem buffeting_system(const ModalResults& modal, const std::vector<Strip>& strips, const BuffetingSpec& spec);
Eigen::MatrixXd modal_force_psd(const std::vector<Strip>& strips, const BuffetingSpec& spec, double n);

struct BuffetingRequest {
  Id node = 0;
  int comp = 0;
};
struct MultiBuffetingResults {
  std::vector<ResponseStats> stats;
  Eigen::MatrixXd modal_cov;
  ModalSystem system;
};
MultiBuffetingResults spectral_buffeting_multi(const Model& model, const ModalResults& modal, const BuffetingSpec& spec,
                                               const std::vector<BuffetingRequest>& requests,
                                               const SolveHooks* hooks = nullptr);

LoadCase mean_buffeting_case(const Model& model, const BuffetingSpec& spec, Id case_id, const std::string& name);

}
