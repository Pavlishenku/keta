#pragma once
#include <functional>

#include "keta/matlaws.h"

namespace keta {

using ComplianceFn = std::function<double(double, double)>;

ComplianceFn ec2_compliance(const ConcreteTime& c, double E);

ComplianceFn matlaw_compliance(const MatLaw& law);

struct KelvinFitOptions {
  int n_units = 8;
  double tau_min = 1e-2;
  double decades = 1.0;
  double fit_min = 1e-2;
  double fit_max = 1e5;
  int n_samples = 120;
};

struct KelvinChain {
  double t0 = 0;
  double a0 = 0;
  std::vector<double> tau;
  std::vector<double> a;
  double fit_max_rel_error = 0;

  double J(double dt) const;
  double J_delayed(double dt) const;
};

KelvinChain fit_kelvin_chain(const ComplianceFn& J, double t0, const KelvinFitOptions& o = {});

struct KelvinState {
  std::vector<double> gamma;
  double sigma = 0;
  double t = 0;
};
KelvinState kelvin_state(const KelvinChain& c, double t_start = 0);

struct KelvinStep {
  double d_eps_total = 0;
  double d_eps_delayed = 0;
  double e_algorithmic = 0;
};

KelvinStep kelvin_step(KelvinState& st, const KelvinChain& c, double t_end, double sigma_end);

double kelvin_creep(KelvinState& st, const KelvinChain& c, double t_end);

std::vector<double> log_time_grid(double t0, double dt_min, double dt_max, int n);

std::vector<double> volterra_strain(const ComplianceFn& J, const std::vector<double>& t,
                                    const std::vector<double>& sigma);

std::vector<double> volterra_stress(const ComplianceFn& J, const std::vector<double>& t,
                                    const std::vector<double>& eps);

std::vector<double> relaxation_function(const ComplianceFn& J, double t0,
                                        const std::vector<double>& t);

VecX nnls(const MatX& A, const VecX& b, int max_iter = 0);

}
