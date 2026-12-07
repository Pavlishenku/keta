#pragma once
#include "keta/section_service.h"

namespace keta::ec2 {

struct StressLimitFactors {
  double k1 = 0.6, k2 = 0.45, k3 = 0.8, k4 = 1.0, k5 = 0.75;
};
struct StressLimits {
  double concrete_characteristic = 0;
  double concrete_quasi_permanent = 0;
  double bar = 0;
  double bar_imposed = 0;
  double tendon = 0;
};
StressLimits stress_limits(double fck, double fyk, double fpk, const StressLimitFactors& k = {});

struct StressRatios {
  double concrete_compression = 0, bar_tension = 0, tendon_tension = 0;
  double concrete_characteristic = 0;
  double concrete_quasi_permanent = 0;
  double bar = 0;
  double bar_imposed = 0;
  double tendon = 0;
};
StressRatios stress_ratios(const PrestressServiceState& state, const StressLimits& limits);

struct ServiceState {
  PrestressServiceState state;
  bool cracked = false;
  double flexural_tension = 0;
};
ServiceState service_state(const RcPolySection& s, double Ecm, double fct_eff,
                           const Vec3& sustained = Vec3::Zero(), const std::vector<Vec2>& points = {},
                           const PassiveSteel& bars = {});

struct CrackingMoment {
  double moment = 0;
  FibreStress fibre;
  double modulus = 0;
};
CrackingMoment cracking_moment(const RcPolySection& s, double Ecm, double fct, double theta,
                               const Vec3& sustained = Vec3::Zero(), const PassiveSteel& bars = {});
RcPolySection without_prestress(const RcPolySection& s);

double brittle_failure_steel(double M_rep, double z, double fyk, double Ap = 0.0, double fptk = 0.0);
double ultimate_lever_arm(const RcPolySection& s, double omega, double NEd, double theta);

struct CrackWidthParams {
  double fct_eff = 0;
  double cover = 0.030;
  double bar_dia = 0.016;
  double spacing = 0;
  double k1 = 0.8;
  double k2 = 0.5;
  double k3 = 3.4, k4 = 0.425;
  double kt = 0.6;
  double alpha_e = 0;
  double xi = 0, tendon_dia = 0;
  bool xi1_squared = false;
};
struct CrackWidth {
  double h = 0, d = 0, x = 0;
  double hc_ef = 0, Ac_eff = 0;
  double As = 0, Ap = 0;
  double xi1 = 0, rho_p_eff = 0;
  double sigma_s = 0;
  double d_eps = 0;
  double s_r_max = 0;
  bool wide_spacing = false;
  double wk = 0;
};
CrackWidth crack_width_of(double sigma_s, double As, double Ap, double Ac_eff, double h_minus_x, double Es,
                          const CrackWidthParams& p);
CrackWidth crack_width(const RcPolySection& s, double Ecm, const Vec3& action, const PassiveSteel& bars,
                       const CrackWidthParams& p);

}
