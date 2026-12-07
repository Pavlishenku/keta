#include "keta/matlaws.h"
#include "keta/model.h"

#include <algorithm>
#include <cmath>

namespace keta {
namespace {

constexpr double kPaPerTm2 = kGravity * 1000.0;
constexpr double kPaPerKnm2 = 1000.0;

using Code = MatLaw::Code;

bool bpel_family(Code c) {
  return c == Code::BPEL || c == Code::BHP1 || c == Code::BHP2 || c == Code::BPEL_BL;
}
bool pcp_legacy(Code c) { return c == Code::IP2 || c == Code::MC78 || c == Code::COURBON; }
bool reads_rm(Code c) { return bpel_family(c) || c == Code::IP2 || c == Code::MC78; }
bool bhp99(Code c) { return c == Code::BHP1 || c == Code::BHP2; }
bool ec2_bhp(Code c) { return c == Code::EC2_BHP1 || c == Code::EC2_BHP2; }
bool silica_fume(Code c) { return c == Code::BHP2 || c == Code::EC2_BHP2; }
bool lightweight(Code c) { return c == Code::BPEL_BL; }
bool in_range(double v, double lo, double hi) { return v >= lo && v <= hi; }

double class_s(Code code, CementClass c) {
  if (code == Code::CEB) {
    switch (c) {
      case CementClass::S: return 0.38;
      case CementClass::N: return 0.25;
      case CementClass::R: return 0.25;
      case CementClass::RS: return 0.20;
    }
  }
  switch (c) {
    case CementClass::S: return 0.38;
    case CementClass::N: return 0.25;
    case CementClass::R: return 0.20;
    case CementClass::RS: return 0.20;
  }
  return 0.25;
}

double fcm_mpa(const MatLaw& m) {
  double fck = m.fc / 1e6;
  return fck + (m.code == Code::ACI_B3 ? 8.3 : 8.0);
}

double pcp_hm(const MatLaw& m) { return m.rm_cm / 100.0; }
double ip2_r(double x) {
  x = std::max(x, 0.0);
  return std::max(0.0, 1.0 - 0.195 * std::exp(-0.127 * x) - 0.51 * std::exp(-0.0144 * x) -
                           0.295 * std::exp(-0.00178 * x));
}
double ip2_e28(const MatLaw& m) {
  return 76650.0 * std::sqrt(m.fc / kPaPerTm2) * kPaPerTm2;
}
double ip2_ei(const MatLaw& m, double t) {
  if (t >= 28.0) return ip2_e28(m);
  return ip2_e28(m) * std::sqrt(std::max(0.0, 0.685 * std::log10(t + 1.0)));
}
double mc78_e28(const MatLaw& m) {
  return 204671.0 * std::cbrt(m.fc / kPaPerTm2 + 800.0) * kPaPerTm2;
}
double mc78_alpha(const MatLaw& m) {
  switch (m.cement) {
    case CementClass::R: return 2.0;
    case CementClass::RS: return 3.0;
    default: return 1.0;
  }
}
double mc78_ratio(double j) {
  j = std::max(j, 0.0);
  return 1.428 * (1.0 - 1.0 / (2.692e-5 * j * j + 0.0756 * j + 1.235));
}
double mc78_fict(const MatLaw& m, double t) { return mc78_alpha(m) * t * (m.theta + 10.0) / 30.0; }
double mc78_h(double H, double v40, double v70, double v90, double v100) {
  const double h[4] = {40, 70, 90, 100}, v[4] = {v40, v70, v90, v100};
  if (H <= h[0]) return v[0];
  if (H >= h[3]) return v[3];
  int i = H <= 70 ? 0 : (H <= 90 ? 1 : 2);
  return v[i] + (v[i + 1] - v[i]) * (H - h[i]) / (h[i + 1] - h[i]);
}
double mc78_h0(const MatLaw& m) { return 2.0 * mc78_h(m.rh, 1.0, 1.5, 5.0, 30.0) * pcp_hm(m); }
double mc78_beta_d(double d) {
  d = std::max(d, 0.0);
  if (d <= 1.0) return 1.0 - std::exp(-0.4415 * d);
  if (d <= 100.0) return 1.0 - std::exp(-0.00769 * d - 0.433);
  return 1.0 - std::exp(-0.00378 * d - 0.825);
}
double mc78_beta_f(double h0, double tf) {
  const double psi = h0 < 0.40 ? 2000.0 * h0 + 200.0 : (h0 < 1.6 ? 1500.0 * h0 + 400.0 : 2800.0);
  tf = std::max(tf, 0.0);
  return std::cbrt(tf / (tf + psi));
}

double s_c_2027(const MatLaw& m) {
  const double fck = m.fc / 1e6;
  const int band = fck < 35.0 ? 0 : (fck <= 60.0 ? 1 : 2);
  static const double tab[3][3] = {{0.6, 0.5, 0.4}, {0.5, 0.4, 0.3}, {0.3, 0.2, 0.1}};
  const int c = m.cement == CementClass::S ? 0 : (m.cement == CementClass::N ? 1 : 2);
  return tab[c][band];
}

double beta_cc(const MatLaw& m, double t) {
  if (m.code == Code::EC2_2027)
    return t < 28.0 ? std::exp(s_c_2027(m) * (1.0 - std::sqrt(28.0 / t))) : 1.0;
  double s = class_s(m.code, m.cement);
  if (m.code == Code::FIB2010 && fcm_mpa(m) > 60.0) s = 0.20;
  return std::exp(s * (1.0 - std::sqrt(28.0 / t)));
}

double bpel_fcj(const MatLaw& m, double j) {
  double fc28 = m.fc / 1e6;
  if (j >= 28.0) return fc28;
  if (lightweight(m.code)) {
    if (j < 7.0) return 0.680 * std::log10(2.0 * j + 1.0) * fc28;
    return (0.519 + 0.332 * std::log10(j)) * fc28;
  }
  if (bhp99(m.code) || fc28 > 40.0) return j / (1.40 + 0.95 * j) * fc28;
  return j / (4.76 + 0.83 * j) * fc28;
}

double bpel_ks(const MatLaw& m) { return 1.0 / (1.0 + 20.0 * m.ros); }

double bpel_eps_r(const MatLaw& m) {
  if (m.er) return m.avance.k_retrait_endogene * *m.er;
  double rm = m.rm_cm;
  double e0 = lightweight(m.code) ? (100.0 - m.rh) * (9.0 + 120.0 / (10.0 + 3.0 * rm)) * 1e-6
                                  : (100.0 - m.rh) * (6.0 + 80.0 / (10.0 + 3.0 * rm)) * 1e-6;
  return m.avance.k_retrait_endogene * bpel_ks(m) * e0;
}

double bpel_r(const MatLaw& m, double t) {
  double rm = m.rm_cm, extra = 0.0;
  if (lightweight(m.code)) {
    double k = rm > 4.0 ? (rm - 4.0) / rm : 0.0;
    extra = m.ea * ((m.rh - 50.0) / 25.0 + k);
  }
  double den = t + 9.0 * rm + extra;
  return den > 0 ? t / den : 0.0;
}

double bhp99_eps_re_final(const MatLaw& m) { return (m.fc / 1e6 - 20.0) * 2.8e-6; }

double bhp99_rd_final(const MatLaw& m) {
  const double k = 1.0 + m.n_equiv() * m.ros;
  if (m.er) return *m.er - m.avance.k_retrait_endogene * bhp99_eps_re_final(m) / k;
  double fc28 = m.fc / 1e6;
  double K = fc28 < 57.0 ? 18.0 : 30.0 - 0.21 * fc28;
  return m.avance.k_retrait_dessication * K * (72.0 * std::exp(-0.046 * fc28) + 75.0 - m.rh) * 1e-6 / k;
}

double bhp99_eps_rd(const MatLaw& m, double t, double ts) {
  if (t <= ts) return 0.0;
  double amp = bhp99_rd_final(m);
  double beta = silica_fume(m.code) ? 2.8 : 8.4;
  double d = t - ts;
  return amp * d / (d + beta * m.rm_cm * m.rm_cm);
}

double bhp99_eps_re(const MatLaw& m, double age) {
  double fc28 = m.fc / 1e6;
  if (age <= 0) return 0.0;
  if (age < 28.0) {
    double ratio = bpel_fcj(m, age) / fc28;
    if (ratio < 0.1) return 0.0;
    return (fc28 - 20.0) * (2.2 * ratio - 0.2) * 1e-6;
  }
  return (fc28 - 20.0) * (2.8 - 1.1 * std::exp(-age / 96.0)) * 1e-6;
}

double ec2bhp_eps_cd(const MatLaw& m, double t, double ts) {
  if (t <= ts) return 0.0;
  double fck = m.fc / 1e6;
  double K = fck < 55.0 ? 18.0 : 30.0 - 0.21 * fck;
  double amp = m.er ? *m.er : K * (72.0 * std::exp(-0.046 * fck) + 75.0 - m.rh) * 1e-6;
  double beta_cd = silica_fume(m.code) ? 0.007 : 0.021;
  double d = t - ts;
  return amp * d / (d + beta_cd * m.h_mm * m.h_mm);
}

double ec2bhp_eps_ca(const MatLaw& m, double age) {
  double fck = m.fc / 1e6;
  if (age <= 0) return 0.0;
  if (age < 28.0) {
    double ratio = fcm_mpa(m) * beta_cc(m, age) / fck;
    if (ratio < 0.1) return 0.0;
    return (fck - 20.0) * (2.2 * ratio - 0.2) * 1e-6;
  }
  return (fck - 20.0) * (2.8 - 1.1 * std::exp(-age / 96.0)) * 1e-6;
}

ConcreteTime ec2_concrete(const MatLaw& m, double ts) {
  ConcreteTime c;
  c.fck = m.fc;
  c.rh = m.rh;
  c.h0 = m.h_mm / 1000.0;
  c.cement_s = class_s(Code::EC2, m.cement);
  c.t_shrink0 = ts;
  return c;
}

double ec2_eps_ca(const MatLaw& m, double t) {
  double fck = m.fc / 1e6;
  return (1.0 - std::exp(-0.2 * std::sqrt(t))) * 2.5 * std::max(0.0, fck - 10.0) * 1e-6;
}
double ec2_beta_ds(const MatLaw& m, double t, double ts) {
  if (t <= ts) return 0.0;
  double h = m.h_mm;
  return (t - ts) / ((t - ts) + 0.04 * std::sqrt(h * h * h));
}

double fib_alpha_ds1(CementClass c) {
  return c == CementClass::S ? 3.0 : (c == CementClass::N ? 4.0 : 6.0);
}
double fib_alpha_ds2(CementClass c) { return c == CementClass::S ? 0.13 : 0.12; }
double fib_alpha_as(CementClass c) {
  return c == CementClass::S ? 800.0 : (c == CementClass::N ? 700.0 : 600.0);
}

double b3_ecm_mpa(const MatLaw& m) { return 4734.0 * std::sqrt(fcm_mpa(m)); }
double b3_age(double t) { return std::sqrt(t / (4.0 + 0.85 * t)); }

double b3_tau_sh(const MatLaw& m, double jc) {
  double kt = 8.5e-2 * std::pow(std::max(jc, 1.0), -0.08) * std::pow(fcm_mpa(m), -0.25);
  double d = m.k_forme * m.h_mm;
  return kt * d * d;
}
double b3_S(const MatLaw& m, double t, double jc) {
  if (t <= jc) return 0.0;
  return std::tanh(std::sqrt((t - jc) / b3_tau_sh(m, jc)));
}
double b3_eps_s_inf(const MatLaw& m) {
  double a1 = m.b3_cement_type == 2 ? 0.85 : (m.b3_cement_type == 3 ? 1.10 : 1.00);
  return a1 * m.k_cure *
         (1.9e-2 * std::pow(m.water, 2.1) * std::pow(fcm_mpa(m), -0.28) + 270.0) * 1e-6;
}
double b3_eps_sh_inf(const MatLaw& m, double jc) {
  if (m.er) return *m.er;
  double tau = b3_tau_sh(m, jc);
  return b3_eps_s_inf(m) * b3_age(607.0) / b3_age(jc + tau);
}
double b3_kh(const MatLaw& m) {
  double h = m.rh / 100.0;
  if (h <= 0.98) return 1.0 - h * h * h;
  return -12.9404 * h + 12.7404;
}
double b3_q1(const MatLaw& m) { return 0.6 / b3_ecm_mpa(m); }
double b3_q2(const MatLaw& m) {
  return 185.4e-6 * std::sqrt(m.cement_qty) * std::pow(fcm_mpa(m), -0.9);
}
double b3_q3(const MatLaw& m) {
  double wc = m.water / m.cement_qty;
  return 0.29 * wc * wc * wc * wc * b3_q2(m);
}
double b3_q4(const MatLaw& m) { return 20.3e-6 * std::pow(m.aggregate / m.cement_qty, -0.7); }
double b3_q5(const MatLaw& m, double jc) {
  double e = std::fabs(b3_eps_sh_inf(m, jc)) * 1e6;
  return 0.757 / fcm_mpa(m) * std::pow(std::max(e, 1e-9), -0.6);
}
double b3_delta001(const MatLaw& m, double t0) {
  return (b3_q3(m) + b3_q2(m) / std::sqrt(t0)) * std::log1p(std::pow(0.01, 0.1));
}
double b3_C0(const MatLaw& m, double t, double t0) {
  double d = std::max(t - t0, 0.0);
  double lnz = std::log1p(std::pow(d, 0.1));
  double Qf = 1.0 / (0.086 * std::pow(t0, 2.0 / 9.0) + 1.21 * std::pow(t0, 4.0 / 9.0));
  double Z = std::pow(t0, -0.5) * lnz;
  double Q = Z > 0 ? Qf * std::pow(1.0 + std::pow(Qf / Z, 1.7 * std::pow(t0, 0.12) + 8.0),
                                   -1.0 / (1.7 * std::pow(t0, 0.12) + 8.0))
                   : 0.0;
  return b3_q2(m) * Q + b3_q3(m) * lnz + b3_q4(m) * std::log(t / t0) - b3_delta001(m, t0);
}
double b3_Cd(const MatLaw& m, double t, double t0, double jc) {
  double rh = m.rh / 100.0;
  double Ht = 1.0 - b3_S(m, t, jc) * (1.0 - rh);
  double H0 = 1.0 - b3_S(m, t0, jc) * (1.0 - rh);
  double br = std::exp(-8.0 * Ht) - std::exp(-8.0 * H0);
  if (br <= 0) return 0.0;
  return b3_q5(m, jc) * std::sqrt(br);
}

}

double strength_to_pa(double value, StrengthUnit unit) {
  require(finite(value) && value > 0, "strength_to_pa: strength must be finite and positive");
  switch (unit) {
    case StrengthUnit::MPa: return value * 1e6;
    case StrengthUnit::TM2: return value * kPaPerTm2;
    case StrengthUnit::KNM2: return value * kPaPerKnm2;
  }
  fail("strength_to_pa: unknown unit");
}

double strength_to_mpa(double value, StrengthUnit unit) {
  return strength_to_pa(value, unit) / 1e6;
}

void MatLaw::validate() const {
  const AvanceFactors& a = avance;
  require(finite(a.k_module) && finite(a.k_retrait_endogene) && finite(a.k_retrait_dessication) &&
              finite(a.k_fluage_endogene) && finite(a.k_fluage_dessication) &&
              finite(a.k_fluage_cinetique) && finite(a.k_retrait_endogene_cin) &&
              finite(a.k_retrait_dessication_cin) && finite(a.k_fluage_endogene_cin) &&
              finite(a.k_fluage_dessication_cin),
          "MatLaw: AVANCE multipliers must be finite");
  require(a.k_module > 0, "MatLaw: K_MODULE must be > 0");
  if (code == Code::Direct) {
    require(finite(e_direct) && e_direct > 0, "MatLaw(Direct): E must be finite and positive");
    return;
  }
  require(finite(fc) && fc > 0, "MatLaw: fc must be finite and positive");
  require(finite(rh) && rh > 0 && rh <= 100, "MatLaw: RH must lie in (0, 100] %");
  require(finite(ts_dry) && ts_dry >= 0, "MatLaw: drying start age must be finite and >= 0");
  require(finite(ros) && ros >= 0 && ros < 1, "MatLaw: ROS must lie in [0, 1)");
  require(finite(es) && es > 0, "MatLaw: Es must be finite and positive");
  if (er) require(finite(*er) && *er >= 0, "MatLaw: ER must be finite and >= 0");
  if (reads_rm(code))
    require(finite(rm_cm) && rm_cm > 0, "MatLaw: RM (mean radius, cm) must be finite and positive");
  else if (code != Code::COURBON)
    require(finite(h_mm) && h_mm > 0, "MatLaw: H (notional size, mm) must be finite and positive");
  if (pcp_legacy(code)) {
    require(finite(theta) && theta > -10, "MatLaw(IP2/MC78): ambient temperature must be finite and > -10 C");
    require(finite(kb) && kb > 0, "MatLaw(IP2): kb must be finite and positive");
    require(finite(k1_consistency) && k1_consistency > 0, "MatLaw(MC78): k1 must be finite and positive");
    if (code == Code::MC78)
      require(finite(phi_f2) && phi_f2 > 0,
              "MatLaw(MC78): phi_f2 (MC78 fig. e.2, not tabulated by the sources) must be given (> 0)");
    if (code == Code::COURBON)
      require(finite(e_direct) && e_direct > 0, "MatLaw(COURBON): the constant modulus e_direct must be > 0");
  }

  double f = fc / 1e6;
  switch (code) {
    case Code::BPEL:
    case Code::BPEL_BL:
      require(f <= 60.0, "MatLaw(BPEL): fc28 must be <= 60 MPa");
      if (lightweight(code))
        require(finite(robs) && robs > 0 && finite(ea) && ea >= 0,
                "MatLaw(BPEL_BL): ROBS must be positive and EA >= 0");
      break;
    case Code::BHP1:
    case Code::BHP2:
      require(in_range(f, 40.0, 80.0), "MatLaw(BHP): fc28 must lie in [40, 80] MPa");
      break;
    case Code::EC2_BHP1:
    case Code::EC2_BHP2:
      require(in_range(f, 40.0, 90.0), "MatLaw(EC2_BHP): fck must lie in [40, 90] MPa");
      break;
    case Code::ACI_B3: {
      require(finite(water) && finite(cement_qty) && finite(aggregate) && cement_qty > 0,
              "MatLaw(ACI_B3): composition must be finite with c > 0");
      require(in_range(cement_qty, 160.0, 720.0),
              "MatLaw(ACI_B3): cement content must lie in [160, 720] kg/m3");
      require(in_range(water / cement_qty, 0.35, 0.85),
              "MatLaw(ACI_B3): w/c must lie in [0.35, 0.85]");
      require(in_range(aggregate / cement_qty, 2.5, 13.5),
              "MatLaw(ACI_B3): a/c must lie in [2.5, 13.5]");
      require(finite(k_forme) && k_forme > 0 && finite(k_cure) && k_cure > 0,
              "MatLaw(ACI_B3): K_FORME and K_CURE must be finite and positive");
      require(b3_cement_type >= 1 && b3_cement_type <= 3,
              "MatLaw(ACI_B3): CIMENT must be 1, 2 or 3 (type I, II, III)");
      break;
    }
    default: break;
  }
}

double MatLaw::ip2_kb_from_mix(double c, double w) {
  require(c > 0 && w > 0, "MatLaw::ip2_kb_from_mix: cement and water contents > 0");
  return (w / c) * (7.9e-3 * c + 0.766) - (9.4e-4 * c + 0.397);
}

double MatLaw::fc_mean(double t_days) const {
  validate();
  require(t_days > 0, "MatLaw::fc_mean: age must be > 0");
  switch (code) {
    case Code::Direct: return fc;
    case Code::BPEL:
    case Code::BHP1:
    case Code::BHP2:
    case Code::BPEL_BL: return bpel_fcj(*this, t_days) * 1e6;
    case Code::ACI_B3: return fcm_mpa(*this) * t_days / (4.0 + 0.85 * t_days) * 1e6;
    case Code::IP2:
    case Code::COURBON: return fc;
    case Code::MC78: return mc78_ratio(std::min(mc78_fict(*this, t_days), 400.0)) * fcm_mpa(*this) * 1e6;
    default: return fcm_mpa(*this) * beta_cc(*this, t_days) * 1e6;
  }
}

double MatLaw::E(double t_days) const {
  validate();
  require(t_days > 0, "MatLaw::E: age must be > 0");
  double km = avance.k_module;
  switch (code) {
    case Code::Direct: return km * e_direct;
    case Code::BPEL:
    case Code::BHP1:
    case Code::BHP2: return km * 11000.0 * std::cbrt(bpel_fcj(*this, t_days)) * 1e6;
    case Code::BPEL_BL:
      return km * 1650.0 * std::sqrt(bpel_fcj(*this, t_days) * robs * robs * robs) * 1e6;
    case Code::CEB:
      return km * 21500.0 * std::cbrt(fcm_mpa(*this) / 10.0) * std::sqrt(beta_cc(*this, t_days)) *
             1e6;
    case Code::EC2:
    case Code::EC2_BHP1:
    case Code::EC2_BHP2: return km * ec2_ecm(fc) * std::pow(beta_cc(*this, t_days), 0.3);
    case Code::FIB2010: {
      double ai = fib_secant ? std::min(0.8 + 0.2 * fcm_mpa(*this) / 88.0, 1.0) : 1.0;
      return km * 21500.0 * std::cbrt(fcm_mpa(*this) / 10.0) * ai *
             std::sqrt(beta_cc(*this, t_days)) * 1e6;
    }
    case Code::ACI_B3: return km * 1e6 / (b3_q1(*this) + b3_delta001(*this, std::max(t_days, 0.01)));
    case Code::EC2_2027:
      return km * 9800.0 * std::cbrt(fcm_mpa(*this)) * std::cbrt(beta_cc(*this, t_days)) * 1e6;
    case Code::IP2: return km * ip2_ei(*this, t_days);
    case Code::MC78:
      return km * mc78_e28(*this) *
             std::cbrt(std::max(0.0, mc78_ratio(std::min(mc78_fict(*this, t_days), 400.0))));
    case Code::COURBON: return km * e_direct;
  }
  fail("MatLaw::E: unknown law");
}

double MatLaw::Ev(double t_days) const {
  validate();
  require(code == Code::BPEL || code == Code::BHP1 || code == Code::BHP2,
          "MatLaw::Ev: the deferred modulus 3700 fcj^(1/3) is a BPEL/BHP law only");
  require(t_days > 0, "MatLaw::Ev: age must be > 0");
  return avance.k_module * 3700.0 * std::cbrt(bpel_fcj(*this, t_days)) * 1e6;
}

double MatLaw::E_ref(double t0) const {
  validate();
  switch (code) {
    case Code::Direct: return avance.k_module * e_direct;
    case Code::EC2: return 1.05 * avance.k_module * ec2_ecm(fc);
    case Code::EC2_BHP1:
    case Code::EC2_BHP2: return (legacy_rules ? 1.0 : 1.05) * avance.k_module * ec2_ecm(fc);
    case Code::ACI_B3:
      require(t0 > 0, "MatLaw::E_ref: t0 must be > 0");
      return avance.k_module * 1e6 / (b3_q1(*this) + b3_delta001(*this, t0));
    case Code::EC2_2027:
      return legacy_rules ? E(28.0) : E(28.0) / std::min(1.0, 0.8 + 0.2 * fcm_mpa(*this) / 88.0);
    case Code::MC78: return avance.k_module * mc78_e28(*this);
    default: return E(28.0);
  }
}

double MatLaw::n_equiv() const {
  validate();
  if (bhp99(code)) return fc / 1e6 < 60.0 ? 15.0 : 9.0;
  if (code == Code::ACI_B3) return 15.0;
  if (code == Code::EC2_2027) return 1.0;
  if (legacy_rules && ec2_bhp(code)) return fc / 1e6 < 60.0 ? 15.0 : 9.0;
  if (ec2_bhp(code) || code == Code::FIB2010 || code == Code::IP2)
    return es / E(28.0);
  return 0.0;
}

double MatLaw::phi(double t, double t0) const {
  validate();
  if (code == Code::Direct) return 0.0;
  require(t0 > 0 && t >= t0, "MatLaw::phi: need t >= t0 > 0");
  const AvanceFactors& a = avance;
  double d = t - t0;

  switch (code) {
    case Code::BPEL:
    case Code::BPEL_BL: {
      double rm = rm_cm;
      double ke = lightweight(code) ? 0.20 : 0.40;
      double kc = lightweight(code)
                      ? (120.0 - rh) / 50.0 + 0.4 * (100.0 - rh) / (20.0 + rm)
                      : (120.0 - rh) / 30.0 + (2.0 / 3.0) * (100.0 - rh) / (20.0 + rm);
      double kfl = bpel_ks(*this) * (ke + kc * 100.0 / (100.0 + t0));
      const double ak = legacy_rules && lightweight(code)
                            ? 9.0 * std::sqrt(rm) * std::sqrt(t0) / (1.0 + 2.0 * std::sqrt(t0))
                            : 5.0 * std::sqrt(rm);
      double f = std::sqrt(d) / (std::sqrt(d) + ak);
      return a.k_fluage_endogene * kfl * f;
    }

    case Code::BHP1:
    case Code::BHP2: {
      double fc28 = fc / 1e6, fcj0 = bpel_fcj(*this, t0);
      double kfl, beta;
      if (silica_fume(code)) {
        kfl = 3.6 / std::pow(fcj0, 0.37);
        beta = a.k_fluage_cinetique * 0.37 * std::exp(2.8 * fcj0 / fc28);
      } else {
        kfl = 1.4;
        beta = a.k_fluage_cinetique * 0.40 * std::exp(3.1 * fcj0 / fc28);
      }
      double sd = std::sqrt(d);
      double basic = sd + beta > 0 ? kfl * sd / (sd + beta) : 0.0;
      double phid0 = silica_fume(code) ? 1e3 : 3.2e3;
      double drying = phid0 * (bhp99_eps_rd(*this, t, ts_dry) - bhp99_eps_rd(*this, t0, ts_dry));
      return a.k_fluage_endogene * basic / (1.0 + n_equiv() * ros) + a.k_fluage_dessication * drying;
    }

    case Code::CEB: {
      double fcm = fcm_mpa(*this);
      double phi_rh = 1.0 + (1.0 - rh / 100.0) / (0.46 * std::cbrt(h_mm / 100.0));
      double beta_fcm = 5.3 / std::sqrt(fcm / 10.0);
      double t0a = legacy_rules ? t0 : ec2_t0_adjusted(t0, class_s(code, cement));
      double beta_t0 = 1.0 / (0.1 + std::pow(t0a, 0.2));
      double bh = std::min(
          150.0 * (1.0 + std::pow(1.2 * rh / 100.0, 18)) * (h_mm / 100.0) + 250.0, 1500.0);
      double beta_c = std::pow(d / (bh + d), 0.3);
      return a.k_fluage_endogene * phi_rh * beta_fcm * beta_t0 * beta_c;
    }

    case Code::EC2: return a.k_fluage_endogene * ec2_phi(t, t0, ec2_concrete(*this, ts_dry));

    case Code::EC2_BHP1:
    case Code::EC2_BHP2: {
      double fck = fc / 1e6, fcm0 = fcm_mpa(*this) * beta_cc(*this, t0);
      const double ratio = legacy_rules ? std::min(1.0, beta_cc(*this, t0)) : fcm0 / fck;
      const double fcm0a = legacy_rules ? std::min(fcm0, fcm_mpa(*this)) : fcm0;
      double phib0, beta_bc;
      if (silica_fume(code)) {
        phib0 = 3.6 / std::pow(fcm0a, 0.37);
        beta_bc = a.k_fluage_cinetique * 0.37 * std::exp(2.8 * ratio);
      } else {
        phib0 = 1.4;
        beta_bc = a.k_fluage_cinetique * 0.40 * std::exp(3.1 * ratio);
      }
      double sd = std::sqrt(d);
      double basic = sd + beta_bc > 0 ? phib0 * sd / (sd + beta_bc) : 0.0;
      double phid0 = silica_fume(code) ? 1000.0 : 3200.0;
      double drying = phid0 * (ec2bhp_eps_cd(*this, t, ts_dry) - ec2bhp_eps_cd(*this, t0, ts_dry));
      return (a.k_fluage_endogene * basic + a.k_fluage_dessication * drying) /
             (1.0 + n_equiv() * ros);
    }

    case Code::FIB2010: {
      double fcm = fcm_mpa(*this);
      double t0a = ec2_t0_adjusted(t0, class_s(code, cement));
      double phib0 = 1.8 / std::pow(fcm, 0.7);
      double g = 30.0 / t0a + 0.035;
      double basic = phib0 * std::log1p(std::max(a.k_fluage_cinetique, 0.0) * g * g * d);
      double beta_dc_fcm = 412.0 / std::pow(fcm, 1.4);
      double beta_rh = (1.0 - rh / 100.0) / std::cbrt(0.1 * h_mm / 100.0);
      double beta_dc_t0 = 1.0 / (0.1 + std::pow(t0a, 0.2));
      double alpha_fcm = std::sqrt(35.0 / fcm);
      double bh = std::min(1.5 * h_mm + 250.0 * alpha_fcm, 1500.0 * alpha_fcm);
      double gamma = 1.0 / (2.3 + 3.5 / std::sqrt(t0a));
      double drying = beta_dc_fcm * beta_rh * beta_dc_t0 * std::pow(d / (bh + d), gamma);
      return (a.k_fluage_endogene * basic + a.k_fluage_dessication * drying) /
             (1.0 + n_equiv() * ros);
    }

    case Code::EC2_2027: {
      double fcm = fcm_mpa(*this);
      double t0a = ec2_t0_adjusted(t0, class_s(Code::EC2, cement));
      double alpha = silica ? std::min(0.7, 0.7 - 0.11 * (fcm - 30.0) / 90.0) : 0.7;
      double g = 0.035 + 30.0 / t0a;
      double basic = 1.8 / std::pow(fcm, alpha) *
                     std::log1p(g * g * d / std::max(a.k_fluage_endogene_cin, 1e-12));
      double b = silica ? std::min(1.4, 1.4 - 0.25 * (fcm - 30.0) / 90.0) : 1.4;
      double beta_dc_fcm = 412.0 / std::pow(fcm, b);
      double beta_rh = (1.0 - rh / 100.0) / std::cbrt(h_mm / 1000.0);
      double beta_dc_t0 = 1.0 / (0.1 + std::pow(t0a, 0.2));
      double alpha_fcm = std::sqrt(35.0 / fcm);
      double bh = std::min(1.5 * h_mm + 250.0 * alpha_fcm, 1500.0 * alpha_fcm);
      double gamma = 1.0 / (2.3 + 3.5 / std::sqrt(t0a));
      double drying = beta_dc_fcm * beta_rh * beta_dc_t0 *
                      std::pow(d / (bh * a.k_fluage_dessication_cin + d), gamma);
      return (a.k_fluage_endogene * basic + a.k_fluage_dessication * drying) /
             (1.0 + n_equiv() * ros);
    }

    case Code::ACI_B3: {
      double j0 = b3_q1(*this) + b3_delta001(*this, t0);
      double c0 = std::max(b3_C0(*this, t, t0), 0.0);
      double cd = b3_Cd(*this, t, t0, ts_dry);
      return (a.k_fluage_endogene * c0 + a.k_fluage_dessication * cd) / j0 /
             (1.0 + n_equiv() * ros);
    }

    case Code::IP2: {
      const double H = rh, hmean = 2.0 * pcp_hm(*this);
      const double kc = -2.73e-4 * H * H + 3.53e-3 * H + 3.38;
      const double t0f = t0 * (theta + 10.0) / 30.0;
      const double kd = (2.82 * t0f + 173.0) / (5.75 * t0f + 94.3);
      const double ker = (464.0 * hmean + 94.2) / (834.0 * hmean + 54.7);
      return a.k_fluage_endogene * kb * kc * kd * ker * ip2_r(d) * ip2_e28(*this) / ip2_ei(*this, t0);
    }
    case Code::MC78: {
      const double tf = mc78_fict(*this, t), t0f = mc78_fict(*this, t0), h0 = mc78_h0(*this);
      const double phi_f = k1_consistency * mc78_h(rh, 3.0, 2.0, 1.0, 0.8) * phi_f2;
      return a.k_fluage_endogene *
             std::max(0.0, 0.4 * mc78_beta_d(tf - t0f) + phi_f * (mc78_beta_f(h0, tf) - mc78_beta_f(h0, t0f)));
    }
    case Code::COURBON: return a.k_fluage_endogene * 2.0 * (1.0 - std::exp(-0.006 * d));

    default: break;
  }
  fail("MatLaw::phi: unknown law");
}

double MatLaw::eps_sh(double t, double ts) const {
  validate();
  if (code == Code::Direct) return 0.0;
  require(t > 0 && ts >= 0, "MatLaw::eps_sh: need t > 0 and ts >= 0");
  const AvanceFactors& a = avance;

  switch (code) {
    case Code::BPEL:
    case Code::BPEL_BL:
      if (t <= ts) return 0.0;
      return -bpel_eps_r(*this) * (bpel_r(*this, t) - bpel_r(*this, ts));

    case Code::BHP1:
    case Code::BHP2:
      return -(bhp99_eps_rd(*this, t, ts) +
               a.k_retrait_endogene * bhp99_eps_re(*this, t) / (1.0 + n_equiv() * ros));

    case Code::CEB: {
      if (t <= ts) return 0.0;
      double fcm = fcm_mpa(*this);
      double beta_sc = cement == CementClass::S ? 4.0 : (cement == CementClass::RS ? 8.0 : 5.0);
      double beta_rh = rh >= 99.0 ? 0.25 : -1.55 * (1.0 - std::pow(rh / 100.0, 3));
      double eps_cs0 = er ? -*er : (160.0 + 10.0 * beta_sc * (9.0 - fcm / 10.0)) * beta_rh * 1e-6;
      double d = t - ts;
      double beta_s = std::sqrt(d / (350.0 * (h_mm / 100.0) * (h_mm / 100.0) + d));
      return a.k_retrait_endogene * eps_cs0 * beta_s;
    }

    case Code::EC2: {
      double ca = ec2_eps_ca(*this, t);
      if (er) return -(a.k_retrait_dessication * *er * ec2_beta_ds(*this, t, ts) +
                       a.k_retrait_endogene * ca);
      ConcreteTime c = ec2_concrete(*this, ts);
      if (a.k_retrait_dessication == a.k_retrait_endogene)
        return a.k_retrait_endogene * ec2_shrinkage(t, c);
      double total = -ec2_shrinkage(t, c);
      return -(a.k_retrait_dessication * (total - ca) + a.k_retrait_endogene * ca);
    }

    case Code::EC2_BHP1:
    case Code::EC2_BHP2:
      return -(a.k_retrait_dessication * ec2bhp_eps_cd(*this, t, ts) +
               a.k_retrait_endogene * ec2bhp_eps_ca(*this, t)) /
             (1.0 + n_equiv() * ros);

    case Code::FIB2010: {
      double fcm = fcm_mpa(*this);
      double eps_cas0 =
          -fib_alpha_as(cement) * std::pow((fcm / 10.0) / (6.0 + fcm / 10.0), 2.5) * 1e-6;
      double ca = eps_cas0 * (1.0 - std::exp(-0.2 * std::sqrt(t)));
      double beta_s1 = std::min(std::pow(35.0 / fcm, 0.1), 1.0);
      double beta_rh = rh >= 99.0 * beta_s1 ? 0.25 : -1.55 * (1.0 - std::pow(rh / 100.0, 3));
      double eps_cds0 = (220.0 + 110.0 * fib_alpha_ds1(cement)) *
                        std::exp(-fib_alpha_ds2(cement) * fcm / 10.0) * 1e-6;
      double d = std::max(t - ts, 0.0);
      double beta_ds = std::sqrt(d / (d + 0.035 * h_mm * h_mm));
      double cd = er ? -*er * beta_ds : eps_cds0 * beta_ds * beta_rh;
      return (a.k_retrait_dessication * cd + a.k_retrait_endogene * ca) / (1.0 + n_equiv() * ros);
    }

    case Code::EC2_2027: {
      double fcm = fcm_mpa(*this);
      const int c = cement == CementClass::S ? 0 : (cement == CementClass::N ? 1 : 2);
      static const double alpha_bs[3] = {800.0, 700.0, 600.0};
      static const double alpha_ds[3] = {3.0, 4.0, 6.0};
      double ca = -alpha_bs[c] * std::pow(fcm / (60.0 + fcm), 2.5) * 1e-6 *
                  (1.0 - std::exp(-0.2 * a.k_retrait_endogene_cin * std::sqrt(t)));
      double rh_eq = std::min(99.0, 90.0 * std::pow(35.0 / fcm, 0.1));
      double beta_rh = rh <= rh_eq ? 1.55 * (1.0 - std::pow(rh / rh_eq, 3))
                                   : 1.55 * (1.0 - std::pow(rh / rh_eq, 2)) -
                                         (rh >= 100.0 ? 0.25 : 0.0);
      double eps_cds = (220.0 + 110.0 * alpha_ds[c]) * std::exp(-0.012 * fcm) * 1e-6;
      double dd = std::max(t - ts, 0.0);
      double beta_ds = std::sqrt(dd / (dd + 0.035 * a.k_retrait_dessication_cin * h_mm * h_mm));
      double cd = er ? -*er * beta_ds : -eps_cds * beta_rh * beta_ds;
      return (a.k_retrait_dessication * cd + a.k_retrait_endogene * ca) / (1.0 + n_equiv() * ros);
    }

    case Code::ACI_B3: {
      double s = b3_S(*this, t, ts);
      double cd = er ? *er * s : b3_eps_sh_inf(*this, ts) * b3_kh(*this) * s;
      return -a.k_retrait_dessication * cd / (1.0 + n_equiv() * ros);
    }

    case Code::IP2: {
      const double hm = pcp_hm(*this), H = rh;
      const double eps_c = (-8.68e-3 * H * H + 0.545 * H + 32.4) * 1e-5;
      const double kc1 = (47.6 * hm + 155.0) / (525.0 * hm + 101.0);
      const double fin = er ? *er : kb * eps_c * kc1 / (1.0 + n_equiv() * ros);
      return -a.k_retrait_endogene * fin * ip2_r(t * std::sqrt(1.0 / (10.0 * hm)));
    }
    case Code::MC78: {
      const double h0 = mc78_h0(*this), hk = std::clamp(h0, 0.05, 0.99);
      const double eps_s1 = mc78_h(rh, -5.2e-4, -3.2e-4, -1.3e-4, 1.0e-4);
      const double eps_s2 = 0.7166 + 0.0333 / h0;
      const double r1 = (-1.85e-3 * hk + 0.0879) / (258.0 * hk - 3.99);
      const double r2 = (-1.61 * hk + 1.6) / (334.0 * hk - 9.36);
      const double tp = t * (theta + 10.0) / 30.0;
      const double bs = 1.0 - 0.633 * std::exp(-r1 * tp) - 0.367 * std::exp(-r2 * tp);
      const double fin = er ? -*er : k1_consistency * eps_s1 * eps_s2;
      return a.k_retrait_endogene * fin * bs;
    }
    case Code::COURBON: return 0.0;

    default: break;
  }
  fail("MatLaw::eps_sh: unknown law");
}

std::shared_ptr<ConcreteLaw> concrete_law_from(const MatLaw& creep, const MatLaw& shrinkage, double ts,
                                               double stress_scale, bool nonlinear) {
  creep.validate();
  shrinkage.validate();
  require(ts >= 0 && stress_scale > 0, "concrete_law_from: ts >= 0 and a positive stress scale");
  auto cl = std::make_shared<ConcreteLaw>();
  cl->phi = [creep](double t, double t0) { return creep.phi(t, t0); };
  cl->E_ref = [creep, stress_scale](double t0) { return creep.E_ref(t0) / stress_scale; };
  cl->shrinkage = [shrinkage, ts](double t) { return t > 0 ? shrinkage.eps_sh(t, ts) : 0.0; };
  if (nonlinear) cl->nonlinear_fcm = [creep, stress_scale](double t0) { return creep.fc_mean(t0) / stress_scale; };
  return cl;
}

double nonlinear_creep_factor(double sigma_c, double fcm_t0) {
  require(finite(sigma_c) && finite(fcm_t0) && fcm_t0 > 0,
          "nonlinear_creep_factor: need a finite stress and fcm(t0) > 0");
  double k = std::max(0.45, std::fabs(sigma_c) / fcm_t0);
  return std::exp(1.5 * (k - 0.45));
}

double relax_seuil_hours(double t_hours, std::optional<double> seuil) {
  require(finite(t_hours) && t_hours >= 0, "relax_seuil_hours: t must be finite and >= 0");
  if (!seuil) return t_hours;
  require(finite(*seuil) && *seuil >= 0, "relax_seuil_hours: SEUIL must be finite and >= 0");
  double cap = *seuil == 0.0 ? kRelaxSeuilDefaultHours : *seuil;
  return std::min(t_hours, cap);
}

double relaxation_ratio_seuil(double t_hours, double sigma_pi, double fpk, int relaxation_class,
                              double rho1000, std::optional<double> seuil) {
  return ec2_relaxation_ratio(relax_seuil_hours(t_hours, seuil), sigma_pi, fpk, relaxation_class,
                              rho1000);
}

}
