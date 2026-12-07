#pragma once
#include <memory>
#include <optional>

#include "keta/creep.h"

namespace keta {

enum class StrengthUnit { MPa, TM2, KNM2 };

double strength_to_pa(double value, StrengthUnit unit);
double strength_to_mpa(double value, StrengthUnit unit);

enum class CementClass { S, N, R, RS };

struct AvanceFactors {
  double k_module = 1.0;
  double k_retrait_endogene = 1.0;
  double k_retrait_dessication = 1.0;
  double k_fluage_endogene = 1.0;
  double k_fluage_dessication = 1.0;
  double k_fluage_cinetique = 1.0;
  double k_retrait_endogene_cin = 1.0;
  double k_retrait_dessication_cin = 1.0;
  double k_fluage_endogene_cin = 1.0;
  double k_fluage_dessication_cin = 1.0;
};

struct MatLaw {
  enum class Code {
    Direct,
    BPEL,
    BHP1,
    BHP2,
    BPEL_BL,
    CEB,
    EC2,
    EC2_BHP1,
    EC2_BHP2,
    FIB2010,
    ACI_B3,
    EC2_2027,
    IP2,
    MC78,
    COURBON
  };

  Code code = Code::EC2;

  double fc = 35e6;
  double e_direct = 35e9;

  double rh = 70.0;
  double rm_cm = 12.5;
  double h_mm = 250.0;
  double ros = 0.0;
  double ts_dry = 3.0;
  CementClass cement = CementClass::N;
  double es = 200e9;

  std::optional<double> er;

  double robs = 1.8;
  double ea = 0.0;

  bool fib_secant = false;

  int b3_cement_type = 1;
  double k_forme = 1.0;
  double k_cure = 1.0;
  double water = 205.0;
  double cement_qty = 409.0;
  double aggregate = 1730.0;

  AvanceFactors avance;
  bool silica = false;
  double theta = 20.0;
  double kb = 1.0;
  double k1_consistency = 1.0;
  double phi_f2 = 0.0;
  bool legacy_rules = false;
  static double ip2_kb_from_mix(double cement_kg_m3, double water_kg_m3);

  void validate() const;

  double E(double t_days) const;
  double Ev(double t_days) const;
  double E_ref(double t0 = 28.0) const;

  double fc_mean(double t_days) const;

  double phi(double t, double t0) const;

  double eps_sh(double t, double ts) const;

  double n_equiv() const;
};

struct ConcreteLaw;
std::shared_ptr<ConcreteLaw> concrete_law_from(const MatLaw& creep, const MatLaw& shrinkage, double ts = 0.0,
                                               double stress_scale = 1.0, bool nonlinear = false);

double nonlinear_creep_factor(double sigma_c, double fcm_t0);

inline constexpr double kRelaxSeuilDefaultHours = 5e5;
double relax_seuil_hours(double t_hours, std::optional<double> seuil);

double relaxation_ratio_seuil(double t_hours, double sigma_pi, double fpk,
                              int relaxation_class, double rho1000,
                              std::optional<double> seuil);

}
