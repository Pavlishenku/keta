#pragma once
#include "keta/fiber.h"

namespace keta {

enum class Aggregate { Siliceous, Calcareous };

enum class SteelClass { N, X };
enum class SteelForming { HotRolled, ColdWorked };

struct ExposureCurve {
  enum class Kind { Iso834, External, Hydrocarbon, Hcm, Table };
  Kind kind = Kind::Iso834;
  std::vector<std::pair<double, double>> table;
  double alpha_c_user = 25.0;

  double gas_temp(double t_minutes) const;
  double alpha_c() const;
};

double net_heat_flux(double theta_g, double theta_m, double alpha_c, double eps_m = 0.7);

std::vector<double> steel_temperature_unprotected(const ExposureCurve& fire, double am_v,
                                                  double ksh, double t_end_minutes,
                                                  double dt_seconds = 5.0);
std::vector<double> steel_temperature_protected(const ExposureCurve& fire, double ap_v,
                                                double dp, double lambda_p, double rho_p,
                                                double cp_p, double t_end_minutes,
                                                double dt_seconds = 5.0);

double steel_ky(double theta_c);
double steel_kp(double theta_c);
double steel_ke(double theta_c);
double steel_critical_temperature(double mu0);

double concrete_kc(double theta_c, Aggregate agg = Aggregate::Siliceous);
double concrete_eps_c1(double theta_c);
double concrete_eps_cu1(double theta_c);

double rebar_ks(double theta_c, SteelClass cls = SteelClass::N,
                SteelForming forming = SteelForming::ColdWorked);
double rebar_kp(double theta_c, SteelClass cls = SteelClass::N,
                SteelForming forming = SteelForming::ColdWorked);
double rebar_kE(double theta_c, SteelClass cls = SteelClass::N,
                SteelForming forming = SteelForming::ColdWorked);

double concrete_thermal_strain(double theta_c, Aggregate agg = Aggregate::Siliceous);
double rebar_thermal_strain(double theta_c);

UniaxialLaw hot_steel_law(double E20, double fy20, double theta_c);
UniaxialLaw hot_concrete_law(double fcd20, double theta_c,
                             Aggregate agg = Aggregate::Siliceous);
UniaxialLaw hot_rebar_law(double E20, double fyk, double theta_c,
                          SteelClass cls = SteelClass::N,
                          SteelForming forming = SteelForming::ColdWorked);

double fire_moment_ratio(const FiberSection& cold, double E20, double fy20, double theta_c);

}
