#pragma once
#include <vector>

#include "keta/model.h"

namespace keta::soil {

double ka_rankine(double phi);
double kp_rankine(double phi);
double k0_jaky(double phi);
double ka_coulomb(double phi, double delta);
double kp_coulomb(double phi, double delta);

Id add_ground_spring(Model& m, Id node, const Vec3& dir, const LinkLaw& law);
LinkLaw law_sum(const LinkLaw& a, const LinkLaw& b);
LinkLaw law_scaled(const LinkLaw& a, double f);

struct EarthLayer {
  double top = 0, bottom = 0;
  double sv_top = 0;
  double gamma = 0;
  double Ka = 0, K0 = 0, Kp = 0;
  double c = 0, Kac = 0, Kpc = 0;
  double kh_A = 0, kh_B = 0, kh_kappa = 1;
};
struct EarthPoint {
  double p0 = 0, pa = 0, pp = 0, kh = 0;
};
EarthPoint earth_pressure_at(const EarthLayer& l, double y);
LinkLaw earth_pressure_law(double P0, double Pa, double Pp, double K);
enum class EarthDistribution { Consistent, Lumped };
std::vector<Id> add_earth_pressure(Model& m, const std::vector<Id>& wall, const Vec3& away, const Vec3& up,
                                   const std::vector<EarthLayer>& layers, double width,
                                   EarthDistribution dist = EarthDistribution::Consistent);

std::vector<double> tributary_lengths(const Model& m, const std::vector<Id>& chain);

double pu_clay(double c, double gamma_eff, double X, double D, double J = 0.5);
struct SandCoefficients {
  double C1 = 0, C2 = 0, C3 = 0;
};
SandCoefficients api_sand_coefficients(double phi);
double pu_sand(double phi, double gamma_eff, double X, double D);

LinkLaw py_soft_clay(double c, double gamma_eff, double X, double D, double eps50, double J = 0.5);
LinkLaw py_stiff_clay(double c, double gamma_eff, double X, double D, double eps50, int n = 16);
LinkLaw py_sand(double phi, double gamma_eff, double X, double D, double k, bool cyclic = false, int n = 16);
LinkLaw tz_clay(double tmax_line, double D);
LinkLaw tz_sand(double tmax_line);
LinkLaw qz_tip(double Qp, double D);
double api_alpha(double c, double sv_eff);

}
