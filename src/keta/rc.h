#pragma once
#include <functional>

#include "keta/creep.h"

namespace keta {

struct RcSection {
  double b = 0;
  double h = 0;
  double bf = 0;
  double hf = 0;
  double d = 0;
  double As = 0;
  double d2 = 0;
  double As2 = 0;

  void validate() const;
  double width(double z) const;
  double conc_area(double t) const;
  double conc_first_moment(double t) const;
  double conc_second_moment(double t) const;
  double area() const { return conc_area(h); }
  double centroid() const;
};

struct RcConcrete {
  double fck = 0;
  double fctm = 0;
  double Ecm = 0;
  double gamma_c = 1.5;
  double alpha_cc = 1.0;
};

struct RcSteel {
  double fyk = 500e6;
  double Es = 200e9;
  double gamma_s = 1.15;
};

struct RcMaterials {
  RcConcrete c;
  RcSteel s;
};

double ec2_fctm(double fck);
double ec2_eps_cu3(double fck);
double ec2_block_lambda(double fck);
double ec2_block_eta(double fck);

double rc_fctm(const RcConcrete& c);
double rc_ecm(const RcConcrete& c);
double rc_ec_eff(const RcConcrete& c, double phi);
double rc_alpha_e(const RcMaterials& m, double phi);

struct RcStateI {
  double alpha_e = 0;
  double A = 0;
  double x = 0;
  double I = 0;
  double sigma_c_top = 0;
  double sigma_c_bot = 0;
  double sigma_s = 0;
  double sigma_s2 = 0;
  double kappa = 0;
};
RcStateI rc_uncracked(const RcSection& s, const RcMaterials& m, double N, double M, double phi);

double rc_cracking_moment(const RcSection& s, const RcMaterials& m, double N, double phi,
                          double fct_eff = 0);

struct RcStateII {
  double alpha_e = 0;
  double x = 0;
  double I = 0;
  double sigma_c_top = 0;
  double sigma_s = 0;
  double sigma_s2 = 0;
  double kappa = 0;
  double lever_arm = 0;
};
RcStateII rc_cracked(const RcSection& s, const RcMaterials& m, double N, double M, double phi);

struct RcCrackParams {
  double cover = 0.030;
  double bar_dia = 0.016;
  double spacing = 0;
  double k1 = 0.8;
  double k2 = 0.5;
  double k3 = 3.4;
  double k4 = 0.425;
  double kt = 0.6;
  double fct_eff = 0;
};

struct RcCrackResult {
  double x = 0;
  double sigma_s = 0;
  double hc_ef = 0;
  double Ac_eff = 0;
  double rho_p_eff = 0;
  double d_eps = 0;
  double s_r_max = 0;
  bool wide_spacing = 0;
  double wk = 0;
};
RcCrackResult rc_crack_width(const RcSection& s, const RcMaterials& m, const RcCrackParams& p,
                             double N, double M, double phi);

struct RcCurvature {
  double M_cr = 0;
  double kappa_I = 0;
  double kappa_II = 0;
  double zeta = 0;
  double kappa = 0;
};
RcCurvature rc_curvature(const RcSection& s, const RcMaterials& m, double N, double M, double phi,
                         double beta = 0.5);

double rc_deflection_ss(const RcSection& s, const RcMaterials& m, double L,
                        const std::function<double(double)>& M_of_x, double N, double phi,
                        double beta = 0.5, int n_per_half = 40);

double rc_shrinkage_curvature(const RcSection& s, const RcMaterials& m, double eps_cs, double phi,
                              bool cracked);
double rc_deflection_ss_cs(const RcSection& s, const RcMaterials& m, double L,
                           const std::function<double(double)>& M_of_x, double phi, double eps_cs,
                           double beta = 0.5, double phi_cr = -1.0);

struct RcUls {
  double fcd = 0, fyd = 0;
  double lambda = 0, eta = 0, eps_cu3 = 0;
  double x = 0;
  double block = 0;
  double eps_s = 0;
  double sigma_s = 0;
  double sigma_s2 = 0;
  double Fc = 0;
  double M_Rd = 0;
  bool steel_yields = false;
};
RcUls rc_mrd(const RcSection& s, const RcMaterials& m, double N = 0.0);

}
