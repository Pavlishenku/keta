#pragma once
#include <vector>

#include "keta/core.h"

namespace keta::ec3 {

double epsilon(double fy);

int class_internal(double c_t, double eps, double alpha, double psi);
int class_outstand(double c_t, double eps, double alpha, double psi, bool tip_in_compression);

struct ISection {
  double h = 0, b = 0, tw = 0, tf = 0, r = 0;
};
double c_flange(const ISection& s);
double c_web(const ISection& s);

double ksigma_internal(double psi);
double ksigma_outstand(double psi, bool max_compression_at_free_edge);
double lambda_p(double b_t, double eps, double ksigma);
double rho_internal(double lambda_p, double psi);
double rho_outstand(double lambda_p);

double sigma_cr_sl(double E, double nu, double t, double a, double b1, double b2, double A_sl,
                   double I_sl);
double a_c(double t, double b1, double b2, double I_sl);
void flat_stiffener(double t, double bp, double hs, double ts, double& A_sl, double& I_sl);

struct Rect {
  double y0 = 0, y1 = 0, z0 = 0, z1 = 0;
};
struct InternalPlate {
  double b = 0, t = 0;
  double yc = 0, zc = 0;
  bool along_y = true;
};
struct EffectiveSection {
  double A = 0, Aeff = 0;
  double yg = 0, zg = 0;
  double yg_eff = 0, zg_eff = 0;
  double Iy_eff = 0, Iz_eff = 0;
  std::vector<double> rho, lambda_p, removed;
};
EffectiveSection effective_uniform_compression(const std::vector<Rect>& gross,
                                               const std::vector<InternalPlate>& plates,
                                               double fy);
struct RectProps {
  double A = 0, yg = 0, zg = 0, Iy = 0, Iz = 0;
};
RectProps rect_props(const std::vector<Rect>& add, const std::vector<Rect>& remove = {});

double vpl_rd(double Av, double fy, double gM0);
double av_z_rolled_i(const ISection& s, double A, double eta = 1.0);
double av_y_flanges(const ISection& s);
double rho_shear(double VEd, double VplRd);
double my_v_rd_i(double Wply, double rho, double hw, double tw, double fy, double gM0);
double mz_v_rd_i(double Wplz, double rho, const ISection& s, double fy, double gM0);
double nv_rd(double A, double Av, double rho, double fy, double gM0);
double mn_y_rd_i(double M, double n, double a);
bool axial_negligible_y(double NEd, double N, double hw, double tw, double rho, double fy,
                        double gM0);

enum class Curve { a0, a, b, c, d };
double imperfection(Curve c);
Curve curve_flexural_i(bool rolled, double h, double b, double tf, bool about_y);
Curve curve_lt_general_i(bool rolled, double h, double b);
Curve curve_lt_rolled_i(bool rolled, double h, double b);
double chi(double lambda, double alpha);
double chi_lt_rolled(double lambda, double alpha, double lambda0 = 0.4, double beta = 0.75);
double f_modification(double kc, double lambda_lt);
double ncr(double EI, double Lcr);
double ncr_torsional(double A, double Iy, double Iz, double G, double IT, double E, double Iw,
                     double LT);
double mcr_din18800(double zeta, double Ncrz, double Iw, double IT, double Iz, double L, double zp);

double cm0_linear(double psi, double NEd, double Ncr);
double cm0_transverse(double EI, double L, double delta, double M, double NEd, double Ncr);

struct AnnexAInput {
  double A = 0, Iy = 0, IT = 0, Wply = 0, Wplz = 0, Wely = 0, Welz = 0;
  double fy = 0, gM1 = 1.0;
  double NEd = 0, MyEd = 0, MzEd = 0;
  double Ncry = 0, Ncrz = 0, NcrT = 0, Mcr0 = 0, C1 = 1;
  double chiy = 1, chiz = 1, chiLT = 1;
  double lambday = 0, lambdaz = 0;
  double Cmy0 = 1, Cmz0 = 1;
};
struct AnnexAResult {
  double mu_y = 0, mu_z = 0, wy = 0, wz = 0, npl = 0, aLT = 0;
  double lambda0 = 0, lambda0_lim = 0, eps_y = 0;
  double Cmy = 0, Cmz = 0, CmLT = 0;
  double bLT = 0, cLT = 0, dLT = 0, eLT = 0;
  double Cyy = 0, Cyz = 0, Czy = 0, Czz = 0;
  double kyy = 0, kyz = 0, kzy = 0, kzz = 0;
  double eq661 = 0, eq662 = 0;
};
AnnexAResult annex_a(const AnnexAInput& in);

double cm_b3_linear(double psi);
double cm_b3_uniform_load_ah(double alpha_h);
double cm_b3_uniform_load_as(double alpha_s);
struct AnnexBInput {
  double NEd = 0, NRk = 0, gM1 = 1.0;
  double chiy = 1, chiz = 1, lambday = 0, lambdaz = 0;
  double Cmy = 1, CmLT = 1;
  bool class34 = false;
};
double kyy_b(const AnnexBInput& in);
double kzy_b2(const AnnexBInput& in);

}
