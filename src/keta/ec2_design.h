#pragma once
#include "keta/core.h"

namespace keta::ec2 {

struct VrdcInput {
  double bw = 0, d = 0, Asl = 0, fck = 0, gamma_c = 1.5;
  double sigma_cp = 0, fcd = 0;
};
double shear_k(double d);
double vrd_c_en(const VrdcInput& in);
double vrd_c_din(const VrdcInput& in);

double nu_en(double fck);
double nu1_din(double fck);
double z_din(double d, double c_vl);
double vrd_cc_din(double fck, double sigma_cd, double fcd, double bw, double z);
double cot_theta_din(double sigma_cd, double fcd, double VRdcc, double VEd, double cot_max = 3.0);
double asf_flange(double vEd, double hf, double cot_theta_f, double fyd);
double torsion_shear_flow(double TEd, double Ak);
double asw_s(double VEd, double z, double fywd, double cot_theta);
double vrd_max(double bw, double z, double nu1, double fcd, double cot_theta, double alpha_cw = 1.0);
double asw_min_s_en(double fck, double fyk, double bw, double alpha = kPi / 2);

struct TorsionBox {
  double tef = 0, Ak = 0, uk = 0;
};
TorsionBox torsion_box(double b, double h, double tef);
double asw_s_torsion(double TEd, const TorsionBox& t, double fyd, double cot_theta);
double asl_torsion(double TEd, const TorsionBox& t, double fyd, double cot_theta);
double trd_max(double nu, double fcd, const TorsionBox& t, double cot_theta, double alpha_cw = 1.0);

struct SteelDesign {
  double fyd = 500e6 / 1.15, Es = 200e9, ftd = 525e6 / 1.15, eps_ud = 0.025;
  double eps_lim = 0;
  double limit() const { return eps_lim > eps_ud ? eps_lim : eps_ud; }
};
double steel_stress(const SteelDesign& s, double eps);
struct Block {
  double alpha = 0, ka = 0;
};
Block parabola_rectangle_block(double fck, double eps_c);
struct RectDesign {
  double mu = 0, mu_lim = 0, xi = 0, zeta = 0, eps_c = 0, eps_s1 = 0, eps_s2 = 0;
  double sigma_s1 = 0, sigma_s2 = 0, As1 = 0, As2 = 0;
};
RectDesign design_rect_bending(double b, double d, double d2, double fck, double fcd,
                               const SteelDesign& st, double MEds, double NEd, double xi_lim);

double rho_interface(double vEdi, double c, double fctd, double mu, double sigma_n, double fyd,
                     double alpha, bool din);
double vrdi_max(double nu, double fcd);

double kc_rect(double sigma_c, double h, double fct_eff);
double k_selfeq_din(double h);
double sigma_s_tab72de(double wk, double phi_star);
double phi_star_min_reinf(double phi_s, double fct_eff);
double phi_star_load(double phi_s, double sigma_s, double As, double h, double d, double b, double fct_eff);
double as_min(double kc, double k, double fct_eff, double Act, double sigma_s);
double crack_width_din(double sigma_s, double As, double Ac_eff, double phi, double fct_eff, double kt,
                       double alpha_e, double Es);

double fcd_fat(double k1, double beta_cc_t0, double fcd, double fck);
double dsigma_rsk_bars(bool din);
double dsigma_s_equ(double lambda_s, double sigma_max, double sigma_min);

double imperfection_theta(double l, double m, double theta0 = 1.0 / 200);
double imperfection_ei(double theta_i, double l0);
double nominal_curvature(double Kr, double Kphi, double eps_yd, double d);
double second_order_e2(double K1, double inv_r, double l0, double c = 10.0);

double punching_u1_rect(double a, double b, double d);
struct PunchingInput {
  double d = 0, rho_ly = 0, rho_lz = 0, fck = 0, fcd = 0, fyd = 0, gamma_c = 1.5;
  double sigma_cp = 0, u0 = 0;
};
double vrd_c_punching_en(const PunchingInput& in);
double vrd_c_punching_din(const PunchingInput& in);
enum class PunchingPosition { Interior, Edge, Corner, WallEnd, WallCorner };
double beta_punching_din(PunchingPosition p);
double ved_punching(double beta, double VEd, double u, double d);
double vrd_max_punching_din(double vrdc);

double sandwich_panel_force(double n, double m, double z);
struct MembraneSteel {
  double Zx = 0, Zy = 0, Fc = 0;
};
MembraneSteel membrane_reinforcement(double Nx, double Ny, double Nxy);
}

namespace keta::sia262 {
double tau_cd(double fck, double gamma_c = 1.5, double eta_t = 1.0);
double perimeter_u(double a, double b, double d);
double area_inside_u(double a, double b, double d);
double ke(double e_u, double b_u);
double psi_loa3(double rs, double d, double fsd, double Es, double msd, double mRd);
double kr(double psi, double d, double Dmax = 0.032);
double vrd_c(double kr, double tau_cd, double d, double u_red);
}
