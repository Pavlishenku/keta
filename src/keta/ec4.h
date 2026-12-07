#pragma once
#include <utility>
#include <vector>

#include "keta/ec3.h"

namespace keta::ec4 {

double stud_prd_solid(double d, double fu, double hsc, double fck, double Ecm, double gamma_v);
double kt_transverse(int nr, double b0, double hp, double hsc, double t_sheet, bool through_welded);

double beff(double b0, double Le, double b1, double b2);

struct SteelI {
  double h = 0, b = 0, tw = 0, tf = 0, r = 0;
  double A = 0, Wpl = 0;
  double I = 0;
  double fy = 0, gM0 = 1.0, gM1 = 1.0, E = 210e9;
  double hw() const { return h - 2 * tf; }
};
struct Slab {
  double hs = 0;
  double hp = 0;
  double fck = 0, gamma_c = 1.5;
  double hc() const { return hs - hp; }
  double fcd() const { return fck / gamma_c; }
};

enum class PnaIn { slab, flange, web };
struct SaggingResult {
  double Ncf = 0;
  double Npla = 0;
  double Mpla = 0;
  PnaIn pna = PnaIn::slab;
  double x = 0;
  double Mpl = 0;
  double Nc = 0;
  double eta = 1;
  double MRd = 0;
};
SaggingResult sagging(const SteelI& s, const Slab& sl, double beff, double Nc);

struct Rebar {
  double As = 0, fsk = 0, gamma_s = 1.15, zs = 0;
  double fsd() const { return fsk / gamma_s; }
};
struct HoggingResult {
  double Ns = 0;
  double Npla = 0, Mpla = 0;
  PnaIn pna = PnaIn::web;
  double x = 0;
  double Mpl = 0;
  double alpha = 0;
  double psi = 0;
  int web_class = 0, flange_class = 0;
  bool plastic_valid() const { return web_class <= 2 && flange_class <= 2; }
};
HoggingResult hogging(const SteelI& s, const Rebar& r);

struct ElasticSection {
  double A = 0, I = 0, z = 0;
};
ElasticSection elastic_uncracked(const SteelI& s, const Slab& sl, double beff, double n,
                                 const Rebar* r = nullptr);
ElasticSection elastic_cracked(const SteelI& s, const Rebar& r);
double n_long_term(double n0, double psiL, double phi_t);

struct DeflectionInput {
  double L = 0;
  double beff = 0;
  double g_a = 0;
  double g_c = 0;
  double g_s = 0;
  double q = 0;
  bool propped = false;
  double n0 = 0;
  double phi_t = 0;
  double phi_sh = 0;
  double eps_cs = 0;
};
struct DeflectionResult {
  double nL = 0, n_sh = 0;
  ElasticSection perm, var, sh;
  double d_construction = 0;
  double d_perm = 0;
  double d_var = 0;
  double Nsh = 0, e_sh = 0, Msh = 0;
  double d_sh = 0;
  double d_total = 0;
};
DeflectionResult deflection_simply_supported(const SteelI& s, const Slab& sl, const DeflectionInput& in);

double eta_min(double fy, double Le, double Abf_over_Atf = 1.0);
double eta_min_sheeting(double fy, double Le, double d, double hsc, double b0, double hp, int studs_per_rib);

double cracked_length(double L_left, double L_right);

double uframe_ks(double alpha, double Ea, double I2, double a, double tw, double hs, double nu = 0.3);
double table61_max_depth(double fy, bool he, bool encased);

struct ColumnRect {
  double b = 0, h = 0, z = 0;
  enum Kind { Steel, Concrete, Bar } kind = Steel;
};
struct CompositeColumn {
  std::vector<ColumnRect> parts;
  double fyd = 0, fsd = 0, fcd_eff = 0;
  double Ea = 210e9, Es = 210e9, Ecm = 33e9;
};
double npl_rd(const CompositeColumn& c);
std::pair<double, double> plastic_nm(const CompositeColumn& c, double z0);
double mpl_n(const CompositeColumn& c, double N);
double ei_eff(const CompositeColumn& c, double Ke, double Ke2, double phi_t = 0.0, double NG_over_N = 0.0);
struct ColumnCheck {
  double Npl_Rk = 0, Npl_Rd = 0, Ncr = 0, lambda = 0, chi = 0;
  double MEd2 = 0;
  double mu_d = 0, MRd = 0, util_N = 0, util_M = 0;
};
ColumnCheck column_check(const CompositeColumn& c, double L_cr, double NEd, double MEd1, double r_end,
                         ec3::Curve curve, double d0, double alpha_M, double phi_t = 0.0, double NG_over_N = 0.0);

struct Opening {
  bool circular = false;
  double ho = 0;
  double lo = 0;
  double eo = 0;
  bool stiffened = false;
  double tr = 0, br = 0, er = 0, fyr = 0;
  bool ko_eq61 = true;
  double x = 0;
};
struct Connection {
  double PRd = 0;
  int nr = 1;
  double s = 0;
  bool floor_studs = false;
};
struct BeamData {
  SteelI steel;
  Slab slab;
  double Le = 0;
  double bl = 0, br = 0;
  double dl = 0, sl = 0;
  Connection conn;
};
struct TeeProps {
  double hw = 0;
  double A = 0;
  double z = 0;
  double Ar = 0;
  double NRd = 0;
};
struct OpeningResult {
  double ho_eq = 0, lo_eq = 0;
  TeeProps top, bottom;
  double heff = 0;
  double beff_o = 0, NcRd1 = 0, NcRd2 = 0, NcRd = 0, nsc = 0;
  bool pna_in_top_tee = true;
  double NbTEd = 0, AtTcap = 0, NtTRd = 0, MoRd = 0;
  double AvT = 0, VtRd = 0, VbRd = 0;
  double sigma_cp = 0, VcRd_a = 0, VcRd_min = 0, VcRd = 0, VRd = 0;
  double lo_eff = 0, mu = 0;
  double hwt_v = 0, hwb_v = 0;
  double MtTVRd = 0, MbTVRd = 0;
  double NtEd = 0, MtTNVRd = 0, MbTNVRd = 0;
  double nsco = 0, dNcRd = 0, ko = 1, MvcRd = 0;
  double MVbRd = 0;
  double MVbEd = 0;
};
OpeningResult opening(const BeamData& b, const Opening& o, double MEd, double VEd, double VEd_edge);

struct WebPostInput {
  double s0 = 0, s = 0, ho = 0, eo = 0;
  double heff = 0, zt = 0, MbTNVRd = 0, lo = 0;
  double VEd = 0;
  double nscs = 0;
};
struct WebPostResult {
  double VwpEd = 0;
  double dNcsRd = 0;
  double VwpRd = 0;
  double MwpRd = 0;
  double lambda = 0, chi = 0, NwpRd = 0;
  double VRdM = 0, VRdN = 0;
};
WebPostResult web_post(const BeamData& b, const WebPostInput& in);

}
