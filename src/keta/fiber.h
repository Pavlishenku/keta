#pragma once
#include <limits>
#include <map>
#include <string>
#include "keta/model.h"

namespace keta {

struct UniaxialLaw {
  enum class Kind {
    Elastic, SteelBilinear, ConcretePR, SteelElliptic,
    ConcreteTensionSoftening,
    SteelHardening,
    Sargin,
    Strand,
    Bfup
  };
  Kind kind = Kind::Elastic;
  double E = 210e9;
  double fy = 355e6;
  double eps_u = 0;
  double fcd = 20e6;
  double eps_c2 = 0.002, eps_cu2 = 0.0035, n_exp = 2.0;
  double fp = 0;

  double sigma(double eps) const;
  double tangent(double eps) const;
  double sup_tangent() const;

  static UniaxialLaw elastic(double E);
  static UniaxialLaw steel(double E, double fy, double eps_u = 0);
  static UniaxialLaw concrete_pr(double fcd, double eps_c2 = 0.002, double eps_cu2 = 0.0035,
                                 double n = 2.0);
  static UniaxialLaw steel_elliptic(double E, double fp, double fy);

  double ft = 0, E_t = 0, eps_tu = 0;
  double hardening = 0, eps_ud = 0;
  double fcm = 0, eps_c1 = 0, eps_cu1 = 0, k_sargin = 0;
  double fpd = 0;
  double eps_cud = 0, ft_el = 0, ft_f = 0, eps_lim = 0;

  static UniaxialLaw concrete_tension_softening(double fcd, double eps_c2, double eps_cu2, double n, double E_t,
                                                double ft, double Gf, double lc);
  static UniaxialLaw steel_hardening(double E, double fy, double k, double eps_uk, double eps_ud);
  static UniaxialLaw sargin(double fcm, double Ecm, double eps_c1, double eps_cu1);
  static UniaxialLaw sargin_ec2(double fck);
  static UniaxialLaw strand(double Ep, double fp01k, double fpk, double eps_uk, double eps_ud,
                            bool inclined = true, double gamma_s = 1.15);
  static UniaxialLaw bfup_t3(double fck, double fcm, double Ecm, double fctm, double K, double fctk_el,
                             double fctfk, double eps_u_lim, double gamma_c = 1.5, double gamma_cf = 1.3,
                             double alpha_cc = 0.85);

  double eps_min() const;
  double eps_max() const;
};

class LawRegistry {
 public:
  void add(const std::string& name, const UniaxialLaw& law);
  const UniaxialLaw& get(const std::string& name) const;
  bool has(const std::string& name) const { return laws_.count(name) != 0; }
  std::vector<std::string> names() const;
 private:
  std::map<std::string, UniaxialLaw> laws_;
};

struct Fiber {
  double y = 0, z = 0, A = 0;
  int law = 0;
  double eps0 = 0;
};

struct FiberSection {
  std::vector<Fiber> fibers;
  std::vector<UniaxialLaw> laws;

  double area() const;
  Vec3 resultants(const Vec3& e) const;
  Mat3 tangent(const Vec3& e) const;

  Vec3 solve_state(const Vec3& target, int max_iter = 100, double tol = 1e-8) const;
  double solve_axial(double n_target, double kappa_y, double kappa_z) const;
  struct MKappaPoint {
    double kappa = 0, moment = 0, eps0 = 0;
  };
  std::vector<MKappaPoint> m_kappa(double n_target, const std::vector<double>& kappas) const;

  static FiberSection rect(double b, double h, int ny, int nz, const UniaxialLaw& law);
  void add_rebar(double y, double z, double A, const UniaxialLaw& law);
  double fiber_stress(std::size_t i, const Vec3& e) const;
  void add_rebar(double y, double z, double A, const UniaxialLaw& law, double eps0);

  struct Tendon {
    double y = 0, z = 0, A = 0;
    int law = 0;
    double eps_p0 = 0;
    bool bonded = true;
  };
  std::vector<Tendon> tendons;
  void add_tendon(double y, double z, double A, const UniaxialLaw& law, double eps_p0, bool bonded = true);
  double tendon_stress(std::size_t i, const Vec3& e) const;
};

}

namespace keta {
struct UltimatePoint {
  double kappa = 0, eps0 = 0;
  double my = 0, mz = 0;
};
UltimatePoint ultimate_point(const FiberSection& s, double n_target, double alpha,
                             double eps_steel_max = std::numeric_limits<double>::infinity());

struct InteractionPoint {
  double alpha = 0;
  double my = 0, mz = 0;
};
std::vector<InteractionPoint> interaction_curve(const FiberSection& s, double n_target,
                                                int n_alpha = 16, double eps_steel_max = 0.01);
}
