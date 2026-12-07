#pragma once
#include "keta/fiber.h"

namespace keta {

struct HystState {
  double eps_p = 0;
  double eps_min = 0;
  double alpha = 0;
  double ebar = 0;
  double r = 0;
  double cr_k[6] = {0, 0, 0, 0, 0, 0};
  double cr_s = 0;
  double cr_dt = 0;
  double age = 0;
  double sh = 0;
  double age0 = 0;
  double sh_drv = 0;
  int sh_mode = 0;
};

struct HystLaw {
  enum class Kind { Memoryless, SteelKinematic, ConcreteKJ, SteelMixed, AsymVonMises, DamageSimoJu, PlasticDamageOliver };
  Kind kind = Kind::Memoryless;
  UniaxialLaw base;
  double E = 210e9;
  double fy = 355e6;
  double b = 0.0;
  double fcd = 20e6;
  double eps_c2 = 0.002, eps_cu2 = 0.0035, n_exp = 2.0;

  double H = 0, iso = 1;
  double ft0 = 0, Ht = 0, fc0 = 0, Hc = 0;
  double r0 = 0, A = 0, B = 0, n_ratio = 1;
  double strain_at(const HystState& st, double sig) const;
  HystState update_stress(const HystState& st, double sig) const;
  double damage(const HystState& st) const;

  static HystLaw steel_mixed(double E, double fy, double H, double iso);
  static HystLaw asym_von_mises(double E, double ft0, double Ht, double fc0, double Hc);
  static HystLaw damage_simo_ju(double E, double r0, double A, double B);
  static HystLaw plastic_damage_oliver(double E, double fy0, double h, double r0, double A, double n);

  void response(const HystState& st, double eps, double& sig, double& Et) const;
  HystState update(const HystState& st, double eps) const;

  std::vector<double> creep_a, creep_tau;
  double creep_fck = 0;
  bool creeps() const { return !creep_a.empty() || !shrink.empty(); }
  std::vector<std::pair<double, double>> shrink;
  double shrink_at(double age) const;
  void response_mech(const HystState& st, double eps, double& sig, double& Et) const;
  HystState update_mech(const HystState& st, double eps) const;
  double sup_tangent() const;

  double kj_residual(double eps_min) const;

  static HystLaw wrap(const UniaxialLaw& l);
  static HystLaw steel_kinematic(double E, double fy, double b);
  static HystLaw concrete_kj(double fcd, double eps_c2 = 0.002, double eps_cu2 = 0.0035,
                             double n = 2.0);
};

struct HystFiberSection {
  std::vector<Fiber> fibers;
  std::vector<HystLaw> laws;

  std::vector<HystState> virgin_states() const {
    return std::vector<HystState>(fibers.size());
  }
  Vec3 resultants(const Vec3& e, const std::vector<HystState>& st) const;
  Mat3 tangent(const Vec3& e, const std::vector<HystState>& st) const;
  Mat3 sup_stiffness() const;
  Vec3 solve_state(const Vec3& target, const std::vector<HystState>& st,
                   const Vec3& e_start = Vec3::Zero(), int max_iter = 100,
                   double tol = 1e-8) const;
  void commit(const Vec3& e, std::vector<HystState>& st) const;

  static HystFiberSection wrap(const FiberSection& s);
  static HystFiberSection rect(double b, double h, int ny, int nz, const HystLaw& law);
  void add_rebar(double y, double z, double A, const HystLaw& law);
};

}
