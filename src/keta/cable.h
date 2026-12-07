#pragma once
#include "keta/statics.h"

namespace keta {

struct Catenary2D {
  double H = 0, V1 = 0;
  double L0 = 0, EA = 0, w = 0;
  double V2() const { return V1 + w * L0; }
  double T1() const { return std::hypot(H, V1); }
  double T2() const { return std::hypot(H, V2()); }
};

Catenary2D solve_catenary(double dx, double dz, double L0, double EA, double w, int max_iterations = 200);

void catenary_projections(const Catenary2D& c, double& lx, double& lz);
Mat3 catenary_flexibility22(const Catenary2D& c);

double catenary_l0_for_tension(double dx, double dz, double EA, double w, double H_target);
double catenary_l0_for_end_tension(double dx, double dz, double EA, double w, double T_target);
double catenary_l0_for_end_tension(double dx, double dz, double EA, double w, double T_target, int end);

struct CableEval {
  Vec3 f1 = Vec3::Zero(), f2 = Vec3::Zero();
  Mat3 k3 = Mat3::Zero();
  double H = 0, T_max = 0;
};
CableEval eval_cable(const Vec3& p1, const Vec3& p2, double L0, double EA, double w);

struct CableStaticOptions {
  int max_iterations = 60;
  double tol_rel = 1e-10;
  int substeps = 1;
  int stations_per_bar = 11;
  const SolveHooks* hooks = nullptr;
};
struct CableStaticResults {
  CaseResult result;
  std::vector<double> cable_H;
  std::vector<double> cable_Tmax;
  int iterations = 0;
};
CableStaticResults solve_cable_static(const Model& model, Id case_id,
                                      const CableStaticOptions& opt = {});

std::vector<double> resolve_cable_l0(const Model& model);

std::pair<double, double> cable_ea_w(const Model& model, const Bar& bar);

double ernst_modulus(double E, double gamma, double l, double sigma);
inline constexpr double kErnstSagNote = 0.1;
struct ErnstStiffness {
  double k = 0;
  double k_elastic = 0;
  double k_sag = 0;
  double chi = 0;
  bool note = false;
};
ErnstStiffness ernst_chord_stiffness(double EA, double L0, double dx, double dz, double w, double H);

struct ErnstSubstitute {
  Model model;
  std::vector<double> axial;
  std::vector<ErnstStiffness> cables;
};
ErnstSubstitute ernst_substitute(const Model& model, const CableStaticResults& state);

}
