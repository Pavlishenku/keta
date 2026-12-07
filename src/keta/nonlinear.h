#pragma once
#include <map>
#include <functional>
#include "keta/hooks.h"
#include "keta/statics.h"

namespace keta {

struct SecondOrderOptions {
  int max_iterations = 30;
  double tol_rel_du = 1e-12;
  double tol_rel_res = 1e-10;
  int stations_per_bar = 11;
  const SolveHooks* hooks = nullptr;
  bool exact_stability = false;
};
struct SecondOrderResults {
  CaseResult result;
  int iterations = 0;
};
SecondOrderResults solve_second_order(const Model& model, Id case_id,
                                      const SecondOrderOptions& opt = {});

enum class CorotRotationMeasure { Log, Sin };

struct CorotOptions {
  CorotRotationMeasure measure = CorotRotationMeasure::Log;
  int substeps = 1;
  int max_iterations = 40;
  double tol_rel = 1e-8;
  int max_backtracks = 20;
  const SolveHooks* hooks = nullptr;
};
struct CorotResults {
  std::vector<Vec6> node_disp;
  std::vector<Vec12> bar_forces;
  VecX u_free;
  int iterations = 0;
  bool non_superposable = true;
  std::vector<Reaction> reactions;
  std::vector<std::array<double, 2>> cable_T;
  std::vector<double> cable_H;
  std::vector<CaseResult::SkewReaction> skew_reactions;
};
CorotResults solve_corotational(const Model& model, Id case_id, const CorotOptions& opt = {});

struct ArcLengthOptions {
  CorotRotationMeasure measure = CorotRotationMeasure::Log;
  double dl0 = 0.1;
  int max_steps = 100;
  int max_iterations = 20;
  int desired_iterations = 5;
  int max_cuts = 8;
  double tol_rel = 1e-8;
  double stop_lambda = 0;
  double stop_disp_inf = 0;
  const SolveHooks* hooks = nullptr;
};
struct ArcPoint {
  double lambda = 0;
  VecX u;
  int n_neg = 0;
  bool crossing = false;
};
struct ArcTrace {
  std::vector<ArcPoint> points;
};
ArcTrace arc_length_trace(const Model& model, Id case_id, const ArcLengthOptions& opt = {});

struct RuinOptions {
  double lambda_init = 1.0;
  double growth = 2.0;
  double lambda_max = 1e6;
  double tol_rel = 1e-6;
  CorotOptions corot;
};
struct RuinResult {
  double lambda_lower = 0, lambda_upper = 0;
  std::string oracle;
};
RuinResult ruin_load(const Model& model, Id case_id, const RuinOptions& opt = {});

struct CorotElementState {
  double energy = 0;
  Vec12 force = Vec12::Zero();
  Mat12 tangent = Mat12::Zero();
};
CorotElementState corot_element_state(const Model& model, Id bar, const Vec12& q,
                                      CorotRotationMeasure measure = CorotRotationMeasure::Log);

struct CorotTangentProbe {
  VecX residual;
  MatX tangent;
};
CorotTangentProbe corot_tangent_probe(const Model& model, Id case_id, const VecX& u, double lam,
                                      CorotRotationMeasure measure = CorotRotationMeasure::Log,
                                      bool allow_cables = false);

struct CorotStage {
  std::vector<Id> activate;
  Id case_id = 0;
  std::vector<std::pair<Id, double>> cable_l0;
};
struct CorotStagedResults {
  std::vector<std::vector<Vec6>> node_disp;
  int iterations = 0;
};
CorotStagedResults solve_corotational_staged(const Model& model, const std::vector<CorotStage>& stages,
                                             const CorotOptions& opt = {});

struct CorotDynOptions {
  double dt = 0.01;
  int steps = 100;
  double gamma = 0.5, beta = 0.25;
  double tol_rel = 1e-9;
  int max_iterations = 40;
  bool lumped_mass = true;
  double rayleigh_a = 0, rayleigh_b = 0;
  std::vector<std::pair<Id, int>> observe;
  CorotRotationMeasure measure = CorotRotationMeasure::Log;
  std::map<Id, Vec6> initial_velocity;
  double rho_inf = -1;
  std::vector<Vec6> initial_displacement;
};
struct CorotDynResult {
  std::vector<double> t;
  std::vector<std::vector<double>> u;
  std::vector<Vec6> node_disp;
  int iterations = 0;
  std::vector<Vec6> node_vel;
};
CorotDynResult corot_newmark(const Model& model, Id case_id, const std::function<double(double)>& lam,
                             const CorotDynOptions& opt);

Mat3 rot_exp(const Vec3& theta);
Vec3 rot_log(const Mat3& R);

}
