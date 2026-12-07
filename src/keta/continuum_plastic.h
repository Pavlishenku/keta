#pragma once
#include <map>

#include "keta/continuum.h"

namespace keta {

struct J2Material {
  double sigma_y = 0;
  double H = 0;
  double creep_A = 0, creep_n = 1, creep_m = 1;
  double creep_Q = 0;
};
struct FrictionalMaterial {
  enum class Kind { DruckerPrager, MohrCoulomb };
  enum class DpFit { Outer, Inner, PlaneStrain };
  Kind kind = Kind::MohrCoulomb;
  double c = 0, phi = 0, psi = 0;
  double H = 0;
  DpFit fit = DpFit::Outer;
};
struct FrictionalPoint {
  Vec6 sigma = Vec6::Zero(), ep = Vec6::Zero();
  Mat6 D = Mat6::Zero();
  double ebar = 0;
  int mode = 0;
};
FrictionalPoint frictional_update(const FrictionalMaterial& m, double E, double nu, const Vec6& eps, const Vec6& ep,
                                  double ebar);

struct ContinuumPlasticOptions {
  std::vector<double> lambdas{1.0};
  int substeps = 4;
  int max_iter = 60;
  double tol = 1e-10;
  std::map<Id, J2Material> plastic;
  bool large_displacements = false;
  std::vector<double> times;
  std::map<Id, FrictionalMaterial> frictional;
  bool stop_at_limit = false;
  int limit_cuts = 6;
  std::map<Id, double> temperature;
};
struct ContinuumPlasticResult {
  std::vector<std::vector<Vec6>> node_disp;
  std::vector<std::vector<std::array<double, 7>>> gauss;
  int iterations = 0;
  std::vector<std::vector<Vec6>> reactions;
  std::vector<double> lambdas_done;
  bool limit_reached = false;
};
ContinuumPlasticResult solve_continuum_plastic(const Model& model, Id case_id, const ContinuumPlasticOptions& opt);

}
