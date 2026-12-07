#pragma once
#include <map>
#include <vector>

#include "keta/model.h"

namespace keta {

struct ConductionMaterial {
  double kx = 1, ky = 1, kz = 1;
  double k1 = 0;
  double capacity = 0;
};
struct ConductionProblem {
  std::map<Id, ConductionMaterial> materials;
  std::map<Id, double> fixed;
  struct Face {
    Id element = 0;
    int face = 0;
    double q = 0;
    double h = 0, u_env = 0;
  };
  std::vector<Face> faces;
  std::map<Id, double> sources;
  struct Link {
    Id a = 0, b = 0;
    double k = 0, u_env = 0;
  };
  std::vector<Link> links;
  double u_initial = 0;
  std::map<Id, double> initial;
};
struct ConductionOptions {
  std::vector<double> times;
  int substeps = 1;
  int max_iter = 50;
  double tol = 1e-12;
};
struct ConductionResult {
  std::vector<std::map<Id, double>> u;
  std::vector<std::map<Id, double>> reactions;
  int iterations = 0;
};
ConductionResult solve_conduction(const Model& model, const ConductionProblem& p, const ConductionOptions& opt = {});

std::vector<Load> continuum_thermal_load(const Model& model, Id element, const std::map<Id, double>& T, double T0);

}
