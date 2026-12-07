#pragma once
#include "keta/model.h"

namespace keta {

struct ContinuumKernel {
  int dim = 2;
  std::vector<int> nodes;
  MatX K, M;
};

void continuum_shape(int dim, int n, const double* xi, VecX& N, MatX& dN);
ContinuumKernel continuum_kernel(const Model& model, const Continuum& c);
VecX continuum_stress(const Model& model, const Continuum& c, const std::vector<Vec6>& node_disp,
                      const std::array<double, 3>& xi);
std::vector<std::array<double, 3>> continuum_node_naturals(int dim, int n);
std::vector<Load> continuum_face_load(const Model& model, Id element, int face, const Vec3& traction);
std::vector<Load> continuum_face_pressure(const Model& model, Id element, int face, double p);

}
