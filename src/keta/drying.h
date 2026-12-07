#pragma once
#include <vector>

#include "keta/core.h"

namespace keta {

struct DryingSection {
  double b = 0, h = 0;
  int ny = 0, nz = 0;
  bool exposed[4] = {false, false, false, false};
  double h_env = 0.6, h0 = 1.0;
  double D1 = 1e-5;
  double alpha0 = 0.05, hc = 0.75, n = 15;
  double surface = 0;
  double eps_inf = -500e-6;
  int substeps = 1;
  double diffusivity(double hh, double* dD = nullptr) const;
  double shrinkage(double hh) const { return eps_inf * ((1 - hh * hh * hh) - (1 - h0 * h0 * h0)); }
};

struct DryingField {
  std::vector<double> hum;
  double content() const;
};
DryingField drying_init(const DryingSection& s);
double drying_step(const DryingSection& s, DryingField& f, double dt);

}
