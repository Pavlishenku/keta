#pragma once
#include "keta/statics.h"

namespace keta {

double tendon_ey(const Tendon& t, double s);
double tendon_ez(const Tendon& t, double s);
double tendon_dey(const Tendon& t, double s);
double tendon_dez(const Tendon& t, double s);
double tendon_d2ey(const Tendon& t, double s);
double tendon_d2ez(const Tendon& t, double s);

struct ForceProfile {
  std::vector<double> s;
  std::vector<double> P;
  double at(double x) const;
  double at(double x, std::size_t rank) const;
  double slope(double x) const;
};
ForceProfile tendon_force_profile(const Model& model, const Tendon& t, int samples_per_meter = 20);

std::vector<Load> tendon_loads(const Model& model, const Tendon& t, double fraction = 1.0,
                               int n_sub = 8);
std::vector<Load> tendon_loads(const Model& model, const Tendon& t, double fraction, int n_sub,
                               double lo, double hi);

double tendon_chain_length(const Model& model, const Tendon& t);

}
