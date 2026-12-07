#pragma once
#include <functional>

#include "keta/dynamics.h"
#include "keta/nonlinear.h"

namespace keta {

struct TimedCase {
  Id case_id = 0;
  std::function<double(double)> factor;
};

struct RuptureHistoryOptions {
  double dt = 0.01;
  int steps = 100;
  int rupture_step = 0;
  std::vector<Id> bars;
  DampingSpec damping = rayleigh_none();
  IntegrationScheme scheme;
  bool lumped_mass = false;
  bool start_static = true;

  static DampingSpec rayleigh_none() {
    DampingSpec d;
    d.kind = DampingSpec::Kind::Rayleigh;
    return d;
  }
};

struct RuptureHistoryResults {
  double dt = 0;
  int rupture_step = 0;
  std::vector<std::vector<Vec6>> u, v, a;
  std::vector<Vec6> static_intact;
  std::vector<Vec6> static_severed;
};

RuptureHistoryResults rupture_time_history(const Model& model, const std::vector<TimedCase>& loads,
                                           const RuptureHistoryOptions& opt);

CorotDynResult corot_rupture_history(const Model& model, Id case_id, const std::function<double(double)>& lam,
                                     const CorotDynOptions& opt, int rupture_step, const std::vector<Id>& bars);

}
