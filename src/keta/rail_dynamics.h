#pragma once
#include "keta/dynamics.h"
#include "keta/influence.h"

namespace keta {

ConvoyPattern rail_hslm_a(int train);

struct RailSweepOptions {
  std::vector<double> speeds;
  DampingSpec damping;
  std::vector<std::pair<Id, int>> observe;
  double free_time = 0;
  int steps_per_period = 20;
  double max_travel = 0.5;
  const SolveHooks* hooks = nullptr;
};

struct RailSweepPoint {
  double speed = 0;
  std::vector<double> u_max, u_min, a_max;
};

struct RailSweepResult {
  std::vector<RailSweepPoint> points;
  std::vector<double> static_max, static_min;
  std::vector<double> dynamic_factor;
  std::vector<double> critical_speed;
};

RailSweepResult rail_speed_sweep(const Model& model, const ModalResults& modal, const std::vector<Id>& path_bars,
                                 const ConvoyPattern& train, const Vec3& dir, const RailSweepOptions& opt);

struct SprungAxle {
  double offset = 0;
  double m_wheel = 0;
  double m_body = 0;
  double k = 0, c = 0;
};
struct VehicleTrain {
  std::vector<SprungAxle> axles;
  double g = 9.81;
};
RailSweepResult rail_speed_sweep_vbi(const Model& model, const ModalResults& modal, const std::vector<Id>& path_bars,
                                     const VehicleTrain& train, const Vec3& dir, const RailSweepOptions& opt);

}
