#pragma once
#include "keta/hooks.h"
#include <map>

#include "keta/fiber.h"
#include "keta/drying.h"
#include "keta/errors.h"
#include "keta/fiber_hyst.h"
#include "keta/statics.h"

namespace keta {

class NonConvergence : public ConvergenceError {
 public:
  using ConvergenceError::ConvergenceError;
};

struct FiberFrameOptions {
  std::map<Id, FiberSection> sections;
  int n_ip = 5;
  int load_steps = 10;
  int max_global_iter = 40;
  int max_element_iter = 30;
  int max_backtracks = 12;
  double tol_force = 1e-9;
  double tol_element = 1e-11;
  double tangent_floor = 1e-6;
  const SolveHooks* hooks = nullptr;
};

struct FiberStation {
  double x = 0;
  double weight = 0;
  double N = 0;
  double My = 0;
  double eps0 = 0;
  double kappa = 0;
};

struct FiberBarState {
  Id bar = 0;
  bool fiber = false;
  Vec3 q = Vec3::Zero();
  std::vector<FiberStation> stations;
};

struct FiberFrameResult {
  std::vector<Vec3> node_disp;
  std::vector<FiberBarState> bars;
  int steps = 0;
  int iterations = 0;
  double lambda = 1.0;
};

FiberFrameResult solve_fiber_frame(const Model& model, Id case_id,
                                   const FiberFrameOptions& opt);

void gauss_lobatto01(int n, std::vector<double>& x, std::vector<double>& w);

struct FiberFrame3DOptions {
  std::map<Id, HystFiberSection> sections;
  int n_ip = 5;
  bool corotational = false;

  enum class Control { Load, Displacement, ArcLength };
  Control control = Control::Load;

  int load_steps = 10;

  Id ctrl_node = 0;
  int ctrl_comp = 2;
  std::vector<double> ctrl_targets;
  int steps_per_leg = 10;

  double dl0 = 0.01;
  int max_steps = 60;
  int max_arc_iterations = 20;
  int max_cuts = 8;
  double stop_lambda = 0;
  double stop_disp_inf = 0;

  int max_global_iter = 40;
  int max_element_iter = 30;
  int max_backtracks = 12;
  double tol_force = 1e-9;
  double tol_element = 1e-11;
  double tangent_floor = 1e-6;

  struct Stage {
    std::vector<Id> activate;
    Id case_id = 0;
    int load_steps = 1;
    double duration = 0;
    int time_steps = 1;
    double activation_age = 0;
  };
  std::vector<Stage> stages;
  std::map<Id, DryingSection> drying;
  const SolveHooks* hooks = nullptr;
};

struct FiberStation3D {
  double x = 0, weight = 0;
  double N = 0, My = 0, Mz = 0;
  double eps0 = 0, kappa_y = 0, kappa_z = 0;
};

struct FiberBarState3D {
  Id bar = 0;
  bool fiber = false;
  Vec6 q = Vec6::Zero();
  std::vector<FiberStation3D> stations;
};

struct FiberTracePoint {
  double lambda = 0;
  double u_ctrl = 0;
  std::vector<Vec6> node_disp;
};

struct FiberFrame3DResult {
  std::vector<Vec6> node_disp;
  std::vector<FiberBarState3D> bars;
  std::vector<FiberTracePoint> trace;
  int steps = 0;
  int iterations = 0;
  double lambda = 0;
  std::vector<std::size_t> stage_end;
  std::vector<double> trace_time;
  std::map<Id, std::vector<double>> humidity;
};

FiberFrame3DResult solve_fiber_frame3d(const Model& model, Id case_id,
                                       const FiberFrame3DOptions& opt);

}
