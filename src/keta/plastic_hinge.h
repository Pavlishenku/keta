#pragma once
#include <optional>
#include <utility>
#include <vector>

#include "keta/statics.h"

namespace keta {

struct BilinearHinge {
  double k1 = 0;
  double My = 0;
  double k2 = 0;
};

struct InteractionSurface {
  std::vector<Vec3> facets;
  static InteractionSurface from_vertices(const std::vector<std::pair<double, double>>& v);
  static InteractionSurface diamond(double Npl_tension, double Npl_compression, double Mpl);
};

struct NMHinge {
  double kN = 0, kM = 0;
  InteractionSurface surface;
  Eigen::Matrix2d H = Eigen::Matrix2d::Zero();
};

struct HingeSpec {
  Id bar = 0;
  int end = 0;
  int axis = 1;
  BilinearHinge law;
  std::optional<NMHinge> nm;
};

struct HingeState {
  double theta = 0;
  double theta_p = 0;
  double M = 0;
  double delta = 0, delta_p = 0;
  double N = 0;
  bool plastic = false;
};

struct HingePushoverPoint {
  double lambda = 0;
  std::vector<Vec6> node_disp;
  std::vector<HingeState> hinges;
};

struct HingePushoverResult {
  std::vector<HingePushoverPoint> points;
  std::vector<double> events;
  std::vector<double> permanent_events;
  HingePushoverPoint permanent;
};

struct HingePushoverOptions {
  std::optional<Id> permanent_case;
  bool second_order = false;
  int substeps = 20;
};

HingePushoverResult hinge_pushover(const Model& model, Id case_id, const std::vector<HingeSpec>& hinges,
                                   const std::vector<double>& lambdas, const HingePushoverOptions& opt = {});

}
