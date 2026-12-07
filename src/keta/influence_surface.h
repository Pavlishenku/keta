#pragma once
#include "keta/influence.h"

namespace keta {

struct NodeGrid {
  int nx = 0, ny = 0;
  std::vector<Id> nodes;
  std::vector<double> x, y;
  Id at(int i, int j) const;
};

NodeGrid build_node_grid(const Model& model, const std::vector<Id>& nodes, int nx, int ny,
                         double tol = 1e-9);

struct InfluenceSurface {
  int nx = 0, ny = 0;
  std::vector<double> x, y;
  std::vector<double> eta;

  double node_eta(int i, int j) const;
  double at(double px, double py) const;
  double integral_box(double x0, double x1, double y0, double y1) const;
  double integral() const;
  double integral_pos() const;
  double integral_neg() const;
  std::pair<double, double> point_extreme() const;
};

InfluenceSurface influence_surface(const Model& model, const NodeGrid& grid, const Vec3& dir,
                                   const ResponseKind& response);
InfluenceSurface influence_surface(const Model& model, const NodeGrid& grid, const Vec3& dir,
                                   const ResponseKind& response, FactorCache& cache,
                                   const SolveHooks* hooks = nullptr);

struct SurfaceExtremes {
  double max = 0, min = 0;
  double rx_max = 0, ry_max = 0;
  double rx_min = 0, ry_min = 0;
};

SurfaceExtremes patch_extreme(const InfluenceSurface& s, double a, double b, double p,
                              int steps_x = 60, int steps_y = 60);

SurfaceExtremes udl_surface_extreme(const InfluenceSurface& s, double p);

struct WheelSet {
  std::vector<std::array<double, 3>> wheels;
  WheelSet mirrored_x() const;
};

SurfaceExtremes wheel_set_extreme(const InfluenceSurface& s, const WheelSet& ws, int steps_x = 60,
                                  int steps_y = 60);

double wheel_set_value(const InfluenceSurface& s, const WheelSet& ws, double rx, double ry);

}
