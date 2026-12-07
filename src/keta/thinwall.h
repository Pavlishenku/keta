#pragma once
#include <array>
#include <string>
#include <vector>

#include "keta/core.h"

namespace keta {

using Vec2 = Eigen::Vector2d;

struct WallSegment {
  int a = 0, b = 0;
  double t = 0;
  double t_b = 0;
  double thickness_at_b() const { return t_b > 0 ? t_b : t; }
  double thickness(double u) const { return t + u * (thickness_at_b() - t); }
};

struct ThinWall {
  std::vector<Vec2> nodes;
  std::vector<WallSegment> segs;
  void validate() const;
  double length(int seg) const;
};

struct WallCycle {
  std::vector<int> seg;
  std::vector<int> dir;
  double area = 0;
};

struct ThinWallProps {
  double A = 0;
  double yc = 0, zc = 0;
  double Iy = 0, Iz = 0, Iyz = 0;
  double I1 = 0, I2 = 0, phi = 0;
  double J = 0, J_open = 0, J_closed = 0;
  int n_cells = 0;
  double y_sc = 0, z_sc = 0;
  double Iw = 0;
  double Avy = 0, Avz = 0;
  double Wely = 0, Welz = 0;
};

struct WallStation {
  int seg = 0;
  double s = 0;
  double y = 0, z = 0;
  double q = 0;
  double tau = 0;
  double omega = 0;
  double sigma_w = 0;
};

ThinWallProps thinwall_props(const ThinWall& w);

std::vector<WallCycle> thinwall_cycles(const ThinWall& w);

struct TorsionFlow {
  double J = 0, J_open = 0, J_closed = 0;
  std::vector<double> q_cell;
  std::vector<double> q_seg;
  std::vector<double> tau_seg;
  std::vector<double> tau_open;
};
TorsionFlow thinwall_torsion(const ThinWall& w, double T);

std::vector<WallStation> thinwall_shear_flow(const ThinWall& w, double Vy, double Vz,
                                             int per_segment = 5);

std::vector<WallStation> thinwall_warping(const ThinWall& w, double B, int per_segment = 2);

ThinWall thinwall_from_quads(const std::vector<Vec2>& contour, const std::vector<std::array<int, 4>>& walls,
                             double snap = 0.0);
ThinWall thinwall_from_nodes(const std::vector<Vec2>& contour, const std::vector<std::vector<int>>& nodes,
                             const std::vector<std::array<int, 2>>& branches);

}
