#pragma once
#include <vector>

#include "keta/core.h"

namespace keta::mesh2 {

using Vec2 = Eigen::Vector2d;

struct MeshInput {
  std::vector<Vec2> outline;
  std::vector<std::vector<Vec2>> holes;
  std::vector<std::pair<Vec2, Vec2>> segments;
  std::vector<Vec2> points;
  double target_h = 0;
  double min_angle_deg = 30;
  bool allow_partial = false;
  bool refine = true;
};

struct TriMesh {
  std::vector<Vec2> nodes;
  std::vector<std::array<int, 3>> tris;
  std::vector<std::array<int, 2>> boundary_edges;
  std::vector<std::array<int, 2>> constraint_edges;
  bool refinement_complete = true;
  double area() const;
};

TriMesh triangulate(const MeshInput& in);

int locate(const TriMesh& m, const Vec2& p);

}
