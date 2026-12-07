#pragma once
#include <vector>

#include "keta/influence_surface.h"
#include "keta/mesh2d.h"

namespace keta {

class ScatteredSurface {
 public:
  ScatteredSurface(const std::vector<mesh2::Vec2>& points, const std::vector<double>& values);
  double at(double x, double y) const;
  double integral() const;
  double integral_pos() const;
  double integral_neg() const;
  const mesh2::TriMesh& mesh() const { return mesh_; }
  double xmin() const { return lo_.x(); }
  double xmax() const { return hi_.x(); }
  double ymin() const { return lo_.y(); }
  double ymax() const { return hi_.y(); }

 private:
  mesh2::TriMesh mesh_;
  std::vector<double> eta_;
  mesh2::Vec2 lo_, hi_;
  int gx_ = 1, gy_ = 1;
  double cw_ = 1, ch_ = 1;
  std::vector<std::vector<int>> cells_;
  double clipped(int sign) const;
};

ScatteredSurface influence_surface_scattered(const Model& model, const std::vector<Id>& nodes, const Vec3& dir,
                                             const ResponseKind& response);

double wheel_set_value(const ScatteredSurface& s, const WheelSet& ws, double rx, double ry);
SurfaceExtremes wheel_set_extreme(const ScatteredSurface& s, const WheelSet& ws, int steps_x = 60, int steps_y = 60);

}
