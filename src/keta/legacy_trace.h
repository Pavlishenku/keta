#pragma once
#include <array>
#include <vector>

#include "keta/model.h"

namespace keta::legacy {

struct SpatialPoint {
  Vec3 p = Vec3::Zero();
  int type = 0;
  double a = 0, b = 0;
};

struct SpatialTrace {
  std::vector<double> t;
  std::vector<Vec3> P, T;
  std::vector<int> type;
  std::vector<double> R;
  struct Stretch {
    std::size_t i = 0, j = 0;
    double h = 0;
    std::array<Vec3, 4> c{};
    Vec3 at(double u) const { return c[0] + u * (c[1] + u * (c[2] + u * c[3])); }
    Vec3 d1(double u) const { return c[1] + u * (2 * c[2] + 3 * u * c[3]); }
    Vec3 d2(double u) const { return 2 * c[2] + 6 * u * c[3]; }
  };
  std::vector<Stretch> stretches;
};

SpatialTrace legacy_spatial_trace(const std::vector<SpatialPoint>& pts, bool plane);

std::vector<Vec3> legacy_spatial_polygon(const SpatialTrace& tr, double pas, bool pretension,
                                      bool exterieur, std::vector<double>* dalpha = nullptr,
                                      std::vector<char>* free_run = nullptr);

}
