#pragma once
#include "keta/influence_surface.h"
#include "keta/traffic.h"

namespace keta {

double surface_integral_where(const InfluenceSurface& value, const InfluenceSurface& driver, int sign, double x0,
                              double x1, double y0, double y1);

struct Lm1SurfaceOptions {
  double y0 = 0, y1 = 0;
  double x0 = -1e300, x1 = 1e300;
  double lane_width = 3.0;
  int n_lanes = 0;
  Lm1Factors factors;
  double step_y = 0.05;
  bool minimise = false;
  std::vector<std::array<double, 4>> exclude;
};

struct Lm1Lane {
  int rank = 0;
  double y_start = 0;
  bool tandem = true;
  double ts_x = 0;
  double ts = 0, udl = 0;
};

struct Lm1SurfaceResult {
  double value = 0;
  std::vector<Lm1Lane> lanes;
  double remaining = 0;
};

Lm1SurfaceResult lm1_surface_extreme(const InfluenceSurface& s, const Lm1SurfaceOptions& o);
double lm1_surface_value(const InfluenceSurface& target, const InfluenceSurface& driver, const Lm1SurfaceResult& r,
                         const Lm1SurfaceOptions& o);

}
