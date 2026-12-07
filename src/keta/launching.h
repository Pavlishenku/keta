#pragma once
#include <vector>

#include "keta/model.h"

namespace keta {

struct LaunchPath {
  enum class Kind { Straight, Circular, Helical };
  Kind kind = Kind::Straight;
  Vec3 origin = Vec3::Zero();
  double heading = 0.0;
  double radius = 0.0;
  double grade = 0.0;
};

struct LaunchPoint {
  Vec3 x = Vec3::Zero();
  Vec3 t = Vec3::UnitX();
};
LaunchPoint launch_path_point(const LaunchPath& path, double s);

struct LaunchOptions {
  int stations_per_bar = 5;
  double path_tol = 1e-6;
};

struct LaunchPosition {
  double advance = 0;
  bool stable = false;
  std::vector<double> contact_s;
  std::vector<double> reaction;
  std::vector<double> guide;
  std::vector<std::size_t> uplift;
  double front_overhang = 0, rear_overhang = 0;
  std::vector<double> moment;
};

struct LaunchPathResults {
  std::vector<LaunchPosition> positions;
  std::vector<double> m_min, m_max;
};

LaunchPathResults launch_on_path(const Model& girder, const std::vector<Id>& chain, const LaunchPath& path,
                                 const std::vector<double>& pier_abscissae, const std::vector<double>& advances,
                                 const LaunchOptions& opt = {});

}
