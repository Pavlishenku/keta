#pragma once
#include "keta/shell.h"

namespace keta {

struct ProfilePoint {
  double s = 0, z = 0;
  bool flat = false;
  double lambda = 0.5;
};
std::vector<Vec3> tendon_polyline(const std::vector<Eigen::Vector2d>& plan,
                                  const std::vector<ProfilePoint>& profile, int per_segment = 16);

std::vector<std::pair<double, double>> shell_tendon_forces(const ShellTendon& t);

std::vector<std::pair<std::size_t, Vec18>> shell_tendon_loads(const Model& model,
                                                              const std::vector<ShellElem>& shells,
                                                              const ShellTendon& t, double factor);

double shell_tendon_mean_force(const ShellTendon& t);

double shell_tendon_mean_strain(const Model& model, const std::vector<ShellElem>& shells, const ShellTendon& t,
                                const std::vector<Vec6>& node_disp);

}
