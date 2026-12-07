#pragma once
#include <optional>
#include <string>
#include <vector>

#include "keta/core.h"

namespace keta {

std::vector<Vec3> filleted_polygon(const std::vector<Vec3>& corners, const std::vector<double>& radii,
                                   int segments = 256);

struct PolygonInertia {
  double A = 0, yc = 0, zc = 0;
  double Iy = 0, Iz = 0, Iyz = 0;
  double I1 = 0, I2 = 0, alpha = 0;
};
PolygonInertia polygon_inertia(const std::vector<Vec3>& ring);

std::vector<Vec3> outline_angle(double h, double t, double r1, double r2, int segments = 256);
std::vector<Vec3> outline_inp(double h, double b, double tw, double tf, double r1, double r2,
                              double slope = 0.14, int segments = 256);
std::vector<Vec3> outline_upe(double h, double b, double tw, double tf, double r, int segments = 256);

std::optional<std::vector<Vec3>> profile_outline(const std::string& designation);

}
