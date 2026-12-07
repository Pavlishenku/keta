#pragma once
#include <functional>
#include <string>
#include <vector>

#include "keta/fiber.h"

namespace keta {
using Vec2 = Eigen::Vector2d;
}

namespace keta::contour {

struct Law {
  std::function<double(double)> sigma, tangent;
  std::vector<double> kinks;
};
struct Disc {
  Vec2 centre = Vec2::Zero();
  double area = 0;
};
struct Response {
  Vec3 R = Vec3::Zero();
  Mat3 K = Mat3::Zero();
};
Law concrete_law(const UniaxialLaw& law, const std::string& who);

Response response(const std::vector<std::vector<Vec2>>& rings, const std::vector<Disc>& discs, const Law& law,
                  const Vec3& e);

}
