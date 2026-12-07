#pragma once
#include <functional>
#include <optional>
#include <vector>

#include "keta/influence.h"

namespace keta {

class IntensityLaw {
 public:
  static IntensityLaw constant(double c);
  static IntensityLaw tabulated(std::vector<std::pair<double, double>> points);
  static IntensityLaw sqrt_law(double a);
  static IntensityLaw power(double b, double p);
  static IntensityLaw log_law(double b, double c);
  static IntensityLaw custom(std::function<double(double)> f);
  IntensityLaw& bounds(std::optional<double> l_min, std::optional<double> l_max, std::optional<double> max_total);
  double at(double loaded_length) const;

 private:
  std::function<double(double)> shape_;
  std::optional<double> l_min_, l_max_, max_total_;
};

struct LoadedZone {
  double a = 0, b = 0;
  double area = 0;
};
std::vector<LoadedZone> sign_zones(const InfluenceLine& il, int sign);

struct IntensityExtreme {
  double value = 0;
  double loaded_length = 0;
  std::vector<int> zones;
};
IntensityExtreme intensity_udl_extreme(const InfluenceLine& il, const IntensityLaw& law, int sign);

}
