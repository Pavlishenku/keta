#pragma once
#include <optional>
#include <vector>

#include "keta/influence.h"

namespace keta {

struct MobileVehicle {
  std::vector<std::pair<double, double>> axles;
  double occ_lo = 0, occ_hi = 0;
  double rem_lo = 0, rem_hi = 0;
  static MobileVehicle from_margins(std::vector<std::pair<double, double>> axles, double occ_back, double occ_front,
                                    double rem_back, double rem_front);
};

struct MultiVehicleResult {
  Extremes extremes;
  std::vector<double> max_r, min_r;
};
MultiVehicleResult multi_vehicle_extreme(const InfluenceLine& il, const std::vector<MobileVehicle>& vehicles,
                                         double udl = 0, int steps = 200);

class IlSignPrefix {
 public:
  explicit IlSignPrefix(const InfluenceLine& il);
  explicit IlSignPrefix(const InfluenceLine&&) = delete;
  std::pair<double, double> integrals(double a, double b) const;
 private:
  const InfluenceLine& il_;
  std::vector<double> x_;
  std::vector<double> cpos_, cneg_;
  double part(std::size_t k, double a, double b, bool pos) const;
};

}
