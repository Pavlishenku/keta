#pragma once
#include <vector>

namespace keta {

struct ThermalStrip {
  double z0 = 0, z1 = 0;
  double b0 = 0, b1 = 0;
  double E = 1;
};
struct TempPoint {
  double z = 0, dT = 0;
};
struct EquivalentTemperature {
  double dT_eq = 0, dTz_eq = 0;
  double zbar = 0, h = 0;
  double EA = 0, EI = 0;
};
EquivalentTemperature equivalent_temperature(const std::vector<ThermalStrip>& strips,
                                             const std::vector<TempPoint>& profile);
double thermal_eigenstress(const EquivalentTemperature& eq, const std::vector<TempPoint>& profile,
                           double z, double E, double alpha_t);
double profile_temperature(const std::vector<TempPoint>& profile, double z);

}
