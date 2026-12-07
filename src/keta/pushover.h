#pragma once
#include <functional>
#include <vector>

namespace keta {

struct N2Result {
  double T = 0, Se = 0, Sde = 0, Ry = 0, mu = 0, Sdp = 0, Sp = 0;
};
N2Result n2_performance_point(double Sdy, double Sy, const std::function<double(double)>& Se, double TC);

struct CapacityPoint {
  double Sd = 0, Sa = 0;
};
struct Atc40Result {
  double beta_eff = 0, SRA = 0, SRV = 0;
  double Sdy = 0, Say = 0, Sdp = 0, Sap = 0;
};
enum class Atc40Behaviour { A, B, C };
Atc40Result atc40_performance_point(const std::vector<CapacityPoint>& capacity, double CA, double CV, double g,
                                    Atc40Behaviour type = Atc40Behaviour::A);

}
