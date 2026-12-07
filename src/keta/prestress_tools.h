#pragma once
#include <array>
#include <optional>
#include <utility>
#include <vector>

#include "keta/model.h"

namespace keta {

struct LumpSumLoss {
  double elastic = 0, shrinkage = 0, creep = 0, relaxation = 0, viscoelastic = 0;
  double total() const { return elastic + viscoelastic; }
};
struct LumpSumOptions {
  double n = 6;
  double eps_r = -1;
  double mu0 = -1;
};
double ip2_lump_shrinkage(double rh);
double bpel_lump_shrinkage(double rh);
double bpel_mu0(double rho1000);
LumpSumLoss ip2_lump_sum(double sigma_b, double sigma_pi, double fprg, double Ep, double rh, double final_relaxation,
                         const LumpSumOptions& o = {});
LumpSumLoss bpel_lump_sum(double sigma_b, double sigma_pi, double fprg, double Ep, double rh, double rho1000,
                          const LumpSumOptions& o = {});

struct StressPlane {
  double a = 0, b = 0, c = 0;
  double at(double y, double z) const { return a + b * y + c * z; }
};
std::optional<StressPlane> plane_fit_stress(const std::vector<std::array<double, 3>>& points);
struct StressTable {
  std::vector<std::pair<double, double>> points;
  double at(double x) const;
};

std::vector<PolySegment> profile_translated(const std::vector<PolySegment>& profile, double dx);
std::vector<PolySegment> profile_mirrored(const std::vector<PolySegment>& profile, double pivot);
std::vector<PolySegment> profile_symmetric_completion(const std::vector<PolySegment>& half, double pivot);

Tendon tendon_mirrored(const Model& model, const Tendon& t, double pivot);
Tendon tendon_translated(const Model& model, const Tendon& t, double dx);
Tendon tendon_on_bars(const Model& model, const Tendon& t, const std::vector<Id>& bars, const std::vector<bool>& flips = {});

}
