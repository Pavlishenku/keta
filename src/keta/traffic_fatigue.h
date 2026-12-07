#pragma once
#include <vector>

#include "keta/influence.h"

namespace keta {

std::vector<double> turning_points(const std::vector<double>& series);

struct RainflowCycle {
  double range = 0;
  double mean = 0;
  double count = 0;
};
std::vector<RainflowCycle> rainflow(const std::vector<double>& series);

struct EffectHistory {
  std::vector<double> r;
  std::vector<double> effect;
  double max() const;
  double min() const;
};
double convoy_effect_at(const InfluenceLine& il, const IlPrefix& prefix, const ConvoyPattern& convoy, double r);
EffectHistory convoy_history(const InfluenceLine& il, const ConvoyPattern& convoy, int steps = 500);
EffectHistory convoy_history_exact(const InfluenceLine& il, const ConvoyPattern& convoy, int per_interval = -1);

ConvoyPattern flm1_tandem(int lane);
double flm1_udl(int lane, double lane_width);
ConvoyPattern flm2_lorry(int i);
ConvoyPattern flm3_vehicle();
ConvoyPattern flm3_double(double gap = 40.0);
enum class FatigueTraffic { LongDistance, MediumDistance, Local };
ConvoyPattern flm4_lorry(int i);
double flm4_share(int i, FatigueTraffic t);

}
