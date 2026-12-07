#pragma once
#include <vector>

#include "keta/influence.h"

namespace keta {

struct ServiceTrain {
  int number = 0;
  double mass_t = 0;
  double v_max_kmh = 0;
  ConvoyPattern pattern;
  double total_load() const;
  double length() const;
};
ServiceTrain annex_d_train(int number);

enum class RailFatigueMix { Standard, Heavy250, Light };
struct RailMixEntry {
  int train = 0;
  int per_day = 0;
  double tonnage_mt = 0;
};
std::vector<RailMixEntry> annex_d_mix(RailFatigueMix mix);
double annex_d_mix_tonnage(RailFatigueMix mix);

double rail_n0_lower(double L_phi);
std::pair<double, double> rail_real_train_increments(double v_ms, double L_phi, double n0);
double rail_fatigue_dynamic_factor(double v_ms, double L_phi, double n0);

}
