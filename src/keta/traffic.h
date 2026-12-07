#pragma once
#include "keta/influence.h"

namespace keta {

struct LaneDivision {
  int n_lanes = 0;
  double lane_width = 0;
  double remaining = 0;
};
LaneDivision en_lane_division(double carriageway_width);

struct Lm1Factors {
  double aQ[3] = {1, 1, 1};
  double aq1 = 1, aq_other = 1;
  static Lm1Factors class1();
  static Lm1Factors class2();
};
ConvoyPattern lm1_tandem(int rank, const Lm1Factors& f = {});
double lm1_udl(int rank, double lane_width, const Lm1Factors& f = {});
ConvoyPattern lm2_axle(double beta_q = 1.0, bool french_na = false);
double lm4_crowd(double lane_width);

Extremes lm1_lane_extreme(const InfluenceLine& il, int rank, double lane_width,
                          const Lm1Factors& f = {}, int steps = 500);

double fasc61_a_of_l(double loaded_length);
double fasc61_a1(int bridge_class, int n_loaded_lanes);
double fasc61_a2(int bridge_class, double lane_width);
double fasc61_a_lane_load(double loaded_length, int bridge_class, double lane_width);

ConvoyPattern fasc61_bc();
ConvoyPattern fasc61_bt();
ConvoyPattern fasc61_mc120();
double fasc61_delta(double element_length, double permanent_load, double max_axle_load);

}

namespace keta {
ConvoyPattern rail_lm71(double alpha = 1.0);
ConvoyPattern rail_sw0(double alpha = 1.0);
ConvoyPattern rail_sw2();
double rail_unloaded_train();
ConvoyPattern rail_hslm_b(int n_axles, double spacing);
}
