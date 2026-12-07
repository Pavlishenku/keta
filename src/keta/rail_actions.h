#pragma once
#include <vector>

#include "keta/influence_surface.h"

namespace keta {

double rail_phi2(double L_phi);
double rail_phi3(double L_phi);

enum class RailModel { LM71, SW0, SW2, HSLM };
double rail_traction(double loaded_length, double alpha = 1.0);
double rail_braking(double loaded_length, RailModel model, double alpha = 1.0);
double rail_nosing(double alpha = 1.0);
double rail_centrifugal_factor(double v_kmh, double L_f);
double rail_centrifugal_force(double v_kmh, double radius, double q_vertical, double L_f);

struct EccentricRail {
  double q1 = 0, q2 = 0;
  double gauge = 1.5;
  double e() const { return (q2 - q1) / (q2 + q1) * gauge / 2; }
};
EccentricRail eccentric_rail(double total, double ratio = 1.25, double gauge = 1.5);

struct LoadPatch {
  double dx = 0, dy = 0, load = 0, ax = 0, ay = 0;
};
enum class Sleeper { Monobloc, TwinBlock };
struct BallastOptions {
  double depth = 0.3;
  Sleeper sleeper = Sleeper::Monobloc;
  double sleeper_width = 0.25;
  double sleeper_length = 2.6;
  double block_width = 0.6;
  double gauge = 1.5;
  double spacing = 0.6;
  bool three_sleepers = true;
};
std::vector<LoadPatch> ballast_patches(double axle_load, const BallastOptions& o = {});
double patches_value(const InfluenceSurface& s, const std::vector<LoadPatch>& p, double rx, double ry);

}
