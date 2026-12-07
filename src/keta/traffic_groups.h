#pragma once
#include "keta/traffic_surface.h"

namespace keta {

using Wheels = std::vector<std::array<double, 3>>;

struct VehiclePlacement {
  double value = 0;
  double x = 0, y = 0;
  bool reversed = false;
};
struct VehicleBand {
  double y0 = -1e300, y1 = 1e300;
  bool both_directions = true;
  bool minimise = false;
};
VehiclePlacement vehicle_surface_extreme(const InfluenceSurface& s, const Wheels& w, const VehicleBand& b);
std::vector<VehiclePlacement> vehicle_surface_placements(const InfluenceSurface& s, const Wheels& w, const VehicleBand& b);

Wheels lm2_wheels(double beta_q = 1.0);
std::vector<std::pair<double, double>> annex_a_axle_lines(const std::string& name);
Wheels axle_lines_to_wheels(const std::vector<std::pair<double, double>>& lines,
                            const std::vector<std::pair<double, double>>& layout);

struct Footway {
  double y0 = 0, y1 = 0;
};
struct GroupResult {
  double value = 0;
  Lm1SurfaceResult lm1;
  double footways = 0;
  VehiclePlacement vehicle;
  int vehicle_positions_tried = 0;
};
GroupResult group_1a(const InfluenceSurface& s, const Lm1SurfaceOptions& lm1, const std::vector<Footway>& footways,
                     double q_footway = 3e3);
GroupResult group_4(const InfluenceSurface& s, double y0, double y1, double q = 5e3, bool minimise = false);
GroupResult group_5(const InfluenceSurface& s, const Wheels& vehicle, const VehicleBand& band, const Lm1SurfaceOptions& lm1,
                    double clear);

double vehicle_value(const InfluenceSurface& target, const Wheels& w, const VehiclePlacement& p);
enum class LoadGroup { Gr1a, Gr4, Gr5 };
struct GroupSpec {
  LoadGroup group = LoadGroup::Gr1a;
  Lm1SurfaceOptions lm1;
  std::vector<Footway> footways;
  double q_footway = 3e3;
  double y0 = 0, y1 = 0, q_crowd = 5e3;
  Wheels vehicle;
  VehicleBand band;
  double clear = 0;
};
GroupResult group_extreme(const InfluenceSurface& driver, const GroupSpec& g);
double group_concomitant(const InfluenceSurface& target, const InfluenceSurface& driver, const GroupResult& r,
                         const GroupSpec& g);

}
