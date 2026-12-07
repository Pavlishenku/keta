#pragma once
#include <vector>

#include "keta/statics.h"

namespace keta {

void rotate2(double& a, double& b, double& c, double beta);

struct TwoWaySteel {
  double x = 0, y = 0;
};
TwoWaySteel two_way_design(double sxx, double syy, double sxy, double alpha);

struct WoodArmerMoments {
  double mx_top = 0, my_top = 0;
  double mx_bot = 0, my_bot = 0;
};
WoodArmerMoments wood_armer(double mx, double my, double mxy, double alpha = kPi / 2);

std::vector<WoodArmerMoments> wood_armer_field(const CaseResult& r, double alpha = kPi / 2, double beta = 0);
std::vector<WoodArmerMoments> wood_armer_envelope(const std::vector<const CaseResult*>& results,
                                                  double alpha = kPi / 2, double beta = 0);

struct SlabCapacity {
  double mx_top = 0, my_top = 0, mx_bot = 0, my_bot = 0;
};
struct WoodArmerAssessment {
  double u_top = 0, u_bot = 0, u = 0;
  double theta_top = 0, theta_bot = 0;
};
WoodArmerAssessment wood_armer_assess(double mx, double my, double mxy, const SlabCapacity& cap,
                                      double alpha = kPi / 2);
double face_utilisation(double sxx, double syy, double sxy, double cx, double cy, double alpha,
                        double* theta = nullptr);

struct ClarkNielsenForces {
  double nx_top = 0, ny_top = 0, nx_bot = 0, ny_bot = 0;
  double fc_top = 0, fc_bot = 0;
};
ClarkNielsenForces clark_nielsen(double nx, double ny, double nxy, double mx, double my, double mxy,
                                 double z_top, double z_bot, double alpha = kPi / 2);

}
