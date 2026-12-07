#pragma once
#include "keta/section_losses.h"

namespace keta::ec2 {

PrestressServiceState cracked_service_state(const RcPolySection& s, double Ecm,
                                            const Vec3& sustained = Vec3::Zero(),
                                            const std::vector<Vec2>& points = {},
                                            const PassiveSteel& bars = {});

PrestressServiceState nonlinear_service_state(const RcPolySection& s, const UniaxialLaw& concrete,
                                              const Vec3& sustained = Vec3::Zero(),
                                              const std::vector<Vec2>& points = {},
                                              const PassiveSteel& bars = {});

struct MaterialPart {
  std::vector<std::vector<Vec2>> rings;
  UniaxialLaw law;
};
struct PointSteel {
  double y = 0, z = 0, A = 0;
  UniaxialLaw law;
  double eps0 = 0;
};
struct CompositeSection {
  std::vector<MaterialPart> parts;
  std::vector<PointSteel> steels;
};
Vec3 composite_resultants(const CompositeSection& s, const StrainPlane& plane);
struct CompositeState {
  StrainPlane plane;
  std::vector<Vec3> part_resultants;
  std::vector<double> steel_stress;
};
CompositeState composite_state(const CompositeSection& s, const Vec3& action);

}
