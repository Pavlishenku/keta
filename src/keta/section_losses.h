#pragma once
#include "keta/contour_integrals.h"
#include "keta/ec2_section.h"

namespace keta::ec2 {

struct FibreStress {
  double y = 0, z = 0, stress = 0;
};

struct PassiveSteel {
  double omega = 0;
  bool displace_concrete = false;
};
using DisplacedDisc = contour::Disc;
std::vector<DisplacedDisc> displaced_concrete(const RcPolySection& s, const PassiveSteel& bars = {});
bool in_concrete(const RcPolySection& s, const std::vector<DisplacedDisc>& discs, const Vec2& p);
struct PrestressServiceState {
  std::vector<double> tendon_stress, concrete_stress;
  std::vector<double> point_stress;
  FibreStress fibre_max, fibre_min;
  std::vector<double> bar_stress;
  StrainPlane plane;
  bool decompressed = false;
};
PrestressServiceState prestress_service_state(const RcPolySection& s, double Ecm,
                                              const Vec3& sustained = Vec3::Zero(),
                                              const std::vector<Vec2>& points = {},
                                              const PassiveSteel& bars = {});

struct TendonLoss {
  double stress = 0;
  double elastic_shortening = 0;
  double creep = 0, shrinkage = 0, relaxation = 0;
  double total = 0;
  double eps_p0_after = 0;
};

struct LossState {
  double Ecm = 0;
  double phi = 0;
  double eps_cs = 0;
  std::vector<double> relaxation;
  Vec3 sustained = Vec3::Zero();
  PassiveSteel bars;
  double ageing = 0.8;
  double relaxation_share = 0.8;
};
std::vector<TendonLoss> prestress_losses(const RcPolySection& s, const LossState& state);

struct StressPlane {
  double s0 = 0, sz = 0, sy = 0;
  double at(double y, double z) const { return s0 + sz * z + sy * y; }
};
struct SectionLosses {
  std::vector<TendonLoss> tendons, bars;
  StressPlane concrete_change;
};
SectionLosses section_losses(const RcPolySection& s, const LossState& state);

double sequential_tensioning_factor(int n_tendons);

RcPolySection after_losses(const RcPolySection& s, const std::vector<TendonLoss>& losses);
RcPolySection after_losses(const RcPolySection& s, const SectionLosses& losses);

struct LossLaws {
  ConcreteTime concrete;
  double Ecm = 0;
  double fpk = 1860e6;
  int relaxation_class = 2;
  double rho1000 = 2.5;
  double t0 = 28.0;
  Vec3 sustained = Vec3::Zero();
  PassiveSteel bars;
};
struct LossAtAge {
  double age = 0;
  std::vector<TendonLoss> losses;
  std::vector<TendonLoss> bars;
};
std::vector<LossAtAge> prestress_loss_history(const RcPolySection& s, const LossLaws& laws,
                                              const std::vector<double>& ages);

}
