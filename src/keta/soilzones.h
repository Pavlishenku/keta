#pragma once
#include <array>
#include <map>

#include "keta/statics.h"

namespace keta {

struct SoilZone {
  double kfx = 0, kfy = 0, kfz = 0, kmx = 0;
  double xl_end = 0;
};

struct SoilPlastic {
  bool pos = false, neg = false;
  double ffx = 0, ffy = 0, ffz = 0, fmx = 0;

  bool bilateral() const { return pos == neg; }
  bool has_cap() const { return ffx > 0 || ffy > 0 || ffz > 0 || fmx > 0; }
  bool nonlinear() const { return !bilateral() || has_cap(); }
};

struct BarSoil {
  std::vector<SoilZone> zones;
  std::optional<SoilPlastic> plastic;
};

using SoilZoneMap = std::map<Id, BarSoil>;

inline constexpr int kBedComps = 4;
inline constexpr int kBedFx = 0, kBedMx = 1, kBedFy = 2, kBedFz = 3;

struct BedSegment {
  double x0 = 0, x1 = 0;
  std::array<double, kBedComps> k{};
  int zone = 0;
  double length() const { return x1 - x0; }
};

std::vector<BedSegment> resolve_zones(const std::vector<SoilZone>& zones, double L);

Mat12 bed_matrix(const std::vector<BedSegment>& segs, double L);
Mat12 zoned_bed_matrix(const std::vector<SoilZone>& zones, double L);

Mat12 zoned_bed_matrix_nodal(const BarElement& el, const std::vector<SoilZone>& zones);

void validate_soil_zones(const Model& model, const SoilZoneMap& soil);

enum class BedState { Elastic, Capped, Inactive };

struct BedSegState {
  double x0 = 0, x1 = 0;
  std::array<BedState, kBedComps> state{};
  std::array<double, kBedComps> p_mean{};
  std::array<double, kBedComps> r_mean{};
};

struct PseBarSoil {
  Id bar = 0;
  bool bedded = false;
  std::vector<Vec3> soil_p;
  std::vector<double> soil_m;
  Vec3 total_force_local = Vec3::Zero();
  double total_torque_local = 0;
  Vec3 total_force_global = Vec3::Zero();
  std::vector<BedSegState> segments;
};

struct PseCaseResult {
  CaseResult result;
  std::vector<PseBarSoil> soil;
  int iterations = 1;
  bool plastic = false;
};

struct PseResults {
  std::vector<PseCaseResult> cases;
  std::vector<CaseResult> combos;
};

struct PseOptions {
  int sub_per_zone = 10;
  int max_iterations = 50;
  double tol = 1e-8;
  bool exact = true;
};

PseResults solve_static_pse(const Model& model, const SoilZoneMap& soil,
                            const StaticOptions& opt = {}, const PseOptions& pse = {});

}
