#pragma once
#include <array>
#include <map>
#include <memory>
#include <optional>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include "keta/hooks.h"
#include "keta/section_exact.h"
#include "keta/statics.h"

namespace keta {

enum class MeshResolution { Coarse, Standard, Fine };
int target_elements(MeshResolution r);

std::vector<std::vector<Vec2>> section_rings(const Section& s);

struct ShearExtreme {
  double tau_max = 0;
  Vec2 tau_max_at = Vec2::Zero();
  double vm_max = 0;
  Vec2 vm_max_at = Vec2::Zero();
};

struct StationStress {
  double sig_min = 0, sig_max = 0;
  Vec2 sig_min_at = Vec2::Zero(), sig_max_at = Vec2::Zero();
  std::optional<ShearExtreme> shear;
  bool has_shear() const { return shear.has_value(); }
};

struct BarStress {
  Id bar = 0;
  std::vector<StationStress> stations;
};

struct CaseStress {
  Id id = 0;
  std::string name;
  std::vector<BarStress> bars;
};

struct StressFallback {
  enum class Reason { NoGeometry, SolveFailed };
  Id section = 0;
  Reason reason = Reason::NoGeometry;
  std::string message;
  friend bool operator==(const StressFallback&, const StressFallback&) = default;
};

struct StressResults {
  std::vector<CaseStress> cases;
  std::vector<CaseStress> combos;
  std::vector<StressFallback> fallback_sections;
};

struct SectionStressEntry {
  std::vector<Vec2> nodes;
  std::vector<std::array<int, 6>> elements;
  std::array<std::vector<Vec3>, 6> unit;
  std::vector<int> candidates;
  std::shared_ptr<const ExactSection> solved;
  Vec3 combine(int k, const std::array<double, 6>& a) const;

  struct CandidateTable {
    std::vector<Vec2> loc;
    std::vector<double> sN, sMy, sMz;
    std::vector<double> tyVy, tyVz, tyT;
    std::vector<double> tzVy, tzVz, tzT;
  } table;
  bool separable = false;
};

class SectionEngineCache {
 public:
  struct Stats {
    int builds = 0, reuses = 0;
  };
  const Stats& stats() const { return stats_; }
  std::size_t size() const { return map_.size(); }

 private:
  friend class SectionStressEngine;
  using Ring = std::vector<std::pair<double, double>>;
  using Key = std::tuple<std::vector<Ring>, double, int, const void*>;
  std::map<Key, std::shared_ptr<const SectionStressEntry>> map_;
  Stats stats_;
};

class SectionStressEngine {
 public:
  static SectionStressEngine build(const Model& model, MeshResolution res,
                                   SectionEngineCache& cache, const SolveHooks* hooks = nullptr);
  static SectionStressEngine build(const Model& model, MeshResolution res = MeshResolution::Standard);

  const std::vector<StressFallback>& fallback_sections() const { return fallback_; }
  const SectionStressEntry* entry(Id section, double nu) const;
  std::vector<Eigen::Vector4d> nodal_field(Id section, double nu, const std::array<double, 6>& a) const;
  std::optional<StressState> point_stress(Id section, double nu, const std::array<double, 6>& a,
                                          const Vec2& yz) const;

 private:
  std::map<std::pair<Id, double>, std::shared_ptr<const SectionStressEntry>> entries_;
  std::vector<StressFallback> fallback_;
};

std::array<double, 6> station_actions(const Station& st);

StressResults recover_stress_results(const Model& model, const StaticResults& results,
                                     const SectionStressEngine& engine, int threads = 0);

struct StationStressEnv {
  double sig_min = 0, sig_max = 0, tau_max = 0, vm_max = 0;
  int sig_min_src = 0, sig_max_src = 0, tau_max_src = 0, vm_max_src = 0;
  bool has_shear = false;
};
struct BarStressEnv {
  Id bar = 0;
  std::vector<StationStressEnv> stations;
};
struct StressEnvelope {
  std::string name;
  bool sources_are_combos = false;
  std::vector<Id> source_ids;
  std::vector<BarStressEnv> bars;
};
StressEnvelope stress_envelope(const StressResults& stress, const std::string& name = "");

}
