#pragma once
#include <array>
#include <map>
#include <memory>
#include <set>
#include <string>
#include <utility>

#include "keta/linsolve.h"
#include "keta/prestress.h"
#include "keta/soilzones.h"

namespace keta {

struct TendonPhaseForce {
  Id tendon = 0;
  double jacked_to = 0;
  double loss = 0;
  double effective = 0;
  bool bed = false;
  std::vector<std::pair<double, double>> local_loss;
};

struct PhaseResult {
  std::string name;
  double time = 0;
  CaseResult cumulated;
  CaseResult incremental;
  std::vector<TendonPhaseForce> tendons;
  std::vector<TendonPhaseForce> shell_tendons;
  struct Part {
    Id bar = 0;
    int part = 0;
    std::vector<Vec3> stations;
  };
  std::vector<Part> parts;
  std::vector<CaseResult> origins;
  CaseResult isostatic;
  std::string origins_invalid;
  struct CableState {
    Id bar = 0;
    bool active = false;
    double L0 = 0, H = 0, T1 = 0, T2 = 0;
  };
  std::vector<CableState> cables;
  CaseResult cable_rupture_peak;
  std::shared_ptr<const Model> structure;
};

struct PhasedResults {
  std::vector<PhaseResult> phases;
  int kelvin_fits = 0;
  FactorCache::Stats cache_stats;
};

class PhasedFactorCache {
 public:
  using Key = std::pair<std::vector<Id>, std::vector<Id>>;
  FactorCache& slot(const Key& key) { return slots_[key]; }
  FactorCache::Stats stats() const;
  std::size_t size() const { return slots_.size(); }
  void clear() { slots_.clear(); }

 private:
  std::map<Key, FactorCache> slots_;
};

enum class CreepEngine { Aaem, Kelvin, Legacy, Exact };

using PseImposed = std::array<int, kBedComps>;

struct PhasingOptions {
  int stations_per_bar = 11;
  CreepEngine creep_engine = CreepEngine::Exact;
  int kelvin_units = 8;
  const SolveHooks* hooks = nullptr;
  bool creep_along_bar = false;
  int creep_substeps_per_decade = 4;
  bool exact_losses = true;
  const std::map<Id, std::vector<double>>* stations_abs = nullptr;
  bool born_deformed = false;
  std::function<double(Id bar, double age_days)> modulus_at;
  bool local_losses = false;
  const SoilZoneMap* pse = nullptr;
  const std::set<Id>* legacy_creep_bars = nullptr;
  const std::set<Id>* legacy_tension_creep_bars = nullptr;
  int legacy_fibre_layout = 0;
  int threads = 1;
  bool origin_ledgers = false;
  bool keep_structures = false;
  bool legacy_cables = false;
  std::function<std::vector<Load>(const Model&, const Tendon&, double)> tendon_loads_fn;
  const std::map<Id, PseImposed>* pse_states = nullptr;
  bool modulus_every_bar = false;
  struct TendonVertices {
    std::vector<double> s;
    std::vector<Vec3> x;
    std::vector<double> chord, c;
    std::vector<Vec3> g;
  };
  std::function<TendonVertices(const Model&, const Tendon&)> tendon_vertices_fn;
  std::function<bool(std::size_t)> keep_result;
  std::function<std::vector<Load>(const Model&, const Tendon&, double)> tendon_loads_after_fn;
  double end_station_xi = 1.0;
};

CaseResult weighted_state(const PhaseResult& phase, double w_g, double w_po, double w_dp);
struct WeightingCoefficients {
  std::pair<double, double> kg{1, 1}, kpo{1, 1}, kpe{1, 1}, kpt{1, 1};
  bool total = false;
  static WeightingCoefficients bpel() { return {{1, 1}, {0.98, 1.02}, {0.80, 1.20}, {1, 1}, false}; }
  static WeightingCoefficients ec2(double r_inf, double r_sup) { return {{1, 1}, {1, 1}, {1, 1}, {r_inf, r_sup}, true}; }
};
std::pair<CaseResult, CaseResult> weighted_envelope(const PhaseResult& phase, const WeightingCoefficients& c);
CaseResult hyperstatic_prestress(const PhaseResult& phase);

bool equal_support(const Support& a, const Support& b);

PhasedResults solve_phased(const Model& model, const PhasePlan& plan,
                           const PhasingOptions& opt = {});
PhasedResults solve_phased_cached(const Model& model, const PhasePlan& plan,
                                  const PhasingOptions& opt, PhasedFactorCache& cache);

class PhasingSession {
 public:
  PhasingSession(const Model& model, const PhasingOptions& opt,
                 const std::set<Id>& active_from_start, PhasedFactorCache* cache = nullptr);
  ~PhasingSession();
  PhasingSession(PhasingSession&&) noexcept;
  PhasingSession& operator=(PhasingSession&&) noexcept;

  void run(const PhasePlan& plan);

  const std::vector<PhaseResult>& results() const;
  std::vector<PhaseResult> take_results();
  std::size_t phases_run() const;
  double time() const;

  void defer_links(const std::set<Id>& elastic, const std::set<Id>& rigid);
  void defer_parts(const std::set<std::pair<Id, int>>& later);

  std::unique_ptr<PhasingSession> fork(const Model& model, const PhasingOptions& opt) const;
  std::string fork_reject(const Model& model, const PhasingOptions& opt) const;

  const ForceProfile& force_profile(Id tendon);

  std::map<Id, PseImposed> pse_final_states() const;
  int kelvin_fits() const;
  FactorCache::Stats cache_stats() const;
  const Model& model() const;

  struct Impl;

 private:
  explicit PhasingSession(std::unique_ptr<Impl> impl);
  std::unique_ptr<Impl> impl_;
};

}
