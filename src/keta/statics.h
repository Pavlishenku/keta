#pragma once
#include <functional>
#include <array>
#include <map>
#include <set>

#include "keta/assembly.h"
#include "keta/hooks.h"
#include "keta/linsolve.h"

namespace keta {

struct Station {
  double x = 0;
  double N = 0, Vy = 0, Vz = 0, T = 0, My = 0, Mz = 0;
  Vec3 defl = Vec3::Zero();
  Vec3 rot = Vec3::Zero();
};

struct StressAtPoint {
  std::string point;
  double sigma = 0;
  double tau = 0;
  double von_mises = 0;
};

struct BarResult {
  Id bar = 0;
  Vec12 end_forces_local = Vec12::Zero();
  std::vector<Station> stations;
  std::vector<Vec3> soil_p;
  std::vector<double> soil_m;
};

struct Reaction {
  Id node = 0;
  Vec6 R = Vec6::Zero();
};

struct LinkResult {
  Id link = 0;
  Vec6 deformation = Vec6::Zero();
  Vec6 force = Vec6::Zero();
};

struct CaseResult {
  Id id = 0;
  std::string name;
  std::vector<Vec6> node_disp;
  std::vector<Reaction> reactions;
  std::vector<BarResult> bars;
  std::vector<ShellResult> shells;
  bool non_superposable = false;
  std::vector<LinkResult> links;
  std::vector<double> constraint_forces;
  struct SkewReaction {
    Id node = 0;
    Vec6 local = Vec6::Zero(), global = Vec6::Zero();
  };
  std::vector<SkewReaction> skew_reactions;
};

struct StaticResults {
  std::vector<CaseResult> cases;
  std::vector<CaseResult> combos;
  std::vector<AutoFixedDof> auto_fixed;
};

struct StaticOptions {
  int stations_per_bar = 11;
  const std::map<Id, std::vector<double>>* stations_abs = nullptr;
  int threads = 1;
  const SolveHooks* hooks = nullptr;
  bool forces_only = false;
  int bar_threads = 1;
  bool exact_soil_beds = true;
  int uplift_max_iterations = 0;
  const std::set<Id>* station_bars = nullptr;
  double end_station_xi = 1.0;
};

class ToleratedMechanisms {
 public:
  explicit ToleratedMechanisms(std::function<void(const std::string&)> report);
  ~ToleratedMechanisms();
  ToleratedMechanisms(const ToleratedMechanisms&) = delete;
  ToleratedMechanisms& operator=(const ToleratedMechanisms&) = delete;

 private:
  std::function<void(const std::string&)> report_;
  const std::function<void(const std::string&)>* previous_;
  bool was_active_;
};

void factorize_refusing_mechanisms(FactorCache& cache, SpMat& K, const Model& model, const DofMap& dofs);

StaticResults solve_static(const Model& model, const StaticOptions& opt = {});
StaticResults solve_static_cached(const Model& model, const StaticOptions& opt, FactorCache& cache);

struct StaticContext {
  const Model* model = nullptr;
  Assembled asm_;
  SpMat K;
  FactorCache cache;

  static StaticContext build(const Model& model, bool links_supported = false);
  CaseResult solve_case(const LoadCase& lc, const StaticOptions& opt);
  VecX solve_displacements(const CaseLoads& cl);
};

CaseResult recover_case(const Model& model, const Assembled& asm_, const CaseLoads& cl,
                        const VecX& u_free, const StaticOptions& opt, Id id,
                        const std::string& name);

void recover_bar_stations(const Model& model, const BarElement& el, const BarSpanLoads& sp,
                          const Vec12& f_end, const Vec12& u_local, const std::vector<double>& xs,
                          BarResult& out);

std::array<double, 7> beam_transfer(double alpha, double s);
Vec12 beam_column_f0(const Model& model, const BarElement& el, const BarSpanLoads& sp,
                     const Vec12& f0_linear, double N);
void recover_beam_column(const Model& model, const BarElement& el, const BarSpanLoads& sp,
                         const Vec12& f0_exact, double N, const Vec12& u_nodal,
                         const StaticOptions& opt, BarResult& br);

CaseResult combine_results(const std::vector<const CaseResult*>& sources,
                           const std::vector<double>& factors, Id id, const std::string& name);

std::vector<double> axial_field(const CaseResult& r);

std::vector<Vec3> shell_membrane_field(const CaseResult& r);

std::vector<StressAtPoint> station_stresses(const Model& model, const Bar& bar,
                                            const Station& st);

}
