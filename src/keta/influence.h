#pragma once
#include "keta/statics.h"

namespace keta {

struct PathStation {
  Id bar = 0;
  double x_local = 0;
  double s = 0;
};
struct LoadPath {
  std::vector<PathStation> stations;
  double length = 0;
};
LoadPath build_path(const Model& model, const std::vector<Id>& bars, int n_per_bar = 11);

struct ResponseKind {
  enum class What { Displacement, Reaction, BarForce, BarDisplacement };
  What what = What::Displacement;
  Id node = 0;
  int comp = 0;
  Id bar = 0;
  double x = 0;
  static ResponseKind displacement(Id node, int comp);
  static ResponseKind reaction(Id node, int comp);
  static ResponseKind bar_force(Id bar, double x, int comp);
  static ResponseKind bar_displacement(Id bar, double x, int comp);
};

struct InfluenceLine {
  std::vector<double> s;
  std::vector<double> eta;
  std::vector<double> dl, dr;
  bool cubic() const { return dl.size() == s.size() && dr.size() == s.size(); }
  double on(std::size_t i, double x) const;
  double at(double x) const;
  double integral(double a, double b) const;
  double integral_pos() const;
  double integral_neg() const;
  std::pair<double, double> point_extreme() const;
};

class IlPrefix {
 public:
  explicit IlPrefix(const InfluenceLine& il);
  explicit IlPrefix(const InfluenceLine&&) = delete;
  double integral(double a, double b) const;
  double prefix_in(std::size_t lo, double q) const;
  double total() const { return cum_.empty() ? 0.0 : cum_.back(); }
 private:
  double prefix_at(double q) const;
  const InfluenceLine& il_;
  std::vector<double> cum_;
};

InfluenceLine influence_line(const Model& model, const LoadPath& path, const Vec3& dir,
                             const ResponseKind& response);
InfluenceLine influence_line(const Model& model, const LoadPath& path, const Vec3& dir,
                             const ResponseKind& response, FactorCache& cache,
                             const SolveHooks* hooks = nullptr);

double extract_response(const Model& model, const Assembled& asm_, const CaseLoads& cl,
                        const VecX& u, const ResponseKind& response);
void extract_bar_displacements(const Model& model, const Assembled& asm_, const CaseLoads& cl,
                               const VecX& u, Id bar, const std::vector<const ResponseKind*>& rs,
                               std::vector<double>& out);

std::vector<int> response_dofs(const Model& model, const Assembled& asm_, const ResponseKind& r);

std::vector<double> unit_load_sweep(const Model& model, const std::vector<Load>& unit,
                                    const ResponseKind& response, FactorCache& fac,
                                    const SolveHooks* hooks = nullptr);

struct ConvoyPattern {
  std::vector<std::pair<double, double>> axles;
  std::vector<std::array<double, 3>> segments;
  ConvoyPattern mirrored() const;
};

struct Extremes {
  double max = 0, min = 0;
  double r_max = 0, r_min = 0;
};
Extremes convoy_extreme(const InfluenceLine& il, const ConvoyPattern& convoy, int steps = 500);
Extremes udl_extreme(const InfluenceLine& il, double q);

}

namespace keta {
std::function<VecX(int)> moving_convoy_force(const Model& model, const LoadPath& path,
                                             const ConvoyPattern& convoy, const Vec3& dir,
                                             double speed, double dt);
double convoy_position_accel(double r0, double v0, double a, double t);
std::function<VecX(int)> moving_convoy_force_accel(const Model& model, const LoadPath& path,
                                                   const ConvoyPattern& convoy, const Vec3& dir, double r0,
                                                   double v0, double a, double dt);
}
