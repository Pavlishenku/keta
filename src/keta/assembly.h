#pragma once
#include "keta/element.h"
#include "keta/shell.h"
#include "keta/continuum.h"

namespace keta {

struct CaseLoads;

struct AutoFixedDof {
  Id node = 0;
  int comp = 0;
};

struct DofMap {
  int n_nodes = 0;
  int n_free = 0;
  std::vector<int> free_ix;
  std::vector<bool> blocked;
  std::vector<AutoFixedDof> auto_fixed;

  int full(int node_ix, int comp) const { return kDofPerNode * node_ix + comp; }
  int free_of(int node_ix, int comp) const { return free_ix[static_cast<std::size_t>(full(node_ix, comp))]; }
};

struct LinkReduction {
  bool active = false;
  int n_red = 0;
  SpMat T;
  struct Expr {
    int slave = 0;
    std::vector<std::pair<int, double>> terms;
  };
  std::vector<Expr> slaves;
  SpMat reduce(const SpMat& A) const;
  VecX reduce(const VecX& f) const;
  MatX reduce(const MatX& f) const;
  VecX expand(const VecX& ur) const;
};

struct LinkElem {
  Id id = 0;
  int ni = 0, nj = 0;
  Eigen::Matrix<double, 6, 12> B = Eigen::Matrix<double, 6, 12>::Zero();
  Mat6 k = Mat6::Zero();
  Mat12 K = Mat12::Zero();
};

struct Assembled {
  std::vector<BarElement> elements;
  std::vector<ShellElem> shells;
  DofMap dofs;
  std::vector<double> spring;
  std::vector<std::pair<int, Mat6>> spring6;
  std::vector<LinkElem> links;
  LinkReduction red;
  std::vector<ContinuumKernel> continua;
};

Assembled assemble_elements(const Model& model, bool links_supported = false,
                            const std::vector<double>* prestress = nullptr);
LinkElem link_element(const Model& model, const ElasticLink& l);
bool links_have_arms(const Model& model);
void fold_link_offsets(const Model& model, const Assembled& asm_, const SpMat& K, CaseLoads& cl);

Mat12 bar_ke_assembled(const Model& model, const BarElement& el);

SpMat assemble_stiffness(const Model& model, const Assembled& asm_, bool cables_added_by_caller = false);
SpMat assemble_mass(const Model& model, const Assembled& asm_, bool lumped = false);
SpMat assemble_geometric(const Model& model, const Assembled& asm_, const std::vector<double>& N,
                         const std::vector<Vec3>* shell_n = nullptr);

struct DistSeg {
  double a = 0, b = 0;
  Vec3 qa = Vec3::Zero(), qb = Vec3::Zero();
  Vec3 ma = Vec3::Zero(), mb = Vec3::Zero();
  Vec3 qc = Vec3::Zero();

  Vec3 q_at(double u) const {
    const double l = b - a;
    if (!(l > 0)) return qa;
    const double t = u / l;
    return qa + (qb - qa) * t + 4.0 * t * (1.0 - t) * qc;
  }
};
bool has_parabolic(const std::vector<DistSeg>& segs);
void require_linear_span(const std::vector<DistSeg>& segs, const std::string& who);
struct PointAt {
  double a = 0;
  Vec3 F = Vec3::Zero(), M = Vec3::Zero();
};
struct KinkAt {
  double a = 0;
  double dux = 0;
  double theta_y = 0, theta_z = 0;
  double dvy = 0, dvz = 0, dthx = 0;
};
struct BarSpanLoads {
  std::vector<DistSeg> segs;
  std::vector<PointAt> points;
  double eps0 = 0;
  double kappa_y = 0, kappa_z = 0;
  double deps0 = 0;
  double dkappa_y = 0, dkappa_z = 0;
  std::vector<KinkAt> kinks;
  double kappa_x = 0, dkappa_x = 0;
  double c2eps0 = 0, c2kappa_y = 0, c2kappa_z = 0, c2kappa_x = 0;
};
void require_no_imposed_twist(const BarSpanLoads& sp, const std::string& who);
bool has_parabolic_strain(const BarSpanLoads& sp);
void require_linear_strain(const BarSpanLoads& sp, const std::string& who);

struct CaseLoads {
  VecX rhs;
  std::vector<std::pair<int, double>> prescribed;
  std::vector<Vec12> f0;
  std::vector<BarSpanLoads> span;
  VecX nodal_full;
  std::vector<ShellRecovery> shell_recovery;
  std::vector<Vec18> shell_f;
  VecX link_u0;
};

CaseLoads lower_case(const Model& model, const Assembled& asm_, const LoadCase& lc);
CaseLoads lower_case(const Model& model, const Assembled& asm_, const LoadCase& lc, int threads);
CaseLoads empty_case_loads(const Assembled& asm_);
void lower_load(const Model& model, const Assembled& asm_, const std::string& case_name,
                const Load& l, CaseLoads& cl);

void fold_prescribed(const Model& model, const Assembled& asm_, CaseLoads& cl);

}
