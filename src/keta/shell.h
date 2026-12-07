#pragma once
#include <array>
#include <optional>

#include "keta/model.h"

namespace keta {

using Vec18 = Eigen::Matrix<double, 18, 1>;
using Mat18 = Eigen::Matrix<double, 18, 18>;

inline constexpr double kShellDrillStab = 1.0;
inline constexpr double kShellShearCorrection = 5.0 / 6.0;
inline constexpr double kShellNearParallelTol = 1e-6;
inline constexpr double kShellAreaDegenTol = 1e-12;

Mat3 plane_frame(const Vec3& normal, const std::optional<Vec3>& local_x = std::nullopt);

Mat3 facet_frame(const std::array<Vec3, 3>& p,
                 const std::optional<Vec3>& local_x = std::nullopt);

void principal2(double a, double b, double c, double& p1, double& p2, double& theta);

struct ShellResultants {
  double nx = 0, ny = 0, nxy = 0;
  double mx = 0, my = 0, mxy = 0;
  double qx = 0, qy = 0;
  double m1 = 0, m2 = 0, m_theta = 0;
  double n1 = 0, n2 = 0, n_theta = 0;
  void recompute_principals();
};

struct ShellNlOps {
  std::vector<Eigen::Matrix<double, 3, 9>> bm;
  std::vector<Eigen::Matrix<double, 2, 9>> bs;
  std::vector<double> w, tp;
  Eigen::Matrix<double, 3, 9> bb;
  Eigen::Matrix<double, 9, 9> k_drill, k_shear;
  std::array<int, 9> mem_idx{}, bend_idx{};
  Mat18 T;
  Mat18 te = Mat18::Identity(), k_bed = Mat18::Zero();
  bool offset = false;
  double area = 0, t = 0;
  struct Ply {
    double z0 = -0.5, z1 = 0.5;
    Eigen::Matrix<double, 5, 5> C = Eigen::Matrix<double, 5, 5>::Zero();
  };
  std::vector<Ply> plies;
  bool laminate = false;
};

class ShellElement {
 public:
  ShellElement(const std::array<Vec3, 3>& coords, double t, double E, double nu,
               const std::optional<Vec3>& local_x = std::nullopt, const ShellEnrich& enrich = {});
  const ShellEnrich& enrichment() const { return en_; }

  const Mat18& ke() const { return ke_; }
  double area() const { return area_; }
  double thickness() const { return t_; }
  const Mat3& R() const { return r_; }
  Mat18 local_transform() const;
  Vec3 strain_at(const Vec18& d_global, const std::array<double, 3>& l, double z) const;
  Vec3 normal() const { return r_.row(2); }
  const std::array<Vec3, 3>& coords() const { return coords_; }

  Mat18 me(double rho, bool lumped = false) const;

  Mat18 kg(double nx, double ny, double nxy) const;

  Vec18 pressure_load_global(const Vec3& q) const;
  Vec18 pressure_load_normal(double p) const;
  Vec18 hydrostatic_load(double gamma, const Vec3& x0, const Vec3& down, double side) const;
  Vec18 pressure_load_projected(const Vec3& q) const;
  Vec18 self_weight_load(double rho, const Vec3& g) const;
  Vec18 thermal_load(const Vec3& eps0, const Vec3& kappa0) const;

  ShellResultants recover(const Vec18& d_global, const Vec3& eps0 = Vec3::Zero(),
                          const Vec3& kappa0 = Vec3::Zero()) const;

  ShellNlOps nl_ops() const;

 private:
  std::array<Vec3, 3> coords_;
  double t_ = 0, area_ = 0;
  Mat3 r_ = Mat3::Identity();
  Mat18 ke_ = Mat18::Zero();
  Eigen::Matrix<double, 3, 9> bm_;
  Eigen::Matrix<double, 3, 9> bb_;
  Eigen::Matrix<double, 2, 9> bsc_;
  Eigen::Matrix<double, 2, 3> gw_;
  Mat3 dm_ = Mat3::Zero(), db_ = Mat3::Zero();
  double ks_coef_ = 0;
  ShellEnrich en_;
  double tc_ = 0;
  Eigen::Matrix2d gs_ = Eigen::Matrix2d::Identity();
  Mat18 te_ = Mat18::Identity();
  std::array<double, 3> tcorner_{};
  std::array<std::array<double, 2>, 3> xy_{};
  double G_ = 0;
  double gd_ = 0;
  bool lam_ = false;
  Mat3 lam_A_ = Mat3::Zero(), lam_B_ = Mat3::Zero(), lam_D_ = Mat3::Zero();
};

struct ShellElem {
  std::size_t index = 0;
  Id id = 0;
  Id slab = 0;
  std::array<int, 3> nodes{};
  double rho = 0;
  double alpha = 0;
  ShellElement el;
};

std::vector<ShellElem> shell_elems(const Model& model);

struct ShellRecovery {
  Vec3 eps0 = Vec3::Zero();
  Vec3 kappa0 = Vec3::Zero();
  Vec18 dstar = Vec18::Zero();
  bool any() const { return eps0.squaredNorm() > 0 || kappa0.squaredNorm() > 0 || dstar.squaredNorm() > 0; }
};

struct ShellResult {
  Id shell = 0;
  Id slab = 0;
  ShellResultants r;
};

std::vector<Id> nodes_on_segment(const Model& model, const Vec3& a, const Vec3& b,
                                 double tol);

std::vector<Id> add_line_support(Model& model, const Vec3& a, const Vec3& b,
                                 const std::array<bool, 6>& fixed, double tol);

}
