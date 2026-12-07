#pragma once
#include "keta/model.h"

namespace keta {

using Mat6 = Eigen::Matrix<double, 6, 6>;

inline constexpr int kTaperedGauss = 16;

enum class TaperLaw {
  LinY,
  LinZ,
  Para,
};

struct TaperedVar {
  TaperLaw law = TaperLaw::LinY;
  SectionProps orig;
  SectionProps mid;
  SectionProps ext;
};

SectionProps tapered_props_at(const TaperedVar& var, double t);
std::function<SectionProps(double)> tapered_props_law(const TaperedVar& var);

Vec6 tapered_compliance(const TaperedVar& var, const Material& mat, double t);

Mat6 tapered_flexibility(const TaperedVar& var, const Material& mat, double L,
                         int gauss = kTaperedGauss);

Mat6 tapered_end_stiffness(const TaperedVar& var, const Material& mat, double L,
                           int gauss = kTaperedGauss);

Mat12 tapered_ke(const TaperedVar& var, const Material& mat, double L,
                 int gauss = kTaperedGauss);

struct TaperedSpanLoad {
  enum class Kind {
    Udl,
    Linear,
    Point,
  };
  Kind kind = Kind::Udl;
  Vec3 qa = Vec3::Zero();
  Vec3 qb = Vec3::Zero();
  Vec3 ma = Vec3::Zero();
  double a = 0.0;
  double b = -1.0;

  static TaperedSpanLoad udl(const Vec3& q, double a = 0, double b = -1);
  static TaperedSpanLoad linear(const Vec3& qa, const Vec3& qb, double a = 0, double b = -1);
  static TaperedSpanLoad point(double a, const Vec3& F, const Vec3& M = Vec3::Zero());
};

struct SpanResultant {
  Vec3 F = Vec3::Zero();
  Vec3 M = Vec3::Zero();
};
SpanResultant tapered_reduce_loads(const std::vector<TaperedSpanLoad>& loads, double L, double s0,
                                   double s1, double x, bool open_at_s1 = false);

Vec12 tapered_f0(const TaperedVar& var, const Material& mat, double L,
                 const std::vector<TaperedSpanLoad>& loads, int gauss = kTaperedGauss);

Vec12 tapered_f0_udl(const TaperedVar& var, const Material& mat, double L, const Vec3& q,
                     double a = 0, double b = -1, int gauss = kTaperedGauss);
Vec12 tapered_f0_linear(const TaperedVar& var, const Material& mat, double L, const Vec3& qa,
                        const Vec3& qb, double a = 0, double b = -1, int gauss = kTaperedGauss);
Vec12 tapered_f0_strain(const TaperedVar& var, const Material& mat, double L, const Vec3& ea,
                        const Vec3& eb, int gauss = kTaperedGauss);
Vec12 tapered_f0_point(const TaperedVar& var, const Material& mat, double L, double a,
                       const Vec3& F, const Vec3& M = Vec3::Zero(), int gauss = kTaperedGauss);

struct TaperedStation {
  double x = 0;
  double N = 0, Vy = 0, Vz = 0, T = 0, My = 0, Mz = 0;
  Vec3 defl = Vec3::Zero();
};

std::vector<TaperedStation> tapered_stations(const TaperedVar& var, const Material& mat, double L,
                                             const std::vector<TaperedSpanLoad>& loads,
                                             const Vec12& f_end_local, const Vec12& u_local,
                                             int n_stations);

struct SpecialLimits {
  std::array<double, 6> cap{};
  bool any() const;
  void validate() const;
};

std::array<double, 6> special_demands(const Vec12& f_local);

std::array<double, 6> special_ratios(const SpecialLimits& lim, const Vec12& f_local);

Vec12 special_clamp(const SpecialLimits& lim, const Vec12& f_local);

std::array<double, 12> special_dof_scales(const SpecialLimits& lim, const Vec12& f_local);
Mat12 special_secant_stiffness(const Mat12& k_local, const std::array<double, 12>& scales);

double special_overshoot(const SpecialLimits& lim, const Vec12& f_local);

void install_tapered(Model& model, Id bar, const TaperedVar& var);

}
