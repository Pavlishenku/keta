#pragma once
#include <functional>
#include <vector>

#include "keta/core.h"

namespace keta::rcnl {

class TabulatedLaw {
 public:
  struct Point {
    double eps = 0, sig = 0;
    bool spline = false;
  };
  explicit TabulatedLaw(std::vector<Point> pts);
  static TabulatedLaw symmetric(const std::vector<Point>& tension);
  double sigma(double eps) const;
  double tangent(double eps) const;
  double eps_min() const { return x_.front(); }
  double eps_max() const { return x_.back(); }
  const std::vector<double>& breakpoints() const { return x_; }

 private:
  std::vector<double> x_, y_;
  std::vector<double> m2_;
  std::vector<char> seg_spline_;
};

struct Sargin {
  double fcm = 0, Ecm = 0, eps_c1 = 0, eps_cu1 = 0;
  double k() const { return 1.05 * Ecm * eps_c1 / fcm; }
  double sigma(double eps) const;
  void integrals(double eta, double& F0, double& F1) const;
};
Sargin sargin_from_fcm(double fcm);

struct Heft525 {
  double Es = 200e9, fy = 500e6, ft = 525e6, eps_su = 0.025;
  double fct_eff = 0, rho_eff = 0, Ec = 0;
  double beta_t = 0.25, delta_d = 0.8;
};
TabulatedLaw ts_steel_heft525(const Heft525& p);

struct Bar {
  double z = 0;
  double As = 0;
  const TabulatedLaw* law = nullptr;
};

class RcSection {
 public:
  RcSection(double b, double h, Sargin concrete, std::vector<Bar> bars);
  double moment(double kappa, double* eps0 = nullptr) const;
  double kappa_peak() const { return kpeak_; }
  double kappa_of(double M) const;
  std::vector<double> kink_curvatures() const;

 private:
  double axial(double eps0, double kappa) const;
  double b_, h_;
  Sargin c_;
  std::vector<Bar> bars_;
  double klim_ = 0, kpeak_ = 0;
};

class SimplySupportedRcBeam {
 public:
  SimplySupportedRcBeam(const RcSection& s, double L, double w, double a);
  double deflection(double P) const;
  double P_limit() const;
  double moment(double P, double x) const;

 private:
  double integrate(double P, double x0, double x1, double tol) const;
  const RcSection& s_;
  double L_, w_, a_;
  std::vector<double> Mk_;
};

}
