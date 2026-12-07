#pragma once
#include <array>
#include <complex>
#include <vector>

#include "keta/wind.h"

namespace keta {

enum class SpectrumForm { EN1991, VonKarman };

double reduced_spectrum(SpectrumForm form, int component, double f);
double auto_spectrum(SpectrumForm form, int component, double n, double U, double sigma, double L);

struct TurbulenceModel {
  WindProfile profile;
  SpectrumForm form = SpectrumForm::EN1991;
  double rv = 0.75, rw = 0.5;
  double lv = 0.25, lw = 1.0 / 12.0;
  std::array<std::array<double, 2>, 3> C = {{{10, 10}, {6.5, 6.5}, {3, 3}}};
  double length_scale_u(double z) const;
};

struct WindPoint {
  double y = 0, z = 0;
  double U = 0;
  std::array<double, 3> sigma{};
  std::array<double, 3> L{};
};
WindPoint wind_point(const TurbulenceModel& m, double y, double z);

double davenport_coherence(double n, double dy, double dz, double Uj, double Uk, double Cy, double Cz);

Eigen::MatrixXd cross_spectral_matrix(const TurbulenceModel& m, const std::vector<WindPoint>& pts, double n);

std::complex<double> theodorsen_exact(double K);
std::complex<double> sears_function(double K);
struct Admittance {
  enum class Kind { QuasiSteady, Sears, Liepmann, Table } kind = Kind::QuasiSteady;
  std::vector<std::pair<double, double>> table;
  double chi2(double K) const;
  double chi2_at(double n, double B, double U) const;
};

}
