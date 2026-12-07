#pragma once
#include "keta/dynamics.h"

namespace keta {

struct WindProfile {
  double vb = 26.0;
  double z0 = 0.05;
  double zmin = 2.0;
  double rho = 1.225;
  double co = 1.0;
  double kI = 1.0;

  double kr() const { return 0.19 * std::pow(z0 / 0.05, 0.07); }
  double vm(double z) const;
  double iv(double z) const;
  double qp(double z) const;
};

struct AeroSection {
  double B = 1.0;
  double cd = 1.0, cl = 0.0, cm = 0.0;
  double dcl = 0.0, dcm = 0.0;
};

LoadCase mean_wind_case(const Model& model, const WindProfile& wind, const AeroSection& aero,
                        const Vec3& wind_dir, Id case_id, const std::string& name);

double vortex_critical_speed(double natural_freq, double width, double strouhal = 0.18);
double scruton_number(double mass_per_length, double damping_ratio, double rho, double width);
double vortex_amplitude_ratio(double strouhal, double scruton, double K = 0.13, double Kw = 0.6,
                              double clat = 0.7);

struct BuffetingOptions {
  double U = 30.0;
  double Iu = 0.15;
  double Lu = 100.0;
  double rho = 1.225;
  double coherence_c = 10.0;
  bool von_karman = false;
  int n_freq = 200;
  double gust_duration = 600.0;
};

double u_spectrum(double n, const BuffetingOptions& o);

struct BuffetingModeResult {
  double sigma_q = 0;
  double peak_factor = 0;
  double nu = 0;
};
struct BuffetingResults {
  std::vector<BuffetingModeResult> modes;
  std::vector<Vec6> rms_disp;
  std::vector<Vec6> peak_disp;
};

BuffetingResults spectral_buffeting(const Model& model, const ModalResults& modal,
                                    const AeroSection& aero, const Vec3& wind_dir,
                                    const DampingSpec& damping, const BuffetingOptions& opt);

struct FlutterSection {
  double m = 0;
  double I = 0;
  double S = 0;
  double b = 0;
  double a = 0;
  double omega_h = 0;
  double omega_a = 0;
  double zeta_h = 0, zeta_a = 0;
  double rho = 1.225;
};

struct FlutterResult {
  double U_flutter = 0;
  double omega_flutter = 0;
  bool found = false;
};

std::complex<double> theodorsen_c(double k);

FlutterResult flutter_speed(const FlutterSection& s, double u_min, double u_max, int n_sweep = 60);

}
