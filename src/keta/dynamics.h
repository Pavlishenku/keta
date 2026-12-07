#pragma once
#include <map>

#include "keta/eigsolve.h"

namespace keta {

struct DampingSpec {
  enum class Kind { Modal, PerMode, Rayleigh };
  Kind kind = Kind::Modal;
  double zeta = 0.05;
  std::vector<double> per_mode;
  double alpha = 0, beta = 0;

  double zeta_for(double omega, std::size_t mode_index) const;
  static DampingSpec rayleigh_two_mode(double om1, double zeta1, double om2, double zeta2);
};

struct IntegrationScheme {
  double gamma = 0.5, beta = 0.25;
  double hht_alpha = 0.0;
  bool massless_a0_zero = false;
  static IntegrationScheme newmark_average() { return {}; }
  static IntegrationScheme newmark_linear() { return {0.5, 1.0 / 6.0, 0.0}; }
  static IntegrationScheme hht(double alpha);
};

struct TimeHistoryResults {
  double dt = 0;
  std::vector<VecX> u, v, a;
  std::vector<double> energy;
};

VecX initial_acceleration(const SpMat& M, const SpMat& K, const VecX& R, bool massless_a0_zero);

TimeHistoryResults time_integrate(const Model& model, int n_steps, double dt,
                                  const std::function<VecX(int)>& force,
                                  const DampingSpec& damping = {},
                                  const IntegrationScheme& scheme = {}, bool lumped_mass = false,
                                  const SolveHooks* hooks = nullptr);

TimeHistoryResults time_integrate_from(const Model& model, int n_steps, double dt,
                                       const std::function<VecX(int)>& force, const VecX& u0, const VecX& v0,
                                       const DampingSpec& damping = {}, const IntegrationScheme& scheme = {},
                                       bool lumped_mass = false, const SolveHooks* hooks = nullptr);

TimeHistoryResults time_history_modal(const Model& model, const ModalResults& modal, int n_steps,
                                      double dt, const std::function<VecX(int)>& force,
                                      const DampingSpec& damping = {},
                                      const IntegrationScheme& scheme = {}, const SolveHooks* hooks = nullptr);

std::function<VecX(int)> seismic_force(const Model& model, int dir,
                                       const std::vector<double>& accel, bool lumped_mass = false,
                                       bool support_coupling = true);
std::function<VecX(int)> harmonic_force(const Model& model, Id node, int comp, double amplitude,
                                        double omega, double dt);

struct HarmonicResults {
  std::vector<double> freqs_hz;
  std::vector<std::vector<Vec6>> disp_re, disp_im;
  std::vector<std::vector<Vec6>> disp_amp;
  std::vector<std::vector<BarResult>> bars_re, bars_im, bars_amp;
  std::vector<double> omegas, zetas;
};

HarmonicResults solve_harmonic(const Model& model, Id case_id, const std::vector<double>& freqs_hz,
                               const DampingSpec& damping = {}, int n_modes = 0,
                               int stations = 0, const SolveHooks* hooks = nullptr);

struct PsdResults {
  std::vector<double> freqs_hz;
  std::vector<std::vector<Vec6>> disp_psd;
  std::vector<Vec6> rms;
  std::vector<BarResult> rms_bars;
};

PsdResults solve_psd(const Model& model, Id case_id, const std::vector<double>& freqs_hz,
                     const std::vector<double>& s_alpha, const DampingSpec& damping = {},
                     int n_modes = 0, int stations = 0, const SolveHooks* hooks = nullptr);

struct ResponseSpectrum {
  enum class Kind { Table, Ec8Elastic, Ec8Design };
  Kind kind = Kind::Table;
  std::vector<std::pair<double, double>> table;
  double ag = 0;
  double S = 1.0;
  double TB = 0.15, TC = 0.4, TD = 2.0;
  double q = 1.0;
  double beta_floor = 0.2;
  double plateau = 2.5;
  double eta_fixed = 0.0;
  double table_zeta = 0.0;
  double table_correction_from = 0.0;
  double legacy_eta_branch = 0.0;

  double sa(double period, double zeta) const;
  static ResponseSpectrum ec8_elastic(double ag, double S, double TB, double TC, double TD);
  static ResponseSpectrum ec8_design(double ag, double S, double TB, double TC, double TD,
                                     double q);
};

enum class ComboRule { Srss, Cqc, TenPercent, DoubleSum, Abs, Nrl };

struct SpectrumOptions {
  int dir = 2;
  ComboRule rule = ComboRule::Cqc;
  int n_modes = 10;
  bool missing_mass = false;
  double duration = 20.0;
  int stations = 0;
  const std::map<Id, std::vector<double>>* stations_abs = nullptr;
  bool support_coupling = true;
  bool lumped_mass = false;
  Vec6 dir_vector = Vec6::Zero();
  bool legacy_inertia = false;
};

struct SpectrumResults {
  std::vector<double> frequencies_hz;
  std::vector<double> zetas;
  std::vector<double> participation;
  std::vector<std::vector<Vec6>> modal_disp;
  std::vector<Vec6> combined_disp;
  std::vector<double> modal_base_shear;
  double base_shear = 0;
  double missing_mass_shear = 0;
  std::vector<std::vector<BarResult>> modal_bars;
  std::vector<BarResult> combined_bars;
  std::vector<std::vector<Reaction>> modal_reactions;
  std::vector<Reaction> combined_reactions;
};

SpectrumResults solve_spectrum(const Model& model, const ResponseSpectrum& spectrum,
                               const DampingSpec& damping = {}, const SpectrumOptions& opt = {});

std::vector<Vec6> combine_directional_srss(const std::vector<std::vector<Vec6>>& dirs);
std::vector<Vec6> combine_directional_30pct(const std::vector<std::vector<Vec6>>& dirs);

void oscillator_step(double w, double zeta, double dt, double p0, double p1, double& u, double& v);

std::vector<double> response_spectrum_of(const std::vector<double>& accel, double dt, const std::vector<double>& periods,
                                         double zeta);

struct FloorSpectrum {
  std::vector<double> accel;
  std::vector<double> periods, sa;
};
FloorSpectrum floor_response_spectrum(const Model& model, const ModalResults& modal, Id node, int comp, int dir,
                                      const std::vector<double>& ground_accel, double dt, const DampingSpec& damping,
                                      const std::vector<double>& periods, double zeta_floor);

DampingSpec strain_energy_damping(const Model& model, const ModalResults& modal, const std::map<Id, double>& zeta_of_material,
                                  double zeta_links = 0.0);

double cqc_rho(double om_i, double om_j, double zi, double zj);
double double_sum_rho(double om_i, double om_j, double zi, double zj, double td);

}
