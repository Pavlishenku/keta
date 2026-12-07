#pragma once
#include <functional>
#include <vector>

#include "keta/eigsolve.h"

namespace keta {

enum class FootbridgeClass { I = 1, II = 2, III = 3, IV = 4 };
enum class PedestrianDirection { Vertical, Longitudinal, Lateral };

double setra_equivalent_pedestrians(double n, double xi, bool very_dense);

int setra_frequency_range(double f_hz, PedestrianDirection dir);

int setra_comfort_range(double accel, PedestrianDirection dir);
inline constexpr double kSetraLockInAccel = 0.10;

double setra_psi(double f_hz, PedestrianDirection dir, int harmonic = 1);

double setra_pedestrian_force(PedestrianDirection dir, int harmonic = 1);

double setra_crowd_density(FootbridgeClass cls, int load_case);

std::vector<int> setra_load_cases(FootbridgeClass cls, int range);

inline double setra_pedestrian_mass(double density) { return 70.0 * density; }

struct SetraSurfaceLoad {
  double density = 0;
  double pedestrians = 0;
  double equivalent = 0;
  double force = 0;
  double psi = 0;
  double amplitude = 0;
  double load_frequency = 0;
};
SetraSurfaceLoad setra_surface_load(FootbridgeClass cls, int load_case, PedestrianDirection dir, double f_hz,
                                    double xi, double area);

struct PedestrianModeLoad {
  std::vector<Id> bars;
  double q = 0;
  int comp = 2;
  bool sign_cancelled = false;
};

LoadCase pedestrian_mode_load_case(const Model& model, const ModalResults& modal, int mode,
                                   const PedestrianModeLoad& load, Id case_id = 0);

std::function<VecX(int)> pedestrian_modal_force(const Model& model, const ModalResults& modal, int mode,
                                                const PedestrianModeLoad& load, double f_hz, double dt);

double fourier_factor(double t, double a0, const std::vector<double>& a_cos, const std::vector<double>& b_sin,
                      double period);
std::vector<double> fourier_load_factors(double a0, const std::vector<double>& a_cos,
                                         const std::vector<double>& b_sin, double period, double dt, int nsteps);

std::vector<double> high_frequency_filtered_damping(const std::vector<double>& freqs_hz,
                                                    const std::vector<double>& xi, double f_c, double d_c);

}
