#pragma once
#include <functional>

#include "keta/fire.h"
#include "keta/hooks.h"

namespace keta {

struct ThermalMaterial {
  enum class Conductivity { Constant, Ec2, FrNaNormal, FrNaBhp };
  enum class DensityLaw { Ec2, Constant };

  Aggregate aggregate = Aggregate::Siliceous;
  double uu = 0.0;
  Conductivity cond = Conductivity::Ec2;
  double lambda_const = 1.6;
  double lambda_alpha = 1.0;
  double emissivity = 0.7;
  double rho20 = 2300.0;
  DensityLaw rho_law = DensityLaw::Ec2;
  double c_const = 0.0;

  double lambda(double theta_c) const;
  double cp(double theta_c) const;
  double rho(double theta_c) const;
  double rho_cp(double theta_c) const { return rho(theta_c) * cp(theta_c); }
  std::vector<std::pair<double, double>> lambda_table, cp_table, enthalpy_table;
  double enthalpy(double theta_c) const;
  double step_capacity(double t0, double t1) const;

  static ThermalMaterial ec2_an_normal();
  static ThermalMaterial ec2_an_bhp();
  static ThermalMaterial constant_props(double lambda, double rho, double cp,
                                        double emissivity = 0.7);
};

struct Exposure {
  enum class Kind {
    Standard,
    Hydrocarbon,
    Hcm,
    Adiabatic,
    ConstantGas,
    GasTable,
    WallTable
  };
  Kind kind = Kind::Standard;
  double temp = 20.0;
  std::vector<std::pair<double, double>> table;
  double protection = 0.0;
  bool user_convection = false;
  double alpha_c_user = 25.0;

  bool adiabatic() const { return kind == Kind::Adiabatic; }
  bool dirichlet() const { return kind == Kind::WallTable; }
  double gas_temp(double t_minutes) const;
  double alpha_c(double t_wall_c) const;
  std::vector<std::pair<double, double>> convection_table;
};

struct FireSection {
  enum class Kind { Slab, Rectangle, Perimeter };
  Kind kind = Kind::Slab;

  double thickness = 0.0;
  double width = 1.0;

  int expo_vy = -1;
  int expo_wy = -1;
  int expo_vz = -1;
  int expo_wz = -1;

  std::vector<Vec3> polygon;
  std::vector<int> seg_exposure;

  double maille = 0.01;

  double min_dimension() const;
  void validate() const;
};

struct HeatCell {
  double y = 0, z = 0;
  double area = 0;
};

struct HeatGrid {
  double hy = 0, hz = 0;
  int ny = 0, nz = 0;
  double y0 = 0, z0 = 0;
  std::vector<int> index;
  std::vector<HeatCell> cells;

  int at(int iy, int iz) const;
  int locate(double y, double z) const;
};

struct HeatResult {
  HeatGrid grid;
  std::vector<double> times;
  std::vector<std::vector<double>> T;

  int snap(int i) const;
  const std::vector<double>& field(int i = -1) const;
  double T_at(double y, double z, int i = -1) const;
  double mean_temp(int i = -1) const;
  double max_temp(int i = -1) const;
};

struct HeatOptions {
  double duration = 60.0;
  double t_init = 20.0;
  double dt = 30.0;
  std::vector<double> snapshots;
  int max_cells = 2000000;
  std::function<double(double, double)> t_initial;
  const SolveHooks* hooks = nullptr;
};

HeatResult solve_heat2d(const FireSection& section, const ThermalMaterial& mat,
                        const std::vector<Exposure>& exposures, const HeatOptions& opt = {});

}
