#pragma once
#include "keta/heat2d.h"
#include "keta/statics.h"

namespace keta {

struct ConcreteFireLaw {
  double fc = 30e6;
  double ec1 = 0.0025;
  double ecu1 = 0.02;
  bool tension = false;

  double e_origin() const { return 3.0 * fc / (2.0 * ec1); }
  double sigma(double eps) const;
  double tangent(double eps) const;
  double secant(double eps) const;
};

struct RebarSteel {
  double diameter = 0.0;
  double area = 0.0;
  SteelClass cls = SteelClass::N;
  SteelForming forming = SteelForming::ColdWorked;
  double E = 200e9;
  double fyk = 500e6;

  double bar_area() const;
};

struct RebarLayer {
  enum class Placement { CoverSup, CoverInf, Local };
  RebarSteel steel;
  int count = 1;
  Placement placement = Placement::CoverSup;
  double cover = 0.0;
  double y = 0, z = 0;
};

struct Rebar {
  double y = 0, z = 0, area = 0;
  RebarSteel steel;
};

std::vector<Rebar> resolve_rebars(const FireSection& section,
                                  const std::vector<RebarLayer>& layers);

struct FireConcrete {
  double fck = 30e6;
  bool tension = false;
  ThermalMaterial thermal;
};

struct FireBarSpec {
  Id bar = 0;
  FireSection section;
  FireConcrete material;
  std::vector<RebarLayer> rebars;
};

struct HotFibers {
  struct Fibre {
    double y = 0, z = 0, area = 0;
    double theta = 20.0;
    double eps_th = 0.0;
    int law = 0;
    bool is_concrete = true;
  };
  std::vector<Fibre> fibres;
  std::vector<ConcreteFireLaw> concrete;
  std::vector<UniaxialLaw> steel;

  double sigma(const Fibre& f, double eps_e) const;
  double tangent(const Fibre& f, double eps_e) const;
  double secant(const Fibre& f, double eps_e) const;
  double max_rebar_temp() const;
};

HotFibers build_hot_fibers(const FireBarSpec& spec, const HeatResult& heat, int snap = -1);

struct HotSectionState {
  Id bar = 0;
  double EA = 0;
  double EIy = 0, EIz = 0;
  double yc = 0, zc = 0;
  double N_th = 0;
  double M_th_y = 0, M_th_z = 0;
  double eps_th = 0;
  double kappa_th_y = 0, kappa_th_z = 0;
  double theta_max = 0, theta_mean = 0, theta_rebar_max = 0;
  bool secant = true;
  double EIyz = 0;
  double angle = 0;
  double EIy_p = 0, EIz_p = 0;
};

HotSectionState hot_section_state(const HotFibers& fib, const Vec3& strain_plane, double yref,
                                  double zref, bool secant, bool centroid_var,
                                  bool ignore_thermal);

Vec3 section_newton(const HotFibers& fib, const Vec3& target, const Vec3& start, double yref,
                    double zref, bool ignore_thermal, int max_iter = 25, double tol = 1e-9);

enum class ModelOption { Plane, Grill, Spatial };

struct FireProblem {
  std::vector<Exposure> exposures;
  std::vector<FireBarSpec> bars;
  double duration = 60.0;
  double t_init = 20.0;
  double dt = 30.0;
  Id preload_case = 0;
  bool local = false;
  ModelOption option = ModelOption::Spatial;
};

struct FireAnalysisOptions {
  int max_iter = 500;
  int period = 5;
  bool centroid_var = true;
  bool keep_hot = false;
  bool fold_centroid_ecc = false;
  double tol = 1e-3;
  int stations_per_bar = 11;
  bool shear_cold = false;
  const std::map<Id, std::vector<double>>* stations_abs = nullptr;
  bool legacy_criterion = false;
  double legacy_tol = 5e-5;
  bool legacy_bar_one_ecc = false;
  const SolveHooks* hooks = nullptr;
};

struct FireOutcome {
  CaseResult result;
  std::vector<HotSectionState> states;
  std::vector<HeatResult> fields;
  Model hot_model;
  bool hot_kept = false;
  int iterations = 0;
  double residual = 0;
  double legacy_change = 0;
};

FireOutcome solve_fire(const Model& model, const FireProblem& problem,
                       const FireAnalysisOptions& opt = {});

}
