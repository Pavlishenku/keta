#pragma once
#include <functional>
#include <memory>

#include "keta/nldyn.h"
#include "keta/statics.h"

namespace keta {

struct LinkDevice {
  Id link = 0;
  int comp = 0;
  std::shared_ptr<Hysteresis> law;
  double C = 0, alpha = 1, v_lin = 1e-4;
};
std::shared_ptr<Hysteresis> lrb_law(double k1, double Qd, double k2);
std::shared_ptr<Hysteresis> fps_law(double W, double R, double mu, double dy = 1e-3);
std::shared_ptr<Hysteresis> elastic_law(const LinkLaw& l);

struct NlExcitation {
  std::vector<std::pair<Id, std::function<double(double)>>> cases;
  int ground_dir = -1;
  std::function<double(double)> ground_accel;
};

struct ModelNlDynOptions {
  double dt = 0.01;
  int steps = 100;
  double gamma = 0.5, beta = 0.25;
  double tol = 1e-10;
  int max_iterations = 50;
  double rayleigh_a = 0, rayleigh_b = 0;
  bool lumped_mass = false;
  std::vector<std::pair<Id, int>> observe;
};

struct ModelNlDynResult {
  std::vector<double> t;
  std::vector<std::vector<double>> u;
  std::vector<std::vector<double>> device_force;
  std::vector<std::vector<double>> device_deform;
  std::vector<double> device_work;
  double input_work = 0, kinetic = 0, strain = 0, rayleigh_work = 0;
  int newton_iterations = 0;
};

ModelNlDynResult newmark_model(const Model& model, const std::vector<LinkDevice>& devices, const NlExcitation& load,
                               const ModelNlDynOptions& opt);

}
