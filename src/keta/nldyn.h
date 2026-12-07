#pragma once
#include <functional>
#include <memory>
#include <vector>

#include "keta/core.h"

namespace keta {

class Hysteresis {
 public:
  virtual ~Hysteresis() = default;
  virtual void trial(double d, double& f, double& kt) const = 0;
  virtual void commit(double d) = 0;
  virtual std::unique_ptr<Hysteresis> clone() const = 0;
};

class ElastoPlastic : public Hysteresis {
 public:
  ElastoPlastic(double k, double fy, double alpha = 0.0);
  void trial(double d, double& f, double& kt) const override;
  void commit(double d) override;
  std::unique_ptr<Hysteresis> clone() const override { return std::make_unique<ElastoPlastic>(*this); }

 private:
  double k_, fy_, alpha_;
  double dp_ = 0;
  double back_ = 0;
  void state(double d, double& f, double& kt, double& dp, double& back) const;
};

class Takeda : public Hysteresis {
 public:
  Takeda(double My, double phi_y, double Mu, double phi_u, double alpha);
  void trial(double d, double& f, double& kt) const override;
  void commit(double d) override;
  std::unique_ptr<Hysteresis> clone() const override { return std::make_unique<Takeda>(*this); }

 private:
  struct Pt {
    double d, f;
  };
  struct State {
    double d = 0, f = 0;
    int last_dir = 0;
    bool on_skeleton = true;
    double dmax = 0;
    Pt peak[2] = {{0, 0}, {0, 0}};
    bool yielded[2] = {false, false};
    std::vector<Pt> apex[2];
  };
  double My_, phiy_, Mu_, phiu_, alpha_, k0_, kh_;
  State st_;
  void walk(State& s, double d, double& f, double& kt) const;
  double skeleton(double d, double& kt) const;
};

double hysteresis_to_force(Hysteresis& h, double d_committed, double f_target);

struct TfpbParams {
  double Re1 = 0, Re2 = 0, Re3 = 0, mu1 = 0, mu2 = 0, mu3 = 0, d1 = 0, d2 = 0, d3 = 0;
};
struct TfpbBackbone {
  double F[6] = {0, 0, 0, 0, 0, 0};
  double u[6] = {0, 0, 0, 0, 0, 0};
};
TfpbBackbone tfpb_backbone(const TfpbParams& p);
double tfpb_displacement(const TfpbParams& p, double F_over_N);

struct NlSpring {
  int i = 0, j = -1;
  std::shared_ptr<Hysteresis> law;
};

struct NlSystem {
  MatX M, C, K;
  std::vector<NlSpring> springs;
};

struct NewmarkNlOptions {
  double gamma = 0.5, beta = 0.25;
  double dt = 0.01;
  int steps = 100;
  double tol = 1e-12;
  int max_iterations = 50;
};

struct NlHistory {
  std::vector<double> t;
  std::vector<VecX> u, v, a;
  std::vector<std::vector<double>> spring_force;
  int newton_iterations = 0;
};

NlHistory newmark_nonlinear(const NlSystem& sys, const std::function<VecX(double)>& p,
                            const NewmarkNlOptions& opt, const VecX& u0 = VecX(), const VecX& v0 = VecX());

}
