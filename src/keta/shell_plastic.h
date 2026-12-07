#pragma once
#include <map>
#include <string>
#include <vector>

#include "keta/fiber_hyst.h"
#include "keta/plastic_hinge.h"
#include "keta/statics.h"

namespace keta {

struct HillYield {
  double r11 = 1, r22 = 1, r33 = 1;
  double r12 = 0.5773502691896258, r13 = 0.5773502691896258, r23 = 0.5773502691896258;
  Vec3 axis1 = Vec3::Zero();
};

struct ShellPlasticOptions {
  int steps = 20;
  int max_iterations = 50;
  double tol = 1e-10;
  int layers = 40;
  double hardening = 0;
  bool plastic_transverse_shear = true;
  bool large_displacements = false;
  std::map<Id, HystFiberSection> fiber_sections;
  std::map<Id, std::vector<HystFiberSection>> fiber_sections_along;
  int fiber_points = 5;
  std::vector<HingeSpec> hinges;
  std::map<Id, HillYield> hill;
  std::map<Id, Vec3> hill_axis1;
  bool stop_at_limit = false;
  int limit_cuts = 6;
};

struct ShellLayerState {
  Vec3 sigma = Vec3::Zero();
  Vec3 eps_p = Vec3::Zero();
  Eigen::Vector2d tau = Eigen::Vector2d::Zero();
  Eigen::Vector2d gamma_p = Eigen::Vector2d::Zero();
  double alpha = 0;
};

struct ShellPlasticStep {
  double lambda = 0;
  std::vector<Vec6> node_disp;
  std::vector<Vec12> bar_end_forces;
  std::vector<Vec6> bar_basic_forces;
  int iterations = 0;
};

struct ShellPlasticResult {
  std::vector<ShellPlasticStep> steps;
  std::vector<std::vector<std::vector<ShellLayerState>>> state;
  std::vector<double> z;
  std::vector<std::vector<double>> per_shell_z;
  bool limit_reached = false;
  std::string limit_message;
};

ShellPlasticResult solve_shell_plastic(const Model& model, Id case_id, const ShellPlasticOptions& opt = {});

ShellLayerState j2_plane_stress(const ShellLayerState& committed, const Vec3& eps, double E, double nu,
                                double fy, double H, Mat3* tangent);
using Mat5 = Eigen::Matrix<double, 5, 5>;
using Vec5 = Eigen::Matrix<double, 5, 1>;
ShellLayerState j2_shell(const ShellLayerState& committed, const Vec5& eps, double E, double nu, double fy,
                         double H, Mat5* tangent);
Mat5 hill_projector(const HillYield& h, double angle);
ShellLayerState hill_shell(const ShellLayerState& committed, const Vec5& eps, double E, double nu, double fy,
                           double H, const Mat5& P, Mat5* tangent);
ShellLayerState general_shell(const ShellLayerState& committed, const Vec5& eps, const Mat5& C, double fy, double H,
                              const Mat5& P, Mat5* tangent);
Mat5 j2_projector5();

}
