#pragma once
#include "keta/cable.h"
#include "keta/cable_tuning.h"

namespace keta {

struct HangerAnchor {
  double x = 0, z = 0;
};

struct FormFindSpec {
  Vec3 left = Vec3::Zero();
  Vec3 right = Vec3::Zero();
  std::vector<double> hanger_x;
  std::vector<double> hanger_load;
  double EA = 0;
  double w = 0;
  std::optional<double> target_sag;
  std::optional<double> target_H;
  int max_iterations = 80;
  double tol_rel = 1e-12;
  std::vector<HangerAnchor> hanger_deck;
};

struct FormFound {
  double H = 0;
  std::vector<Vec3> nodes;
  std::vector<double> segment_l0;
  std::vector<double> segment_v1;
  std::vector<double> segment_tmax;
  std::vector<double> hanger_tension;
  double sag = 0;
  Vec3 saddle_force_left = Vec3::Zero();
  Vec3 saddle_force_right = Vec3::Zero();
  double total_l0 = 0;
  double EA = 0, w = 0;
  int iterations = 0;
  std::vector<double> segment_h;
  std::vector<Vec3> hanger_force;
};

FormFound form_find_cable(const FormFindSpec& spec);

double form_found_elevation(const FormFound& ff, double x);

enum class SaddleRegime { Clamped, Frictionless };

struct BackstaySpec {
  Vec3 anchor = Vec3::Zero();
  SaddleRegime regime = SaddleRegime::Clamped;
  std::optional<double> back_H;
  Id anchor_node = 0;
};

struct BackstayFound {
  double H = 0;
  double l0 = 0;
  double T_saddle = 0, T_anchor = 0;
  Vec3 saddle_force = Vec3::Zero();
  Vec3 anchor_force = Vec3::Zero();
};

struct SuspensionSpec {
  FormFindSpec form;
  Id cable_material = 0, cable_section = 0;
  Id hanger_material = 0, hanger_section = 0;
  BarKind hanger_kind = BarKind::Truss;
  std::vector<Id> hanger_deck_nodes;
  Id left_node = 0, right_node = 0;
  bool fix_saddles = true;
  std::vector<Id> deck_bars;
  double plane_tol = 1e-6;
  double saddle_pos_tol = 1e-6;
  std::optional<BackstaySpec> back_left, back_right;
  Id hanger_fit_case = 0;
  double hanger_weight = 0;
};

struct SuspensionModel {
  FormFound form;
  std::vector<Id> cable_nodes;
  std::vector<Id> cable_bars;
  std::vector<Id> hanger_bars;
  std::vector<Id> deck_nodes;
  std::vector<Id> deck_bars;
  std::optional<BackstayFound> back_left, back_right;
  std::vector<Id> backstay_bars;
  std::vector<Id> anchor_nodes;
  std::vector<double> hanger_l0;
};

double hanger_unstrained_length(double length, double EA, double tension, double w_axial = 0);

SuspensionModel build_suspension(Model& model, const SuspensionSpec& spec);

struct SuspensionFlexOptions {
  int max_iterations = 40;
  double saddle_tol = 1e-8;
};

struct SuspensionFlexResult {
  SuspensionModel sm;
  Vec3 saddle_disp_left = Vec3::Zero();
  Vec3 saddle_disp_right = Vec3::Zero();
  double saddle_gap = 0;
  int iterations = 0;
};

SuspensionFlexResult build_suspension_on_towers(Model& model, const SuspensionSpec& spec,
                                                Id dead_case,
                                                const SuspensionFlexOptions& opt = {});

struct SuspensionResponse {
  double cable_H = 0;
  double cable_Tmax = 0;
  std::vector<double> segment_H;
  std::vector<double> hanger_tension;
  double deck_my_max = 0;
  double deck_my_min = 0;
  double deck_dz_min = 0;
  double deck_dz_max = 0;
  CableStaticResults raw;
  std::vector<double> backstay_H;
  std::vector<double> backstay_Tmax;
};

SuspensionResponse suspension_response(const Model& model, const SuspensionModel& sm, Id case_id,
                                       const CableStaticOptions& opt = {});

struct SuspensionDelta {
  SuspensionResponse dead;
  SuspensionResponse total;
  std::vector<double> hanger_delta;
  double cable_H_delta = 0;
  double deck_my_max_delta = 0, deck_my_min_delta = 0;
};

SuspensionDelta suspension_live_response(const Model& model, const SuspensionModel& sm,
                                         Id dead_case, Id live_case,
                                         const CableStaticOptions& opt = {});

struct UelmOptions {
  CableTuningOptions tuning;
};
struct UelmResult {
  SuspensionModel sm;
  std::vector<double> l0;
  double deviation_stage1 = 0;
  double deviation = 0;
  int iterations = 0;
  CaseResult state;
};
UelmResult solve_uelm(Model& model, const SuspensionSpec& spec, Id dead_case, const UelmOptions& opt = {});

struct CamberOptions {
  int max_iterations = 30;
  double tol_rel = 1e-9;
  CableStaticOptions statics;
};
struct CamberResults {
  std::vector<double> camber;
  std::vector<double> deviation;
  double max_deviation = 0;
  double span_scale = 0;
  int iterations = 0;
  std::vector<double> trace;
  Model cambered;
  CaseResult state;
};
CamberResults solve_deck_camber(const Model& model, Id dead_case, const std::vector<std::pair<Id, double>>& targets,
                                const CamberOptions& opt = {});

}
