#pragma once
#include <cstdint>
#include <memory>
#include <string>

#include "keta/cable.h"
#include "keta/eigsolve.h"
#include "keta/nonlinear.h"
#include "keta/phasing.h"

namespace keta {

enum class TangentSource { StaticCase, CableState, Corotational, PhasingStage };

struct TangentState {
  TangentSource source = TangentSource::StaticCase;
  Id case_id = 0;
  std::string label;
  std::uint64_t model_fingerprint = 0;
  std::shared_ptr<const Model> structure;
  std::vector<Vec6> u;
  std::vector<double> axial;
  std::vector<Vec3> shell_membrane;
  SpMat K;
  bool converged = true;
  double asymmetry = 0;
};

std::uint64_t model_fingerprint(const Model& model);

TangentState tangent_of_static_case(const Model& model, Id case_id);
TangentState tangent_of_cable_state(const Model& model, Id case_id, const CableStaticResults& state);
TangentState tangent_of_corotational(const Model& model, Id case_id, const CorotResults& state,
                                     CorotRotationMeasure measure = CorotRotationMeasure::Log);
TangentState tangent_of_phase(const Model& model, const PhaseResult& phase);

ModalResults solve_modal_on_state(const Model& model, const TangentState& tangent, ModalOptions opt = {});

BucklingResults solve_buckling_on_state(const Model& model, const TangentState& tangent,
                                        const std::vector<Load>& additional, int n_modes = 3,
                                        int dense_threshold = 600);

}
