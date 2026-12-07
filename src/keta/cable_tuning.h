#pragma once
#include <limits>
#include <vector>

#include "keta/cable.h"

namespace keta {

struct TuningTarget {
  enum class Kind { Displacement, Reaction, BarForce, LinkForce, CableTension };
  enum class Mode { Equal, AtMost, AtLeast, Fit };
  Kind kind = Kind::Displacement;
  Id id = 0;
  int comp = 0;
  int station = 0;
  double value = 0;
  Mode mode = Mode::Equal;
  double weight = 1;
};

struct TuningUnknown {
  Id case_id = 0;
  double lower = -std::numeric_limits<double>::infinity();
  double upper = std::numeric_limits<double>::infinity();
  double cost = 0;
  double ref = 0;
  enum class Kind { CableLength, BarShortening };
  Kind kind = Kind::CableLength;
};

struct TuningResult {
  std::vector<double> x;
  std::vector<double> achieved;
  MatX influence;
  std::vector<double> base;
  CaseResult state;
  int iterations = 0;
};

Id add_unit_prestress_case(Model& m, Id bar, double P = 1.0, const std::string& name = "");

TuningResult tune_linear(const Model& model, const std::vector<Id>& base_cases,
                         const std::vector<TuningUnknown>& unknowns, const std::vector<TuningTarget>& targets);

struct CableTuningOptions {
  double tol = 1e-9;
  int max_iter = 50;
  CableStaticOptions statics;
  bool large_displacements = false;
  int substeps = 1;
};
TuningResult tune_cables(const Model& model, Id case_id, const std::vector<TuningUnknown>& cables,
                         const std::vector<TuningTarget>& targets, const CableTuningOptions& opt = {});

double target_value(const Model& model, const CaseResult& r, const TuningTarget& t);

}
