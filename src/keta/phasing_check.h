#pragma once
#include <string>
#include <vector>

#include "keta/model.h"

namespace keta {

struct PlanIssue {
  enum class Severity { Erreur, Avertissement };
  Severity severity = Severity::Erreur;
  std::size_t phase = 0;
  std::string kind;
  std::string message;
};

std::vector<PlanIssue> check_plan(const Model& model, const PhasePlan& plan);

}
