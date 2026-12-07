#pragma once
#include "keta/model.h"

namespace keta {

enum class DiagnosticKind {
  CoincidentNodes,
  ZeroLengthBar,
  IsolatedNode,
  FloatingIsland,
  DegenerateProperty,
  Mechanism,
  IndefiniteStiffness,
};
enum class Severity { Error, Warning };

struct Diagnostic {
  DiagnosticKind kind;
  Severity severity;
  std::vector<Id> nodes;
  std::vector<Id> bars;
  int dof = -1;
  std::string message;
  std::string suggestion;
};

std::vector<Diagnostic> diagnose(const Model& model, bool mechanism_probe = true,
                                 double coincident_tol = 1e-6);

}
