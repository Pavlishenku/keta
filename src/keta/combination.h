#pragma once
#include "keta/envelope.h"

namespace keta {

enum class ActionKind { Permanent, Settlement, Variable };
struct CombAction {
  Id case_id = 0;
  std::string name;
  ActionKind kind = ActionKind::Variable;
  double gamma_sup = 1.5, gamma_inf = 0.0;
  double psi0 = 0.7, psi1 = 0.5, psi2 = 0.3;
  std::string exclusive;
  bool may_lead = true;
};
struct CombinationRules {
  double gamma_G_sup = 1.35, gamma_G_inf = 1.0;
  double gamma_set_sup = 1.2, gamma_set_inf = 0.0;
  double xi = 0.85;
  bool eq610ab = false;
  static CombinationRules en_recommended() { return {}; }
};
enum class LimitState { ULS, SLS_characteristic, SLS_frequent, SLS_quasi_permanent };
struct CombTerm {
  Id case_id = 0;
  double factor = 0;
};
struct CombinationExtreme {
  double value = 0;
  std::vector<CombTerm> terms;
  std::string label;
};
CombinationExtreme combination_extreme(const std::vector<double>& effects, const std::vector<CombAction>& actions,
                                       const CombinationRules& rules, LimitState ls, bool maximise);

struct CombinationEnvelope {
  EnvelopeBound lo, hi;
  std::vector<CombinationExtreme> combinations;
};
CombinationEnvelope combination_envelope(const std::vector<const CaseResult*>& results, const std::vector<CombAction>& actions,
                                         const CombinationRules& rules, LimitState ls);

}
