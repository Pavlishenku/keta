#pragma once
#include "keta/model.h"

namespace keta {

struct VariableAction {
  Id case_id = 0;
  std::string name;
  double psi0 = 0.7, psi1 = 0.5, psi2 = 0.3;
  double gamma_q = 1.5;
};
struct PermanentAction {
  Id case_id = 0;
  double gamma_sup = 1.35, gamma_inf = 1.0;
};

struct Ec0Options {
  bool use_610ab = false;
  double xi = 0.85;
};

VariableAction traffic_gr1a(Id case_id);
VariableAction wind_action(Id case_id);
VariableAction thermal_action(Id case_id);
VariableAction snow_action(Id case_id);

std::vector<Id> generate_uls(Model& model, const std::vector<PermanentAction>& G,
                             const std::vector<VariableAction>& Q, const Ec0Options& opt = {});
std::vector<Id> generate_sls_characteristic(Model& model, const std::vector<PermanentAction>& G,
                                            const std::vector<VariableAction>& Q);
std::vector<Id> generate_sls_frequent(Model& model, const std::vector<PermanentAction>& G,
                                      const std::vector<VariableAction>& Q);
std::vector<Id> generate_sls_quasi_permanent(Model& model, const std::vector<PermanentAction>& G,
                                             const std::vector<VariableAction>& Q);

}
