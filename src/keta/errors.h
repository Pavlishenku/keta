#pragma once

#include <optional>
#include <string>
#include <utility>

#include "keta/core.h"

namespace keta {

class MechanismError : public Error {
 public:
  explicit MechanismError(std::string msg, std::optional<Id> node = std::nullopt,
                          std::optional<int> dof = std::nullopt)
      : Error(std::move(msg)), node(node), dof(dof) {}
  std::optional<Id> node;
  std::optional<int> dof;
};

struct ConvergenceCriterion {
  std::string name;
  double value = 0;
  std::string unit;
};

class ConvergenceError : public Error {
 public:
  explicit ConvergenceError(std::string msg, std::optional<int> iterations = std::nullopt,
                            std::optional<double> residual = std::nullopt,
                            std::optional<double> load_factor = std::nullopt,
                            std::optional<ConvergenceCriterion> criterion = std::nullopt)
      : Error(std::move(msg)),
        iterations(iterations),
        residual(residual),
        load_factor(load_factor),
        criterion(std::move(criterion)) {}
  std::optional<int> iterations;
  std::optional<double> residual;
  std::optional<double> load_factor;
  std::optional<ConvergenceCriterion> criterion;
};

[[noreturn]] inline void fail_mechanism(const std::string& msg, std::optional<Id> node = std::nullopt,
                                        std::optional<int> dof = std::nullopt) {
  throw MechanismError(msg, node, dof);
}
inline void require_regular(bool cond, const std::string& msg) {
  if (!cond) throw MechanismError(msg);
}

[[noreturn]] inline void fail_convergence(const std::string& msg, std::optional<int> iterations = std::nullopt,
                                          std::optional<double> residual = std::nullopt,
                                          std::optional<double> load_factor = std::nullopt,
                                          std::optional<ConvergenceCriterion> criterion = std::nullopt) {
  throw ConvergenceError(msg, iterations, residual, load_factor, std::move(criterion));
}
inline void require_converged(bool cond, const std::string& msg, std::optional<int> iterations = std::nullopt,
                              std::optional<double> residual = std::nullopt,
                              std::optional<double> load_factor = std::nullopt) {
  if (!cond) throw ConvergenceError(msg, iterations, residual, load_factor);
}

}
