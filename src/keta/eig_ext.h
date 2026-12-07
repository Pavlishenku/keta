#pragma once
#include "keta/eigsolve.h"

namespace keta {

enum class EigMethod { InverseIteration = 1, Subspace = 2 };

std::vector<PencilPair> inverse_iteration(const FactorCache& Kfac, const SpMat& K, const SpMat& B,
                                          int n_wanted, int max_iters = 2000,
                                          double tol = 1e-12);

struct BucklingCteVarOptions {
  int dense_threshold = 600;
  EigMethod method = EigMethod::Subspace;
  bool tension_stiffening = false;
  bool uniform_var_if_zero = false;
  int max_iters = 2000;
};

struct BucklingCteVar {
  std::vector<double> load_factors;
  std::vector<std::vector<Vec6>> modes;
  std::vector<double> residuals;
  std::vector<double> N_cte, N_var;
  Inertia cte_inertia;
  std::vector<double> gen_stiffness;
  std::vector<double> participation;
  double total_kg = 0;
};

BucklingCteVar solve_buckling_cte_var(const Model& model, Id case_cte_id, Id case_var_id,
                                      int n_modes = 2, const BucklingCteVarOptions& opt = {});

BucklingCteVar solve_buckling_cte_var_fields(const Model& model, const std::vector<double>& N_cte,
                                             const std::vector<double>& N_var, int n_modes = 2,
                                             const BucklingCteVarOptions& opt = {});

struct BucklingCteVarBisectOptions {
  double lambda_max = 1e12;
  double tol_rel = 1e-9;
  bool exact_stability = false;
  bool tension_stiffening = false;
  bool uniform_var_if_zero = false;
};

double buckling_cte_var_bisection(const Model& model, Id case_cte_id, Id case_var_id,
                                  const BucklingCteVarBisectOptions& opt = {});
double buckling_cte_var_bisection_fields(const Model& model, const std::vector<double>& N_cte,
                                         const std::vector<double>& N_var,
                                         const BucklingCteVarBisectOptions& opt = {});

struct ModalExtOptions : ModalOptions {
  EigMethod method = EigMethod::Subspace;
  int max_iters = 2000;
};

ModalResults solve_modal_method(const Model& model, const ModalExtOptions& opt = {});

struct ModalFrequencyResults {
  ModalResults modal;
  double cutoff_hz = 0;
  int expected_count = 0;
  bool complete = true;
  std::string warning;
};

ModalFrequencyResults solve_modal_frequency(const Model& model, double f_cutoff_hz,
                                            const ModalExtOptions& opt = {});

struct ModalRatioResults {
  ModalResults modal;
  std::array<double, 6> reached_pct{};
  std::vector<std::array<double, 6>> cumulative_pct;
  std::array<bool, 6> has_mass{};
  int n_modes = 0;
  bool target_reached = false;
  std::string warning;
};

ModalRatioResults solve_modal_ratio(const Model& model, double target_pct, int nm_increment = 10,
                                    const ModalExtOptions& opt = {});

}
