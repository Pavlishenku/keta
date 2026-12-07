#pragma once
#include <cstdint>
#include <limits>
#include <string>

#include "keta/linsolve.h"
#include "keta/statics.h"

namespace keta {

struct ModalOptions {
  int n_modes = 10;
  bool lumped_mass = false;
  int dense_threshold = 600;
  const std::vector<double>* axial_state = nullptr;
  const SolveHooks* hooks = nullptr;
  bool support_coupling = true;
  double shift = std::numeric_limits<double>::quiet_NaN();
  int block_size = 6;
  const SpMat* stiffness = nullptr;
};

struct ModalResults {
  std::vector<double> frequencies_hz;
  std::vector<double> omegas;
  std::vector<VecX> modes_free;
  std::vector<std::vector<Vec6>> modes;
  std::vector<std::array<double, 6>> participation;
  std::vector<std::array<double, 6>> effective_mass;
  std::array<double, 6> total_mass{};
  std::vector<double> residuals;
  double shift = 0;
  int sturm_count = -1;
  std::string warning;
};

ModalResults solve_modal(const Model& model, const ModalOptions& opt = {});

double automatic_shift(const SpMat& K, const SpMat& M);

int eigenvalue_count_below(const SpMat& K, const SpMat& M, double c);

struct BucklingOptions {
  Id case_id = 0;
  int n_modes = 3;
  int dense_threshold = 600;
  const SolveHooks* hooks = nullptr;
};

struct BucklingResults {
  std::vector<double> load_factors;
  std::vector<std::vector<Vec6>> modes;
  std::vector<double> residuals;
  std::vector<double> gen_stiffness;
  std::vector<double> participation;
  double total_kg = 0;
};

BucklingResults solve_buckling(const Model& model, const BucklingOptions& opt = {});

double buckling_factor_bisection(const Model& model, Id case_id = 0, double lambda_max = 1e12,
                                 double tol_rel = 1e-9, bool exact_stability = false);

int mode_count_in_band(const Model& model, double f_lo_hz, double f_hi_hz,
                       bool lumped_mass = false);

Model apply_imperfection(const Model& model, const std::vector<Vec6>& shape, double scale);

struct PencilPair {
  double mu;
  VecX x;
  double residual;
};
struct LanczosStop {
  double tol = 1e-12;
  int check_every = 5;
  bool lazy_vectors = true;
  double accept = 1e-6;
};
std::vector<PencilPair> k_inner_lanczos(const FactorCache& Kfac, const SpMat& K, const SpMat& B,
                                        int n_wanted, int max_iters = 0, const LanczosStop* stop = nullptr);
struct BlockLanczosOptions {
  int n_wanted = 1;
  int block_size = 1;
  int max_columns = 0;
  std::uint64_t seed = 0;
  const LanczosStop* stop = nullptr;
};
std::vector<PencilPair> k_inner_block_lanczos(const FactorCache& Kfac, const SpMat& K, const SpMat& B,
                                              const BlockLanczosOptions& opt,
                                              const std::vector<VecX>& locked = {},
                                              const std::vector<VecX>& k_locked = {});
std::vector<PencilPair> dense_pencil(const SpMat& K, const SpMat& B);
double pencil_residual(const SpMat& K, const SpMat& B, double mu, const VecX& x);

VecX rigid_influence_vector(const Model& model, const DofMap& dofs, int d);
VecX ground_coupling(const Model& model, const Assembled& asm_, bool lumped, int d);
std::vector<Vec6> expand_unit_crest(const DofMap& dofs, const VecX& x);
ModalResults modal_from_pairs(const Model& model, const Assembled& asm_, const SpMat& M,
                              const std::vector<PencilPair>& pairs, int n_modes,
                              bool lumped = false, double shift = 0.0);

}

namespace keta::ltb {
double critical_uniform_moment(double L, double E, double Iz, double G, double J, double Iw);
double critical_uniform_moment_monosym(double L, double E, double Iz, double G, double J,
                                       double Iw, double beta_x);
}
