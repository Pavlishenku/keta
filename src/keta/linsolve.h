#pragma once
#include <memory>

#include "keta/core.h"
#include "keta/ordering.h"
#include "keta/supernodal.h"

namespace keta {

struct Inertia {
  int n_neg = 0, n_zero = 0, n_pos = 0;
};

class FactorCache {
 public:
  int factorize(const SpMat& K);

  VecX solve(const VecX& rhs) const;
  MatX solve(const MatX& rhs) const;
  void require_spd() const;
  Inertia inertia() const;
  double min_abs_pivot() const;
  double max_abs_pivot() const;
  double min_pivot_ratio() const;
  std::pair<double, Eigen::Index> weakest_pivot() const;

  void set_reduction(const SpMat& T);
  bool reduced() const { return has_T_; }
  void invalidate() { valid_ = false; }

  struct Stats {
    int full = 0, symbolic_reused = 0, factor_reused = 0;
  };
  const Stats& stats() const { return stats_; }

 public:
  FactorCache() : ldlt_ptr_(std::make_unique<Eigen::SimplicialLDLT<SpMat, Eigen::Lower, KetaOrdering>>()) {}
  FactorCache(FactorCache&&) = default;
  FactorCache& operator=(FactorCache&&) = default;

 private:
  Eigen::SimplicialLDLT<SpMat, Eigen::Lower, KetaOrdering>& ldlt_() const { return *ldlt_ptr_; }
  std::unique_ptr<Eigen::SimplicialLDLT<SpMat, Eigen::Lower, KetaOrdering>> ldlt_ptr_;
  std::unique_ptr<SupernodalLDLT> sn_ = std::make_unique<SupernodalLDLT>();
  bool use_sn_ = false;
  VecX D_() const { return use_sn_ ? VecX(sn_->vectorD()) : VecX(ldlt_().vectorD()); }
  SpMat stored_;
  SpMat T_;
  bool has_T_ = false;
  bool valid_ = false;
  bool analyzed_ = false;
  Stats stats_;
};

}
