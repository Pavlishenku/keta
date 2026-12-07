#pragma once
#include <limits>
#include <memory>

#include "keta/hinge_law.h"
#include "keta/statics.h"

namespace keta {

using HingeLawFamilyRef = std::shared_ptr<const HingeLawFamily>;

struct LinkLawOptions {
  int stations_per_bar = 11;
  int max_iter = 200;
};
struct LinkLawResult {
  CaseResult result;
  int iterations = 0;
};
LinkLawResult solve_static_link_laws(const Model& model, Id case_id, const LinkLawOptions& opt = {});

class LinkLawCore {
 public:
  struct Comp {
    std::size_t link = 0;
    int c = 0;
    std::vector<std::pair<int, double>> bfree;
    std::vector<std::pair<int, double>> bfull;
  };
  LinkLawCore(const Model& model, const std::vector<std::pair<std::size_t, int>>& extra = {},
              bool allow_softening = false);
  const std::vector<Comp>& comps() const { return comps_; }
  int n_free() const { return asm_.dofs.n_free; }
  CaseLoads lower(const LoadCase& lc) const;
  std::vector<double> d0(const CaseLoads& cl) const;
  int solve(const VecX& rhs, const std::vector<double>& d0, const std::vector<const LinkLaw*>& laws, VecX& v,
            int max_iter = 200) const;
  double deformation(std::size_t j, const VecX& v, const std::vector<double>& d0) const;
  CaseResult recover(const CaseLoads& cl, const VecX& v, const std::vector<double>& F, int stations, Id id,
                     const std::string& name) const;
  const SpMat& K() const { return K_; }
  const Assembled& assembled() const { return asm_; }

 private:
  Model w_;
  Assembled asm_;
  SpMat K_;
  std::vector<Comp> comps_;
};

struct LinkHingeFamily {
  Id link = 0;
  int comp = 5;
  HingeLawFamilyRef family;
  int axial_comp = 0;
};
struct LinkPathOptions {
  Id ctrl_node = 0;
  int ctrl_comp = 0;
  std::vector<double> targets;
  int steps_per_leg = 20;
  int max_iter = 50;
  int max_cuts = 10;
  double tol = 1e-10;
  Id dead_case = 0;
  std::vector<LinkHingeFamily> families;
  int arc_steps = 0;
  double arc_length = 0;
  double arc_psi = 0;
  double arc_stop_ctrl = std::numeric_limits<double>::quiet_NaN();
  int arc_first_sign = 1;
};
struct LinkPathPoint {
  double lambda = 0, u_ctrl = 0;
  std::vector<double> d, F;
};
struct LinkPathResult {
  std::vector<LinkPathPoint> trace;
  std::vector<Vec6> node_disp;
  int iterations = 0;
};
LinkPathResult solve_link_laws_path(const Model& model, Id case_id, const LinkPathOptions& opt);

}
