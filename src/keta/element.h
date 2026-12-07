#pragma once
#include "keta/model.h"

namespace keta {

Mat3 bar_rotation(const Vec3& xi, const Vec3& xj, double roll);

double projected_load_factor(const Vec3& ex, const Vec3& q_mid);

class BarElement {
 public:
  BarElement(const Model& model, const Bar& bar);

  const Bar& bar() const { return *bar_; }
  double L() const { return L_; }
  const Mat3& R() const { return R_; }

  const Mat12& ke() const { return ke_nodal_; }
  Mat12 me(bool lumped = false, bool rotary = true) const;
  Mat12 kg(double N) const;

  Vec12 equivalent_nodal(const Load& load, const Material& mat) const;

  Vec12 local_displacements(const Vec12& u_nodal, const Vec12& f0_local) const;
  Vec12 end_forces_local(const Vec12& u_local, const Vec12& f0_local) const;

  Vec12 f0_local(const Load& load, const Material& mat) const;

  Mat12 ke_exact(double N) const;
  Mat12 k_exact_local(double N) const;
  Vec12 condense_f0_with(const Mat12& k_raw, const Vec12& f0) const;
  Vec12 local_displacements_with(const Mat12& k_raw, const Vec12& u_nodal, const Vec12& f0) const;
  Mat12 condense_matrix(const Mat12& k) const;

  const Mat12& T() const { return T_; }

  const Mat12& k_local() const { return k_local_cond_; }

  Vec12 condense_f0(const Vec12& f0) const;

  bool has_shear_centre() const;
  Mat12 shear_centre_map() const;

 private:
  void build_local_stiffness();
  void build_transform();
  void build_condensation();

  const Model* model_;
  const Bar* bar_;
  const Material* mat_;
  const SectionProps* sec_;
  double L_ = 0;
  Mat3 R_ = Mat3::Identity();
  Mat12 T_ = Mat12::Identity();
  Mat12 k_local_raw_ = Mat12::Zero();
  Mat12 k_local_cond_ = Mat12::Zero();
  Mat12 k_soil_local_ = Mat12::Zero();
  Mat12 ke_nodal_ = Mat12::Zero();
  bool has_rel_ = false;
  std::vector<int> rel_, keep_;
  MatX krr_inv_krk_;
  MatX krr_inv_;
};

struct ShearPhi {
  double phi_y = 0;
  double phi_z = 0;
};
ShearPhi shear_phi(const Material& m, const SectionProps& s, double L);

}

namespace keta {
struct StabilityFunctions {
  double s = 4.0, c = 0.5;
  double u2 = 0.0;
};
StabilityFunctions stability_functions(double N, double EI, double L);
Load dislocation_local(const Load& l, const Mat3& R);

}
