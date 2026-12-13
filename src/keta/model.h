#pragma once
#include <array>
#include <functional>
#include <map>
#include <memory>
#include <set>
#include <unordered_map>

#include "keta/core.h"
#include "keta/sections.h"

namespace keta {

struct BarSpanLoads;
struct BarResult;

struct ConcreteTime {
  double fck = 35e6;
  double rh = 70.0;
  double h0 = 0.3;
  double cement_s = 0.25;
  double t_shrink0 = 3.0;
  bool autogenous = true;
};

struct ConcreteLaw {
  std::function<double(double, double)> phi;
  std::function<double(double)> E_ref;
  std::function<double(double)> shrinkage;
  bool creep_tension = true;
  std::function<double(double)> nonlinear_fcm;
  double age_shift = 0.0;
};

struct Material {
  Id id = 0;
  std::string name;
  double E = 210e9;
  double nu = 0.3;
  double rho = 7850;
  double alpha = 1.2e-5;
  double fy = 0.0;
  double damping = 0.0;
  std::optional<ConcreteTime> concrete;
  std::shared_ptr<const ConcreteLaw> concrete_law;
  double G_given = 0.0;

  double G() const { return G_given > 0 ? G_given : E / (2.0 * (1.0 + nu)); }
};

enum class BarKind { Frame, Truss, Cable };

using Releases = std::array<bool, 12>;

struct SoilProps {
  double kfx = 0, kfy = 0, kfz = 0, kmx = 0;
  bool any() const { return kfx != 0 || kfy != 0 || kfz != 0 || kmx != 0; }
};

struct CableProps {
  double pretension = 0.0;
  double unstressed_length = 0.0;
  double ea = 0.0;
  std::optional<double> w;
  double end_tension = 0.0;
  static CableProps with_length(double l0) {
    CableProps c;
    c.unstressed_length = l0;
    return c;
  }
};

struct Bar {
  Id id = 0;
  Id ni = 0, nj = 0;
  Id material = 0;
  Id section = 0;
  BarKind kind = BarKind::Frame;
  double roll = 0.0;
  Releases releases{};
  std::array<Vec3, 2> ecc{Vec3::Zero(), Vec3::Zero()};
  SoilProps soil;
  std::optional<CableProps> cable;

  bool has_ecc() const { return ecc[0].squaredNorm() > 0 || ecc[1].squaredNorm() > 0; }
};

struct Node {
  Id id = 0;
  Vec3 x = Vec3::Zero();
};

struct ShellTendon {
  Id id = 0;
  std::vector<Vec3> pts;
  double P0 = 0;
  double mu = 0, k = 0;
  enum class Jack { Start, End, Both } jack = Jack::Start;
  Id slab = 0;
  double Ap = 0.0, Ep = 195e9;
  double fpk = 0.0, rho1000 = 2.5;
  int relaxation_class = 2;
};

struct SectionPart {
  std::string name;
  Id material = 0;
  SectionProps props;
  double z = 0.0;
};
struct CompositeBar {
  std::vector<SectionPart> parts;
};

struct RigidLink {
  Id id = 0;
  Id master = 0;
  std::vector<Id> slaves;
  std::array<bool, 6> dofs{true, true, true, true, true, true};
};
struct ConstraintTerm {
  Id node = 0;
  int comp = 0;
  double coef = 0;
};
struct Constraint {
  Id id = 0;
  std::vector<ConstraintTerm> terms;
};
struct SkewSupport {
  Id id = 0;
  Id node = 0;
  Mat3 axes = Mat3::Identity();
  std::array<bool, 6> fixed{};
};
struct LinkLaw {
  std::vector<std::pair<double, double>> pts;
  double force(double d) const;
  double tangent(double d) const;
  double energy(double d) const;
  static LinkLaw tension_only(double k);
  static LinkLaw compression_only(double k);
  static LinkLaw gap(double g, double k);
  static LinkLaw bilinear(double k, double Fy, double kp = 0.0);
};

struct ElasticLink {
  Id id = 0;
  Id ni = 0, nj = 0;
  Mat6 k = Mat6::Zero();
  std::array<std::optional<LinkLaw>, 6> law{};
  bool has_law() const {
    for (const auto& l : law)
      if (l) return true;
    return false;
  }
  std::optional<Mat3> axes;
  double roll = 0.0;
  double s = 0.5;
  static Mat6 diagonal(double kx, double ky, double kz, double krx, double kry, double krz) {
    Mat6 m = Mat6::Zero();
    m.diagonal() << kx, ky, kz, krx, kry, krz;
    return m;
  }
};

struct PointMass {
  Id node = 0;
  double mass = 0;
  Vec3 inertia = Vec3::Zero();
};

struct Support {
  Id node = 0;
  std::array<bool, 6> fixed{};
  std::array<double, 6> spring{};
  bool implicit = false;
  std::array<int, 6> oneside{};
  std::optional<Mat6> spring6;
  double rot = 0.0;
  int decol_axis = -1;
  int decol_sign = 1;
  std::array<double, 6> cap{};
  Id tag = 0;
  bool any() const {
    for (bool b : fixed)
      if (b) return true;
    for (double k : spring)
      if (k != 0) return true;
    if (spring6 && spring6->squaredNorm() > 0) return true;
    return false;
  }
};

struct NodalMass {
  Id node = 0;
  Mat6 m = Mat6::Zero();
  bool add = false;
};

enum class BarMassKind { Auto, Nul, Uni, Lin, Parabol };

struct BarMass {
  Id bar = 0;
  BarMassKind kind = BarMassKind::Auto;
  double m1 = 0, m2 = 0, m3 = 0;
  Vec3 ecc_or = Vec3::Zero(), ecc_ex = Vec3::Zero();
  enum class Form { ModelWide, Diagonal, Consistent } form = Form::ModelWide;
};

enum class SurfaceFrame {
  Global,
  LocalNormal,
  Projected,
};

struct Slab {
  Id id = 0;
  std::vector<Vec3> outline;
  std::vector<std::vector<Vec3>> holes;
  double t = 0;
  Id material = 0;
  double mesh_size = 0;
  std::optional<Vec3> local_x;
};

struct ShellOrtho {
  double Ex = 0, Ey = 0, nu_xy = 0, Gxy = 0, Gxz = 0, Gyz = 0;
  double angle = 0;
};
struct ShellPly {
  double t = 0, E1 = 0, E2 = 0, nu12 = 0, G12 = 0, G13 = 0, G23 = 0, angle = 0;
};
struct ShellLaminate {
  std::vector<ShellPly> plies;
  bool centred = true;
  double z_bottom = 0;
};
struct ShellEnrich {
  std::array<double, 3> tn{0.0, 0.0, 0.0};
  double ecc = 0.0;
  std::optional<ShellOrtho> ortho;
  double kbed = 0.0;
  std::optional<ShellLaminate> laminate;
  bool plain() const {
    return tn[0] == 0 && tn[1] == 0 && tn[2] == 0 && ecc == 0 && !ortho && kbed == 0 && !laminate;
  }
};

struct Continuum {
  enum class Kind { PlaneStress, PlaneStrain, Axisymmetric, Solid };
  Id id = 0;
  Kind kind = Kind::PlaneStress;
  std::vector<Id> n;
  Id material = 0;
  double t = 1.0;
};

struct ShellTri {
  Id id = 0;
  std::array<Id, 3> n{};
  double t = 0;
  Id material = 0;
  Id slab = 0;
  ShellEnrich enrich;
};

enum class LoadFrame { Global, Local, GlobalProjected };

struct Load {
  enum class Kind {
    NodalForce,
    BarUdl,
    BarLinear,
    BarPoint,
    BarThermal,
    SelfWeight,
    SupportDisp,
    Prestrain,
    SurfacePressure,
    SurfaceThermal,
    PrestrainPoint,
    PrestrainLinear,
    PolygonPressure,
    ShellPrestress,
    ShellImposed,
    Hydrostatic,
    BarParabolic,
    PrestrainParabolic,
  };
  Kind kind = Kind::NodalForce;

  Id node = 0;
  Id bar = 0;
  Vec3 F = Vec3::Zero();
  Vec3 M = Vec3::Zero();
  Vec3 F2 = Vec3::Zero();
  LoadFrame frame = LoadFrame::Global;
  double a = 0.0, b = -1.0;
  bool relative = false;
  double dt = 0.0, gy = 0.0, gz = 0.0;
  Vec3 g = Vec3(0, 0, -kGravity);
  std::array<std::optional<double>, 6> disp{};
  double strain = 0.0;
  double kappa_y = 0.0, kappa_z = 0.0;
  Id slab = 0;
  SurfaceFrame sframe = SurfaceFrame::Global;
  double grad = 0.0;
  double strain2 = 0.0;
  double kappa_y2 = 0.0, kappa_z2 = 0.0;
  Vec3 M2 = Vec3::Zero();
  double dvy = 0.0, dvz = 0.0, dthx = 0.0;
  std::vector<Vec3> poly;
  std::vector<std::vector<Vec3>> holes;
  Vec3 proj = Vec3(0, 0, 1);
  double hydro_gamma = 0.0, hydro_side = 1.0;
  Vec3 hydro_point = Vec3::Zero();
  Vec3 Fmid = Vec3::Zero();
  double kappa_x = 0.0, kappa_x2 = 0.0;
  double strain_m = 0.0, kappa_y_m = 0.0, kappa_z_m = 0.0, kappa_x_m = 0.0;

  static Load nodal(Id node, const Vec3& F, const Vec3& M = Vec3::Zero());
  static Load udl(Id bar, const Vec3& q, LoadFrame fr = LoadFrame::Global, double a = 0,
                  double b = -1);
  static Load linear(Id bar, const Vec3& qa, const Vec3& qb, LoadFrame fr = LoadFrame::Global,
                     double a = 0, double b = -1);
  static Load point(Id bar, double a, const Vec3& F, const Vec3& M = Vec3::Zero(),
                    LoadFrame fr = LoadFrame::Global);
  static Load parabolic(Id bar, const Vec3& qa, const Vec3& qmid, const Vec3& qb,
                        LoadFrame fr = LoadFrame::Global, double a = 0, double b = -1);
  static Load thermal(Id bar, double dt, double gy = 0, double gz = 0);
  static Load self_weight(const Vec3& g = Vec3(0, 0, -kGravity));
  static Load support_disp(Id node, const std::array<std::optional<double>, 6>& d);
  static Load surface_pressure(Id slab, const Vec3& w,
                               SurfaceFrame fr = SurfaceFrame::Global);
  static Load surface_thermal(Id slab, double dt, double grad = 0.0);
  static Load shell_prestress(Id tendon, double factor = 1.0);
  static Load shell_imposed(Id shell, const Eigen::Matrix<double, 18, 1>& d);
  static Load hydrostatic(double gamma, const Vec3& surface_point, Id slab = 0, double side = 1.0,
                          const Vec3& down = Vec3(0, 0, -1));
  static Load polygon_pressure(const std::vector<Vec3>& poly, const Vec3& q,
                               const std::vector<std::vector<Vec3>>& holes = {}, Id slab = 0,
                               const Vec3& proj = Vec3(0, 0, 1));
  static Load prestrain(Id bar, double strain, double kappa_y = 0.0, double kappa_z = 0.0);
  static Load prestrain_point(Id bar, double a, double dux, double theta_y = 0.0,
                              double theta_z = 0.0);
  static Load prestrain_linear(Id bar, double strain_i, double kappa_y_i, double kappa_z_i,
                               double strain_j, double kappa_y_j, double kappa_z_j);
  static Load prestrain_parabolic(Id bar, const Vec3& at_i, const Vec3& at_mid, const Vec3& at_j);
};

struct LoadCase {
  Id id = 0;
  std::string name;
  std::vector<Load> loads;
};

struct TaperedSource {
  std::string law;
  SectionProps orig, mid, ext;
};

class TaperedTable;

struct TaperedBar {
  Mat12 ke = Mat12::Zero();
  std::function<Vec12(const Load&)> f0;
  std::function<Vec12(const BarSpanLoads&)> f0_span;
  std::function<void(const BarSpanLoads&, const Vec12& u_local, const std::vector<double>& xs,
                     BarResult&)>
      recover;
  std::function<SectionProps(double t)> props;
  TaperedSource source;
  std::shared_ptr<const TaperedTable> table;
};

struct Combination {
  Id id = 0;
  std::string name;
  std::vector<std::pair<Id, double>> terms;
};

struct PolySegment {
  double s0 = 0, s1 = 0;
  std::array<double, 4> cy{};
  std::array<double, 4> cz{};
  int exact = 0;
  std::array<Vec3, 4> p{Vec3::Zero(), Vec3::Zero(), Vec3::Zero(), Vec3::Zero()};
  Vec3 C = Vec3::Zero(), U = Vec3::Zero(), D = Vec3::Zero();
  double R = 0, th = 0;
};

struct TendonLosses {
  double mu = 0.19;
  double k = 0.01;
  double slip = 0.006;
  double Ep = 195e9;
  double Ap = 0.0;
  double rho1000 = 2.5;
  double fpk = 0.0;
  int relaxation_class = 2;
  bool relaxation_bpel = false;
  double relax_teb_days = 0.0;
  double thermal_loss = 0.0;
  double phi_abs = 0.0;
  int non_simul = 1;
  double relax_seuil_h = 0.0;
  double relax_kp = 0.0;
  std::array<double, 3> relax_taux{0.5, 0.7, 0.8};
  std::array<double, 3> relax_r{0.0, 2.5, 4.5};
};

struct Tendon {
  Id id = 0;
  std::string name;
  std::vector<Id> bars;
  std::vector<PolySegment> profile;
  double jack_force = 0.0;
  bool jack_both_ends = false;
  TendonLosses losses;
  std::vector<std::pair<double, double>> force_profile;
  std::vector<bool> flips;
  Id case_id = 0;
  double s_begin = 0.0, s_end = -1.0;
  bool exact_angle = false;
  bool jack_from_end = false;
  bool release_end_first = false;
  std::vector<std::pair<double, double>> free_runs;
};

struct TensionAction {
  Id tendon = 0;
  double fraction = 1.0;
  enum class Mode { Jack, Bed, Release };
  Mode mode = Mode::Jack;
  bool unbonded = false;
  int group = 0;
  bool shell = false;
};

struct Phase {
  std::string name;
  double time = 0.0;
  std::vector<Id> activate_bars;
  std::vector<Id> deactivate_bars;
  std::vector<Support> add_supports;
  std::vector<Id> remove_support_nodes;
  std::vector<Id> cases;
  std::vector<TensionAction> tension;
  std::map<Id, double> activate_age;
  std::set<Id> activate_rel;
  std::vector<Support> modify_supports;
  std::vector<Id> jack_support_nodes;
  std::vector<Id> inject;
  std::vector<Id> activate_links, deactivate_links;
  std::vector<Id> activate_rigid_links;
  std::vector<std::pair<Id, int>> activate_parts;
  std::vector<std::pair<Id, Id>> modify_sections;
  struct HingeAction {
    Id bar = 0;
    int end = 1;
    std::array<bool, 6> dofs{};
    std::array<double, 4> jump{};
  };
  std::vector<HingeAction> place_hinges, close_hinges;
  struct PartialGrout {
    Id tendon = 0;
    double s0 = 0, s1 = 0;
  };
  std::vector<PartialGrout> inject_partial;
  struct CableAction {
    enum class Kind { Length, Horizontal, EndTension, Thermal, Rupture };
    Id bar = 0;
    Kind kind = Kind::Length;
    double value = 0;
  };
  std::vector<CableAction> cable_actions;
  enum class Regime { Linear, SecondOrder };
  Regime regime = Regime::Linear;
  std::vector<std::pair<Id, Vec6>> imperfection;
  bool flush_k1 = false;
  std::vector<Id> remove_support_tags;
};

struct PhasePlan {
  std::vector<Phase> phases;
};

struct Model {
  std::vector<Node> nodes;
  std::vector<Material> materials;
  std::vector<Section> sections;
  std::vector<Bar> bars;
  std::vector<Support> supports;
  std::vector<PointMass> point_masses;
  std::vector<NodalMass> nodal_masses;
  std::vector<BarMass> bar_masses;
  bool bar_mass_selective = false;
  std::vector<LoadCase> cases;
  std::vector<Combination> combos;
  std::vector<Tendon> tendons;
  std::vector<Slab> slabs;
  std::vector<ShellTri> shells;
  std::vector<Continuum> continua;
  std::map<Id, TaperedBar> tapered;
  std::vector<RigidLink> rigid_links;
  std::vector<ElasticLink> links;
  std::vector<ShellTendon> shell_tendons;
  std::map<Id, CompositeBar> composite;
  std::vector<Constraint> constraints;
  std::vector<SkewSupport> skew_supports;
  bool bar_rotary_inertia = true;
  bool has_links() const {
    return !rigid_links.empty() || !links.empty() || !constraints.empty() || !skew_supports.empty();
  }

  Id add_node(double x, double y, double z);
  Id add_material(const Material& m);
  Id add_section(const Section& s);
  Id add_bar(Id ni, Id nj, Id mat, Id sec, BarKind kind = BarKind::Frame);
  void resolve_shear(Bar& b);
  void add_support(Id node, const std::array<bool, 6>& fixed,
                   const std::array<double, 6>& spring = {});
  Id add_case(const std::string& name, std::vector<Load> loads);
  Id add_continuum(Continuum::Kind kind, const std::vector<Id>& nodes, Id material, double t = 1.0);
  Id add_combo(const std::string& name, std::vector<std::pair<Id, double>> terms);
  Id add_slab(const Slab& s);
  Id add_shell(const std::array<Id, 3>& n, double t, Id mat, Id slab);
  Id add_rigid_link(Id master, std::vector<Id> slaves,
                    const std::array<bool, 6>& dofs = {true, true, true, true, true, true});
  Id add_elastic_link(Id ni, Id nj, const Mat6& k, double s = 0.5);
  Id add_constraint(std::vector<ConstraintTerm> terms);
  Id add_skew_support(Id node, const Mat3& axes, const std::array<bool, 6>& fixed);

  const Node& node(Id id) const;
  const Material& material(Id id) const;
  const Section& section(Id id) const;
  const Bar& bar(Id id) const;
  const LoadCase& load_case(Id id) const;
  const Combination& combo(Id id) const;
  const Tendon& tendon(Id id) const;
  const Slab& slab(Id id) const;
  int node_index(Id id) const;
  int bar_index(Id id) const;
  bool has_surface(Id id) const;
  const TaperedBar* tapered_of(Id bar) const {
    auto it = tapered.find(bar);
    return it == tapered.end() ? nullptr : &it->second;
  }

  double bar_chord_length(const Bar& b) const;

  void validate() const;

  void index() const;
  void invalidate_index() const { indexed_ = false; }

 private:
  mutable std::unordered_map<Id, int> node_ix_, mat_ix_, sec_ix_, bar_ix_, case_ix_, combo_ix_,
      tendon_ix_, slab_ix_, shell_ix_;
  mutable bool indexed_ = false;
};

}
