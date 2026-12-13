#pragma once
#include <functional>
#include <limits>
#include <vector>

#include "keta/influence.h"

namespace keta {

inline constexpr double kTonneForce = 1000.0 * kGravity;

int legacy_lane_count(double width, bool eurocode = false);

struct TransZone {
  double width = 0;
  int nvoies = 0;
};

struct RepTransBlock {
  std::vector<Id> bars;
  std::vector<double> k;
};

struct DeckLane {
  double y = 0;
  double width = 0;
  int zone = 0;
};

struct Tablier {
  bool trafic_class = false;
  int classe = 0;
  int classe_trafic = 0;
  std::vector<TransZone> zones;
  double pas_ligne = 0.5;
  double ldif = 0.0;
  std::vector<Id> bars;
  std::vector<RepTransBlock> rep_trans;

  int bridge_class() const { return classe > 0 ? classe : (trafic_class ? 2 : 1); }
  int fasc61_class() const {
    return (classe > 0 && !(trafic_class && classe_trafic == 0)) ? classe : 1;
  }
  int eurocode_class() const {
    return classe_trafic > 0 ? classe_trafic : (trafic_class && classe > 0 ? classe : 2);
  }
  double width() const;
  std::vector<int> resolved_zones(const std::vector<int>& ids) const;
  double loaded_width(const std::vector<int>& ids) const;
  std::vector<DeckLane> lanes(const std::vector<int>& ids) const;
  std::vector<DeckLane> lanes(const std::vector<int>& ids, bool eurocode) const;
  double rep_coef(Id study_bar, double y, double half_width = 0) const;
  double rep_extreme(Id study_bar, double lo, double hi, double half_width, bool maximise) const;
  bool rep_trans_uniform() const;
  void validate() const;
};

enum class TransLaw {
  None,
  Fasc61Bc,
  Fasc61Bt,
  Table,
};

struct ConvoyAxle {
  double xl = 0;
  double weight_t = 0;
  std::vector<double> yl;
  double impact_l = 0;
  double impact_t = 0;
};

struct ConvoyDef {
  std::string name;
  std::string source;
  std::vector<ConvoyAxle> axles;
  double longueur = 0;
  double largeur = 0;
  int max_cam = 1;
  int max_file = 0;
  TransLaw trans = TransLaw::None;
  std::vector<double> coef_trans;
  bool longitudinal = false;
  double axis_ecc = -1;
  Vec3 dir_coef = Vec3::Zero();
  bool symmetric = false;

  double total_t() const;
  ConvoyDef mirrored() const;
  void validate() const;
};

ConvoyDef legacy_convoy(const std::string& name);
std::vector<std::string> legacy_convoy_names();

double legacy_a1(int bridge_class, int n_lanes);
double legacy_v0(int bridge_class);
double legacy_bc(int bridge_class, int n_lanes);
double legacy_bt(int bridge_class, int n_lanes);

double legacy_al(double loaded_length);
double legacy_al_calech(double loaded_length);
double legacy_al_frein_calech(double loaded_length);
double legacy_al_plancher_frein_calech(double loaded_length);
double legacy_al_pieton_calech(double loaded_length);
double legacy_al_frein(double loaded_length, double loaded_surface);
double legacy_al_plancher(double loaded_length);
double legacy_al_plancher_frein(double loaded_length, double loaded_surface);
double legacy_trot();
double legacy_al_pieton(double loaded_length);

struct AlgDef {
  std::string name;
  std::vector<std::pair<double, double>> dens;
  double larg_voie = 0;
  std::vector<double> coef_trans;
  Vec3 dir = Vec3::Zero();
  bool dir_local = false;
  double density(double loaded_length) const;
  void validate() const;
};

struct EurocodeParams {
  std::array<double, 3> Qk{{300e3, 200e3, 100e3}};
  std::array<double, 4> qk{{9e3, 2.5e3, 2.5e3, 2.5e3}};
  double qrk = 2.5e3;
  double aQ1 = 1, aQi = 1, aq1 = 1, aqi = 1, aqr = 1, beta_lm2 = 1;
  double psi_freq_ts = 0.75, psi_freq_udl = 0.4, psi_freq_lm2 = 0.75;
  double psi_comb_ts = 0.5, psi_comb_udl = 0.3;
  double force_scale = 1.0;

  static EurocodeParams traffic_class(int cls);
  EurocodeParams scaled_forces(double f) const;
  double aQ(int rank) const { return rank <= 1 ? aQ1 : aQi; }
  double aq(int rank) const { return rank <= 1 ? aq1 : aqi; }
  double Q(int rank) const { return rank >= 1 && rank <= 3 ? Qk[static_cast<std::size_t>(rank) - 1] : 0.0; }
  double q(int rank) const {
    return qk[static_cast<std::size_t>(std::min(std::max(rank, 1), 4)) - 1];
  }
};

enum class SurchLoad {
  Al,
  AlFrein,
  AlPlancher,
  AlPlancherFrein,
  Trot,
  AlPieton,
  Alg,
  Convoy,
  Lm1,
  Lm2,
  Lm3,
  Lm4Cte,
  Lm4Var,
  TrotEc,
  TrotLm1,
};

enum class SurchPriv { Effort, Depla, Reac };

struct SurchDef {
  SurchLoad load = SurchLoad::Al;
  std::string convoy;
  ConvoyDef conv;
  AlgDef alg;
  EurocodeParams ec;

  bool freq = false;
  bool lm1_libre = false;
  int lm3_lm1 = 1;
  double lgexclu = 10.0;
  double pondvs = 1.0;
  int zonevs = 0;
  double yvs1 = 0, yvs2 = -1;
  bool yvs_abs = false;
  double vs_exc = 0, vs_debv = 0;
  bool has_exc = false, has_debv = false;
  int correle_j = 1, correle_k = 2;

  std::vector<int> zones;
  double pond = 1.0;
  double pas_conv = 0.5;
  bool pas_conv_grid_only = false;
  int sens = 3;
  double seuil = 0.01;
  double tonne_force = kTonneForce;

  SurchPriv priv = SurchPriv::Effort;
  int priv_comp = 4;
  int conc_effort = -1, conc_depla = -1, conc_reac = -1;
  void validate() const;
  bool calech_grid = false;
  int calech_fine_reac = -1;
  int calech_fine_reac2 = -1;
  bool lm3_null = false;
};

struct PlacedGroup {
  ConvoyPattern pattern;
  std::vector<double> positions;
  double ecc = 0;
};

struct SurchPlacement {
  std::vector<PlacedGroup> groups;
  bool mirrored = false;
  std::vector<std::array<double, 3>> udl;
  std::vector<double> udl_ecc;
  Vec3 dir = Vec3(0, 0, -1);
  bool dir_local = false;
  double trans_factor = 1.0;
  int n_lanes = 0;
  double loaded_length = 0;
  double loaded_surface = 0;
  double density = 0;
  bool empty() const { return groups.empty() && udl.empty(); }
};

struct SurchExtreme {
  double value = 0;
  SurchPlacement placement;
  CaseResult state;
  bool has_state = false;
};

struct SurchTarget {
  ResponseKind response;
  Id bar = 0;
  double x = 0;
  Id node = 0;
  int comp = 0;
};

struct SurchTargetResult {
  SurchTarget target;
  InfluenceLine il;
  SurchExtreme lo, hi;
};

struct SurchResults {
  std::vector<SurchTargetResult> sections;
  std::vector<SurchTargetResult> reactions;
  LoadPath path;
};

struct SurchSection {
  Id bar = 0;
  double x = 0;
};

struct SurchOptions {
  std::vector<SurchSection> sections;
  int stations_per_bar = 3;
  std::vector<std::pair<Id, int>> reactions;
  int reac_comp = 2;
  Vec3 down = Vec3(0, 0, -1);
  bool auto_reactions = true;
  double il_step = 0;
  bool concomitant = true;
  bool eccentric_lanes = false;
  int out_stations = 11;
  std::size_t concomitant_max = std::numeric_limits<std::size_t>::max();
  std::size_t il_chunk = 2048;
};

SurchResults run_surch(const Model& model, const Tablier& tablier, const SurchDef& def,
                       const SurchOptions& opt = {});

struct SurchEnvSpec {
  std::vector<SurchSection> effort_sections;
  std::vector<SurchSection> depla_sections;
  std::vector<Id> support_nodes;
  std::vector<int> effort_comps;
  std::vector<int> depla_comps;
  std::vector<int> reac_comps;
  int effort_priv = -1, depla_priv = -1, reac_priv = -1;
  std::vector<std::vector<std::array<double, 6>>> effort_fibres;
  std::vector<int> effort_priv_fibre;
  std::vector<std::vector<std::array<double, 6>>> depla_fibres;
  std::vector<int> depla_priv_fibre;
};

struct SurchEnvRow {
  Id id = 0;
  double x = 0;
  std::array<double, 6> lo{}, hi{};
  std::vector<double> fibre_lo, fibre_hi;
};

struct SurchEnvelope {
  std::vector<SurchEnvRow> efforts;
  std::vector<SurchEnvRow> deplas;
  std::vector<SurchEnvRow> reactions;
};

SurchEnvelope run_surch_envelope(const Model& model, const Tablier& tablier, const SurchDef& def,
                                 const SurchEnvSpec& spec, const SurchOptions& opt = {});

SurchTargetResult surch_response(const Model& model, const Tablier& tablier,
                                 const SurchDef& def, const ResponseKind& response,
                                 const SurchOptions& opt = {});

struct SignZone {
  double s0 = 0, s1 = 0;
  double integral = 0;
  int sign = 0;
};
std::vector<SignZone> il_sign_zones(const InfluenceLine& il, double seuil);

struct ConvoyPlacement {
  double value = 0;
  std::vector<double> positions;
};
ConvoyPlacement convoy_placement(const InfluenceLine& il, const ConvoyPattern& pat,
                                 int max_cam, double pitch, double step, bool maximise,
                                 bool grid_only = false);

std::vector<double> calech_cell_means(const std::vector<double>& X, const std::vector<double>& F,
                                      double x0, double h, long n);

InfluenceLine calech_si(const InfluenceLine& pts, double h);

std::vector<double> calech_file_candidates(double z0, double z1, double w);

struct CalechFiles {
  double value = 0;
  std::vector<std::size_t> files;
};
CalechFiles calech_greedy_files(const std::vector<double>& y, const std::vector<double>& v, double w,
                                int nmax, const std::function<double(int)>& coef, bool maximise);

std::vector<double> calech_gen_grid(double z0, double z1, double w);
std::vector<double> calech_dp_best_sums(const std::vector<double>& v, std::size_t gap, int kmax,
                                        bool maximise, std::vector<std::vector<std::size_t>>* picks);

ConvoyPattern convoy_pattern(const ConvoyDef& c, double tonne_force, double ldif);

}
