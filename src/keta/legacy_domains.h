#pragma once
#include <array>
#include <functional>
#include <map>
#include <memory>
#include <optional>
#include <set>
#include <string>
#include <vector>

#include "keta/draw.h"
#include "keta/dynamics.h"
#include "keta/firechain.h"
#include "keta/matlaws.h"
#include "keta/phasing.h"
#include "keta/legacy_cables.h"
#include "keta/legacy_trace.h"
#include "keta/legacy_run.h"
#include "keta/surch.h"

namespace keta::legacy {

struct MatDef {
  Id id = 0;
  std::string title;
  MatLaw law;
  bool has_retrait = false;
  bool has_fluage = false;
  bool creep_traction = true;
  bool creep_linear = true;
  std::optional<MatLaw::Code> code_retrait, code_fluage;
  double nu = 0.2;
  double ro = 0;
  double g_dyn = 0;
  double alpha = 0;
  int amortissement = 0;
  bool has_nu = false, has_ro = false, has_alpha = false;
  bool fire = false;
  FireConcrete fire_mat;
  StrengthUnit unit = StrengthUnit::MPa;
  double stress_scale() const { return strength_to_pa(1.0, unit); }
  bool therm = false;
  double therm_fcmp = 0, therm_lambda = 0.5;
  std::vector<double> therm_dt, therm_theta;
  double therm_end() const;
  double therm_dtheta_max() const;
  double therm_teb() const;
  bool traction_given = false;
};

struct PrecDef {
  Id id = 0;
  std::string title;
  double ap = 0;
  double sigma = 0;
  double ep = 195e9;
  double fpk = 0;
  double rho1000 = 0.0;
  double recul = 0;
  std::optional<double> seuil;
  double f = 0;
  double phi = 0;
  double kphi = 0;
  bool eurocode_form = false;
  double perte_inst = 0;
  bool loi_ec2_2027 = false;
  int loi = 0;
  double kp = 0.16;
  bool pretension = false;
  int pret_law = 0;
  double lg_scel1 = 0, lg_scel2 = 0, pret_alpha = 1;
  double transmission(double d) const;
  double jack_force() const { return sigma * ap; }
  std::array<double, 3> taux2027{0.5, 0.7, 0.8};
  std::array<double, 3> r2027{0.0, 2.5, 4.5};
  bool ep_given = false, pret_alpha_given = false;
};

struct TracePoint {
  Vec3 p = Vec3::Zero();
  bool aligne = false;
  std::optional<double> pente;
  std::optional<double> gis;
  std::optional<double> rayon;
};

struct CableDef {
  Id id = 0;
  std::string title;
  Id prec = 0;
  int simul = 1;
  bool non_simul = false;
  int anchor = 0;
  std::vector<Id> bars;
  double pas_cable = 0.25;
  double lg_gaine_or = 0, lg_gaine_ex = 0;
  bool exterieur = false;
  std::vector<TracePoint> trace;
  bool bars_tout = false;
};

struct CableTension {
  std::vector<double> s;
  std::vector<double> P;
  std::vector<double> sigma;
  std::vector<Vec3> pos;
  double sigma0 = 0;
};

struct DampingDef {
  Id id = 0;
  DampingSpec spec;
  double pond = 1.0;
  bool energie = false;
};

struct Ec8Branch {
  bool set = false;
  double ag = 0, s_soil = 1, st_topo = 1, alpha = 2.5, eta = 0;
  double q = 1, beta0 = 0.2, gamma = 2.0 / 3.0;
  double tb = 0.15, tc = 0.4, td = 2.0, te = 0;
};

struct SpectrumDef {
  Id id = 0;
  double pond = 1.0;
  double beta = 0;
  bool eurocode = false, reduit = false;
  std::vector<std::pair<double, double>> ax, ay, az;
  std::array<Ec8Branch, 3> ec8;
  ResponseSpectrum build(int dir) const;
};

struct SpectreResponseDef {
  Id id = 0;
  Id spectrum = 0;
  ComboRule rule = ComboRule::Srss;
  bool linear = false;
  std::array<double, 3> pond{{0, 0, 0}};
};

struct AccelDef {
  Id id = 0;
  std::string title;
  int methode = 1;
  double hht_alpha = 0;
  double dt = 0;
  double pond = 1.0;
  double beta = 0;
  std::vector<std::array<double, 3>> accel;
};

struct DynConvoiDef {
  Id id = 0;
  int methode = 1;
  double hht_alpha = 0;
  Id convoi = 0;
  double dt = 0, speed = 0, duration = 0, pond = 1.0;
};

struct DynChargeDef {
  Id id = 0;
  int methode = 1;
  double hht_alpha = 0;
  double dt = 0, duration = 0;
  int mode = 1;
  double f0 = 0;
  std::vector<double> phi, coef;
  struct BarLine {
    std::vector<Id> bars;
    Vec3 F = Vec3::Zero(), M = Vec3::Zero();
    LoadFrame frame = LoadFrame::Global;
  };
  std::vector<BarLine> lines;
};

struct HistoryResult {
  Id id = 0;
  std::string name;
  CaseResult max, min;
  int steps = 0;
  double dt = 0;
  bool keep_time = true;
  std::vector<double> peak_disp;
  std::vector<Vec6> v_max, v_min, a_max, a_min;
};

struct ActivationOp {
  enum Kind { BarOn, BarOff, NodeUp, NodeDown } kind = BarOn;
  Id id = 0;
  bool operator==(const ActivationOp& o) const { return kind == o.kind && id == o.id; }
};

struct PhasageDef {
  Id id = 0;
  std::string title;
  PhasePlan plan;
  std::vector<LoadCase> cases;
  std::vector<std::pair<std::size_t, Id>> etats;
  std::vector<std::string> etat_names;
  std::vector<Id> suite;
  std::vector<std::pair<std::vector<Id>, std::vector<Id>>> appui_ops;
  std::vector<std::map<Id, SupportDef>> appui_mods;
  std::vector<EnvDef> envs;
  std::vector<std::set<Id>> phase_envs;
  std::vector<std::vector<ActivationOp>> activation_log;
};

struct FireSectionDef {
  Id id = 0;
  std::string title;
  FireSection section;
  Id mat = 0;
  std::array<Id, 4> expo_ids{{0, 0, 0, 0}};
};

struct ArmatureDef {
  Id id = 0;
  std::vector<RebarLayer> layers;
  std::vector<Id> steels;
};

struct FireBarDef {
  Id bar = 0;
  Id section = 0;
  Id armature = 0;
};

struct FeuDef {
  Id id = 0;
  std::string title;
  double duree = 60;
  double temp = 20;
  double maille = 0;
};

struct IncendieDef {
  Id id = 0;
  std::string title;
  Id feu = 0;
  bool local = false;
  Id charg = 0;
};

struct DomMasseDef {
  std::vector<NodalMass> nodes;
  std::vector<BarMass> bars;
  bool declared = false;
};

class LegacyDomains {
 public:
  explicit LegacyDomains(LegacyRuntime& rt) : rt_(&rt) {}

  bool handle(const Statement& st);

  Model& snapshot() { return model(); }

  std::map<Id, MatDef> mats;
  std::map<Id, int> bar_mat;
  std::map<Id, PrecDef> precs;
  std::map<Id, CableDef> cables;
  std::map<Id, CableTension> cable_tension;
  Tablier tablier;
  bool has_tablier = false;
  std::map<Id, SurchDef> surchs;
  std::map<Id, std::pair<std::string, std::string>> surch_priv_fibre;
  std::map<Id, AlgDef> algs;
  std::map<Id, ConvoyDef> convs;
  EurocodeParams eurocode = EurocodeParams{}.scaled_forces(1e-3);
  std::map<int, EurocodeParams> ec_class_;
  int ec_cur_class_ = 0;
  EurocodeParams eurocode_for_class(int cls) const;
  std::map<Id, PhasageDef> phasages;
  struct PhasageRun {
    Model model;
    std::set<Id> legacy_creep_bars, legacy_tension_creep_bars;
    std::map<Id, std::vector<double>> sections;
    SoilZoneMap pse_soil;
    PhasingOptions po;
    bool pse = false;
    bool resumed = false;
    unsigned long description_gen = 0;
    std::vector<std::tuple<Phase, std::pair<std::vector<Id>, std::vector<Id>>,
                           std::map<Id, SupportDef>, std::vector<ActivationOp>>> seq;
    std::vector<LoadCase> cases;
    std::unique_ptr<PhasingSession> session;
    std::map<Id, PseImposed> pse_imposed;
  };
  std::map<Id, std::shared_ptr<PhasageRun>> phasage_runs;
  std::map<Id, DampingDef> dampings;
  std::map<Id, SpectrumDef> spectra;
  std::map<Id, SpectreResponseDef> spectre_reps;
  std::map<Id, AccelDef> accels;
  std::map<Id, DynConvoiDef> dyn_convois;
  std::map<Id, DynChargeDef> dyn_charges;
  DomMasseDef masse;

  std::map<Id, HistoryResult> historique;
  std::map<Id, std::pair<CaseResult, CaseResult>> historique_env;
  std::map<Id, FireOutcome> fire_outcomes;
  std::vector<std::string> hot_cara_lines;

  std::map<Id, Exposure> exposures;
  std::map<Id, FireSectionDef> fire_sections;
  std::map<Id, RebarSteel> aciers;
  std::map<Id, ArmatureDef> armatures;
  std::map<Id, FireBarDef> fire_bars;
  std::map<Id, FeuDef> feux;
  std::map<Id, IncendieDef> incendies;
  FireAnalysisOptions fire_opt;
  std::set<Id> incendie_overwritten_chargs;
  std::map<Id, SectionProps> fire_section_cold;

  DrawState draw;
  std::string last_drawing_path;

  std::map<Id, Tendon> tendons;

  Tendon build_tendon(const Model& m, const CableDef& c, const PrecDef& p, bool with_losses);
  struct CableFigures {
    bool ok = false;
    double length = 0, deviation = 0, transmission = 1, elongation = 0;
  };
  CableFigures cable_figures(const CableDef& c, const PrecDef& p) const;
  std::map<Id, std::vector<double>> trace_breaks;
  std::map<Id, SpatialTrace> trace_space;
  LegacyPolygon cable_polygon(const Model& m, const Tendon& t, const CableDef& c,
                           bool pretension) const;
  std::vector<Load> cable_loads(const Model& m, const Tendon& t, const CableDef& c,
                                const PrecDef& p, double fraction, int nsub);
  const LegacyPolygon* polygon_of(const Model& m, const Tendon& t) const;
  std::vector<LegacyRuntime::CableRow> cable_rows(const Model& m, const Tendon& t, double pas,
                                               const std::function<double(double, std::size_t)>& sigma_at,
                                               double sigma0,
                                               const std::function<double(double)>& ref = nullptr,
                                               std::vector<LegacyRuntime::CableRow>* vertices = nullptr) const;

  void sync_materials();

 private:
  enum class Block {
    None, Mat, Prec, Cable, Tablier, Surch, Alg, Conv, Eurocode, Phasage,
    Amortissement, Spectre, SpectreRep, Accel, DynConvoi, DynCharge, Masse,
    Exposition, FireSection, Acier, Armature, CaraFeu, Feu, Incendie, AnalyseFeu
  };

 public:
  std::string open_block_name() const;
 private:
  bool open_block(const Statement& st, const std::string& head);
  void block_stmt(const Statement& st, const std::string& head);
  void close_block();

  void mat_stmt(const Statement&, const std::string& head);
  void prec_stmt(const Statement&, const std::string& head);
  void cable_stmt(const Statement&, const std::string& head);
  void tablier_stmt(const Statement&, const std::string& head);
  void surch_stmt(const Statement&, const std::string& head);
  void alg_stmt(const Statement&, const std::string& head);
  void conv_stmt(const Statement&, const std::string& head);
  void eurocode_stmt(const Statement&, const std::string& head);
  void phasage_stmt(const Statement&, const std::string& head);
  void amortissement_stmt(const Statement&, const std::string& head);
  void spectre_stmt(const Statement&, const std::string& head);
  void spectre_rep_stmt(const Statement&, const std::string& head);
  void accel_stmt(const Statement&, const std::string& head);
  void dyn_convoi_stmt(const Statement&, const std::string& head);
  void dyn_charge_stmt(const Statement&, const std::string& head);
  void masse_stmt(const Statement&, const std::string& head);
  void exposition_stmt(const Statement&, const std::string& head);
  void fire_section_stmt(const Statement&, const std::string& head);
  void acier_stmt(const Statement&, const std::string& head);
  void armature_stmt(const Statement&, const std::string& head);
  void cara_feu_stmt(const Statement&, const std::string& head);
  void feu_stmt(const Statement&, const std::string& head);
  void incendie_stmt(const Statement&, const std::string& head);
  void analyse_feu_stmt(const Statement&, const std::string& head);

  void phas_charg_stmt(const Statement&, const std::string& head);

  bool exec_stmt(const Statement& st);
  void exec_surch(const Statement&);
  void exec_phasage(const Statement&);
  void exec_spectre_reponse(const Statement&);
  void exec_historique(const Statement&);
  void exec_incendie(const Statement&);
 public:
  bool resu_feu(const std::vector<std::vector<std::string>>& req);
 private:
  std::string vtk_folder() const;
  void lower_cable_actions();

  void dess_stmt(const Statement&, const std::string& head);
  std::vector<const CaseResult*> draw_sources(const Statement& st, std::size_t i) const;

  bool lister(const Statement& st, const std::string& what);
  void get_tension(const Statement& st);
  void get_history_rate(const Statement& st, bool accel);
  DampingSpec damping_for_spectre_legacy() const;

  Model& model();
  double ec2_2027_final_ratio(const PrecDef& p, double sigma) const;
  double deferred_fraction(const PrecDef& p, const ChargDef::CableAction& a) const;
  double deferred_loss(const PrecDef& p, const ChargDef::CableAction& a, double sigma) const;
  DampingSpec damping_for() const;
  Support support_of(Id appui_id) const;
  void flush_phase(bool essential = false);
  void warn(const std::string& s) const { rt_->warn(s); }

  LegacyRuntime* rt_;
  Block block_ = Block::None;
  Id block_id_ = 0;
  Id last_surch_def_ = 0;
  int sub_ = 0;
  bool in_dess_ = false;
  std::set<Id> merged_said_;
  bool phas_charg_ = false;
  LegacyRuntime::Mode phas_charg_mode_ = LegacyRuntime::Mode::Top;
  LoadCase phas_case_;
  Phase phas_cur_;
  std::vector<Id> phas_appui_on_, phas_appui_off_;
  std::map<Id, SupportDef> phas_appui_mods_;
  std::vector<ActivationOp> phas_log_;
  std::map<Id, SupportDef> phas_appui_defs_;
  std::set<Id> phas_env_on_;
  int phas_kind_ = 0;
  bool phas_date_step_ = false;
  int phas_tension_group_ = 0;
  bool phas_et_ = false;
  void phase_step(int kind);
  double phas_time_ = 0;
  bool phas_dirty_ = false;
  Id phas_id_ = 0;
  std::vector<Id> cara_ids_;
  std::set<Id> cable_lowered_;
  mutable std::map<Id, LegacyPolygon> polygons_;
};

void install_legacy_domains(LegacyRuntime& rt);
LegacyDomains* legacy_domains(LegacyRuntime& rt);

}
