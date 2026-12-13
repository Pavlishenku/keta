#pragma once
#include <fstream>
#include <functional>
#include <map>
#include <memory>
#include <optional>
#include <set>

#include "keta/eig_ext.h"
#include "keta/eigsolve.h"
#include "keta/etude.h"
#include "keta/model.h"
#include "keta/soilzones.h"
#include "keta/springmass.h"
#include "keta/legacy.h"
#include "keta/legacy_lang.h"
#include "keta/legacy_syntaxe.h"
#include "keta/statics.h"
#include "keta/surch.h"
#include "keta/tapered.h"

namespace keta::legacy {

bool legacy_bar_load_line(const Statement& st, std::size_t i, const std::vector<Id>& ids,
                       std::vector<Load>& out, std::string* ignored = nullptr,
                       bool* lin_without_xl = nullptr);

struct CaraProps {
  double sx = 0, sy = 0, sz = 0, ix = 0, iy = 0, iz = 0, ipol = 0;
  double vy = 0, wy = 0, vz = 0, wz = 0;
  double exty = 0, extz = 0;
  bool operator<(const CaraProps& o) const;
  bool operator==(const CaraProps& o) const;
};
struct ConsProps {
  double E = 0, nu = 0, ro = 0, alpha = 0, g_dyn = 0;
  int amortissement = 0;
  int mat = 0;
  int mat_origin = 0;
  bool operator<(const ConsProps& o) const;
};

struct CaraVarDef {
  TaperLaw law = TaperLaw::LinY;
  CaraProps orig, mid, ext;
  bool has_or = false, has_mi = false, has_ex = false;
};

struct CaraSpecialDef {
  CaraProps cara;
  SpecialLimits lim;
  bool has_cara = false, has_effort = false;
};

struct MasseDef {
  std::vector<NodalMass> nodal;
  std::vector<BarMass> bars;
  bool lumped = false, consistent = false;
  bool lumped_default = false;
  bool selective = false;
  bool diagonal() const { return lumped || (lumped_default && !consistent); }
  bool any() const {
    return !nodal.empty() || !bars.empty() || lumped || consistent || lumped_default;
  }
};

struct EnvDef {
  Id id = 0;
  std::string name;
  bool comb = false;
  bool has_priv = false;
  EnvWhat what = EnvWhat::Effort;
  int comp = 0;
  ContrFiber fiber = ContrFiber::VY;
  Id contrg = 0;
  bool has_reac = false;
  Id reac_appui = 0;
  int reac_comp = 0;
  struct Source {
    std::string kind;
    Id id = 0;
    double cmin = 1.0, cmax = 1.0;
  };
  std::vector<Source> sources;
};

struct EnvResult {
  Id id = 0;
  std::string name;
  bool has_priv = false;
  EnvWhat what = EnvWhat::Effort;
  Id contrg = 0;
  ContrFiber fiber = ContrFiber::VY;
  std::map<Id, std::pair<Vec6, Vec6>> appui_bounds;
  int comp = 0;
  std::vector<EnvPoint> points;
  Envelope bounds;
  EnvRun run;
  bool has_run = false;
  std::map<Id, std::pair<Vec6, Vec6>> reac_concom;
  int reac_comp = -1;
  struct ContrBound {
    double x = 0;
    std::vector<double> lo, hi;
  };
  std::map<Id, std::vector<ContrBound>> contr;
  std::map<Id, std::map<Id, std::vector<ContrBound>>> contrg_b;
  bool contains_surch = false;
  bool has_depla = false;
  DeplaConcom depla;
  bool has_states = false;
  Envelope states;
};

struct SupportDef {
  std::array<bool, 6> fix{};
  std::array<double, 6> spring{};
  std::vector<double> spring_lt;
  bool spring_di = false;
  double rot = 0;
  int decol = 0;
  int decol_axis = -1;
  Id node = 0;
};

struct ChargDef {
  Id id = 1;
  std::string name;
  std::vector<Load> loads;
  bool is_comb = false;
  std::vector<std::pair<Id, double>> parts;
  struct CableAction {
    std::vector<Id> cables;
    bool tension = false, perte = false, perte_inst = false, relax = false;
    double retrait = 0, uni = 0, relax_cf = 5.0 / 6.0;
  };
  std::vector<CableAction> cable_actions;
};

struct EtudeDef {
  std::vector<EtudeSpec> blocks;
  bool any() const { return !blocks.empty(); }
};

struct CombDef {
  Id id = 0;
  std::string name;
  struct Term {
    std::string kind;
    Id id;
    double coef;
  };
  std::vector<Term> terms;
};

struct ResultsStore {
  std::map<Id, CaseResult> charg;
  std::map<Id, CaseResult> comb;
  std::map<Id, CaseResult> etat;
  std::map<Id, CaseResult> phasage;
  std::map<Id, CaseResult> spectre;
  std::map<Id, CaseResult> incendie;
  std::map<Id, CaseResult> phase_step;
  ModalResults modal;
  bool has_modal = false;
  BucklingResults buckling;
  bool has_buckling = false;
  const CaseResult* find(const std::string& kind, Id id) const;
};

struct Output {
  std::string console;
  std::unique_ptr<std::ofstream> file;
  bool to_file = false;
  std::string last_file_path;
  int message_level = 2;
  void line(const std::string& s);
  void note(const std::string& s);
  std::function<void(const std::string&)> on_console;
  bool latin1 = false;
};

class LegacyRuntime {
 public:
  LegacyRuntime(Env& env, const LegacyOptions& opt);
  ~LegacyRuntime();

  void execute(const Statement& st);
  void end_of_input();
  void dispatch(const Statement& st);
  void dispatch_routed(const Statement& st);
  int failed_line_ = 0;

  Model& snapshot();

  std::optional<Mat6> support_spring6(const SupportDef& s) const;

  std::vector<Load> lower_loads(const std::vector<Load>& loads, const Model* target = nullptr,
                                bool say = true);

  std::vector<Load> self_weight_loads(const std::vector<Id>& list, const Vec3& dir);

  Model snapshot_exact_bars(const std::set<Id>& bars);

  const std::string& title() const { return title_; }
  const std::vector<std::string>& warnings() const { return warnings_; }
  ResultsStore& results() { return store_; }
  Output& output() { return out_; }
  bool exec_charg_requested = false;
  bool exec_modal_requested = false;
  bool exec_buckling_requested = false;
  double etude_pas_hint = 0;
  bool finished = false;

  std::function<bool(const Statement&)> domain_handler;
  std::function<std::string()> domain_block;
  std::shared_ptr<void> domain_state;
  std::function<bool(const std::vector<std::vector<std::string>>&)> domain_resu;
  std::function<void()> domain_sync;
  std::string deck_path;
  std::map<Id, SurchResults> surch_results;
  bool surch_sweep_read = true;
  bool surch_depla_read = true;
  std::map<Id, std::string> surch_titles;
  void stamp_cara(const std::string& kind, Id id);
  std::map<std::pair<std::string, Id>, std::shared_ptr<const std::map<Id, CaraProps>>> result_cara_;
  std::shared_ptr<const std::map<Id, CaraProps>> cara_snap_;
  std::map<std::pair<std::string, Id>, std::set<Id>> result_appuis_;
  std::map<std::pair<std::string, Id>, std::map<Id, SupportDef>> result_appui_defs_;
  struct StudyFamilies {
    bool any = false;
    std::map<Id, std::vector<double>> fam[2];
  };
  std::map<std::pair<std::string, Id>, std::shared_ptr<const StudyFamilies>> result_families_;
  std::shared_ptr<const StudyFamilies> families_snap_;
  std::shared_ptr<const StudyFamilies> families_snapshot();
  const StudyFamilies* families_of(const std::string& kind, Id id) const;
  const StudyFamilies* edit_families_ = nullptr;
  std::map<Id, SupportDef> appui_defs_of(const std::string& kind, Id id) const;
  std::set<Id> appuis_of(const std::string& kind, Id id) const;
  std::map<Id, Vec6> appui_reactions(const CaseResult& r, const std::set<Id>& active,
                                     bool zero_at_held_node = false,
                                     const std::map<Id, SupportDef>* defs = nullptr) const;
  const std::map<Id, CaraProps>& cara_of(const std::string& kind, Id id) const;
  std::vector<double> contr_fibres(const std::map<Id, CaraProps>& cara, Id bid,
                                   const Station& s) const;
  std::map<Id, SurchEnvelope> surch_envelopes;
  std::map<Id, bool> surch_effort_priv;
  std::map<Id, int> surch_reac_priv;
  struct SurchHeads {
    std::string effort, depla;
    bool effort_swap = false;
  };
  std::map<Id, SurchHeads> surch_heads;
  std::set<Id> spectre_linear;
  std::map<Id, std::map<Id, std::vector<EnvResult::ContrBound>>> surch_contr;
  std::map<Id, std::map<Id, std::map<Id, std::vector<EnvResult::ContrBound>>>> surch_contrg;
  std::map<Id, EnvRun> env_results;
  std::map<Id, std::pair<CaseResult, CaseResult>> historique_env;
  std::map<Id, std::vector<std::array<double, 7>>> cable_tension_store;
  struct CableRow {
    double x = 0, y = 0, z = 0, sigma = 0, dsigma = 0;
  };
  struct CableTable {
    Id cable = 0;
    std::vector<CableRow> rows;
    std::vector<CableRow> vertices;
  };
  std::map<std::pair<std::string, Id>, std::vector<CableTable>> cable_tables;
  struct HistorySeries {
    std::string title;
    std::vector<double> times;
    std::vector<CaseResult> states;
    std::vector<std::vector<Vec6>> vel, acc;
    bool kept = true;
    std::map<Id, std::size_t> study_points;
  };
  std::map<Id, HistorySeries> historique_series;
  std::vector<Id> spectre_last;

  std::map<Id, std::vector<double>> etude_stations(StudyFamily which = StudyFamily::Any);
  std::map<Id, std::vector<double>> etude_stations_for(const Model& m,
                                                       StudyFamily which = StudyFamily::Any) const;
  StaticOptions recovery_options();
  const std::map<Id, std::vector<double>>* etude_stations_ref();
  bool in_study_family(Id bid, double x, StudyFamily fam);

  std::map<Id, ContrgDef> contrgs;
  std::map<Id, EnvDef> envs;
  std::map<Id, EnvResult> env_full;
  std::map<Id, std::vector<PseBarSoil>> pse_soil;

 public:
  std::vector<Id> id_list(const Statement& st, std::size_t& i, const std::vector<Id>& all,
                          bool comma_only = false) const;
  std::vector<Id> all_bar_ids() const;
  std::vector<Id> defined_bar_ids() const { return bar_order_; }
  std::vector<Id> all_node_ids() const;
  std::vector<Id> all_appui_ids() const;
  double bar_length(Id bar) const;

  void cmd_noeud(const Statement&);
  void cmd_gener(const Statement&);
  void cmd_barre(const Statement&);
  void cmd_appui(const Statement&);
  void cmd_exc(const Statement&);
  void cmd_art(const Statement&);
  void cmd_beta(const Statement&);
  void cmd_cara(const Statement&);
  void cmd_cons(const Statement&);
  void cmd_charg_open(const Statement&);
  void cmd_comb(const Statement&);
  void cmd_etude(const Statement&);
  void cmd_activer(const Statement&, bool activate);
  void cmd_exec(const Statement&);
  void cmd_get(const Statement&);
  void cmd_sortie(const Statement&);
  void cmd_lister(const Statement&);
  void cmd_resu_line(const Statement&);
  void cmd_projet(const Statement&, bool save);

  void cmd_masse(const Statement&);
  void cmd_contrg(const Statement&);
  void cmd_env(const Statement&);

  void charg_stmt(const Statement&);
  void comb_stmt(const Statement&);
  void etude_stmt(const Statement&);
  void cara_stmt(const Statement&);
  void cons_stmt(const Statement&);
  void appui_stmt(const Statement&);
  void mat_stmt(const Statement&);
  void apply_appui(const std::vector<Id>& ids, const std::vector<Id>& node_ids,
                   const std::array<bool, 6>& fix, int decol, int decol_axis, double rot,
                   const std::vector<double>& el, bool el_di, bool has_el);
  void cara_var_stmt(const Statement&);
  void cara_pse_stmt(const Statement&);
  void cara_special_stmt(const Statement&);
  void masse_stmt(const Statement&);
  void contrg_stmt(const Statement&);
  void env_stmt(const Statement&);
  void compute_comb(const CombDef&);
  std::vector<CaseResult> align_for_comb(const std::vector<const CaseResult*>& srcs, Id cid);
  void compute_env(const EnvDef&);
  void render_resu();
  void save_model_json(const std::string& name);
  std::size_t model_node_index(Id nid) const;

  const Envelope& surch_bounds(Id id);

  void exec_charg(const Statement&);
  void exec_mode(const Statement&);
  void exec_flambement(const Statement&);
  void exec_charg_special(const std::vector<Id>& cases);

  void build_model();
  void invalidate() {
    built_ = false;
    etude_cache_valid_ = false;
    etude_family_valid_ = false;
    families_snap_.reset();
    ++description_gen_;
  }
  unsigned long description_gen() const { return description_gen_; }
  void touch_description() { ++description_gen_; }
  unsigned long description_gen_ = 0;
  void warn(const std::string& s);
  void error(const std::string& s);
  void syntax_error(const Statement& st);
  bool is_error(std::size_t k) const { return k < message_error_.size() && message_error_[k]; }
  bool error_flag() const { return error_flag_; }
  std::string first_error() const;
  int message_line(std::size_t k) const { return k < message_line_.size() ? message_line_[k] : 0; }

  Env& env_;
  LegacyOptions opt_;
  int option_ = 0;
  std::string title_;
  std::vector<std::string> warnings_;
  std::vector<bool> message_error_;
  std::vector<int> message_line_;
  int line_ = 0;
  int read_line_ = 0;
  bool error_flag_ = false;
  Output out_;

  OpenBlock open_;
  Statement pending_;
  std::string pending_sub_;
  void flush_pending();
  bool number_after_list(const Statement& st) const;
  void close_block();
  void top_level(Statement st);
  void misplaced(const Statement& st);

  enum class Mode {
    Top, Nodes, Bars, Charg, ChargBars, ChargNodes, ChargDefor, ChargTemp, ChargAppui,
    Comb, Etude, Pagination, Resu,
    Cara, Cons, Appui, Exc, CaraVar, CaraPse, CaraSpecial, Masse, Contrg, Env, Mat
  };
  Mode mode_ = Mode::Top;
  void charg_line(std::vector<Load>& loads, Mode& sub, const Statement& st);

  struct RawBar {
    Id id, n1, n2;
  };
  std::map<Id, Vec3> nodes_;
  std::vector<Id> node_order_;
  std::map<Id, RawBar> bars_;
  std::vector<Id> bar_order_;
  std::map<Id, CaraProps> cara_;
  std::map<Id, ConsProps> cons_;
  std::map<Id, SupportDef> appui_;
  std::vector<Id> appui_order_;
  std::map<Id, std::array<Vec3, 2>> exc_;
  std::map<Id, Releases> art_;
  std::map<Id, double> beta_;
  std::set<Id> active_bars_, active_appuis_;
  bool selective_activation_ = false;

  std::map<Id, CaraVarDef> cara_var_;
  SoilZoneMap soil_zones_;
  std::set<Id> bef_bars_;
  std::map<Id, CaraSpecialDef> cara_special_;
  MasseDef masse_;
  std::vector<Id> cara_block_bars_;
  TaperLaw cara_block_law_ = TaperLaw::LinY;
  Id cara_special_bar_ = 0;
  int cara_special_section_ = 0;
  std::vector<double> cara_special_nums_;
  std::vector<Id> masse_pending_nodes_, masse_pending_bars_;
  Vec3 masse_exc_or_ = Vec3::Zero(), masse_exc_ex_ = Vec3::Zero();
  std::vector<Id> cara_pending_bars_;
  bool appui_el_open_ = false;
  std::vector<Id> appui_el_ids_, appui_el_nodes_;
  std::array<bool, 6> appui_el_fix_{};
  int appui_el_decol_ = 0, appui_el_axis_ = -1;
  double appui_el_rot_ = 0;
  std::vector<double> appui_el_vals_;
  bool appui_el_di_ = false;
  std::size_t appui_el_need_ = 0;
  std::map<int, ConsProps> mat_props_;
  int open_mat_ = 0;

  std::map<Id, ChargDef> chargs_;
  std::vector<Id> charg_order_;
  ChargDef* open_charg_ = nullptr;
  CombDef open_comb_;
  bool comb_open_ = false;
  bool block_failed_ = false;
  std::map<Id, CombDef> combs_;
  EtudeDef etude_;
  EtudeSpec open_etude_;
  bool etude_open_ = false;
  std::map<Id, std::vector<double>> etude_cache_;
  std::map<Id, std::vector<double>> etude_family_[2];
  bool etude_family_valid_ = false;
  bool etude_cache_valid_ = false;
  ContrgDef open_contrg_;
  bool contrg_open_ = false;
  ContrgKind contrg_kind_ = ContrgKind::Cte;
  std::vector<Id> contrg_pending_bars_;
  ContrgCoeffs contrg_or_, contrg_mi_, contrg_ex_;
  EnvDef open_env_;
  bool env_open_ = false;
  std::string env_cur_kind_;
  std::map<Id, Envelope> surch_bounds_;
  std::string project_;
  std::string pending_block_;
  std::vector<std::vector<std::string>> resu_req_;

  Model model_;
  bool built_ = false;
  std::map<Id, Id> bar_index_;

  ResultsStore store_;
};

struct LegacySession {
  Env env;
  std::unique_ptr<LegacyRuntime> runtime;
  std::unique_ptr<Interp> interp;
  explicit LegacySession(const LegacyOptions& opt = {});
  void run(const std::string& text, const std::string& file = "");

  std::function<void(const Statement&, const Interp::Where&, bool done)> on_statement;
  std::vector<Interp::Where> warning_where;
  Interp::Where failure_where() const;
  Interp::Where last_where;

 private:
  Interp::Where after_end(std::size_t k) const;
};

class ErreurLog {
 public:
  explicit ErreurLog(std::function<void(const std::string&)> sink) : sink_(std::move(sink)) {}
  void header(const std::string& deck);
  void step(const std::string& text);
  void elapsed(double seconds);
  void message(const Interp::Where& at, bool error, const std::string& text);

 private:
  std::function<void(const std::string&)> sink_;
  std::string file_;
  bool file_known_ = false;
  int line_ = -1;
};

}
