#pragma once
#include <map>

#include "keta/envelope.h"

namespace keta {

enum class StudyFamily { Any, Effort, Depla };

struct StudySection {
  double x = 0;
  bool effort = false;
  bool depla = false;
};

enum class EtudeMode { Default, Sup, Seul };

struct EtudeLine {
  std::vector<Id> bars;
  bool all = false;
  std::vector<double> abscissas;
  double step = 0;
  bool absolute = false;
};

struct EtudeSpec {
  EtudeMode mode = EtudeMode::Default;
  bool effort = false, depla = false;
  std::vector<EtudeLine> lines;
};

bool etude_step_is_legal(double lpas);

class EtudePlan {
 public:
  void add_default(const Model& model);

  void add(const Model& model, const EtudeSpec& spec);

  void clear() { bars_.clear(); }
  bool empty() const { return bars_.empty(); }

  const std::vector<StudySection>* sections(Id bar) const;
  const std::map<Id, std::vector<StudySection>>& all() const { return bars_; }

  std::map<Id, std::vector<double>> stations_abs(StudyFamily which = StudyFamily::Any) const;

 private:
  void insert(Id bar, double L, double x, bool effort, bool depla);
  std::map<Id, std::vector<StudySection>> bars_;
};

double bar_axis_length(const Model& model, const Bar& bar);

struct ContrgCoeffs {
  double cfn = 0;
  double cfty = 0;
  double cftz = 0;
  double cfmx = 0;
  double cfmy = 0;
  double cfmz = 0;
  double cst = 0;
};

enum class ContrgKind { Cte, VarLin, VarPara };

struct ContrgRule {
  ContrgKind kind = ContrgKind::Cte;
  ContrgCoeffs or_;
  ContrgCoeffs mi;
  ContrgCoeffs ex;
};

enum class ForceConvention { Keta, Legacy };

struct ContrgDef {
  Id id = 0;
  std::string title;
  ForceConvention convention = ForceConvention::Keta;
  std::map<Id, ContrgRule> bars;

  void set_cte(const std::vector<Id>& bar_ids, const ContrgCoeffs& c);
  void set_var_lin(const std::vector<Id>& bar_ids, const ContrgCoeffs& or_,
                   const ContrgCoeffs& ex);
  void set_var_para(const std::vector<Id>& bar_ids, const ContrgCoeffs& or_,
                    const ContrgCoeffs& mi, const ContrgCoeffs& ex);
  bool defined_for(Id bar) const { return bars.find(bar) != bars.end(); }
};

Station legacy_signs(const Station& st);

ContrgCoeffs contrg_coeffs(const ContrgDef& def, Id bar, double xx);

double contrg_at(const ContrgDef& def, Id bar, double xx, const Station& st,
                 bool include_cst = true);

enum class ContrFiber { VY, WY, VZ, WZ, VYVZ, VYWZ, WYVZ, WYWZ };

struct SectionFibers {
  double vy = 0, wy = 0, vz = 0, wz = 0;
};

SectionFibers section_fibers(const Section& sec);

double fiber_sigma(const Model& model, const Bar& bar, const Station& st, ContrFiber fiber,
                   bool legacy_sign = false);

enum class EnvWhat { Effort, Depla, Contr, Contrg, Press };

struct EnvSpec {
  EnvWhat what = EnvWhat::Effort;

  Id bar = 0;
  std::size_t station = 0;
  Id node = 0;

  int comp = 0;

  ContrFiber fiber = ContrFiber::VY;
  bool sigma_legacy_sign = false;
  const ContrgDef* contrg = nullptr;
  bool contrg_include_cst = true;

  bool has_reac = false;
  Id reac_node = 0;
  int reac_comp = 0;
};

struct EnvSource {
  const CaseResult* r = nullptr;
  double cmin = 1.0, cmax = 1.0;
  std::vector<const CaseResult*> alts;
  bool skip_null = false;
  std::vector<const CaseResult*> raw;
};

inline EnvSource env_source(const CaseResult& r, double coef = 1.0) {
  return EnvSource{&r, coef, coef, {}, false, {}};
}
inline EnvSource env_source_range(const CaseResult& r, double cmin, double cmax) {
  return EnvSource{&r, cmin, cmax, {}, false, {}};
}
EnvSource env_source_of_env(const Envelope& e, double cmin = 1.0, double cmax = 1.0);

struct EnvPoint {
  Id bar = 0;
  std::size_t station = 0;
  double x = 0;
  double max = 0, min = 0;
  std::vector<double> coef_max, coef_min;
  std::vector<std::size_t> alt_max, alt_min;
  Station st_max, st_min;
};

struct DeplaConcom {
  int comp = 0;
  std::map<Id, std::pair<Vec6, Vec6>> nodes;
  std::vector<EnvPoint> points;
};

struct DeplaAlt {
  const CaseResult* r = nullptr;
  const DeplaConcom* env = nullptr;
  bool hi = false;
  double c = 1.0;
};
using DeplaTerm = std::vector<DeplaAlt>;

DeplaConcom env_run_depla(const Model& model, int comp, const std::vector<DeplaTerm>& terms);

struct EnvRun {
  double max = 0, min = 0;
  std::vector<double> coef_max, coef_min;
  std::vector<std::size_t> alt_max, alt_min;
  CaseResult state_max, state_min;
  bool has_reac = false;
  double reac_max = 0, reac_min = 0;
  std::vector<double> reac_coef_max, reac_coef_min;
  Vec6 reac_state_max = Vec6::Zero(), reac_state_min = Vec6::Zero();
};

double env_value(const Model& model, const EnvSpec& spec, const CaseResult& r);

EnvRun env_run(const Model& model, const EnvSpec& spec, const std::vector<EnvSource>& sources);

std::vector<EnvPoint> env_run_sections(const Model& model, const EnvSpec& spec,
                                       const std::vector<EnvSource>& sources);

}
