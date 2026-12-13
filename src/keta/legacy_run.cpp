#include "keta/legacy_run.h"

#include <algorithm>
#include <deque>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <functional>
#include <set>
#include <sstream>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#if defined(__GLIBC__)
#include <malloc.h>
#endif

#include "keta/legacy.h"
#include "keta/assembly.h"
#include "keta/bef.h"
#include "keta/legacy_domains.h"
#include "keta/legacy_edit.h"

namespace keta::legacy {
namespace {

void release_free_memory() {
#if defined(__GLIBC__)
  malloc_trim(0);
#endif
}

constexpr int kDecolOff = 2;

Id history_short_bar(const LegacyRuntime::HistorySeries& hs, const std::vector<Id>& order) {
  std::size_t most = 0;
  for (const auto& [bar, n] : hs.study_points) most = std::max(most, n);
  for (Id bar : order)
    if (auto it = hs.study_points.find(bar); it != hs.study_points.end() && it->second < most)
      return bar;
  return 0;
}

std::unordered_map<Id, const Bar*> bars_by_id(const Model& m) {
  std::unordered_map<Id, const Bar*> out;
  out.reserve(m.bars.size());
  for (const Bar& b : m.bars) out.emplace(b.id, &b);
  return out;
}

int model_has_bar(const Model& m, Id id) {
  try {
    const int ix = m.bar_index(id);
    return m.bars[static_cast<std::size_t>(ix)].id == id ? ix : -1;
  } catch (const Error&) {
    return -1;
  }
}

std::string upper(std::string s) {
  for (char& c : s) c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
  return s;
}

bool is_integer(const std::string& s) {
  if (s.empty()) return false;
  std::size_t k = (s[0] == '-' || s[0] == '+') ? 1 : 0;
  if (k == s.size()) return false;
  for (; k < s.size(); ++k)
    if (!std::isdigit(static_cast<unsigned char>(s[k]))) return false;
  return true;
}

bool is_id_tok(const Tok& t) { return !t.str && is_integer(t.s); }

bool is_uid_tok(const Tok& t) {
  return !t.str && is_integer(t.s) && t.s[0] != '-' && t.s[0] != '+';
}

bool is_num_tok(const Tok& t) { return !t.str && is_legacy_number(t.s); }
double num(const Tok& t) { return legacy_num(t.s); }
double num(const Statement& st, std::size_t i) {
  require(i < st.size(), "valeur attendue apres '" +
                             (i > 0 && i - 1 < st.size() ? st[i - 1].s : std::string()) + "'");
  return legacy_num(st[i].s);
}

std::string fmt(double v) {
  char buf[32];
  std::snprintf(buf, sizeof buf, "%.6g", v);
  return buf;
}

bool cara_keyword(const std::string& key, double v, CaraProps& p, std::array<bool, 13>& set) {
  static const char* const kWords[13] = {"SX", "SY", "SZ", "IX", "IY", "IZ", "IPOL",
                                         "VY", "WY", "VZ", "WZ", "EXTY", "EXTZ"};
  for (int k = 0; k < 13; ++k)
    if (key == kWords[k] && set[static_cast<std::size_t>(k)]) return false;
  if (key == "SX") { p.sx = v; set[0] = true; }
  else if (key == "SY") { p.sy = v; set[1] = true; }
  else if (key == "SZ") { p.sz = v; set[2] = true; }
  else if (key == "IX") { p.ix = v; set[3] = true; }
  else if (key == "IY") { p.iy = v; set[4] = true; }
  else if (key == "IZ") { p.iz = v; set[5] = true; }
  else if (key == "IPOL") { p.ipol = v; set[6] = true; }
  else if (key == "VY") { p.vy = v; set[7] = true; }
  else if (key == "WY") { p.wy = v; set[8] = true; }
  else if (key == "VZ") { p.vz = v; set[9] = true; }
  else if (key == "WZ") { p.wz = v; set[10] = true; }
  else if (key == "EXTY") { p.exty = v; set[11] = true; }
  else if (key == "EXTZ") { p.extz = v; set[12] = true; }
  else return false;
  return true;
}

void cara_merge(CaraProps& dst, const CaraProps& src, const std::array<bool, 13>& set) {
  if (set[0]) dst.sx = src.sx;
  if (set[1]) dst.sy = src.sy;
  if (set[2]) dst.sz = src.sz;
  if (set[3]) dst.ix = src.ix;
  if (set[4]) dst.iy = src.iy;
  if (set[5]) dst.iz = src.iz;
  if (set[6]) dst.ipol = src.ipol;
  if (set[7]) dst.vy = src.vy;
  if (set[8]) dst.wy = src.wy;
  if (set[9]) dst.vz = src.vz;
  if (set[10]) dst.wz = src.wz;
  if (set[11]) dst.exty = src.exty;
  if (set[12]) dst.extz = src.extz;
}

SectionProps cara_to_props(const CaraProps& c) {
  SectionProps p;
  p.A = c.sx;
  p.Avy = c.sy;
  p.Avz = c.sz;
  p.Iz = c.iz > 0 ? c.iz : c.iy;
  p.Iy = c.iy > 0 ? c.iy : c.iz;
  p.J = c.ix > 0 ? c.ix : std::max(p.Iy, p.Iz);
  p.ysc = c.exty;
  p.zsc = c.extz;
  return p;
}

Mat6 to_grill_frame(const Mat6& plane) {
  static const int kPlane[3] = {0, 1, 5};
  static const int kGrill[3] = {3, 2, 4};
  Mat6 out = Mat6::Zero();
  for (int a = 0; a < 3; ++a)
    for (int b = 0; b < 3; ++b) out(kGrill[a], kGrill[b]) = plane(kPlane[a], kPlane[b]);
  return out;
}

Load scaled_load(Load l, double c) {
  l.F *= c;
  l.M *= c;
  l.F2 *= c;
  l.M2 *= c;
  l.dt *= c;
  l.gy *= c;
  l.gz *= c;
  l.g *= c;
  for (auto& d : l.disp)
    if (d) *d *= c;
  l.strain *= c;
  l.kappa_y *= c;
  l.kappa_z *= c;
  l.strain2 *= c;
  l.kappa_y2 *= c;
  l.kappa_z2 *= c;
  l.dvy *= c;
  l.dvz *= c;
  l.dthx *= c;
  l.grad *= c;
  return l;
}

}

bool CaraProps::operator<(const CaraProps& o) const {
  return std::tie(sx, sy, sz, ix, iy, iz, ipol, vy, wy, vz, wz, exty, extz) <
         std::tie(o.sx, o.sy, o.sz, o.ix, o.iy, o.iz, o.ipol, o.vy, o.wy, o.vz, o.wz,
                  o.exty, o.extz);
}
bool CaraProps::operator==(const CaraProps& o) const { return !(*this < o) && !(o < *this); }
bool ConsProps::operator<(const ConsProps& o) const {
  return std::tie(E, nu, ro, alpha, g_dyn, amortissement, mat, mat_origin) <
         std::tie(o.E, o.nu, o.ro, o.alpha, o.g_dyn, o.amortissement, o.mat, o.mat_origin);
}

const CaseResult* ResultsStore::find(const std::string& kind, Id id) const {
  auto pick = [&](const std::map<Id, CaseResult>& m) -> const CaseResult* {
    auto it = m.find(id);
    return it == m.end() ? nullptr : &it->second;
  };
  if (kind == "CHARG") return pick(charg);
  if (kind == "COMB") return pick(comb);
  if (kind == "ETAT") return pick(etat);
  if (kind == "PHASAGE") return pick(phasage);
  if (kind == "SPECTRE") return pick(spectre);
  if (kind == "INCENDIE") return pick(incendie);
  if (kind == "PHASE_STEP") return pick(phase_step);
  return nullptr;
}

void Output::note(const std::string& s) {
  console += s + "\n";
  if (on_console) on_console(s);
}

void Output::line(const std::string& s) {
  if (to_file && file && file->good())
    *file << (latin1 ? utf8_to_latin1(s) : s) << '\n';
  else {
    console += s + "\n";
    if (on_console) on_console(s);
  }
}

std::shared_ptr<const LegacyRuntime::StudyFamilies> LegacyRuntime::families_snapshot() {
  if (!families_snap_) {
    auto f = std::make_shared<StudyFamilies>();
    f->any = etude_.any();
    if (f->any) {
      in_study_family(0, 0.0, StudyFamily::Effort);
      f->fam[0] = etude_family_[0];
      f->fam[1] = etude_family_[1];
    }
    families_snap_ = f;
  }
  return families_snap_;
}

const LegacyRuntime::StudyFamilies* LegacyRuntime::families_of(const std::string& kind, Id id) const {
  auto it = result_families_.find({kind, id});
  return it == result_families_.end() ? nullptr : it->second.get();
}

void LegacyRuntime::stamp_cara(const std::string& kind, Id id) {
  if (!cara_snap_ || *cara_snap_ != cara_)
    cara_snap_ = std::make_shared<const std::map<Id, CaraProps>>(cara_);
  result_cara_[{kind, id}] = cara_snap_;
  result_families_[{kind, id}] = families_snapshot();
  const std::vector<Id> act = all_appui_ids();
  result_appuis_[{kind, id}] = std::set<Id>(act.begin(), act.end());
}

std::set<Id> LegacyRuntime::appuis_of(const std::string& kind, Id id) const {
  auto it = result_appuis_.find({kind, id});
  if (it != result_appuis_.end()) return it->second;
  const std::vector<Id> act = all_appui_ids();
  return std::set<Id>(act.begin(), act.end());
}

std::map<Id, SupportDef> LegacyRuntime::appui_defs_of(const std::string& kind, Id id) const {
  std::map<Id, SupportDef> d = appui_;
  auto it = result_appui_defs_.find({kind, id});
  if (it != result_appui_defs_.end())
    for (const auto& [a, s] : it->second) d[a] = s;
  return d;
}

std::map<Id, Vec6> LegacyRuntime::appui_reactions(const CaseResult& r, const std::set<Id>& active,
                                               bool zero_at_held_node,
                                               const std::map<Id, SupportDef>* defs) const {
  const std::map<Id, SupportDef>& appui_ = defs ? *defs : this->appui_;
  std::map<Id, Vec6> out;
  std::map<Id, std::array<bool, 6>> taken;
  for (Id aid : appui_order_) {
    if (!active.count(aid)) continue;
    auto ad = appui_.find(aid);
    if (ad == appui_.end()) continue;
    const SupportDef& s = ad->second;
    Vec6 R = Vec6::Zero();
    const Reaction* re = nullptr;
    for (const Reaction& x : r.reactions)
      if (x.node == s.node) re = &x;
    std::array<bool, 6>& tk = taken[s.node];
    for (std::size_t c = 0; c < 6; ++c) {
      const bool holds = s.fix[c] || s.spring[c] != 0 || !s.spring_lt.empty();
      if (!holds || tk[c]) continue;
      tk[c] = true;
      if (re) R(static_cast<int>(c)) = re->R(static_cast<int>(c));
    }
    out[aid] = R;
  }
  if (zero_at_held_node)
    for (Id aid : appui_order_) {
      if (active.count(aid) || out.count(aid)) continue;
      auto ad = appui_.find(aid);
      if (ad != appui_.end() && taken.count(ad->second.node)) out[aid] = Vec6::Zero();
    }
  return out;
}

const std::map<Id, CaraProps>& LegacyRuntime::cara_of(const std::string& kind, Id id) const {
  auto it = result_cara_.find({kind, id});
  return it != result_cara_.end() && it->second ? *it->second : cara_;
}

std::vector<double> LegacyRuntime::contr_fibres(const std::map<Id, CaraProps>& cara, Id bid,
                                             const Station& s) const {
  std::vector<double> v(option_ == 2 ? 4 : 2, 0.0);
  auto it = cara.find(bid);
  if (it == cara.end()) return v;
  CaraProps cp = it->second;
  if (auto vr = cara_var_.find(bid); vr != cara_var_.end() && vr->second.has_or && vr->second.has_ex) {
    const CaraVarDef& d = vr->second;
    double L = 0;
    if (auto rb = bars_.find(bid); rb != bars_.end())
      L = (nodes_.at(rb->second.n2) - nodes_.at(rb->second.n1)).norm();
    const double t = L > 0 ? std::clamp(s.x / L, 0.0, 1.0) : 0.0;
    TaperedVar var;
    var.law = d.law;
    var.orig = cara_to_props(d.orig);
    var.mid = cara_to_props(d.mid);
    var.ext = cara_to_props(d.ext);
    const SectionProps sp = tapered_props_at(var, t);
    auto interp = [&](double a, double m, double b) {
      if (d.law == TaperLaw::Para && d.has_mi)
        return a * (1 - t) * (1 - 2 * t) + 4 * m * t * (1 - t) + b * t * (2 * t - 1);
      return a + (b - a) * t;
    };
    cp.sx = sp.A;
    cp.iy = sp.Iy;
    cp.iz = sp.Iz;
    cp.vy = interp(d.orig.vy, d.mid.vy, d.ext.vy);
    cp.wy = interp(d.orig.wy, d.mid.wy, d.ext.wy);
    cp.vz = interp(d.orig.vz, d.mid.vz, d.ext.vz);
    cp.wz = interp(d.orig.wz, d.mid.wz, d.ext.wz);
  }
  if (cp.sx <= 0 && option_ != 1) return v;
  auto sigma = [&](double y, double z) {
    double sg = cp.sx > 0 ? -s.N / cp.sx : 0.0;
    if (cp.iy > 0) sg += -s.My * z / cp.iy;
    if (cp.iz > 0) sg += s.Mz * y / cp.iz;
    return sg;
  };
  if (option_ == 0) v = {sigma(cp.vy, 0), sigma(-cp.wy, 0)};
  else if (option_ == 1) v = {sigma(0, cp.vz), sigma(0, -cp.wz)};
  else v = {sigma(cp.vy, cp.vz), sigma(-cp.wy, cp.vz), sigma(cp.vy, -cp.wz), sigma(-cp.wy, -cp.wz)};
  return v;
}

LegacyRuntime::LegacyRuntime(Env& env, const LegacyOptions& opt) : env_(env), opt_(opt) {
  out_.latin1 = opt.files_latin1;
}
LegacyRuntime::~LegacyRuntime() = default;

void LegacyRuntime::warn(const std::string& s) {
  warnings_.push_back(s);
  message_error_.push_back(false);
  message_line_.push_back(line_);
  if (out_.message_level >= 2) out_.line("### AVERTISSEMENT ### " + s);
}

void LegacyRuntime::syntax_error(const Statement& st) {
  error(open_.cmd ? syntax_message(open_, st) : std::string("mot clef mal place"));
}

void LegacyRuntime::error(const std::string& s) {
  warnings_.push_back(s);
  message_error_.push_back(true);
  message_line_.push_back(line_);
  error_flag_ = true;
}

std::vector<Id> LegacyRuntime::all_bar_ids() const {
  std::vector<Id> v;
  for (Id b : bar_order_)
    if (!selective_activation_ || active_bars_.count(b)) v.push_back(b);
  return v;
}
std::vector<Id> LegacyRuntime::all_node_ids() const {
  std::vector<Id> v;
  for (Id n : node_order_) v.push_back(n);
  return v;
}
double LegacyRuntime::bar_length(Id bar) const {
  auto rb = bars_.find(bar);
  if (rb == bars_.end()) return 0.0;
  auto n1 = nodes_.find(rb->second.n1), n2 = nodes_.find(rb->second.n2);
  return n1 != nodes_.end() && n2 != nodes_.end() ? (n2->second - n1->second).norm() : 0.0;
}
std::vector<Id> LegacyRuntime::all_appui_ids() const {
  std::vector<Id> v;
  for (Id a : appui_order_)
    if (!selective_activation_ || active_appuis_.count(a)) v.push_back(a);
  return v;
}

std::vector<Id> LegacyRuntime::id_list(const Statement& st, std::size_t& i,
                                    const std::vector<Id>& all, bool comma_only) const {
  std::vector<Id> out;
  bool expect_item = true;
  while (i < st.size()) {
    if (st[i].s == ",") {
      ++i;
      expect_item = true;
      continue;
    }
    if (comma_only && !expect_item) break;
    expect_item = false;
    std::string u = st[i].str ? "" : upper(st[i].s);
    if (u == "TOUT" || u == "TOUTES") {
      out = all;
      ++i;
      continue;
    }
    if (!is_uid_tok(st[i])) break;
    Id start = static_cast<Id>(num(st, i));
    ++i;
    std::size_t save = i;
    if (i < st.size() && upper(st[i].s) == "A") {
      ++i;
      if (i < st.size() && is_id_tok(st[i])) {
        Id end = static_cast<Id>(num(st, i));
        ++i;
        Id step = 1;
        if (i + 1 < st.size() && upper(st[i].s) == "PAS" && is_id_tok(st[i + 1])) {
          step = static_cast<Id>(num(st, i + 1));
          i += 2;
        }
        require(step != 0, "PAS nul dans une liste");
        if (step > 0)
          for (Id k = start; k <= end; k += step) out.push_back(k);
        else
          for (Id k = start; k >= end; k += step) out.push_back(k);
        continue;
      }
      i = save;
    }
    out.push_back(start);
  }
  return out;
}

void LegacyRuntime::cmd_noeud(const Statement& st) {
  if (st.size() == 1) {
    mode_ = Mode::Nodes;
    return;
  }
  bool has_kw = false;
  for (std::size_t k = 1; k < st.size(); ++k) {
    std::string u = st[k].str ? "" : upper(st[k].s);
    if (u == "X" || u == "Y" || u == "Z") has_kw = true;
  }
  Vec3 c = Vec3::Zero();
  std::vector<Id> ids;
  if (has_kw) {
    std::size_t i = 1;
    ids = id_list(st, i, all_node_ids());
    require(!ids.empty(), "NOEUD sans identifiant");
    while (i + 1 < st.size()) {
      std::string k = upper(st[i].s);
      if (!is_num_tok(st[i + 1])) break;
      double v = num(st, i + 1);
      if (k == "X") c.x() = v;
      else if (k == "Y") c.y() = v;
      else if (k == "Z") c.z() = v;
      else break;
      i += 2;
    }
    if (i < st.size()) syntax_error(st);
  } else {
    std::size_t arity = option_ == 2 ? 3 : 2;
    std::size_t split = st.size();
    std::size_t got = 0;
    while (split > 1 && got < arity) {
      const Tok& t = st[split - 1];
      if (t.str || !is_num_tok(t)) break;
      if (split >= 2) {
        std::string prev = st[split - 2].str ? "" : upper(st[split - 2].s);
        if (prev == "A" || prev == "PAS") break;
      }
      --split;
      ++got;
    }
    bool list_empty = split <= 1 || !(is_id_tok(st[1]) || upper(st[1].s) == "TOUT" ||
                                      upper(st[1].s) == "TOUTES");
    if (split == 1 && got > 2) {
      ++split;
      --got;
    } else if (list_empty && got > 2 && is_id_tok(st[split])) {
      ++split;
      --got;
    }
    require(got >= 2, "coordonnees de noeud incompletes");
    Statement listpart(st.begin(), st.begin() + static_cast<long>(split));
    std::size_t i = 1;
    ids = id_list(listpart, i, all_node_ids());
    require(!ids.empty(), "NOEUD sans identifiant");
    std::vector<double> coords;
    for (std::size_t k = split; k < st.size(); ++k)
      if (is_num_tok(st[k])) coords.push_back(num(st, k));
    require(coords.size() >= 2, "coordonnees de noeud incompletes");
    c = Vec3(coords[0], coords[1], coords.size() > 2 ? coords[2] : 0.0);
  }
  for (Id n : ids) {
    if (!nodes_.count(n)) node_order_.push_back(n);
    nodes_[n] = c;
  }
  invalidate();
}

void LegacyRuntime::cmd_gener(const Statement& st) {
  require(st.size() >= 3 && is_num_tok(st[1]), "GENER invalide");
  int n = static_cast<int>(num(st, 1));
  std::string what = upper(st[2].s);
  std::size_t i = 3;
  auto grab = [&](double& v0, double& pas) {
    require(i < st.size() && is_num_tok(st[i]), "GENER — valeur attendue");
    v0 = num(st, i++);
    pas = (i < st.size() && is_num_tok(st[i])) ? num(st, i++) : 0.0;
  };
  auto leading_id = [&](double& j, double& pas0) {
    if (i < st.size() && is_num_tok(st[i])) grab(j, pas0);
  };
  if (what == "NOEUD") {
    double j = 1, pas0 = 1, x0 = 0, px = 0, y0 = 0, py = 0, z0 = 0, pz = 0;
    leading_id(j, pas0);
    while (i < st.size()) {
      std::string key = upper(st[i++].s);
      if (key == "ID") grab(j, pas0);
      else if (key == "X") grab(x0, px);
      else if (key == "Y") grab(y0, py);
      else if (key == "Z") grab(z0, pz);
      else warn("GENER NOEUD — mot '" + key + "' ignore");
    }
    if (pas0 == 0) pas0 = 1;
    for (int k = 0; k < n; ++k) {
      Id id = static_cast<Id>(j + k * pas0);
      Vec3 c(x0 + k * px, y0 + k * py, z0 + k * pz);
      if (!nodes_.count(id)) node_order_.push_back(id);
      nodes_[id] = c;
    }
  } else if (what == "BARRE") {
    double j = 1, pas0 = 1, n1 = 0, p1 = 0, n2 = 0, p2 = 0;
    leading_id(j, pas0);
    while (i < st.size()) {
      std::string key = upper(st[i++].s);
      if (key == "ID") grab(j, pas0);
      else if (key == "DE") grab(n1, p1);
      else if (key == "A") grab(n2, p2);
      else warn("GENER BARRE — mot '" + key + "' ignore");
    }
    if (pas0 == 0) pas0 = 1;
    for (int k = 0; k < n; ++k) {
      Id id = static_cast<Id>(j + k * pas0);
      RawBar b{id, static_cast<Id>(n1 + k * p1), static_cast<Id>(n2 + k * p2)};
      if (!bars_.count(id)) bar_order_.push_back(id);
      bars_[id] = b;
    }
  } else {
    warn("GENER '" + what + "' non reconnu");
  }
  invalidate();
}

void LegacyRuntime::cmd_barre(const Statement& st) {
  if (st.size() == 1) {
    mode_ = Mode::Bars;
    return;
  }
  bool has_de = false;
  for (std::size_t k = 1; k < st.size(); ++k)
    if (!st[k].str && upper(st[k].s) == "DE") has_de = true;
  Id n1 = 0, n2 = 0;
  std::vector<Id> ids;
  if (has_de) {
    std::size_t i = 1;
    ids = id_list(st, i, all_bar_ids());
    require(!ids.empty(), "BARRE sans identifiant");
    require(i + 3 < st.size() && upper(st[i].s) == "DE" && upper(st[i + 2].s) == "A",
            "BARRE DE j1 A j2");
    n1 = static_cast<Id>(num(st, i + 1));
    n2 = static_cast<Id>(num(st, i + 3));
  } else {
    std::vector<std::size_t> numpos;
    for (std::size_t k = 1; k < st.size(); ++k)
      if (is_num_tok(st[k])) numpos.push_back(k);
    require(numpos.size() >= 3, "BARRE — noeuds manquants");
    std::size_t split = numpos[numpos.size() - 2];
    Statement listpart(st.begin(), st.begin() + static_cast<long>(split));
    std::size_t i = 1;
    ids = id_list(listpart, i, all_bar_ids());
    require(!ids.empty(), "BARRE sans identifiant");
    n1 = static_cast<Id>(num(st[numpos[numpos.size() - 2]]));
    n2 = static_cast<Id>(num(st[numpos[numpos.size() - 1]]));
  }
  for (Id b : ids) {
    if (!bars_.count(b)) bar_order_.push_back(b);
    bars_[b] = {b, n1, n2};
  }
  invalidate();
}

void LegacyRuntime::cmd_appui(const Statement& st) {
  if (st.size() == 1) {
    mode_ = Mode::Appui;
    return;
  }
  std::size_t i = 1;
  std::vector<Id> ids = id_list(st, i, all_node_ids());
  require(!ids.empty(), "APPUI sans liste");
  std::vector<Id> node_ids = ids;
  if (i < st.size() && upper(st[i].s) == "NOEUD") {
    ++i;
    node_ids = id_list(st, i, all_node_ids());
    require(node_ids.size() == ids.size(),
            "APPUI — listes appuis/noeuds de longueurs differentes");
  }
  int decol = 0, decol_axis = -1;
  double rot = 0;
  std::array<bool, 6> fix{};
  std::vector<double> el;
  bool el_di = false, has_el = false;
  while (i < st.size()) {
    std::string d = st[i].str ? "" : upper(st[i].s);
    if (d == "DX") fix[0] = true;
    else if (d == "DY") fix[1] = true;
    else if (d == "DZ") fix[2] = true;
    else if (d == "RX") fix[3] = true;
    else if (d == "RY") fix[4] = true;
    else if (d == "RZ") fix[5] = true;
    else if (d == "DECOL") {
      decol = +1;
      if (i + 1 < st.size()) {
        std::string a = upper(st[i + 1].s);
        if (a == "NON") {
          decol = kDecolOff;
          ++i;
        } else if (a == "X" || a == "Y" || a == "Z") {
          decol_axis = a == "X" ? 0 : (a == "Y" ? 1 : 2);
          ++i;
          if (i + 1 < st.size()) {
            std::string sgn = upper(st[i + 1].s);
            if (sgn == "POS") {
              decol = +1;
              ++i;
            } else if (sgn == "NEG") {
              decol = -1;
              ++i;
            }
          }
        }
      }
    } else if (d == "POS" && decol != 0 && decol != kDecolOff) decol = +1;
    else if (d == "NEG" && decol != 0 && decol != kDecolOff) decol = -1;
    else if (d == "ROT" && i + 1 < st.size() && is_num_tok(st[i + 1])) {
      rot = num(st, i + 1);
      ++i;
    } else if (d == "EL") {
      has_el = true;
      if (i + 1 < st.size() && upper(st[i + 1].s) == "DI") {
        el_di = true;
        ++i;
      }
      ++i;
      while (i < st.size() && (is_num_tok(st[i]) || st[i].s == ",")) {
        if (st[i].s != ",") el.push_back(num(st, i));
        ++i;
      }
      continue;
    } else {
      syntax_error(st);
    }
    ++i;
  }
  if (has_el) {
    bool plane = option_ != 2;
    std::size_t need = el_di ? (plane ? 3u : 6u) : (plane ? 6u : 21u);
    if (el.size() < need) {
      appui_el_open_ = true;
      appui_el_ids_ = ids;
      appui_el_nodes_ = node_ids;
      appui_el_fix_ = fix;
      appui_el_decol_ = decol;
      appui_el_axis_ = decol_axis;
      appui_el_rot_ = rot;
      appui_el_vals_ = el;
      appui_el_di_ = el_di;
      appui_el_need_ = need;
      mode_ = Mode::Appui;
      return;
    }
  }
  apply_appui(ids, node_ids, fix, decol, decol_axis, rot, el, el_di, has_el);
}

void LegacyRuntime::apply_appui(const std::vector<Id>& ids, const std::vector<Id>& node_ids,
                             const std::array<bool, 6>& fix, int decol, int decol_axis,
                             double rot, const std::vector<double>& el, bool el_di,
                             bool has_el) {
  for (std::size_t k = 0; k < ids.size(); ++k) {
    Id a = ids[k];
    if (!appui_.count(a)) appui_order_.push_back(a);
    else warn("redefinition de l'appui : " + std::to_string(a));
    SupportDef& s = appui_[a];
    s.node = node_ids[k];
    if (std::any_of(fix.begin(), fix.end(), [](bool f) { return f; })) s.fix = fix;
    s.rot = rot;
    if (decol == kDecolOff) {
      s.decol = 0;
    } else if (decol != 0) {
      s.decol = decol;
      s.decol_axis = decol_axis;
    }
    if (has_el) {
      if (el_di && rot == 0) {
        std::array<double, 6> ks{};
        if (option_ == 0) {
          if (el.size() > 0) ks[0] = el[0];
          if (el.size() > 1) ks[1] = el[1];
          if (el.size() > 2) ks[5] = el[2];
        } else if (option_ == 1) {
          if (el.size() > 0) ks[3] = el[0];
          if (el.size() > 1) ks[2] = el[1];
          if (el.size() > 2) ks[4] = el[2];
        } else {
          for (std::size_t c = 0; c < 6 && c < el.size(); ++c) ks[c] = el[c];
        }
        s.spring = ks;
        s.spring_lt.clear();
      } else {
        s.spring = {};
        s.spring_lt = el;
        s.spring_di = el_di;
      }
    }
  }
  invalidate();
}

void LegacyRuntime::cmd_exc(const Statement& st) {
  if (st.size() == 1) {
    mode_ = Mode::Exc;
    return;
  }
  std::size_t i = 1;
  std::vector<Id> ids = id_list(st, i, all_bar_ids());
  std::array<Vec3, 2> e{Vec3::Zero(), Vec3::Zero()};
  while (i < st.size()) {
    std::string end = upper(st[i++].s);
    int slot = end == "OR" ? 0 : (end == "EX" ? 1 : -1);
    if (slot < 0) {
      syntax_error(st);
      continue;
    }
    Vec3 vv = Vec3::Zero();
    int comp = 0;
    while (i < st.size()) {
      std::string k = st[i].str ? "" : upper(st[i].s);
      if (k == "X" || k == "Y" || k == "Z") {
        comp = k[0] - 'X';
        ++i;
        continue;
      }
      if (!is_num_tok(st[i])) break;
      const double x = num(st, i++);
      if (comp < 3) vv(comp++) = x;
      else warn("EXC — composante en trop ignoree");
    }
    e[static_cast<std::size_t>(slot)] = vv;
  }
  for (Id b : ids) exc_[b] = e;
  invalidate();
}

void LegacyRuntime::cmd_art(const Statement& st) {
  std::size_t i = 1;
  std::vector<Id> ids = id_list(st, i, all_bar_ids());
  Releases rel{};
  int base = 0;
  while (i < st.size()) {
    std::string t = upper(st[i++].s);
    if (t == "OR") base = 0;
    else if (t == "EX") base = 6;
    else if (t == "RX") rel[static_cast<std::size_t>(base + 3)] = true;
    else if (t == "RY") rel[static_cast<std::size_t>(base + 4)] = true;
    else if (t == "RZ") rel[static_cast<std::size_t>(base + 5)] = true;
    else syntax_error(st);
  }
  for (Id b : ids) art_[b] = rel;
  invalidate();
}

void LegacyRuntime::cmd_beta(const Statement& st) {
  std::size_t i = 1;
  std::vector<Id> ids = id_list(st, i, all_bar_ids());
  require(i < st.size() && is_num_tok(st[i]), "BETA attend un angle");
  double b = num(st, i);
  for (Id id : ids) beta_[id] = b;
  invalidate();
}

void LegacyRuntime::cmd_cara(const Statement& st) {
  if (st.size() == 1) {
    cara_pending_bars_.clear();
    mode_ = Mode::Cara;
    return;
  }
  if (st.size() >= 2 && !st[1].str) {
    std::string w1 = upper(st[1].s);
    if (w1 == "VAR") {
      std::size_t i = 2;
      require(i < st.size(), "CARA VAR <LIN Y, LIN Z, PARA>");
      std::string k = upper(st[i++].s);
      if (same_keyword(k, "LIN")) {
        require(i < st.size(), "CARA VAR LIN <Y, Z>");
        std::string ax = upper(st[i++].s);
        require(ax == "Y" || ax == "Z", "CARA VAR LIN attend Y ou Z (manuel p.59)");
        cara_block_law_ = ax == "Y" ? TaperLaw::LinY : TaperLaw::LinZ;
      } else if (same_keyword(k, "PARA")) {
        cara_block_law_ = TaperLaw::Para;
      } else {
        fail("CARA VAR '" + k + "' — attendu LIN Y, LIN Z ou PARA (manuel p.59)");
      }
      cara_block_bars_ = id_list(st, i, all_bar_ids());
      for (Id b : cara_block_bars_) {
        CaraVarDef d;
        d.law = cara_block_law_;
        cara_var_[b] = d;
      }
      mode_ = Mode::CaraVar;
      invalidate();
      if (i < st.size()) cara_var_stmt(Statement(st.begin() + static_cast<long>(i), st.end()));
      return;
    }
    if (w1 == "PSE") {
      if (st.size() == 2) {
        cara_block_bars_.clear();
        mode_ = Mode::CaraPse;
        return;
      }
      mode_ = Mode::CaraPse;
      Statement rest(st.begin() + 2, st.end());
      cara_pse_stmt(rest);
      return;
    }
    if (w1 == "SPECIAL") {
      require(st.size() >= 3 && is_id_tok(st[2]), "CARA SPECIAL j (manuel p.210)");
      cara_special_bar_ = static_cast<Id>(num(st, 2));
      cara_special_[cara_special_bar_] = CaraSpecialDef{};
      cara_special_section_ = 0;
      cara_special_nums_.clear();
      mode_ = Mode::CaraSpecial;
      invalidate();
      return;
    }
  }
  std::size_t i = 1;
  std::vector<Id> ids = id_list(st, i, all_bar_ids());
  if (i >= st.size() && !ids.empty()) {
    cara_pending_bars_ = ids;
    mode_ = Mode::Cara;
    return;
  }
  CaraProps base;
  std::array<bool, 13> set{};
  while (i + 1 < st.size()) {
    std::string key = upper(st[i].s);
    if (!is_num_tok(st[i + 1])) {
      syntax_error(st);
      ++i;
      continue;
    }
    if (!cara_keyword(key, num(st, i + 1), base, set))
      syntax_error(st);
    i += 2;
  }
  for (Id b : ids) {
    CaraProps p = cara_.count(b) ? cara_[b] : CaraProps{};
    cara_merge(p, base, set);
    cara_[b] = p;
  }
  invalidate();
}

void LegacyRuntime::cara_stmt(const Statement& st) {
  std::string head = st[0].str ? "" : upper(st[0].s);
  if (head == "FIN") {
    mode_ = Mode::Top;
    return;
  }
  std::size_t i = 0;
  if (is_uid_tok(st[0]) || head == "TOUT" || head == "TOUTES") {
    cara_pending_bars_ = id_list(st, i, all_bar_ids());
  } else {
    CaraProps probe;
    std::array<bool, 13> probe_set{};
    bool is_kw = st.size() >= 2 && is_num_tok(st[1]) &&
                 cara_keyword(head, num(st, 1), probe, probe_set);
    if (!is_kw || cara_pending_bars_.empty()) {
      syntax_error(st);
      return;
    }
  }
  CaraProps base;
  std::array<bool, 13> set{};
  while (i + 1 < st.size()) {
    if (!is_num_tok(st[i + 1]) || !cara_keyword(upper(st[i].s), num(st, i + 1), base, set)) {
      syntax_error(st);
      ++i;
      continue;
    }
    i += 2;
  }
  for (Id b : cara_pending_bars_) {
    CaraProps p = cara_.count(b) ? cara_.at(b) : CaraProps{};
    cara_merge(p, base, set);
    cara_[b] = p;
  }
  invalidate();
}

void LegacyRuntime::cons_stmt(const Statement& st) {
  std::string head = st[0].str ? "" : upper(st[0].s);
  if (head == "FIN") {
    mode_ = Mode::Top;
    return;
  }
  if (!is_num_tok(st[0]) && head != "TOUT" && head != "TOUTES") {
    syntax_error(st);
    return;
  }
  Statement full;
  full.push_back({"CONS", false});
  for (const Tok& t : st) full.push_back(t);
  cmd_cons(full);
}

void LegacyRuntime::appui_stmt(const Statement& st) {
  std::string head = st[0].str ? "" : upper(st[0].s);
  if (appui_el_open_) {
    bool all_num = true;
    for (const Tok& t : st) all_num = all_num && (is_num_tok(t) || t.s == ",");
    if (all_num) {
      for (const Tok& t : st)
        if (is_num_tok(t)) appui_el_vals_.push_back(num(t));
      if (appui_el_vals_.size() >= appui_el_need_) {
        apply_appui(appui_el_ids_, appui_el_nodes_, appui_el_fix_, appui_el_decol_,
                    appui_el_axis_, appui_el_rot_, appui_el_vals_, appui_el_di_, true);
        appui_el_open_ = false;
        invalidate();
      }
      return;
    }
    fail("APPUI EL — demi-matrice incomplete (" +
         std::to_string(appui_el_vals_.size()) + " termes sur " +
         std::to_string(appui_el_need_) + ", manuel p.49)");
  }
  if (head == "FIN") {
    mode_ = Mode::Top;
    return;
  }
  if (!is_uid_tok(st[0]) && head != "TOUT" && head != "TOUTES") {
    syntax_error(st);
    return;
  }
  Statement full;
  full.push_back({"APPUI", false});
  for (const Tok& t : st) full.push_back(t);
  cmd_appui(full);
}

void LegacyRuntime::mat_stmt(const Statement& st) {
  std::string head = st[0].str ? "" : upper(st[0].s);
  if (head == "FIN") {
    mode_ = Mode::Top;
    return;
  }
  ConsProps& p = mat_props_[open_mat_];
  if (st.size() >= 2 && is_num_tok(st[1])) {
    double v = num(st, 1);
    if (head == "E") { p.E = v; return; }
    if (head == "NU") { p.nu = v; return; }
    if (head == "RO") { p.ro = v; return; }
    if (head == "TEMP") { p.alpha = v; return; }
    if (head == "G_DYN") { p.g_dyn = v; return; }
    if (head == "AMORTISSEMENT") { p.amortissement = static_cast<int>(v); return; }
  }
  warn("MAT " + std::to_string(open_mat_) + " — ligne '" + st[0].s +
       "' hors du lecteur de repli (extension domaine requise)");
}

void LegacyRuntime::cara_var_stmt(const Statement& st) {
  std::string head = st[0].str ? "" : upper(st[0].s);
  if (head == "FIN") {
    mode_ = Mode::Top;
    return;
  }
  if (head == "OR" || head == "MI" || head == "EX") {
    require(!cara_block_bars_.empty(), "CARA VAR — ligne OR/MI/EX sans liste de barres");
    CaraProps base;
    std::array<bool, 13> set{};
    std::size_t i = 1;
    while (i + 1 < st.size()) {
      if (!is_num_tok(st[i + 1]) || !cara_keyword(upper(st[i].s), num(st, i + 1), base, set)) {
        syntax_error(st);
        ++i;
        continue;
      }
      i += 2;
    }
    for (Id b : cara_block_bars_) {
      CaraVarDef& d = cara_var_[b];
      if (head == "OR") {
        cara_merge(d.orig, base, set);
        d.has_or = true;
        CaraProps p = cara_.count(b) ? cara_.at(b) : CaraProps{};
        cara_merge(p, base, set);
        cara_[b] = p;
      } else if (head == "MI") {
        cara_merge(d.mid, base, set);
        d.has_mi = true;
      } else {
        cara_merge(d.ext, base, set);
        d.has_ex = true;
      }
    }
    invalidate();
    return;
  }
  if (is_id_tok(st[0]) || head == "TOUT" || head == "TOUTES") {
    std::size_t i = 0;
    cara_block_bars_ = id_list(st, i, all_bar_ids());
    for (Id b : cara_block_bars_) {
      CaraVarDef d;
      d.law = cara_block_law_;
      cara_var_[b] = d;
    }
    invalidate();
    return;
  }
  syntax_error(st);
}

void LegacyRuntime::cara_pse_stmt(const Statement& st) {
  std::string head = st[0].str ? "" : upper(st[0].s);
  if (head == "FIN") {
    mode_ = Mode::Top;
    return;
  }
  auto moduli = [&](std::size_t i, double& kfx, double& kfy, double& kfz, double& kmx,
                    double& xl, bool& has_xl) {
    while (i < st.size()) {
      std::string k = upper(st[i].s);
      if (i + 1 >= st.size() || !is_num_tok(st[i + 1])) {
        syntax_error(st);
        ++i;
        continue;
      }
      double v = num(st, i + 1);
      if (k == "KFX") kfx = v;
      else if (k == "KFY") kfy = v;
      else if (k == "KFZ") kfz = v;
      else if (k == "KMX") kmx = v;
      else if (k == "XL") { xl = v; has_xl = true; }
      else syntax_error(st);
      i += 2;
    }
  };
  if (head == "ZONE") {
    require(!cara_block_bars_.empty(), "CARA PSE ZONE sans liste de barres");
    std::size_t i = 1;
    if (i < st.size() && is_id_tok(st[i])) ++i;
    SoilZone z;
    double xl = 0;
    bool has_xl = false;
    moduli(i, z.kfx, z.kfy, z.kfz, z.kmx, xl, has_xl);
    z.xl_end = xl;
    for (Id b : cara_block_bars_) soil_zones_[b].zones.push_back(z);
    invalidate();
    return;
  }
  if (head == "PLASTIQUE") {
    require(!cara_block_bars_.empty(), "CARA PSE PLASTIQUE sans liste de barres");
    SoilPlastic pl;
    std::size_t i = 1;
    while (i < st.size()) {
      std::string k = upper(st[i].s);
      if (k == "POS") { pl.pos = true; ++i; continue; }
      if (k == "NEG") { pl.neg = true; ++i; continue; }
      break;
    }
    double xl = 0;
    bool has_xl = false;
    moduli(i, pl.ffx, pl.ffy, pl.ffz, pl.fmx, xl, has_xl);
    for (Id b : cara_block_bars_) soil_zones_[b].plastic = pl;
    invalidate();
    return;
  }
  if (is_uid_tok(st[0]) || head == "TOUT" || head == "TOUTES") {
    std::size_t i = 0;
    cara_block_bars_ = id_list(st, i, all_bar_ids());
    require(!cara_block_bars_.empty(), "CARA PSE — liste de barres vide");
    CaraProps base;
    std::array<bool, 13> set{};
    while (i + 1 < st.size() && is_num_tok(st[i + 1])) {
      if (!cara_keyword(upper(st[i].s), num(st, i + 1), base, set)) break;
      i += 2;
    }
    for (Id b : cara_block_bars_) {
      CaraProps p = cara_.count(b) ? cara_.at(b) : CaraProps{};
      cara_merge(p, base, set);
      cara_[b] = p;
      soil_zones_[b] = BarSoil{};
    }
    invalidate();
    if (i < st.size()) {
      Statement rest(st.begin() + static_cast<long>(i), st.end());
      cara_pse_stmt(rest);
    }
    return;
  }
  syntax_error(st);
}

void LegacyRuntime::cara_special_stmt(const Statement& st) {
  std::string head = st[0].str ? "" : upper(st[0].s);
  auto flush = [&]() {
    if (cara_special_section_ == 0) return;
    CaraSpecialDef& d = cara_special_[cara_special_bar_];
    const std::vector<double>& v = cara_special_nums_;
    if (cara_special_section_ == 1) {
      if (option_ == 2) {
        require(v.size() >= 6, "CARA SPECIAL RIGIDITE CARA — 6 ou 7 valeurs en SPATIALE");
        d.cara.sx = v[0];
        d.cara.sy = v[1];
        d.cara.sz = v[2];
        d.cara.ix = v[3];
        d.cara.iy = v[4];
        d.cara.iz = v[5];
        if (v.size() > 6) d.cara.ipol = v[6];
      } else {
        require(v.size() >= 3, "CARA SPECIAL RIGIDITE CARA — 3 valeurs en PLANE/GRILL");
        d.cara.sx = v[0];
        d.cara.sy = v[1];
        d.cara.iz = v[2];
      }
      d.has_cara = true;
      CaraProps p = d.cara;
      cara_[cara_special_bar_] = p;
    } else {
      if (option_ == 2) {
        require(v.size() >= 6, "CARA SPECIAL EFFORT — 6 valeurs en SPATIALE");
        for (std::size_t c = 0; c < 6; ++c) d.lim.cap[c] = std::fabs(v[c]);
      } else {
        require(v.size() >= 3, "CARA SPECIAL EFFORT — 3 valeurs en PLANE/GRILL");
        d.lim.cap[0] = std::fabs(v[0]);
        d.lim.cap[1] = std::fabs(v[1]);
        d.lim.cap[5] = std::fabs(v[2]);
      }
      d.lim.validate();
      d.has_effort = true;
    }
    cara_special_nums_.clear();
    cara_special_section_ = 0;
  };
  if (head == "FIN") {
    flush();
    mode_ = Mode::Top;
    invalidate();
    return;
  }
  if (head == "RIGIDITE") {
    flush();
    cara_special_section_ = 1;
    for (std::size_t i = 1; i < st.size(); ++i)
      if (is_num_tok(st[i])) cara_special_nums_.push_back(num(st, i));
    return;
  }
  if (head == "EFFORT") {
    flush();
    cara_special_section_ = 2;
    for (std::size_t i = 1; i < st.size(); ++i)
      if (is_num_tok(st[i])) cara_special_nums_.push_back(num(st, i));
    return;
  }
  bool all_num = true;
  for (const Tok& t : st) all_num = all_num && is_num_tok(t);
  if (all_num && cara_special_section_ != 0) {
    for (const Tok& t : st) cara_special_nums_.push_back(num(t));
    return;
  }
  flush();
  syntax_error(st);
}

void LegacyRuntime::cmd_cons(const Statement& st) {
  if (st.size() == 1) {
    mode_ = Mode::Cons;
    return;
  }
  std::size_t i = 1;
  if (st.size() > 1 && is_num_tok(st[1]) && !is_id_tok(st[1])) {
    const int at = line_;
    line_ = read_line_;
    error("barre : " + std::to_string(static_cast<long long>(num(st, 1))) + " non definie");
    line_ = at;
    return;
  }
  std::vector<Id> ids = id_list(st, i, all_bar_ids());
  std::vector<std::function<void(ConsProps&)>> sets;
  int mat = 0;
  bool any = false;
  while (i < st.size()) {
    std::string key = upper(st[i].s);
    if (key == "MAT" && i + 1 < st.size() && is_num_tok(st[i + 1])) {
      mat = static_cast<int>(num(st, i + 1));
      i += 2;
      any = true;
      continue;
    }
    if (i + 1 >= st.size() || !is_num_tok(st[i + 1])) {
      if (key != "E" && key != "NU" && key != "RO" && key != "TEMP" && key != "G_DYN" &&
          key != "AMORTISSEMENT")
        syntax_error(st);
      ++i;
      any = true;
      continue;
    }
    double v = num(st, i + 1);
    if (key == "E") sets.push_back([v](ConsProps& c) { c.E = v; });
    else if (key == "NU") sets.push_back([v](ConsProps& c) { c.nu = v; });
    else if (key == "RO") sets.push_back([v](ConsProps& c) { c.ro = v; });
    else if (key == "TEMP") sets.push_back([v](ConsProps& c) { c.alpha = v; });
    else if (key == "G_DYN") sets.push_back([v](ConsProps& c) { c.g_dyn = v; });
    else if (key == "AMORTISSEMENT")
      sets.push_back([v](ConsProps& c) { c.amortissement = static_cast<int>(v); });
    else syntax_error(st);
    i += 2;
    any = true;
  }
  require(any, "CONS sans constantes");
  for (Id b : ids)
    if (!bars_.count(b)) {
      const int at = line_;
      line_ = read_line_;
      error("barre : " + std::to_string(b) + " non definie");
      line_ = at;
    }
  for (Id b : ids)
    if (cons_.count(b) && bars_.count(b)) {
      const int at = line_;
      line_ = read_line_;
      warn("redefinition du materiau de la barre : " + std::to_string(b));
      line_ = at;
    }
  for (Id b : ids) {
    ConsProps c;
    if (mat != 0) c.mat = mat;
    else if (auto it = cons_.find(b); it != cons_.end()) c = it->second;
    for (const auto& f : sets) f(c);
    cons_[b] = c;
  }
  invalidate();
}

void LegacyRuntime::cmd_charg_open(const Statement& st) {
  ChargDef def;
  std::size_t i = 1;
  if (i < st.size() && is_id_tok(st[i])) {
    def.id = static_cast<Id>(num(st, i));
    ++i;
  } else {
    def.id = 1;
  }
  if (i < st.size() && !st[i].str && upper(st[i].s) == "COMB") {
    def.is_comb = true;
    ++i;
  }
  if (i < st.size() && st[i].str) def.name = st[i].s;
  if (def.name.empty()) def.name = "CHARG " + std::to_string(def.id);
  if (!chargs_.count(def.id)) charg_order_.push_back(def.id);
  chargs_[def.id] = def;
  open_charg_ = &chargs_[def.id];
  mode_ = Mode::Charg;
}

void LegacyRuntime::charg_line(std::vector<Load>& loads, Mode& sub, const Statement& st) {
  ChargDef tmp;
  tmp.loads = std::move(loads);
  ChargDef* const save_open = open_charg_;
  const Mode save_mode = mode_;
  const bool save_sel = selective_activation_;
  auto restore = [&] {
    loads = std::move(tmp.loads);
    open_charg_ = save_open;
    mode_ = save_mode;
    selective_activation_ = save_sel;
  };
  open_charg_ = &tmp;
  selective_activation_ = false;
  mode_ = sub == Mode::Top ? Mode::Charg : sub;
  const std::string head = st[0].str ? "" : upper(st[0].s);
  if (mode_ != Mode::Charg && !is_uid_tok(st[0]) && head != "TOUT") mode_ = Mode::Charg;
  try {
    charg_stmt(st);
  } catch (...) {
    restore();
    throw;
  }
  if (!tmp.cable_actions.empty())
    warn("PHASAGE CHARG CABLE — utiliser TENDRE / DETENDRE dans le phasage");
  sub = mode_;
  restore();
}

void LegacyRuntime::charg_stmt(const Statement& st) {
  ChargDef& c = *open_charg_;
  std::string head = st[0].str ? "" : upper(st[0].s);

  if (head == "FIN") {
    open_charg_ = nullptr;
    mode_ = Mode::Top;
    return;
  }
  if (head == "NOEUD" && st.size() == 1) {
    mode_ = Mode::ChargNodes;
    return;
  }
  if (head == "BARRE" && st.size() == 1) {
    mode_ = Mode::ChargBars;
    return;
  }
  if (head == "BARRE") {
    Statement rest(st.begin() + 1, st.end());
    Mode save = mode_;
    mode_ = Mode::ChargBars;
    charg_stmt(rest);
    mode_ = save == Mode::ChargBars ? Mode::ChargBars : Mode::Charg;
    return;
  }

  if (c.is_comb) {
    require(head == "CHARG", "CHARG COMB attend des lignes 'CHARG liste coef'");
    std::size_t i = 1;
    std::vector<Id> ids;
    for (Id cid : charg_order_) ids.push_back(cid);
    std::vector<Id> list = id_list(st, i, ids);
    double coef = (i < st.size() && is_num_tok(st[i])) ? num(st, i) : 1.0;
    for (Id cid : list) c.parts.emplace_back(cid, coef);
    return;
  }

  if (head == "POIDS") {
    require(option_ != 1, "POIDS PROPRE interdit en GRILL (manuel p.104)");
    std::size_t i = 1;
    if (i < st.size() && upper(st[i].s) == "PROPRE") ++i;
    Vec3 dir = Vec3::Zero();
    if (option_ == 0)
      dir.y() = -1;
    else
      dir.z() = -1;
    if (i < st.size()) {
      std::string a = upper(st[i].s);
      double sgn = -1;
      int axis = -1;
      if (a == "X") axis = 0;
      else if (a == "Y") axis = 1;
      else if (a == "Z") axis = 2;
      if (axis >= 0) {
        ++i;
        if (i < st.size() && upper(st[i].s) == "POS") {
          sgn = +1;
          ++i;
        } else if (i < st.size() && upper(st[i].s) == "NEG") {
          sgn = -1;
          ++i;
        }
        dir = Vec3::Zero();
        dir(axis) = sgn;
      }
    }
    std::vector<Id> list = id_list(st, i, all_bar_ids());
    for (Load& l : self_weight_loads(list, dir)) c.loads.push_back(std::move(l));
    return;
  }

  if (head == "NOEUD") {
    std::size_t i = 1;
    std::vector<Id> ids = id_list(st, i, all_node_ids());
    Vec3 F = Vec3::Zero(), M = Vec3::Zero();
    while (i + 1 < st.size()) {
      std::string key = upper(st[i].s);
      if (!is_num_tok(st[i + 1])) break;
      double v = num(st, i + 1);
      if (key == "FX") F.x() += v;
      else if (key == "FY") F.y() += v;
      else if (key == "FZ") F.z() += v;
      else if (key == "MX") M.x() += v;
      else if (key == "MY") M.y() += v;
      else if (key == "MZ") M.z() += v;
      else break;
      i += 2;
    }
    if (i < st.size())
      syntax_error(st);
    for (Id n : ids) c.loads.push_back(Load::nodal(n, F, M));
    return;
  }

  if (head == "APPUI" || mode_ == Mode::ChargAppui) {
    if (head == "APPUI" && st.size() == 1) {
      mode_ = Mode::ChargAppui;
      return;
    }
    std::size_t i = head == "APPUI" ? 1 : 0;
    std::vector<Id> ids = id_list(st, i, all_node_ids());
    std::array<std::optional<double>, 6> d{};
    while (i + 1 < st.size()) {
      std::string key = upper(st[i].s);
      if (!is_num_tok(st[i + 1])) break;
      double v = num(st, i + 1);
      if (key == "DX") d[0] = v;
      else if (key == "DY") d[1] = v;
      else if (key == "DZ") d[2] = v;
      else if (key == "RX") d[3] = v;
      else if (key == "RY") d[4] = v;
      else if (key == "RZ") d[5] = v;
      else break;
      i += 2;
    }
    if (i < st.size())
      syntax_error(st);
    for (Id a : ids) {
      Id n = appui_.count(a) ? appui_.at(a).node : a;
      c.loads.push_back(Load::support_disp(n, d));
    }
    return;
  }

  if (head == "TEMP" || mode_ == Mode::ChargTemp) {
    std::size_t i = head == "TEMP" ? 1 : 0;
    if (head == "TEMP" && st.size() == 1) {
      mode_ = Mode::ChargTemp;
      return;
    }
    std::vector<Id> ids = id_list(st, i, all_bar_ids());
    if (ids.empty()) ids = all_bar_ids();
    double dt = 0, dty = 0, dtz = 0;
    while (i + 1 < st.size()) {
      std::string key = upper(st[i].s);
      if (!is_num_tok(st[i + 1])) break;
      double v = num(st, i + 1);
      if (key == "UNI") dt = v;
      else if (key == "GY") dty = v;
      else if (key == "GZ") dtz = v;
      else break;
      i += 2;
    }
    if (i < st.size())
      syntax_error(st);
    if (domain_sync) domain_sync();
    for (Id b : ids)
      if (!cons_.count(b) || cons_.at(b).alpha <= 0)
        warn("barre : " + std::to_string(b) +
             " valeur du coefficient de dilatation negatif ou nul");
    auto height = [](double v, double w) { return v + (w > 0 ? w : v); };
    for (Id b : ids) {
      if (!cons_.count(b) || cons_.at(b).alpha <= 0) continue;
      double gy = 0, gz = 0;
      auto var = cara_var_.find(b);
      if ((dty != 0 || dtz != 0) && var != cara_var_.end() && var->second.has_or &&
          var->second.has_ex) {
        const CaraProps& o = var->second.orig;
        const CaraProps& e = var->second.ext;
        require(cons_.count(b) && cons_.at(b).alpha != 0,
                "TEMP gradient — coefficient TEMP (CONS) requis barre " + std::to_string(b));
        const double al = cons_.at(b).alpha;
        const CaraProps& ce = e.vy > 0 || e.vz > 0 ? e : o;
        auto inv_h_linear = [](double h0, double h1, double& k0, double& k1) {
          const double d = h1 - h0;
          if (std::fabs(d) < 1e-9 * h0) {
            k0 = k1 = 1 / h0;
            return;
          }
          const double m0 = std::log(h1 / h0) / d, m1 = (1 - h0 * m0) / d;
          const double bb = 12 * (m1 - m0 / 2), aa = m0 - bb / 2;
          k0 = aa;
          k1 = aa + bb;
        };
        double kz[2] = {0, 0}, ky[2] = {0, 0};
        if (dty != 0) {
          double h0 = height(o.vy, o.wy), h1 = height(ce.vy, ce.wy);
          require(h0 > 0 && h1 > 0, "TEMP GY — VY/WY requis barre " + std::to_string(b));
          inv_h_linear(h0, h1, kz[0], kz[1]);
          kz[0] *= al * dty;
          kz[1] *= al * dty;
        }
        if (dtz != 0) {
          double h0 = height(o.vz, o.wz), h1 = height(ce.vz, ce.wz);
          require(h0 > 0 && h1 > 0, "TEMP GZ — VZ/WZ requis barre " + std::to_string(b));
          inv_h_linear(h0, h1, ky[0], ky[1]);
          ky[0] *= -al * dtz;
          ky[1] *= -al * dtz;
        }
        if (dt != 0) c.loads.push_back(Load::thermal(b, dt));
        c.loads.push_back(Load::prestrain_linear(b, 0.0, ky[0], kz[0], 0.0, ky[1], kz[1]));
        continue;
      }
      if (dty != 0 || dtz != 0) {
        require(cara_.count(b),
                "TEMP gradient — fibres CARA manquantes barre " + std::to_string(b));
        const CaraProps& cp = cara_.at(b);
        if (dty != 0) {
          double h = height(cp.vy, cp.wy);
          require(h > 0, "TEMP GY — VY/WY requis barre " + std::to_string(b));
          gy = dty / h;
        }
        if (dtz != 0) {
          double h = height(cp.vz, cp.wz);
          require(h > 0, "TEMP GZ — VZ/WZ requis barre " + std::to_string(b));
          gz = dtz / h;
        }
      }
      c.loads.push_back(Load::thermal(b, dt, gy, gz));
    }
    return;
  }

  if (head == "DEFOR" || mode_ == Mode::ChargDefor) {
    std::size_t i = head == "DEFOR" ? 1 : 0;
    if (head == "DEFOR" && st.size() == 1) {
      mode_ = Mode::ChargDefor;
      return;
    }
    std::vector<Id> ids = id_list(st, i, all_bar_ids());
    if (ids.empty()) ids = all_bar_ids();
    require(i < st.size(), "DEFOR incomplet");
    std::string kind = upper(st[i++].s);
    auto frame_of = [&](Id b) {
      const RawBar& rb = bars_.at(b);
      return bar_rotation(nodes_.at(rb.n1), nodes_.at(rb.n2), beta_.count(b) ? beta_.at(b) : 0.0);
    };
    constexpr int kDeforPts = 16;
    auto lumped = [&](Id b, double x1, double x2, const std::array<double, 6>& ga,
                      const std::array<double, 6>& gb, bool all) {
      const double h = (x2 - x1) / kDeforPts;
      for (int k = 0; k < kDeforPts; ++k) {
        const double f = (k + 0.5) / kDeforPts, x = x1 + (k + 0.5) * h;
        std::array<double, 6> g{};
        for (int c = 0; c < 6; ++c) g[c] = (ga[c] + f * (gb[c] - ga[c])) * h;
        Load l = Load::prestrain_point(b, x, all ? g[0] : 0.0, all ? -g[4] : 0.0,
                                       all ? -g[5] : 0.0);
        l.dvy = g[1];
        l.dvz = g[2];
        l.dthx = g[3];
        if (l.strain != 0 || l.kappa_y != 0 || l.kappa_z != 0 || l.dvy != 0 || l.dvz != 0 ||
            l.dthx != 0)
          c.loads.push_back(l);
      }
    };
    static const std::string comps[] = {"DX", "DY", "DZ", "RX", "RY", "RZ"};
    auto to_local = [&](Id b, std::array<double, 6> g) {
      const Mat3 R = frame_of(b);
      const Vec3 d = R * Vec3(g[0], g[1], g[2]), r = R * Vec3(g[3], g[4], g[5]);
      return std::array<double, 6>{d.x(), d.y(), d.z(), r.x(), r.y(), r.z()};
    };
    if (kind == "UNI") {
      std::array<double, 6> g{};
      bool glo = false;
      if (i < st.size() && is_num_tok(st[i])) {
        g[0] = num(st, i);
      } else {
        while (i < st.size()) {
          const std::string key = st[i].str ? "" : upper(st[i].s);
          if (key == "GLO") glo = true;
          else if (same_keyword(key, "LOC")) glo = false;
          else if (const auto* k = std::find(std::begin(comps), std::end(comps), key);
                   k != std::end(comps) && i + 1 < st.size() && is_num_tok(st[i + 1])) {
            g[static_cast<std::size_t>(k - std::begin(comps))] = num(st, i + 1);
            ++i;
          } else {
            syntax_error(st);
          }
          ++i;
        }
      }
      for (Id b : ids) {
        const std::array<double, 6> gl = glo ? to_local(b, g) : g;
        Load l;
        l.kind = Load::Kind::Prestrain;
        l.bar = b;
        l.strain = gl[0];
        l.kappa_y = -gl[4];
        l.kappa_z = -gl[5];
        l.kappa_x = gl[3];
        if (l.strain != 0 || l.kappa_y != 0 || l.kappa_z != 0 || l.kappa_x != 0) c.loads.push_back(l);
        if (gl[1] != 0 || gl[2] != 0) {
          std::array<double, 6> shear = gl;
          shear[3] = 0.0;
          lumped(b, 0.0, bar_length(b), shear, shear, false);
        }
      }
    } else if (kind == "CON") {
      double x0 = 0;
      bool relative = false, glo = false;
      double d[6] = {0, 0, 0, 0, 0, 0};
      while (i < st.size()) {
        std::string t = st[i].str ? "" : upper(st[i].s);
        if (t == "REL") relative = true;
        else if (t == "ABS") relative = false;
        else if (t == "GLO") glo = true;
        else if (same_keyword(t, "LOC")) glo = false;
        else if ((t == "XL" || t == "X") && i + 1 < st.size() && is_num_tok(st[i + 1])) {
          x0 = num(st, i + 1);
          ++i;
        } else if (const auto* k = std::find(std::begin(comps), std::end(comps), t);
                   k != std::end(comps) && i + 1 < st.size() && is_num_tok(st[i + 1])) {
          d[k - std::begin(comps)] = num(st, i + 1);
          ++i;
        } else {
          syntax_error(st);
        }
        ++i;
      }
      for (Id b : ids) {
        Load l = Load::prestrain_point(b, x0, d[0], -d[4], -d[5]);
        l.dvy = d[1];
        l.dvz = d[2];
        l.dthx = d[3];
        l.relative = relative;
        if (glo) l.frame = LoadFrame::Global;
        c.loads.push_back(l);
      }
    } else if (same_keyword(kind, "LIN")) {
      std::array<double, 6> ga{}, gb{};
      double r1 = 0, r2 = -1;
      bool rrel = false, glo = false;
      while (i < st.size()) {
        const std::string t = st[i].str ? "" : upper(st[i].s);
        if (t == "REL") rrel = true;
        else if (t == "ABS") rrel = false;
        else if (t == "GLO") glo = true;
        else if (same_keyword(t, "LOC")) glo = false;
        else if ((t == "XL" || t == "X") && i + 2 < st.size() && is_num_tok(st[i + 1]) &&
                 is_num_tok(st[i + 2])) {
          r1 = num(st, i + 1);
          r2 = num(st, i + 2);
          i += 2;
        } else if (const auto* k = std::find(std::begin(comps), std::end(comps), t);
                   k != std::end(comps) && i + 2 < st.size() && is_num_tok(st[i + 1]) &&
                   is_num_tok(st[i + 2])) {
          const std::size_t c6 = static_cast<std::size_t>(k - std::begin(comps));
          ga[c6] = num(st, i + 1);
          gb[c6] = num(st, i + 2);
          i += 2;
        } else {
          syntax_error(st);
        }
        ++i;
      }
      for (Id b : ids) {
        const double L = bar_length(b), x1 = rrel ? r1 * L : r1,
                     x2 = r2 < 0 ? L : (rrel ? r2 * L : r2);
        const std::array<double, 6> la = glo ? to_local(b, ga) : ga,
                                    lb = glo ? to_local(b, gb) : gb;
        const bool whole = x1 <= 1e-9 * (1 + L) && std::fabs(x2 - L) <= 1e-6 * (1 + L);
        if (whole) {
          if (la[0] != 0 || lb[0] != 0 || la[3] != 0 || lb[3] != 0 || la[4] != 0 || lb[4] != 0 || la[5] != 0 ||
              lb[5] != 0) {
            Load l = Load::prestrain_linear(b, la[0], -la[4], -la[5], lb[0], -lb[4], -lb[5]);
            l.kappa_x = la[3];
            l.kappa_x2 = lb[3];
            c.loads.push_back(l);
          }
          if (la[1] != 0 || lb[1] != 0 || la[2] != 0 || lb[2] != 0) {
            std::array<double, 6> sa = la, sb = lb;
            sa[3] = sb[3] = 0.0;
            lumped(b, 0.0, L, sa, sb, false);
          }
        } else {
          lumped(b, x1, x2, la, lb, true);
        }
      }
    } else {
      warn("DEFOR " + kind + " — genre non reconnu (UNI/CON/LIN tenus)");
    }
    return;
  }

  if (head == "CABLE") {
    ChargDef::CableAction a;
    std::size_t i = 1;
    a.cables = id_list(st, i, {});
    while (i < st.size()) {
      std::string k = upper(st[i].s);
      if (k == "TENSION") a.tension = true;
      else if (k == "PERTE") a.perte = true;
      else if (k == "INST") a.perte_inst = true;
      else if (k == "RETRAIT" && i + 1 < st.size() && is_num_tok(st[i + 1])) {
        a.retrait = num(st, ++i);
      } else if (k == "UNI" && i + 1 < st.size() && is_num_tok(st[i + 1])) {
        a.uni = num(st, ++i);
      } else if (k == "RELAX") {
        a.relax = true;
        if (i + 1 < st.size() && is_num_tok(st[i + 1])) a.relax_cf = num(st, ++i);
      } else {
        syntax_error(st);
      }
      ++i;
    }
    if (!a.tension && !a.perte) a.tension = true;
    c.cable_actions.push_back(a);
    return;
  }

  if (mode_ == Mode::ChargBars) {
    std::size_t i = 0;
    std::vector<Id> ids = id_list(st, i, all_bar_ids());
    require(!ids.empty() && i < st.size(), "ligne de charge de barre invalide");
    std::string bad;
    bool lin_no_xl = false;
    if (!legacy_bar_load_line(st, i, ids, c.loads, &bad, &lin_no_xl))
      syntax_error(st);
    else if (!bad.empty())
      syntax_error(st);
    if (lin_no_xl)
      warn("CHARG " + std::to_string(c.id) +
           " — charge LIN sans XL : keta la repartit sur toute la barre, l'original (v4.24) ne l'applique pas "
           "(aucune charge, aucun message) ; ecrire XL 0. 1. REL");
    return;
  }
  if (mode_ == Mode::ChargNodes) {
    std::size_t i = 0;
    std::vector<Id> ids = id_list(st, i, all_node_ids());
    Vec3 F = Vec3::Zero(), M = Vec3::Zero();
    while (i + 1 < st.size()) {
      std::string key = upper(st[i].s);
      if (!is_num_tok(st[i + 1])) break;
      double v = num(st, i + 1);
      if (key == "FX") F.x() += v;
      else if (key == "FY") F.y() += v;
      else if (key == "FZ") F.z() += v;
      else if (key == "MX") M.x() += v;
      else if (key == "MY") M.y() += v;
      else if (key == "MZ") M.z() += v;
      else break;
      i += 2;
    }
    if (i < st.size())
      syntax_error(st);
    for (Id n : ids) c.loads.push_back(Load::nodal(n, F, M));
    return;
  }
  error("definition du chargement : " + std::to_string(c.id));
}

bool legacy_bar_load_line(const Statement& st, std::size_t i, const std::vector<Id>& ids,
                       std::vector<Load>& out, std::string* ignored, bool* lin_without_xl) {
  require(i < st.size(), "ligne de charge de barre invalide");
  const std::string kind = upper(st[i++].s);
  if (kind != "UNI" && kind != "CON" && !same_keyword(kind, "LIN")) return false;
  const int nv = same_keyword(kind, "LIN") ? 2 : 1;
  LoadFrame frame = LoadFrame::Global;
  bool relative = false, has_x = false;
  double x1 = 0, x2 = -1;
  Vec3 Fa = Vec3::Zero(), Fb = Vec3::Zero(), Ma = Vec3::Zero(), Mb = Vec3::Zero();
  static const std::string comps[] = {"FX", "FY", "FZ", "MX", "MY", "MZ"};
  while (i < st.size()) {
    const std::string t = st[i].str ? "" : upper(st[i].s);
    if (t == "GLO") frame = LoadFrame::Global;
    else if (same_keyword(t, "LOC")) frame = LoadFrame::Local;
    else if (t == "PRO") frame = LoadFrame::GlobalProjected;
    else if (t == "REL") relative = true;
    else if (t == "ABS") relative = false;
    else if ((t == "XL" || t == "X") && i + 1 < st.size() && is_num_tok(st[i + 1])) {
      x1 = num(st, ++i);
      if (i + 1 < st.size() && is_num_tok(st[i + 1])) x2 = num(st, ++i);
      has_x = true;
    } else {
      const auto* c = std::find(std::begin(comps), std::end(comps), t);
      if (c == std::end(comps) || i + nv >= st.size() + 0 || !is_num_tok(st[i + 1]) ||
          (nv == 2 && !is_num_tok(st[i + 2]))) {
        if (ignored) *ignored = st[i].s;
        break;
      }
      const int k = static_cast<int>(c - std::begin(comps));
      const double va = num(st, i + 1), vb = nv == 2 ? num(st, i + 2) : va;
      (k < 3 ? Fa : Ma)(k % 3) += va;
      (k < 3 ? Fb : Mb)(k % 3) += vb;
      i += nv;
    }
    ++i;
  }
  if (lin_without_xl) *lin_without_xl = same_keyword(kind, "LIN") && !has_x;
  for (Id b : ids) {
    Load l;
    if (kind == "UNI") {
      l = Load::udl(b, Fa, frame);
      l.M = Ma;
    } else if (kind == "CON") {
      l = Load::point(b, has_x ? x1 : 0.0, Fa, Ma, frame);
    } else {
      l = Load::linear(b, Fa, Fb, frame, has_x ? x1 : 0.0, has_x ? x2 : -1.0);
      l.M = Ma;
      l.M2 = Mb;
    }
    l.relative = relative;
    out.push_back(l);
  }
  return true;
}

void LegacyRuntime::cmd_comb(const Statement& st) {
  require(st.size() >= 2 && is_id_tok(st[1]), "COMB invalide");
  CombDef cb;
  cb.id = static_cast<Id>(num(st, 1));
  std::size_t i = 2;
  if (i < st.size() && st[i].str) cb.name = st[i++].s;
  if (cb.name.empty()) cb.name = "COMB " + std::to_string(cb.id);
  open_comb_ = cb;
  comb_open_ = true;
  mode_ = Mode::Comb;
}

void LegacyRuntime::comb_stmt(const Statement& st) {
  std::string head = upper(st[0].s);
  if (head == "FIN") {
    if (!block_failed_) {
      combs_[open_comb_.id] = open_comb_;
      compute_comb(open_comb_);
    }
    block_failed_ = false;
    comb_open_ = false;
    mode_ = Mode::Top;
    return;
  }
  if (head == "CHARGE") head = "CHARG";
  static const std::set<std::string> kinds = {"CHARG",   "COMB",     "ETAT",
                                             "PHASAGE", "SPECTRE",  "INCENDIE"};
  require(kinds.count(head), "COMB — source '" + st[0].s + "' inconnue");
  std::size_t i = 1;
  std::vector<Id> ids = id_list(st, i, {}, true);
  double coef = 1.0;
  if (i < st.size() && is_num_tok(st[i])) coef = num(st, i++);
  if (i < st.size()) {
    syntax_error(st);
    block_failed_ = true;
    return;
  }
  for (Id id : ids) open_comb_.terms.push_back({head, id, coef});
}

std::vector<CaseResult> LegacyRuntime::align_for_comb(const std::vector<const CaseResult*>& srcs, Id cid) {
  std::vector<CaseResult> out;
  if (srcs.empty()) return out;
  std::vector<Id> bars, nodes;
  std::map<Id, const BarResult*> bar_shape;
  std::map<Id, const Reaction*> reac_shape;
  for (const CaseResult* c : srcs) {
    for (const BarResult& b : c->bars)
      if (!bar_shape.count(b.bar)) {
        bar_shape[b.bar] = &b;
        bars.push_back(b.bar);
      }
    for (const Reaction& re : c->reactions)
      if (!reac_shape.count(re.node)) {
        reac_shape[re.node] = &re;
        nodes.push_back(re.node);
      }
  }
  std::set<Id> dropped;
  for (Id b : bars) {
    std::size_t n = 0;
    const BarResult* first = nullptr;
    bool moved = false;
    for (const CaseResult* c : srcs)
      for (const BarResult& br : c->bars) {
        if (br.bar != b) continue;
        if (!first) {
          first = &br;
          n = br.stations.size();
        } else if (br.stations.size() != n) {
          dropped.insert(b);
        } else {
          for (std::size_t q = 0; q < n; ++q)
            moved = moved || std::fabs(br.stations[q].x - first->stations[q].x) > 1e-9;
        }
      }
    if (dropped.count(b))
      warn("COMB " + std::to_string(cid) + " — le nombre de section d'etude de la barre " +
           std::to_string(b) + " n'est pas le meme dans tous les chargements : barre non combinee");
    else if (moved)
      warn("COMB " + std::to_string(cid) + " — les abscisses d'etude de la barre " + std::to_string(b) +
           " ne sont pas les memes dans tous les chargements (abscisses du dernier terme)");
  }
  for (const CaseResult* c : srcs) {
    CaseResult a = *c;
    a.bars.clear();
    a.reactions.clear();
    for (Id b : bars) {
      if (dropped.count(b)) continue;
      const BarResult* own = nullptr;
      for (const BarResult& br : c->bars)
        if (br.bar == b) own = &br;
      if (own) {
        a.bars.push_back(*own);
        continue;
      }
      BarResult z = *bar_shape.at(b);
      z.end_forces_local.setZero();
      for (Station& q : z.stations) {
        q.N = q.Vy = q.Vz = q.T = q.My = q.Mz = 0;
        q.defl.setZero();
        q.rot.setZero();
      }
      for (auto& p : z.soil_p) p.setZero();
      for (auto& m : z.soil_m) m = 0;
      a.bars.push_back(std::move(z));
    }
    for (Id n : nodes) {
      const Reaction* own = nullptr;
      for (const Reaction& re : c->reactions)
        if (re.node == n) own = &re;
      Reaction re = own ? *own : *reac_shape.at(n);
      if (!own) re.R.setZero();
      a.reactions.push_back(re);
    }
    a.skew_reactions.clear();
    a.constraint_forces.clear();
    out.push_back(std::move(a));
  }
  return out;
}

void LegacyRuntime::compute_comb(const CombDef& cb) {
  std::vector<const CaseResult*> srcs;
  std::vector<double> coefs;
  std::vector<std::string> kinds;
  for (const auto& t : cb.terms) {
    const CaseResult* r = store_.find(t.kind, t.id);
    if (!r) {
      warn("COMB " + std::to_string(cb.id) + " — les resultats " + t.kind + " " +
           std::to_string(t.id) + " ne sont pas en base de donnees : terme ignore");
      continue;
    }
    srcs.push_back(r);
    coefs.push_back(t.coef);
    kinds.push_back(t.kind);
  }
  if (srcs.empty()) {
    warn("COMB " + std::to_string(cb.id) + " vide");
    return;
  }
  std::vector<CaseResult> lin;
  lin.reserve(srcs.size());
  for (std::size_t k = 0; k < srcs.size(); ++k)
    if (kinds[k] == "SPECTRE") {
      lin.push_back(*srcs[k]);
      for (BarResult& b : lin.back().bars)
        for (Station& st : b.stations) {
          st.N = -st.N;
          st.Vy = -st.Vy;
          st.Vz = -st.Vz;
          st.T = -st.T;
          st.My = -st.My;
          st.Mz = -st.Mz;
        }
      srcs[k] = &lin.back();
    }
  for (const CaseResult*& r : srcs)
    if (r->non_superposable) {
      lin.push_back(*r);
      lin.back().non_superposable = false;
      r = &lin.back();
    }
  if (!lin.empty())
    warn("COMB " + std::to_string(cb.id) +
         " — resultats non lineaires superposes tels quels (comme l'original)");
  std::vector<CaseResult> aligned = align_for_comb(srcs, cb.id);
  std::vector<const CaseResult*> asrc;
  for (const CaseResult& c : aligned) asrc.push_back(&c);
  CaseResult r = combine_results(asrc, coefs, cb.id, cb.name);
  if (!aligned.empty())
    for (std::size_t e = 0; e < r.bars.size() && e < aligned.back().bars.size(); ++e)
      for (std::size_t q = 0; q < r.bars[e].stations.size() && q < aligned.back().bars[e].stations.size(); ++q)
        r.bars[e].stations[q].x = aligned.back().bars[e].stations[q].x;
  store_.comb[cb.id] = std::move(r);
  stamp_cara("COMB", cb.id);
  for (auto t = cb.terms.rbegin(); t != cb.terms.rend(); ++t)
    if (auto fi = result_families_.find({t->kind, t->id}); fi != result_families_.end()) {
      result_families_[{"COMB", cb.id}] = fi->second;
      break;
    }
}

namespace {

enum class EntityMerge { Sum, Min, Max };

CaseResult merge_by_entity(const std::vector<const CaseResult*>& srcs,
                           const std::vector<double>& factors, EntityMerge how, Id id,
                           const std::string& name, std::vector<Id>* clipped) {
  require(!srcs.empty() && srcs.size() == factors.size(), "ENV — sources incoherentes");
  for (const CaseResult* s : srcs)
    require(!s->non_superposable,
            "ENV — source '" + s->name + "' non superposable (elements speciaux / PSE)");

  std::unordered_set<Id> clipped_set;
  if (clipped) clipped_set.insert(clipped->begin(), clipped->end());
  CaseResult out;
  out.id = id;
  out.name = name;

  std::size_t nn = 0;
  for (const CaseResult* s : srcs) nn = std::max(nn, s->node_disp.size());
  out.node_disp.assign(nn, Vec6::Zero());
  std::vector<char> node_seen(nn, 0);

  std::map<Id, std::size_t> rindex, bindex;
  for (const CaseResult* s : srcs) {
    for (const Reaction& re : s->reactions)
      if (!rindex.count(re.node)) {
        rindex[re.node] = out.reactions.size();
        Reaction r;
        r.node = re.node;
        out.reactions.push_back(r);
      }
    for (const BarResult& b : s->bars) {
      auto it = bindex.find(b.bar);
      if (it == bindex.end()) {
        bindex[b.bar] = out.bars.size();
        BarResult t = b;
        t.end_forces_local.setZero();
        for (Station& st : t.stations) {
          st.N = st.Vy = st.Vz = st.T = st.My = st.Mz = 0;
          st.defl.setZero();
          st.rot.setZero();
        }
        for (Vec3& p : t.soil_p) p.setZero();
        for (double& m : t.soil_m) m = 0;
        out.bars.push_back(std::move(t));
        continue;
      }
      BarResult& t = out.bars[it->second];
      if (b.stations.size() != t.stations.size()) {
        if (clipped && clipped_set.insert(b.bar).second) clipped->push_back(b.bar);
        if (b.stations.size() < t.stations.size()) {
          t.stations.resize(b.stations.size());
          if (t.soil_p.size() > t.stations.size()) t.soil_p.resize(t.stations.size());
          if (t.soil_m.size() > t.stations.size()) t.soil_m.resize(t.stations.size());
        }
      }
    }
  }
  std::vector<char> reac_seen(out.reactions.size(), 0), bar_seen(out.bars.size(), 0);

  auto acc = [&](double& dst, double v, bool first) {
    require(finite(v), "ENV — valeur non finie dans une source");
    if (how == EntityMerge::Sum) dst += v;
    else if (first) dst = v;
    else if (how == EntityMerge::Max) dst = std::max(dst, v);
    else dst = std::min(dst, v);
  };

  for (std::size_t s = 0; s < srcs.size(); ++s) {
    const CaseResult& c = *srcs[s];
    double f = factors[s];
    for (std::size_t i = 0; i < c.node_disp.size() && i < out.node_disp.size(); ++i) {
      bool first = !node_seen[i];
      for (int k = 0; k < 6; ++k) acc(out.node_disp[i](k), f * c.node_disp[i](k), first);
      node_seen[i] = 1;
    }
    for (const Reaction& re : c.reactions) {
      std::size_t ix = rindex.at(re.node);
      bool first = !reac_seen[ix];
      for (int k = 0; k < 6; ++k) acc(out.reactions[ix].R(k), f * re.R(k), first);
      reac_seen[ix] = 1;
    }
    for (const BarResult& b : c.bars) {
      std::size_t ix = bindex.at(b.bar);
      BarResult& d = out.bars[ix];
      bool first = !bar_seen[ix];
      for (int k = 0; k < 12; ++k)
        acc(d.end_forces_local(k), f * b.end_forces_local(k), first);
      for (std::size_t k = 0; k < d.stations.size() && k < b.stations.size(); ++k) {
        Station& a = d.stations[k];
        const Station& q = b.stations[k];
        acc(a.N, f * q.N, first);
        acc(a.Vy, f * q.Vy, first);
        acc(a.Vz, f * q.Vz, first);
        acc(a.T, f * q.T, first);
        acc(a.My, f * q.My, first);
        acc(a.Mz, f * q.Mz, first);
        for (int u = 0; u < 3; ++u) acc(a.defl(u), f * q.defl(u), first);
        for (int u = 0; u < 3; ++u) acc(a.rot(u), f * q.rot(u), first);
      }
      for (std::size_t k = 0; k < d.soil_p.size() && k < b.soil_p.size(); ++k)
        for (int u = 0; u < 3; ++u) acc(d.soil_p[k](u), f * b.soil_p[k](u), first);
      for (std::size_t k = 0; k < d.soil_m.size() && k < b.soil_m.size(); ++k)
        acc(d.soil_m[k], f * b.soil_m[k], first);
      bar_seen[ix] = 1;
    }
  }
  return out;
}

}

const Envelope& LegacyRuntime::surch_bounds(Id id) {
  auto cached = surch_bounds_.find(id);
  if (cached != surch_bounds_.end()) return cached->second;
  auto ev = surch_envelopes.find(id);
  if (ev != surch_envelopes.end()) {
    build_model();
    Model mm = model_;
    mm.cases.clear();
    mm.combos.clear();
    LoadCase lc;
    lc.id = id;
    lc.name = "SURCH";
    mm.cases.push_back(lc);
    CaseResult tmpl = solve_static(mm, recovery_options()).cases.front();
    for (Vec6& u : tmpl.node_disp) u.setZero();
    Envelope e;
    e.lo.value = tmpl;
    e.hi.value = tmpl;
    auto station_at = [&](CaseResult& cr, Id bar, double x) -> Station* {
      BarResult& br = cr.bars[static_cast<std::size_t>(mm.bar_index(bar))];
      Station* best = nullptr;
      for (Station& st : br.stations)
        if (!best || std::fabs(st.x - x) < std::fabs(best->x - x)) best = &st;
      return best;
    };
    for (int side = 0; side < 2; ++side) {
      CaseResult& cr = side == 0 ? e.lo.value : e.hi.value;
      for (const SurchEnvRow& r : ev->second.efforts) {
        Station* st = station_at(cr, r.id, r.x);
        if (!st) continue;
        const std::array<double, 6>& v = side == 0 ? r.lo : r.hi;
        st->N = v[0];
        st->Vy = v[1];
        st->Vz = v[2];
        st->T = v[3];
        st->My = v[4];
        st->Mz = v[5];
      }
      for (const SurchEnvRow& r : ev->second.deplas) {
        Station* st = station_at(cr, r.id, r.x);
        if (!st) continue;
        const std::array<double, 6>& v = side == 0 ? r.lo : r.hi;
        const Bar& b = mm.bar(r.id);
        Mat3 R = bar_rotation(mm.node(b.ni).x, mm.node(b.nj).x, b.roll);
        st->defl = R * Vec3(v[0], v[1], v[2]);
        st->rot = R * Vec3(v[3], v[4], v[5]);
        const std::vector<double>& pf = side == 0 ? r.fibre_lo : r.fibre_hi;
        BarResult& br = cr.bars[static_cast<std::size_t>(mm.bar_index(r.id))];
        const std::size_t k = static_cast<std::size_t>(st - br.stations.data());
        if (!pf.empty() && k < br.soil_p.size()) {
          Vec3 q = Vec3::Zero();
          double mx = 0;
          if (option_ == 0) q = Vec3(pf[0], pf.size() > 1 ? pf[1] : 0.0, 0.0);
          else if (option_ == 1) {
            q = Vec3(0.0, 0.0, pf[0]);
            mx = pf.size() > 1 ? pf[1] : 0.0;
          } else if (pf.size() >= 4) {
            q = Vec3(pf[0], pf[1], pf[2]);
            mx = pf[3];
          }
          br.soil_p[k] = q;
          if (k < br.soil_m.size()) br.soil_m[k] = mx;
        }
      }
      for (const SurchEnvRow& r : ev->second.reactions)
        for (Reaction& re : cr.reactions)
          if (re.node == r.id)
            for (int c = 0; c < 6; ++c)
              re.R(c) = side == 0 ? r.lo[static_cast<std::size_t>(c)] : r.hi[static_cast<std::size_t>(c)];
    }
    surch_bounds_[id] = std::move(e);
    return surch_bounds_.at(id);
  }
  auto it = surch_results.find(id);
  require(it != surch_results.end(),
          "SURCH " + std::to_string(id) + " non calculee (EXEC SURCH prealable requis)");
  std::vector<const CaseResult*> states;
  for (const SurchTargetResult& t : it->second.sections) {
    if (t.lo.has_state) states.push_back(&t.lo.state);
    if (t.hi.has_state) states.push_back(&t.hi.state);
  }
  for (const SurchTargetResult& t : it->second.reactions) {
    if (t.lo.has_state) states.push_back(&t.lo.state);
    if (t.hi.has_state) states.push_back(&t.hi.state);
  }
  require(!states.empty(), "SURCH " + std::to_string(id) +
                               " — aucun etat concomitant stocke (option concomitance requise)");
  surch_bounds_[id] = envelope(states);
  return surch_bounds_.at(id);
}

void LegacyRuntime::compute_env(const EnvDef& declared) {
  EnvDef def = declared;
  if (!def.has_priv) {
    const EnvResult* first = nullptr;
    bool mixed = false;
    for (const EnvDef::Source& s : def.sources) {
      if (s.kind != "ENV") continue;
      auto it = env_full.find(s.id);
      if (it == env_full.end() || !it->second.has_priv) continue;
      if (!first) first = &it->second;
      else if (it->second.what != first->what || it->second.comp != first->comp) mixed = true;
    }
    if (mixed)
      warn("ENV " + std::to_string(def.id) +
           " — ==> ATTENTION : Resultats comportant des incoherences sur les concomitances");
    else if (first && (first->has_depla || first->has_states)) {
      def.has_priv = true;
      def.what = first->has_depla ? EnvWhat::Depla : first->what;
      def.comp = first->comp;
      def.fiber = first->fiber;
      def.contrg = first->contrg;
    }
  }
  const bool priv_depla = def.has_priv && def.what == EnvWhat::Depla;
  std::vector<DeplaTerm> depla_terms(def.comb ? 0 : 1);
  if (def.sources.empty()) {
    warn("ENV " + std::to_string(def.id) + " sans source, ignoree");
    return;
  }
  build_model();
  std::deque<CaseResult> as_is;
  bool warned_as_is = false;

  std::vector<EnvSource> sources;
  std::vector<std::vector<std::pair<const CaseResult*, double>>> corners;
  std::vector<std::pair<const CaseResult*, double>> plain_alts;
  std::vector<CaseResult> plain_scaled;
  struct ContrAlt {
    const CaseResult* r = nullptr;
    const std::map<Id, CaraProps>* cara = nullptr;
    const std::map<Id, std::vector<EnvResult::ContrBound>>* bounds = nullptr;
    const std::map<Id, std::map<Id, std::vector<EnvResult::ContrBound>>>* gbounds = nullptr;
    bool cst = true;
    double c = 1.0;
  };
  std::vector<std::vector<ContrAlt>> contr_groups(def.comb ? 0 : 1);
  using AppuiMap = std::map<Id, Vec6>;
  std::vector<std::vector<std::pair<AppuiMap, double>>> appui_groups(def.comb ? 0 : 1);
  for (const EnvDef::Source& s : def.sources) {
    double cmin = s.cmin, cmax = s.cmax;
    std::vector<const CaseResult*> alts;
    std::vector<ContrAlt> calts;
    if (s.kind == "SURCH") {
      if (!surch_results.count(s.id)) {
        warn("ENV " + std::to_string(def.id) + " — SURCH " + std::to_string(s.id) +
             " non calculee, source ignoree");
        continue;
      }
      const Envelope& e = surch_bounds(s.id);
      alts = {&e.lo.value, &e.hi.value};
      if (auto sc = surch_contr.find(s.id); sc != surch_contr.end()) {
        ContrAlt ca;
        ca.bounds = &sc->second;
        calts = {ca};
      } else {
        calts = {{&e.lo.value, &cara_of("SURCH", s.id)}, {&e.hi.value, &cara_of("SURCH", s.id)}};
      }
      auto sg = surch_contrg.find(s.id);
      for (ContrAlt& ca : calts) {
        ca.cst = false;
        if (sg != surch_contrg.end()) ca.gbounds = &sg->second;
      }
    } else if (s.kind == "HISTORIQUE") {
      auto it = historique_env.find(s.id);
      if (it == historique_env.end()) {
        warn("ENV " + std::to_string(def.id) + " — HISTORIQUE " + std::to_string(s.id) +
             " non calcule, source ignoree");
        continue;
      }
      if (auto ser = historique_series.find(s.id);
          ser != historique_series.end() && !ser->second.states.empty()) {
        std::vector<Id> order;
        for (const BarResult& br : ser->second.states.front().bars) order.push_back(br.bar);
        if (history_short_bar(ser->second, order))
          warn("ENV " + std::to_string(def.id) + " — HISTORIQUE " + std::to_string(s.id) +
               " : ses barres n'ont pas toutes le meme nombre de sections d'etude ; l'original (v2.24) "
               "laisse alors les barres de l'enveloppe a +-0.1E+21 (anomalie de l'original) ; keta "
               "enveloppe les extremites des barres");
        alts.clear();
        calts.clear();
        for (const CaseResult& st : ser->second.states) {
          alts.push_back(&st);
          calts.push_back({&st, &cara_});
        }
      } else {
        alts = {&it->second.first, &it->second.second};
        calts = {{alts[0], &cara_}, {alts[1], &cara_}};
      }
    } else if (s.kind == "ENV") {
      auto it = env_full.find(s.id);
      if (it == env_full.end()) {
        warn("ENV " + std::to_string(def.id) + " — ENV " + std::to_string(s.id) +
             " non calculee, source ignoree");
        continue;
      }
      if (it->second.has_states)
        alts = {&it->second.states.lo.value, &it->second.states.hi.value};
      else
        alts = {&it->second.bounds.lo.value, &it->second.bounds.hi.value};
      if (it->second.has_states && def.has_priv &&
          (def.what != it->second.what || def.comp != it->second.comp ||
           (def.what == EnvWhat::Contr && def.fiber != it->second.fiber) ||
           (def.what == EnvWhat::Contrg && def.contrg != it->second.contrg)))
        warn("ENV " + std::to_string(def.id) + " — ENV " + std::to_string(s.id) +
             " : extrema et concomitances incompatibles ==> ATTENTION : Resultats comportant des "
             "incoherences sur les concomitances");
      ContrAlt ca;
      ca.bounds = &it->second.contr;
      ca.gbounds = &it->second.contrg_b;
      calts = {ca};
    } else {
      const CaseResult* r = store_.find(s.kind, s.id);
      if (!r) {
        warn("ENV " + std::to_string(def.id) + " — " + s.kind + " " +
             std::to_string(s.id) + " non calcule, source ignoree");
        continue;
      }
      if (r->non_superposable) {
        as_is.push_back(*r);
        as_is.back().non_superposable = false;
        r = &as_is.back();
        if (!warned_as_is)
          warn("ENV " + std::to_string(def.id) +
               " — resultats non lineaires enveloppes tels quels (comme l'original)");
        warned_as_is = true;
      }
      alts = {r};
      calts = {{r, &cara_of(s.kind, s.id)}};
    }
    if (priv_depla) {
      DeplaTerm& t = def.comb ? depla_terms.emplace_back() : depla_terms.front();
      const EnvResult* inner = s.kind == "ENV" ? &env_full.at(s.id) : nullptr;
      const bool concom = inner && inner->has_depla && inner->comp == def.comp;
      if (inner && inner->has_priv && !concom)
        warn("ENV " + std::to_string(def.id) + " — ENV " + std::to_string(s.id) +
             " ==> ATTENTION : Resultats comportant des incoherences sur les concomitances");
      for (double c : {cmax, cmin}) {
        if (concom) {
          t.push_back({nullptr, &inner->depla, false, c});
          t.push_back({nullptr, &inner->depla, true, c});
        } else {
          for (const CaseResult* a : alts) t.push_back({a, nullptr, false, c});
        }
        if (cmin == cmax) break;
      }
    }
    {
      std::vector<AppuiMap> amaps;
      if (s.kind == "ENV") {
        const EnvResult& ne = env_full.at(s.id);
        AppuiMap lo, hi;
        for (const auto& [aid, b] : ne.appui_bounds) {
          lo[aid] = b.first;
          hi[aid] = b.second;
        }
        amaps = {lo, hi};
      } else {
        const std::set<Id> act = appuis_of(s.kind, s.id);
        const std::map<Id, SupportDef> defs = appui_defs_of(s.kind, s.id);
        for (const CaseResult* a : alts) amaps.push_back(appui_reactions(*a, act, true, &defs));
      }
      auto& ag = def.comb ? appui_groups.emplace_back() : appui_groups.front();
      for (const AppuiMap& am : amaps) {
        ag.push_back({am, cmax});
        if (cmin != cmax) ag.push_back({am, cmin});
      }
    }
    {
      std::vector<ContrAlt>& g = def.comb ? contr_groups.emplace_back() : contr_groups.front();
      for (ContrAlt ca : calts) {
        ca.c = cmax;
        g.push_back(ca);
        if (cmin != cmax) {
          ca.c = cmin;
          g.push_back(ca);
        }
      }
    }
    if (def.comb) {
      EnvSource es;
      es.cmin = cmin;
      es.cmax = cmax;
      if (alts.size() == 1) es.r = alts[0];
      else es.alts = alts;
      sources.push_back(es);

      std::vector<std::pair<const CaseResult*, double>> cs;
      for (const CaseResult* a : alts) {
        cs.emplace_back(a, cmax);
        if (cmin != cmax) cs.emplace_back(a, cmin);
      }
      corners.push_back(std::move(cs));
    } else {
      for (const CaseResult* a : alts) {
        plain_alts.emplace_back(a, cmax);
        if (cmin != cmax) plain_alts.emplace_back(a, cmin);
      }
    }
  }
  if (!def.comb) {
    plain_scaled.reserve(plain_alts.size());
    for (const auto& [r, c] : plain_alts)
      plain_scaled.push_back(combine_results({r}, {c}, 0, "alternative"));
    if (!plain_scaled.empty()) {
      EnvSource es;
      es.cmin = es.cmax = 1.0;
      es.skip_null = true;
      for (const CaseResult& r : plain_scaled) es.alts.push_back(&r);
      sources.push_back(es);
    }
  }
  if (sources.empty()) {
    warn("ENV " + std::to_string(def.id) + " — aucune source calculee, enveloppe ignoree");
    return;
  }

  EnvResult out;
  out.id = def.id;
  out.name = def.name;
  out.has_priv = def.has_priv;
  out.what = def.what;
  out.comp = def.comp;
  out.contrg = def.contrg;
  for (const auto& src : def.sources)
    if (src.kind == "SURCH" ||
        (src.kind == "ENV" && env_full.count(src.id) && env_full.at(src.id).contains_surch))
      out.contains_surch = true;
  out.fiber = def.fiber;

  std::map<Id, Mat3> rot_cache;
  const std::unordered_map<Id, const Bar*> model_bar = bars_by_id(model_);
  auto bar_rot = [&](Id bar, Mat3& R) {
    auto c = rot_cache.find(bar);
    if (c != rot_cache.end()) {
      R = c->second;
      return true;
    }
    if (auto it = model_bar.find(bar); it != model_bar.end()) {
      const Bar* mb = it->second;
      R = bar_rotation(model_.node(mb->ni).x, model_.node(mb->nj).x, mb->roll);
    } else {
      auto rb = bars_.find(bar);
      if (rb == bars_.end()) return false;
      R = bar_rotation(nodes_.at(rb->second.n1), nodes_.at(rb->second.n2), 0.0);
    }
    rot_cache[bar] = R;
    return true;
  };
  auto deform_frame = [&](CaseResult& r, bool to_global) {
    for (BarResult& b : r.bars) {
      Mat3 R;
      if (!bar_rot(b.bar, R)) continue;
      const Mat3 M = to_global ? Mat3(R.transpose()) : R;
      for (Station& st : b.stations) {
        st.defl = M * st.defl;
        st.rot = M * st.rot;
      }
    }
  };
  std::vector<Id> clipped;
  if (def.comb) {
    std::vector<CaseResult> per_lo, per_hi;
    for (const auto& cs : corners) {
      std::vector<CaseResult> scaled;
      scaled.reserve(cs.size());
      for (const auto& [r, c] : cs) scaled.push_back(combine_results({r}, {c}, 0, "corner"));
      for (CaseResult& r : scaled) deform_frame(r, true);
      std::vector<const CaseResult*> ptrs;
      std::vector<double> ones(scaled.size(), 1.0);
      for (const CaseResult& r : scaled) ptrs.push_back(&r);
      per_lo.push_back(
          merge_by_entity(ptrs, ones, EntityMerge::Min, 0, "corner min", &clipped));
      per_hi.push_back(
          merge_by_entity(ptrs, ones, EntityMerge::Max, 0, "corner max", &clipped));
    }
    std::vector<const CaseResult*> lo_ptr, hi_ptr;
    for (const CaseResult& r : per_lo) lo_ptr.push_back(&r);
    for (const CaseResult& r : per_hi) hi_ptr.push_back(&r);
    std::vector<double> ones(lo_ptr.size(), 1.0);
    out.bounds.lo.value =
        merge_by_entity(lo_ptr, ones, EntityMerge::Sum, def.id, def.name + " min", &clipped);
    out.bounds.hi.value =
        merge_by_entity(hi_ptr, ones, EntityMerge::Sum, def.id, def.name + " max", &clipped);
  } else {
    std::vector<CaseResult> glob = plain_scaled;
    for (CaseResult& r : glob) deform_frame(r, true);
    std::vector<const CaseResult*> ptrs;
    for (const CaseResult& r : glob) ptrs.push_back(&r);
    std::vector<double> ones(ptrs.size(), 1.0);
    out.bounds.lo.value =
        merge_by_entity(ptrs, ones, EntityMerge::Min, def.id, def.name + " min", &clipped);
    out.bounds.hi.value =
        merge_by_entity(ptrs, ones, EntityMerge::Max, def.id, def.name + " max", &clipped);
  }
  deform_frame(out.bounds.lo.value, false);
  deform_frame(out.bounds.hi.value, false);
  for (CaseResult* cr : {&out.bounds.lo.value, &out.bounds.hi.value}) {
    std::set<Id> have;
    for (const Reaction& re : cr->reactions) have.insert(re.node);
    for (const auto& [aid, ad] : appui_) {
      (void)aid;
      if (have.insert(ad.node).second) cr->reactions.push_back({ad.node, Vec6::Zero()});
    }
  }
  {
    std::set<Id> keys(appui_order_.begin(), appui_order_.end());
    for (const auto& g : appui_groups)
      for (const auto& [am, c] : g)
        for (const auto& [aid, v] : am) keys.insert(aid);
    for (Id aid : keys) {
      Vec6 lo = Vec6::Zero(), hi = Vec6::Zero();
      for (const auto& g : appui_groups) {
        if (g.empty()) continue;
        Vec6 glo = Vec6::Constant(1e300), ghi = Vec6::Constant(-1e300);
        bool any = false;
        for (const auto& [am, c] : g) {
          auto it = am.find(aid);
          if (it == am.end()) continue;
          const Vec6 v = c * it->second;
          glo = glo.cwiseMin(v);
          ghi = ghi.cwiseMax(v);
          any = true;
        }
        if (!any) continue;
        lo += glo;
        hi += ghi;
      }
      out.appui_bounds[aid] = {lo, hi};
    }
  }
  {
    auto near = [](double a, double b) { return std::fabs(a - b) <= 1e-6 * (1.0 + std::fabs(a)); };
    auto rows_of = [&](const ContrAlt& ca, Id bar, double x) {
      std::vector<std::vector<double>> rows;
      auto scaled = [&](std::vector<double> v) {
        for (double& t : v) t *= ca.c;
        return v;
      };
      if (ca.bounds) {
        auto b = ca.bounds->find(bar);
        if (b == ca.bounds->end()) return rows;
        for (const EnvResult::ContrBound& cb : b->second)
          if (near(cb.x, x)) {
            rows.push_back(scaled(cb.lo));
            rows.push_back(scaled(cb.hi));
            break;
          }
        return rows;
      }
      for (const BarResult& br : ca.r->bars) {
        if (br.bar != bar) continue;
        for (const Station& st : br.stations)
          if (near(st.x, x)) {
            rows.push_back(scaled(contr_fibres(*ca.cara, bar, st)));
            break;
          }
        break;
      }
      return rows;
    };
    for (const BarResult& br : out.bounds.lo.value.bars) {
      std::vector<EnvResult::ContrBound>& cbs = out.contr[br.bar];
      for (const Station& st : br.stations) {
        EnvResult::ContrBound cb;
        cb.x = st.x;
        bool first_group = true;
        for (const std::vector<ContrAlt>& g : contr_groups) {
          std::vector<double> glo, ghi;
          for (const ContrAlt& ca : g)
            for (const std::vector<double>& row : rows_of(ca, br.bar, st.x)) {
              if (glo.empty()) {
                glo = ghi = row;
                continue;
              }
              for (std::size_t k = 0; k < row.size() && k < glo.size(); ++k) {
                glo[k] = std::min(glo[k], row[k]);
                ghi[k] = std::max(ghi[k], row[k]);
              }
            }
          if (glo.empty()) continue;
          if (first_group) {
            cb.lo = glo;
            cb.hi = ghi;
            first_group = false;
          } else {
            for (std::size_t k = 0; k < glo.size() && k < cb.lo.size(); ++k) {
              cb.lo[k] += glo[k];
              cb.hi[k] += ghi[k];
            }
          }
        }
        if (!cb.lo.empty()) cbs.push_back(std::move(cb));
      }
    }
  }
  for (const auto& [cid, cd] : contrgs) {
    auto near = [](double a, double b) { return std::fabs(a - b) <= 1e-6 * (1.0 + std::fabs(a)); };
    auto values_of = [&](const ContrAlt& ca, Id bar, double x, double L) {
      std::vector<double> v;
      if (ca.gbounds) {
        auto g = ca.gbounds->find(cid);
        if (g == ca.gbounds->end()) return v;
        auto b = g->second.find(bar);
        if (b == g->second.end()) return v;
        for (const EnvResult::ContrBound& cb : b->second)
          if (near(cb.x, x) && !cb.lo.empty()) {
            v = {ca.c * cb.lo[0], ca.c * cb.hi[0]};
            break;
          }
        return v;
      }
      if (!ca.r) return v;
      for (const BarResult& br : ca.r->bars) {
        if (br.bar != bar) continue;
        for (const Station& st : br.stations)
          if (near(st.x, x)) {
            const double xx = L > 0 ? std::clamp(st.x / L, 0.0, 1.0) : 0.0;
            v = {ca.c * contrg_at(cd, bar, xx, st, ca.cst)};
            break;
          }
        break;
      }
      return v;
    };
    for (const BarResult& br : out.bounds.lo.value.bars) {
      if (!cd.defined_for(br.bar)) continue;
      const double L = bar_length(br.bar);
      std::vector<EnvResult::ContrBound>& cbs = out.contrg_b[cid][br.bar];
      for (const Station& st : br.stations) {
        double lo = 0, hi = 0;
        bool any = false;
        for (const std::vector<ContrAlt>& g : contr_groups) {
          double glo = 1e300, ghi = -1e300;
          for (const ContrAlt& ca : g)
            for (double v : values_of(ca, br.bar, st.x, L)) {
              glo = std::min(glo, v);
              ghi = std::max(ghi, v);
            }
          if (glo > ghi) continue;
          lo += glo;
          hi += ghi;
          any = true;
        }
        if (any) cbs.push_back({st.x, {lo}, {hi}});
      }
    }
  }
  if (!clipped.empty()) {
    std::string list;
    for (Id b : clipped) list += (list.empty() ? "" : ",") + std::to_string(b);
    warn("ENV " + std::to_string(def.id) +
         " — sections d'etude differentes entre sources sur la/les barre(s) " + list +
         "; enveloppe sur la grille commune la plus courte");
  }

  if (def.has_priv) {
    EnvSpec spec;
    spec.what = def.what;
    spec.comp = def.comp;
    spec.fiber = def.fiber;
    spec.sigma_legacy_sign = true;
    if (def.what == EnvWhat::Contrg) {
      auto it = contrgs.find(def.contrg);
      require(it != contrgs.end(),
              "ENV CONTRG " + std::to_string(def.contrg) + " non definie");
      spec.contrg = &it->second;
    }
    if (def.what == EnvWhat::Depla) {
      out.depla = env_run_depla(model_, def.comp, depla_terms);
      out.has_depla = true;
      out.points = out.depla.points;
    } else {
      out.points = env_run_sections(model_, spec, sources);
      if (def.what != EnvWhat::Press) {
        out.states = out.bounds;
        std::unordered_map<Id, std::size_t> bix;
        for (std::size_t b = 0; b < out.states.lo.value.bars.size(); ++b)
          bix[out.states.lo.value.bars[b].bar] = b;
        for (const EnvPoint& p : out.points) {
          auto b = bix.find(p.bar);
          if (b == bix.end()) continue;
          std::vector<Station>& lo = out.states.lo.value.bars[b->second].stations;
          std::vector<Station>& hi = out.states.hi.value.bars[b->second].stations;
          if (p.station >= lo.size() || p.station >= hi.size()) continue;
          lo[p.station] = p.st_min;
          hi[p.station] = p.st_max;
        }
        out.has_states = true;
      }
      if (!out.points.empty()) {
        spec.bar = out.points.front().bar;
        spec.station = out.points.front().station;
        if (def.has_reac) {
          spec.has_reac = true;
          spec.reac_comp = def.reac_comp;
          out.reac_comp = def.reac_comp;
          std::vector<Id> aps;
          if (def.reac_appui != 0) aps.push_back(def.reac_appui);
          else
            for (Id a : all_appui_ids()) aps.push_back(a);
          const CaseResult& shape =
              sources.front().r ? *sources.front().r : *sources.front().alts.front();
          for (Id a : aps) {
            const Id node = appui_.count(a) ? appui_.at(a).node : a;
            if (std::none_of(shape.reactions.begin(), shape.reactions.end(),
                             [&](const Reaction& r) { return r.node == node; }))
              continue;
            spec.reac_node = node;
            const EnvRun rr = env_run(model_, spec, sources);
            out.reac_concom[a] = {rr.reac_state_min, rr.reac_state_max};
            if (!out.has_run) {
              out.run = rr;
              out.has_run = true;
            }
          }
        }
        if (!out.has_run) {
          spec.has_reac = false;
          out.run = env_run(model_, spec, sources);
          out.has_run = true;
        }
      }
    }
  }
  if (out.has_run) env_results[def.id] = out.run;
  env_full[def.id] = std::move(out);
  stamp_cara("ENV", def.id);
  for (auto src = def.sources.rbegin(); src != def.sources.rend(); ++src)
    if (auto fi = result_families_.find({src->kind, src->id}); fi != result_families_.end()) {
      result_families_[{"ENV", def.id}] = fi->second;
      break;
    }
  out_.note("ENV " + std::to_string(def.id) + " : " + std::to_string(def.sources.size()) +
            " source(s) enveloppees");
}

void LegacyRuntime::cmd_etude(const Statement& st) {
  if (st.size() <= 3)
    for (std::size_t i = 1; i + 1 < st.size(); ++i)
      if (upper(st[i].s) == "PAS" && is_num_tok(st[i + 1])) {
        etude_pas_hint = num(st, i + 1);
        return;
      }
  open_etude_ = EtudeSpec{};
  std::size_t i = 1;
  for (; i < st.size(); ++i) {
    std::string k = st[i].str ? "" : upper(st[i].s);
    if (k == "SUP") open_etude_.mode = EtudeMode::Sup;
    else if (k == "SEUL") open_etude_.mode = EtudeMode::Seul;
    else if (k == "EFFORT") open_etude_.effort = true;
    else if (k == "DEPLA") open_etude_.depla = true;
    else break;
  }
  etude_open_ = true;
  mode_ = Mode::Etude;
  if (i < st.size()) {
    Statement rest(st.begin() + static_cast<long>(i), st.end());
    etude_stmt(rest);
  }
}

void LegacyRuntime::etude_stmt(const Statement& st) {
  std::string head = st[0].str ? "" : upper(st[0].s);
  if (head == "FIN") {
    if (etude_open_ && !open_etude_.lines.empty()) etude_.blocks.push_back(open_etude_);
    etude_open_ = false;
    etude_cache_valid_ = false;
    etude_family_valid_ = false;
    families_snap_.reset();
    mode_ = Mode::Top;
    return;
  }
  if (head == "EFFORT" || head == "DEPLA") {
    if (!open_etude_.lines.empty()) {
      etude_.blocks.push_back(open_etude_);
      const EtudeMode m = open_etude_.mode;
      open_etude_ = EtudeSpec{};
      open_etude_.mode = m;
    }
    std::size_t k = 0;
    for (; k < st.size(); ++k) {
      const std::string w = st[k].str ? "" : upper(st[k].s);
      if (w == "EFFORT") open_etude_.effort = true;
      else if (w == "DEPLA") open_etude_.depla = true;
      else break;
    }
    if (k < st.size()) etude_stmt(Statement(st.begin() + static_cast<long>(k), st.end()));
    return;
  }
  std::size_t i = 0;
  bool all = head == "TOUT" || head == "TOUTES";
  std::vector<Id> bars = id_list(st, i, all_bar_ids());
  if (bars.empty() && !all) {
    syntax_error(st);
    return;
  }
  EtudeLine line;
  line.all = all;
  if (!all) line.bars = bars;
  while (i < st.size()) {
    std::string k = st[i].str ? "" : upper(st[i].s);
    if (same_keyword(k, "SE")) {
      ++i;
      bool sep = true;
      while (i < st.size()) {
        if (st[i].s == "," || (!st[i].str && upper(st[i].s) == "A")) { ++i; sep = true; continue; }
        if (!is_num_tok(st[i])) break;
        if (!sep) {
          syntax_error(st);
          return;
        }
        line.abscissas.push_back(num(st, i++));
        sep = false;
      }
      continue;
    }
    if (k == "PAS" && i + 1 < st.size() && is_num_tok(st[i + 1])) {
      line.step = num(st, i + 1);
      i += 2;
      continue;
    }
    if (k == "REL") { line.absolute = false; ++i; continue; }
    if (k == "ABS") { line.absolute = true; ++i; continue; }
    syntax_error(st);
    ++i;
  }
  require(!line.abscissas.empty() || line.step > 0, "ETUDE — 'SE liste2' requis");
  open_etude_.lines.push_back(std::move(line));
  etude_cache_valid_ = false;
    etude_family_valid_ = false;
    families_snap_.reset();
}

std::map<Id, std::vector<double>> LegacyRuntime::etude_stations(StudyFamily which) {
  if (!etude_.any() && which == StudyFamily::Any) return {};
  build_model();
  return etude_stations_for(model_, which);
}

std::map<Id, std::vector<double>> LegacyRuntime::etude_stations_for(const Model& m,
                                                                 StudyFamily which) const {
  if (!etude_.any() && which == StudyFamily::Any) return {};
  EtudePlan plan;
  plan.add_default(m);
  for (const EtudeSpec& spec : etude_.blocks) plan.add(m, spec);
  return plan.stations_abs(which);
}

StaticOptions LegacyRuntime::recovery_options() {
  StaticOptions sopt;
  if (etude_pas_hint > 0) sopt.stations_per_bar = std::max(2, static_cast<int>(etude_pas_hint) + 1);
  if (!etude_.any()) sopt.stations_per_bar = 2;
  sopt.stations_abs = etude_stations_ref();
  if (opt_.bar_end_legacy) sopt.end_station_xi = static_cast<double>(0.999999f);
  return sopt;
}

const std::map<Id, std::vector<double>>* LegacyRuntime::etude_stations_ref() {
  if (!etude_.any()) return nullptr;
  if (!etude_cache_valid_) {
    etude_cache_ = etude_stations();
    etude_cache_valid_ = true;
  }
  return &etude_cache_;
}

void LegacyRuntime::cmd_masse(const Statement& st) {
  masse_pending_nodes_.clear();
  masse_pending_bars_.clear();
  masse_exc_or_ = Vec3::Zero();
  masse_exc_ex_ = Vec3::Zero();
  mode_ = Mode::Masse;
  std::size_t i = 1;
  if (i < st.size() && !st[i].str && upper(st[i].s) == "PROPRE") ++i;
  if (i < st.size()) {
    Statement rest(st.begin() + static_cast<long>(i), st.end());
    masse_stmt(rest);
  }
}

void LegacyRuntime::masse_stmt(const Statement& st) {
  std::string head = st[0].str ? "" : upper(st[0].s);
  if (head == "FIN") {
    mode_ = Mode::Top;
    invalidate();
    return;
  }
  std::size_t i = 0;
  if (head == "NOEUD") {
    i = 1;
    masse_pending_nodes_ = id_list(st, i, all_node_ids());
    masse_pending_bars_.clear();
    require(!masse_pending_nodes_.empty(), "MASSE PROPRE NOEUD sans liste");
  } else if (head == "BARRE") {
    i = 1;
    masse_pending_bars_ = id_list(st, i, all_bar_ids());
    masse_pending_nodes_.clear();
    masse_exc_or_ = Vec3::Zero();
    masse_exc_ex_ = Vec3::Zero();
    require(!masse_pending_bars_.empty(), "MASSE PROPRE BARRE sans liste");
    if (i < st.size() && upper(st[i].s) == "EXC") {
      ++i;
      while (i < st.size()) {
        std::string end = upper(st[i].s);
        if (end != "OR" && end != "EX") break;
        ++i;
        std::vector<double> v;
        while (i < st.size()) {
          std::string k = st[i].str ? "" : upper(st[i].s);
          if (k == "X" || k == "Y" || k == "Z") { ++i; continue; }
          if (!is_num_tok(st[i])) break;
          v.push_back(num(st, i++));
        }
        Vec3 e = Vec3::Zero();
        for (std::size_t c = 0; c < 3 && c < v.size(); ++c) e(static_cast<int>(c)) = v[c];
        (end == "OR" ? masse_exc_or_ : masse_exc_ex_) = e;
      }
    }
  }
  masse_.selective = true;
  auto mark_auto = [&]() {
    for (Id b : masse_pending_bars_) {
      if (std::any_of(masse_.bars.begin(), masse_.bars.end(), [&](const BarMass& x) {
            return x.bar == b && x.kind == BarMassKind::Auto;
          }))
        continue;
      BarMass bm;
      bm.bar = b;
      bm.kind = BarMassKind::Auto;
      masse_.bars.push_back(bm);
    }
  };
  if (i >= st.size()) {
    if (!masse_pending_bars_.empty()) {
      masse_.lumped_default = true;
      mark_auto();
      invalidate();
    }
    return;
  }
  static const std::set<std::string> kMasseForms = {"SUP", "DI",       "NUL",  "UNI",
                                                    "LIN", "LINEAIRE", "PARA", "PARABOL"};
  if (upper(st[i].s) == "MASSE") ++i;
  else
    require(kMasseForms.count(upper(st[i].s)) > 0,
            "MASSE PROPRE — mot '" + st[i].s + "' inattendu (MASSE attendu)");
  bool sup = false, di = false, nul = false;
  BarMassKind line_kind = BarMassKind::Auto;
  while (i < st.size()) {
    std::string k = upper(st[i].s);
    if (k == "SUP") { sup = true; ++i; continue; }
    if (k == "DI") { di = true; ++i; continue; }
    if (k == "NUL") { nul = true; ++i; continue; }
    if (k == "UNI") { line_kind = BarMassKind::Uni; ++i; continue; }
    if (same_keyword(k, "LIN")) { line_kind = BarMassKind::Lin; ++i; continue; }
    if (same_keyword(k, "PARABOL")) { line_kind = BarMassKind::Parabol; ++i; continue; }
    break;
  }
  std::vector<double> vals;
  for (; i < st.size(); ++i)
    if (is_num_tok(st[i])) vals.push_back(num(st, i));

  if (!masse_pending_nodes_.empty()) {
    bool plane = option_ != 2;
    if (di && !vals.empty() && vals.size() < (plane ? 3u : 6u)) {
      warn("MASSE PROPRE NOEUD — " + std::to_string(vals.size()) +
           " termes diagonaux au lieu de " + std::to_string(plane ? 3 : 6) +
           "; termes d'inertie de rotation completes a zero (manuel p.70-71)");
      vals.resize(plane ? 3u : 6u, 0.0);
    }
    Mat6 mm = di ? mass_from_diagonal(vals, plane) : mass_from_lower_triangle(vals, plane);
    if (option_ == 1) mm = to_grill_frame(mm);
    for (Id n : masse_pending_nodes_) {
      NodalMass nm;
      nm.node = n;
      nm.m = mm;
      nm.add = sup;
      masse_.nodal.push_back(nm);
    }
    invalidate();
    return;
  }
  require(!masse_pending_bars_.empty(), "MASSE PROPRE — ni NOEUD ni BARRE");
  for (Id b : masse_pending_bars_) {
    if (nul) {
      BarMass bm;
      bm.bar = b;
      bm.kind = BarMassKind::Nul;
      masse_.bars.push_back(bm);
      continue;
    }
    if (line_kind == BarMassKind::Auto) {
      if (di) masse_.lumped = true;
      else masse_.consistent = true;
      auto it = std::find_if(masse_.bars.begin(), masse_.bars.end(), [&](const BarMass& x) {
        return x.bar == b && x.kind == BarMassKind::Auto;
      });
      if (it == masse_.bars.end()) {
        BarMass bm;
        bm.bar = b;
        bm.kind = BarMassKind::Auto;
        masse_.bars.push_back(bm);
        it = std::prev(masse_.bars.end());
      }
      it->form = di ? BarMass::Form::Diagonal : BarMass::Form::Consistent;
      continue;
    }
    std::size_t need = line_kind == BarMassKind::Uni ? 1 : (line_kind == BarMassKind::Lin ? 2 : 3);
    require(vals.size() >= need, "MASSE PROPRE — masses lineiques manquantes");
    if (!sup)
      std::erase_if(masse_.bars, [&](const BarMass& x) {
        return x.bar == b && x.kind != BarMassKind::Nul;
      });
    BarMass bm;
    bm.bar = b;
    bm.kind = line_kind;
    bm.m1 = vals[0];
    if (need > 1) bm.m2 = vals[1];
    if (need > 2) bm.m3 = vals[2];
    bm.ecc_or = masse_exc_or_;
    bm.ecc_ex = masse_exc_ex_;
    masse_.bars.push_back(bm);
  }
  invalidate();
}

namespace {

std::size_t parse_contrg_coeffs(const Statement& st, std::size_t i, ContrgCoeffs& c,
                                std::vector<std::string>& unknown) {
  while (i + 1 < st.size() && is_legacy_number(st[i + 1].s) && !st[i + 1].str) {
    std::string k = upper(st[i].s);
    double v = legacy_num(st[i + 1].s);
    if (k == "N") c.cfn = v;
    else if (k == "TY") c.cfty = v;
    else if (k == "TZ") c.cftz = v;
    else if (k == "MX") c.cfmx = v;
    else if (k == "MY") c.cfmy = v;
    else if (k == "MZ") c.cfmz = v;
    else if (k == "CST") c.cst = v;
    else {
      unknown.push_back(st[i].s);
      break;
    }
    i += 2;
  }
  return i;
}

}

void LegacyRuntime::cmd_contrg(const Statement& st) {
  require(st.size() >= 2 && is_id_tok(st[1]), "CONTRG i (manuel p.99)");
  open_contrg_ = ContrgDef{};
  open_contrg_.id = static_cast<Id>(num(st, 1));
  open_contrg_.convention = ForceConvention::Legacy;
  for (std::size_t i = 2; i < st.size(); ++i)
    if (st[i].str) open_contrg_.title = st[i].s;
  contrg_kind_ = ContrgKind::Cte;
  contrg_pending_bars_.clear();
  contrg_or_ = contrg_mi_ = contrg_ex_ = ContrgCoeffs{};
  contrg_open_ = true;
  mode_ = Mode::Contrg;
}

void LegacyRuntime::contrg_stmt(const Statement& st) {
  std::string head = st[0].str ? "" : upper(st[0].s);
  auto flush = [&]() {
    if (contrg_pending_bars_.empty()) return;
    switch (contrg_kind_) {
      case ContrgKind::Cte:
        open_contrg_.set_cte(contrg_pending_bars_, contrg_or_);
        break;
      case ContrgKind::VarLin:
        open_contrg_.set_var_lin(contrg_pending_bars_, contrg_or_, contrg_ex_);
        break;
      case ContrgKind::VarPara:
        open_contrg_.set_var_para(contrg_pending_bars_, contrg_or_, contrg_mi_, contrg_ex_);
        break;
    }
    contrg_pending_bars_.clear();
    contrg_or_ = contrg_mi_ = contrg_ex_ = ContrgCoeffs{};
  };
  if (head == "FIN") {
    flush();
    contrgs[open_contrg_.id] = open_contrg_;
    contrg_open_ = false;
    mode_ = Mode::Top;
    return;
  }
  if (head == "CTE") {
    flush();
    contrg_kind_ = ContrgKind::Cte;
    return;
  }
  if (head == "VAR") {
    flush();
    require(st.size() >= 2, "CONTRG VAR <LIN, PARA>");
    std::string k = upper(st[1].s);
    require(same_keyword(k, "LIN") || same_keyword(k, "PARA"), "CONTRG VAR attend LIN ou PARA (manuel p.99)");
    contrg_kind_ = same_keyword(k, "LIN") ? ContrgKind::VarLin : ContrgKind::VarPara;
    return;
  }
  std::vector<std::string> unknown;
  if (head == "OR" || head == "MI" || head == "EX") {
    require(!contrg_pending_bars_.empty(), "CONTRG — ligne OR/MI/EX sans liste de barres");
    ContrgCoeffs& slot = head == "OR" ? contrg_or_ : (head == "MI" ? contrg_mi_ : contrg_ex_);
    parse_contrg_coeffs(st, 1, slot, unknown);
    if (!unknown.empty()) syntax_error(st);
    return;
  }
  if (is_id_tok(st[0]) || head == "TOUT" || head == "TOUTES") {
    flush();
    std::size_t i = 0;
    contrg_pending_bars_ = id_list(st, i, all_bar_ids());
    require(!contrg_pending_bars_.empty(), "CONTRG — liste de barres vide");
    if (i < st.size() && !st[i].str) {
      std::string k = upper(st[i].s);
      if (k == "OR" || k == "MI" || k == "EX") {
        ContrgCoeffs& slot = k == "OR" ? contrg_or_ : (k == "MI" ? contrg_mi_ : contrg_ex_);
        parse_contrg_coeffs(st, i + 1, slot, unknown);
      } else {
        parse_contrg_coeffs(st, i, contrg_or_, unknown);
      }
    }
    if (!unknown.empty()) syntax_error(st);
    return;
  }
  syntax_error(st);
}

void LegacyRuntime::cmd_env(const Statement& st) {
  require(st.size() >= 2 && is_id_tok(st[1]), "ENV i (manuel p.231)");
  open_env_ = EnvDef{};
  open_env_.id = static_cast<Id>(num(st, 1));
  std::size_t i = 2;
  if (i < st.size() && !st[i].str && upper(st[i].s) == "COMB") {
    open_env_.comb = true;
    ++i;
  }
  for (; i < st.size(); ++i)
    if (st[i].str) open_env_.name = st[i].s;
  if (open_env_.name.empty()) open_env_.name = "ENV " + std::to_string(open_env_.id);
  env_cur_kind_.clear();
  env_open_ = true;
  mode_ = Mode::Env;
}

void LegacyRuntime::env_stmt(const Statement& st) {
  std::string head = st[0].str ? "" : upper(st[0].s);
  if (head == "FIN") {
    env_open_ = false;
    mode_ = Mode::Top;
    if (block_failed_) {
      block_failed_ = false;
      return;
    }
    envs[open_env_.id] = open_env_;
    compute_env(envs.at(open_env_.id));
    return;
  }
  static const std::vector<std::string> kEffort = {"N", "TY", "TZ", "MX", "MY", "MZ"};
  static const std::vector<std::string> kDepla = {"DX", "DY", "DZ", "RX", "RY", "RZ"};
  static const std::vector<std::string> kPress = {"PX", "PY", "PZ", "MX"};
  static const std::vector<std::string> kFiber = {"VY",   "WY",   "VZ",   "WZ",
                                                  "VYVZ", "VYWZ", "WYVZ", "WYWZ"};
  auto index_of = [](const std::vector<std::string>& v, const std::string& s) {
    for (std::size_t k = 0; k < v.size(); ++k)
      if (v[k] == s) return static_cast<int>(k);
    return -1;
  };
  if (head == "EFFORT" || head == "DEPLA" || head == "PRESS" || head == "CONTR" ||
      head == "CONTRG") {
    require(st.size() >= 2, "ENV " + head + " — composante attendue");
    std::string c = upper(st[1].s);
    open_env_.has_priv = true;
    if (head == "EFFORT") {
      open_env_.what = EnvWhat::Effort;
      open_env_.comp = index_of(kEffort, c);
    } else if (head == "DEPLA") {
      open_env_.what = EnvWhat::Depla;
      open_env_.comp = index_of(kDepla, c);
    } else if (head == "PRESS") {
      open_env_.what = EnvWhat::Press;
      open_env_.comp = index_of(kPress, c);
    } else if (head == "CONTR") {
      open_env_.what = EnvWhat::Contr;
      int f = index_of(kFiber, c);
      require(f >= 0, "ENV CONTR — fibre '" + c + "' inconnue (manuel p.231)");
      open_env_.fiber = static_cast<ContrFiber>(f);
      open_env_.comp = 0;
    } else {
      open_env_.what = EnvWhat::Contrg;
      require(is_id_tok(st[1]), "ENV CONTRG ic — numero attendu");
      open_env_.contrg = static_cast<Id>(num(st, 1));
      open_env_.comp = 0;
    }
    require(open_env_.what == EnvWhat::Contr || open_env_.what == EnvWhat::Contrg ||
                open_env_.comp >= 0,
            "ENV " + head + " — composante '" + c + "' inconnue (manuel p.231)");
    return;
  }
  if (head == "REAC") {
    require(st.size() >= 2, "ENV REAC — composante attendue");
    static const std::vector<std::string> kReac = {"FX", "FY", "FZ", "MX", "MY", "MZ"};
    std::string c = upper(st[1].s);
    int k = index_of(kReac, c);
    require(k >= 0, "ENV REAC — composante '" + c + "' inconnue");
    open_env_.has_reac = true;
    open_env_.reac_comp = k;
    std::size_t i = 2;
    std::vector<Id> ids = id_list(st, i, all_appui_ids());
    if (!ids.empty()) open_env_.reac_appui = ids.front();
    return;
  }
  static const std::set<std::string> kKinds = {"CHARG",   "SURCH",   "COMB",       "ETAT",
                                               "PHASAGE", "SPECTRE", "HISTORIQUE", "INCENDIE",
                                               "ENV"};
  std::size_t i = 1;
  if (!kKinds.count(head)) {
    require(!env_cur_kind_.empty() && (is_uid_tok(st[0]) || head == "TOUT"),
            "ENV — source '" + st[0].s + "' inconnue (manuel p.231)");
    head = env_cur_kind_;
    i = 0;
  } else {
    env_cur_kind_ = head;
  }
  std::vector<Id> ids = id_list(st, i, {}, true);
  if (ids.empty()) return;
  double c1 = 1.0, c2 = 1.0;
  bool has1 = false;
  if (i < st.size() && is_num_tok(st[i])) {
    c1 = num(st, i++);
    has1 = true;
  }
  if (i < st.size() && is_num_tok(st[i])) {
    c2 = num(st, i++);
    if (!open_env_.comb) {
      warn("ENV " + std::to_string(open_env_.id) +
           " — definition d'une combinaison ou d'une enveloppe, erreur de syntaxe (second "
           "coefficient ignore, seul le premier sert)");
      c2 = c1;
    }
  } else {
    c2 = c1;
  }
  if (!has1) c1 = c2 = 1.0;
  if (i < st.size()) {
    syntax_error(st);
    block_failed_ = true;
    return;
  }
  for (Id id : ids) {
    EnvDef::Source s;
    s.kind = head;
    s.id = id;
    s.cmin = std::min(c1, c2);
    s.cmax = std::max(c1, c2);
    open_env_.sources.push_back(s);
  }
}

void LegacyRuntime::cmd_activer(const Statement& st, bool activate) {
  std::size_t i = 1;
  if (i < st.size() && (upper(st[i].s) == "TOUT" || upper(st[i].s) == "TOUTES")) {
    if (activate) {
      for (Id b : bar_order_) active_bars_.insert(b);
      for (Id a : appui_order_) active_appuis_.insert(a);
      selective_activation_ = true;
    } else {
      active_bars_.clear();
      active_appuis_.clear();
      selective_activation_ = true;
    }
    invalidate();
    return;
  }
  auto go_selective = [&] {
    if (selective_activation_) return;
    active_bars_.clear();
    active_appuis_.clear();
    selective_activation_ = true;
  };
  while (i < st.size()) {
    std::string k = upper(st[i].s);
    if (k == "BARRE") {
      ++i;
      std::vector<Id> ids = id_list(st, i, [&] {
        std::vector<Id> v(bar_order_.begin(), bar_order_.end());
        return v;
      }());
      go_selective();
      for (Id b : ids)
        if (activate) active_bars_.insert(b);
        else active_bars_.erase(b);
    } else if (k == "APPUI") {
      ++i;
      std::vector<Id> ids = id_list(st, i, [&] {
        std::vector<Id> v(appui_order_.begin(), appui_order_.end());
        return v;
      }());
      go_selective();
      for (Id a : ids)
        if (activate) active_appuis_.insert(a);
        else active_appuis_.erase(a);
    } else {
      syntax_error(st);
      ++i;
    }
  }
  invalidate();
}

void LegacyRuntime::cmd_exec(const Statement& st) {
  std::string what = st.size() > 1 ? upper(st[1].s) : "CHARG";
  if (what == "CHARG") {
    exec_charg(st);
  } else if (what == "MODE") {
    exec_mode(st);
  } else if (what == "FLAMBEMENT") {
    exec_flambement(st);
  } else if (domain_handler && domain_handler(st)) {
  } else {
    warn("EXEC " + what + " — integration moteur en cours");
  }
  mode_ = Mode::Top;
}

void LegacyRuntime::exec_charg(const Statement& st) {
  exec_charg_requested = true;
  std::size_t i = 2;
  bool pse = false;
  if (i < st.size() && !st[i].str && upper(st[i].s) == "PSE") {
    pse = true;
    ++i;
  }
  std::vector<Id> all;
  for (Id c : charg_order_)
    if (!chargs_.at(c).is_comb) all.push_back(c);
  std::vector<Id> requested = id_list(st, i, all);
  if (i < st.size()) {
    error("execution des chargements, erreur de syntaxe");
    return;
  }
  if (requested.empty()) requested = all;
  std::vector<Id> list;
  std::set<Id> aux;
  std::vector<Id> pse_combs;
  std::function<void(Id, bool)> want = [&](Id cid, bool asked) {
    require(chargs_.count(cid),
            "EXEC CHARG — chargement " + std::to_string(cid) + " inconnu");
    const ChargDef& c = chargs_.at(cid);
    if (c.is_comb && pse && asked) {
      if (std::find(pse_combs.begin(), pse_combs.end(), cid) == pse_combs.end())
        pse_combs.push_back(cid);
      return;
    }
    if (c.is_comb) {
      for (const auto& part : c.parts) want(part.first, false);
      return;
    }
    if (std::find(list.begin(), list.end(), cid) != list.end()) {
      if (asked) aux.erase(cid);
      return;
    }
    list.push_back(cid);
    if (!asked && !store_.charg.count(cid)) aux.insert(cid);
  };
  for (Id cid : requested) want(cid, true);

  build_model();
  model_.cases.clear();
  for (Id cid : list) {
    require(chargs_.count(cid),
            "EXEC CHARG — chargement " + std::to_string(cid) + " inconnu");
    const ChargDef& c = chargs_.at(cid);
    LoadCase lc;
    lc.id = c.id;
    lc.name = c.name;
    lc.loads = lower_loads(c.loads);
    model_.cases.push_back(lc);
  }
  for (Id cid : pse_combs) {
    const ChargDef& c = chargs_.at(cid);
    LoadCase lc;
    lc.id = c.id;
    lc.name = c.name;
    std::function<void(Id, double)> gather = [&](Id pid, double coef) {
      require(chargs_.count(pid), "CHARG COMB " + std::to_string(cid) + " — chargement " +
                                      std::to_string(pid) + " inconnu");
      const ChargDef& p = chargs_.at(pid);
      if (p.is_comb) {
        for (const auto& [q, cq] : p.parts) gather(q, coef * cq);
        return;
      }
      for (const Load& l : lower_loads(p.loads)) lc.loads.push_back(scaled_load(l, coef));
    };
    gather(cid, 1.0);
    model_.cases.push_back(lc);
  }
  model_.combos.clear();
  StaticOptions sopt = recovery_options();
  std::string how;
  if (!cara_special_.empty()) {
    exec_charg_special(list);
    how = " (elements speciaux, rotules plastiques)";
  } else if (!soil_zones_.empty()) {
    auto nonlinear = [](const BarSoil& bs) {
      if (!bs.plastic) return false;
      const SoilPlastic& p = *bs.plastic;
      return !p.bilateral() || p.ffx > 0 || p.ffy > 0 || p.ffz > 0 || p.fmx > 0;
    };
    bool any_nl = false;
    SoilZoneMap fallback;
    for (const auto& [bid, bs] : soil_zones_) {
      if (nonlinear(bs)) any_nl = true;
      if (!bef_bars_.count(bid)) fallback[bid] = bs;
    }
    if (pse)
      for (const auto& [bid, bs] : soil_zones_)
        if (bs.zones.size() > 1)
          warn("EXEC CHARG PSE — barre " + std::to_string(bid) + " sur " +
               std::to_string(bs.zones.size()) + " couches de sol : l'original (v2.24) refuse ce cas "
               "(une seule couche par barre en pseudo-plastique), keta le calcule");
    PseOptions po;
    po.sub_per_zone = 1;
    if (pse && any_nl) {
      Model mm = model_;
      for (Id b : bef_bars_) mm.tapered.erase(b);
      PseResults pr = solve_static_pse(mm, soil_zones_, sopt, po);
      for (const PseCaseResult& pc : pr.cases) {
        store_.charg[pc.result.id] = pc.result;
        pse_soil[pc.result.id] = pc.soil;
        stamp_cara("CHARG", pc.result.id);
      }
      how = " sur sol pseudo-plastique";
    } else if (!fallback.empty()) {
      PseResults pr = solve_static_pse(model_, fallback, sopt, po);
      for (const PseCaseResult& pc : pr.cases) {
        store_.charg[pc.result.id] = pc.result;
        pse_soil[pc.result.id] = pc.soil;
        stamp_cara("CHARG", pc.result.id);
      }
      how = " sur sol elastique";
    } else {
      StaticResults r = solve_static(model_, sopt);
      for (const CaseResult& cr : r.cases) {
        store_.charg[cr.id] = cr;
        pse_soil.erase(cr.id);
        stamp_cara("CHARG", cr.id);
      }
      how = " sur sol elastique (element exact)";
    }
  } else {
    if (pse)
      warn("EXEC CHARG PSE — aucune barre CARA PSE definie, calcul elastique classique");
    StaticResults r = solve_static(model_, sopt);
    for (const CaseResult& cr : r.cases) {
      store_.charg[cr.id] = cr;
      stamp_cara("CHARG", cr.id);
    }
  }

  for (Id cid : charg_order_) {
    const ChargDef& c = chargs_.at(cid);
    if (!c.is_comb) continue;
    if (std::count(pse_combs.begin(), pse_combs.end(), cid)) continue;
    std::vector<const CaseResult*> srcs;
    std::vector<double> coefs;
    bool ok = true;
    for (auto& [pid, coef] : c.parts) {
      auto it = store_.charg.find(pid);
      if (it == store_.charg.end()) {
        ok = false;
        break;
      }
      srcs.push_back(&it->second);
      coefs.push_back(coef);
    }
    if (!ok) {
      warn("CHARG COMB " + std::to_string(cid) + " — composantes non calculees");
      continue;
    }
    store_.charg[cid] = combine_results(srcs, coefs, cid, c.name);
    stamp_cara("CHARG", cid);
  }
  for (Id cid : aux) {
    store_.charg.erase(cid);
    pse_soil.erase(cid);
  }
  out_.note("EXEC CHARG : " + std::to_string(requested.size()) + " chargement(s) calcules" + how);
}

void LegacyRuntime::exec_charg_special(const std::vector<Id>& cases) {
  std::unordered_set<Id> bar_ids;
  for (const Bar& b : model_.bars) bar_ids.insert(b.id);
  {
    std::string ids;
    for (const auto& [bid, d] : cara_special_)
      if (bar_ids.count(bid)) ids += (ids.empty() ? "" : ",") + std::to_string(bid);
    if (!ids.empty())
      warn("EXEC CHARG — barre(s) CARA SPECIAL " + ids +
           " : l'original (v2.24) s'arrete sur ce calcul statique (seul le temporel les prend en compte), "
           "keta le calcule");
  }
  for (const auto& [bid, d] : cara_special_) {
    if (!bar_ids.count(bid)) continue;
    require(d.has_effort, "CARA SPECIAL " + std::to_string(bid) + " sans bloc EFFORT");
    if (d.lim.cap[1] > 0 || d.lim.cap[2] > 0)
      warn("CARA SPECIAL " + std::to_string(bid) +
           " — plafond d'effort tranchant non modelise (composante elastique)");
  }
  StaticOptions sopt;
  sopt.stations_abs = etude_stations_ref();
  if (opt_.bar_end_legacy) sopt.end_station_xi = static_cast<double>(0.999999f);
  if (etude_pas_hint > 0) sopt.stations_per_bar = std::max(2, static_cast<int>(etude_pas_hint) + 1);
  if (!etude_.any()) sopt.stations_per_bar = 2;

  struct Hinge {
    Id bar;
    int end;
    int comp;
    double value;
  };
  const std::vector<LoadCase> all_cases = model_.cases;
  const std::vector<Bar> elastic_bars = model_.bars;
  StaticResults r;
  for (const LoadCase& lc : all_cases) {
    std::vector<Hinge> hinges;
    StaticResults rc;
    const int max_events = 1 + 8 * static_cast<int>(cara_special_.size());
    bool settled = false;
    for (int ev = 0; ev <= max_events; ++ev) {
      model_.bars = elastic_bars;
      LoadCase c = lc;
      for (const Hinge& h : hinges) {
        const int bx = model_has_bar(model_, h.bar);
        Bar& b = model_.bars[static_cast<std::size_t>(bx)];
        b.releases[static_cast<std::size_t>(h.comp + 6 * h.end)] = true;
        const Mat3 R = bar_rotation(model_.node(b.ni).x, model_.node(b.nj).x, b.roll);
        Vec3 e = Vec3::Zero();
        e(h.comp % 3) = h.value;
        Load onbar;
        onbar.kind = Load::Kind::BarPoint;
        onbar.bar = h.bar;
        onbar.frame = LoadFrame::Local;
        onbar.relative = true;
        onbar.a = h.end == 0 ? 0.0 : 1.0;
        (h.comp < 3 ? onbar.F : onbar.M) = e;
        Load onnode;
        onnode.kind = Load::Kind::NodalForce;
        onnode.node = h.end == 0 ? b.ni : b.nj;
        (h.comp < 3 ? onnode.F : onnode.M) = -(R.transpose() * e);
        c.loads.push_back(onbar);
        c.loads.push_back(onnode);
      }
      model_.cases = {c};
      rc = solve_static(model_, sopt);
      double worst = 0;
      Hinge next{0, 0, 0, 0};
      for (const auto& [bid, d] : cara_special_) {
        if (!bar_ids.count(bid) || !d.lim.any()) continue;
        for (const CaseResult& cr : rc.cases)
          for (const BarResult& br : cr.bars) {
            if (br.bar != bid) continue;
            for (int comp : {0, 3, 4, 5}) {
              const double cap = d.lim.cap[static_cast<std::size_t>(comp)];
              if (!(cap > 0)) continue;
              const bool uniform = comp == 0 || comp == 3;
              for (int end : uniform ? std::vector<int>{1} : std::vector<int>{0, 1}) {
                bool held = false;
                for (const Hinge& h : hinges)
                  held = held || (h.bar == bid && h.comp == comp && (uniform || h.end == end));
                if (held) continue;
                const double f = br.end_forces_local(end == 0 ? comp : comp + 6);
                const double over = std::fabs(f) / cap - 1.0;
                if (over > 1e-9 && over > worst) {
                  worst = over;
                  next = Hinge{bid, end, comp, f > 0 ? cap : -cap};
                }
              }
            }
          }
      }
      if (!(worst > 0)) {
        settled = true;
        break;
      }
      hinges.push_back(next);
    }
    if (!settled)
      warn("CARA SPECIAL — CHARG " + std::to_string(lc.id) +
           " : ensemble actif non converge (manuel p.210)");
    for (CaseResult& cr : rc.cases) {
      cr.id = lc.id;
      cr.name = lc.name;
      r.cases.push_back(std::move(cr));
    }
  }
  model_.bars = elastic_bars;
  model_.cases = all_cases;
  for (const CaseResult& cr : r.cases) {
    CaseResult out = cr;
    out.non_superposable = true;
    const Id oid = out.id;
    store_.charg[oid] = std::move(out);
    stamp_cara("CHARG", oid);
  }
  (void)cases;
  model_.tapered.clear();
  invalidate();
}

void LegacyRuntime::exec_mode(const Statement& st) {
  exec_modal_requested = true;
  build_model();
  for (const Support& sp : model_.supports)
    require(sp.decol_axis < 0, "EXEC MODE — appui avec decollement non autorise (noeud " +
                                   std::to_string(sp.node) + ", DECOL)");
  ModalExtOptions mo;
  mo.lumped_mass = masse_.diagonal();
  mo.support_coupling = false;
  mo.n_modes = 100;
  std::size_t i = 2;
  double freq_cut = 0, ratio = 0;
  int avance = 10;
  while (i < st.size()) {
    std::string k = st[i].str ? "" : upper(st[i].s);
    if (is_num_tok(st[i]) && i == 2) mo.n_modes = static_cast<int>(num(st, i));
    else if (k == "METHODE" && i + 1 < st.size() && is_num_tok(st[i + 1])) {
      mo.method = static_cast<int>(num(st, i + 1)) == 1 ? EigMethod::InverseIteration
                                                        : EigMethod::Subspace;
      ++i;
    } else if (k == "FREQUENCE" && i + 1 < st.size() && is_num_tok(st[i + 1])) freq_cut = num(st, ++i);
    else if (k == "RATIO" && i + 1 < st.size() && is_num_tok(st[i + 1])) ratio = num(st, ++i);
    else if (k == "AVANCE" && i + 1 < st.size() && is_num_tok(st[i + 1]))
      avance = static_cast<int>(num(st, ++i));
    ++i;
  }
  if (freq_cut > 0) {
    ModalFrequencyResults fr = solve_modal_frequency(model_, freq_cut, mo);
    if (!fr.warning.empty()) warn("EXEC MODE FREQUENCE — " + fr.warning);
    const int a = std::max(1, avance);
    const int m = static_cast<int>(fr.modal.frequencies_hz.size());
    const int p = std::min(mo.n_modes, (m / a + 1) * a);
    if (p > m) {
      ModalExtOptions mp = mo;
      mp.n_modes = p;
      store_.modal = solve_modal_method(model_, mp);
    } else {
      store_.modal = std::move(fr.modal);
    }
  } else if (ratio > 0) {
    ModalRatioResults rr = solve_modal_ratio(model_, ratio, avance, mo);
    if (!rr.warning.empty()) warn("EXEC MODE RATIO — " + rr.warning);
    store_.modal = std::move(rr.modal);
  } else {
    store_.modal = solve_modal_method(model_, mo);
  }
  store_.has_modal = true;
  out_.line("EXEC MODE : " + std::to_string(store_.modal.frequencies_hz.size()) +
            " mode(s) calcules");
}

void LegacyRuntime::exec_flambement(const Statement& st) {
  exec_buckling_requested = true;
  build_model();
  int n_modes = 2;
  BucklingCteVarOptions bo;
  std::size_t i = 2;
  Id var_case = 0, cte_case = 0;
  std::string var_kind = "CHARG", cte_kind = "CHARG";
  while (i < st.size()) {
    std::string k = st[i].str ? "" : upper(st[i].s);
    if (is_num_tok(st[i]) && i == 2) n_modes = std::max(1, static_cast<int>(num(st, i)));
    else if (k == "METHODE" && i + 1 < st.size() && is_num_tok(st[i + 1])) {
      bo.method = static_cast<int>(num(st, i + 1)) == 1 ? EigMethod::InverseIteration
                                                        : EigMethod::Subspace;
      ++i;
    } else if ((k == "CTE" || k == "VAR") && i + 1 < st.size()) {
      std::string kind = "CHARG";
      std::size_t j = i + 1;
      if (!is_num_tok(st[j])) kind = upper(st[j++].s);
      require(j < st.size() && is_num_tok(st[j]),
              "EXEC FLAMBEMENT " + k + " — numero de resultat attendu");
      Id id = static_cast<Id>(num(st, j));
      if (k == "CTE") { cte_kind = kind; cte_case = id; }
      else { var_kind = kind; var_case = id; }
      i = j;
    }
    ++i;
  }
  auto field_of = [&](const std::string& kind, Id id) -> std::vector<double> {
    if (id == 0) return {};
    const CaseResult* r = store_.find(kind, id);
    require(r, "EXEC FLAMBEMENT — " + kind + " " + std::to_string(id) +
                   " non calcule (les cas doivent avoir ete calcules au prealable, p.211)");
    return axial_field(*r);
  };
  std::vector<double> N_cte = field_of(cte_kind, cte_case);
  std::vector<double> N_var = field_of(var_kind, var_case);
  if (N_var.empty()) {
    bo.uniform_var_if_zero = true;
    N_var.assign(model_.bars.size(), 0.0);
  }
  bool any_var = bo.uniform_var_if_zero;
  for (double v : N_var) any_var = any_var || v != 0.0;
  if (!any_var && store_.has_buckling) {
    warn("EXEC FLAMBEMENT — effort normal VAR nul : rien a amplifier, les modes "
         "critiques precedents sont conserves (comme l'original)");
    return;
  }
  BucklingCteVar b = solve_buckling_cte_var_fields(model_, N_cte, N_var, n_modes, bo);
  store_.buckling.load_factors = b.load_factors;
  store_.buckling.modes = b.modes;
  store_.buckling.residuals = b.residuals;
  store_.buckling.gen_stiffness = b.gen_stiffness;
  store_.buckling.participation = b.participation;
  store_.buckling.total_kg = b.total_kg;
  store_.has_buckling = true;
  out_.line("EXEC FLAMBEMENT : " + std::to_string(store_.buckling.load_factors.size()) +
            " mode(s) critiques");
}

void LegacyRuntime::cmd_get(const Statement& st) {
  env_.scalars["$err"] = 0.0;
  try {
    std::size_t i = 1;
    require(st.size() >= 3, "GET incomplet");
    std::string what = upper(st[i++].s);
    Id contrg_id = 0;
    if (what == "CONTRG") {
      require(i < st.size() && is_uid_tok(st[i]), "GET CONTRG k BARRE …");
      contrg_id = static_cast<Id>(num(st, i++));
    }
    int side = 0;
    if (i < st.size() && !st[i].str) {
      std::string k = upper(st[i].s);
      if (k == "MAX") { side = +1; ++i; }
      else if (k == "MIN") { side = -1; ++i; }
    }

    auto set6 = [&](const char* const names[6], const Vec6& v, double sign = 1.0) {
      for (int c = 0; c < 6; ++c) env_.scalars[names[c]] = sign * v(c);
    };
    static const char* kD[6] = {"$dx", "$dy", "$dz", "$rx", "$ry", "$rz"};
    static const char* kF[6] = {"$fx", "$fy", "$fz", "$mx", "$my", "$mz"};

    auto pick = [&](const std::string& kind, Id id) -> const CaseResult* {
      if (kind == "ENV") {
        auto it = env_full.find(id);
        require(it != env_full.end(), "GET — ENV " + std::to_string(id) + " non calculee");
        require(side != 0, "GET … ENV j — MAX ou MIN requis (manuel p.271)");
        return side < 0 ? &it->second.bounds.lo.value : &it->second.bounds.hi.value;
      }
      if (kind == "SURCH") {
        const Envelope& e = surch_bounds(id);
        require(side != 0, "GET … SURCH j — MAX ou MIN requis (manuel p.272)");
        return side < 0 ? &e.lo.value : &e.hi.value;
      }
      const bool single = kind == "CHARG" || kind == "COMB" || kind == "ETAT" || kind == "PHASAGE";
      require(side == 0 || !single, "GET … " + kind + " " + std::to_string(id) +
                             " — MAX / MIN reserves a ENV, SURCH (erreur de syntaxe "
                             "extraction des resultats)");
      require(kind != "HISTORIQUE",
              "GET … HISTORIQUE " + std::to_string(id) +
                  " — forme reservee a GET ACCELERATION / VITESSE (p.279) ; l'original s'arrete sur "
                  "« erreur de syntaxe extraction des resultats »");
      const CaseResult* r = store_.find(kind, id);
      require(r, "GET — resultat " + kind + " " + std::to_string(id) + " absent");
      return r;
    };

    if (what == "COORD") {
      require(i + 1 < st.size() && upper(st[i].s) == "NOEUD" && is_uid_tok(st[i + 1]),
              "GET COORD NOEUD i");
      const Id nid = static_cast<Id>(num(st, i + 1));
      auto it = nodes_.find(nid);
      require(it != nodes_.end(), "GET COORD — noeud " + std::to_string(nid) + " inconnu");
      env_.scalars["$x"] = it->second.x();
      env_.scalars["$y"] = it->second.y();
      env_.scalars["$z"] = it->second.z();
      return;
    }
    if (what == "LONG") {
      require(i + 1 < st.size() && upper(st[i].s) == "BARRE" && is_uid_tok(st[i + 1]),
              "GET LONGUEUR BARRE i");
      const Id bid = static_cast<Id>(num(st, i + 1));
      build_model();
      const int bx = model_has_bar(model_, bid);
      require(bx >= 0, "GET LONGUEUR — barre " + std::to_string(bid) + " inconnue");
      env_.scalars["$long"] = bar_axis_length(model_, model_.bars[static_cast<std::size_t>(bx)]);
      return;
    }
    if (what == "ALPHA") {
      require(i < st.size() && upper(st[i].s) == "FLAMBEMENT", "GET ALPHA FLAMBEMENT i");
      ++i;
      std::size_t idx = 1;
      if (i < st.size() && is_uid_tok(st[i])) idx = static_cast<std::size_t>(num(st, i));
      require(store_.has_buckling && idx >= 1 && idx <= store_.buckling.load_factors.size(),
              "GET ALPHA — mode critique absent");
      env_.scalars["$alpha"] = store_.buckling.load_factors[idx - 1];
      return;
    }

    if (what == "TENSION") {
      require(i < st.size() && upper(st[i].s) == "CABLE", "GET TENSION CABLE i SEC n …");
      ++i;
      require(i < st.size() && is_uid_tok(st[i]), "GET TENSION CABLE — numero attendu");
      Id cid = static_cast<Id>(num(st, i++));
      require(i + 1 < st.size() && same_keyword(upper(st[i].s), "SEC"), "GET TENSION — SEC n requis");
      ++i;
      std::size_t sec = static_cast<std::size_t>(num(st, i++));
      auto it = cable_tension_store.find(cid);
      require(it != cable_tension_store.end() && !it->second.empty(),
              "GET TENSION CABLE " + std::to_string(cid) +
                  " — aucune tension stockee (module precontrainte requis)");
      require(sec >= 1 && sec <= it->second.size(), "GET TENSION — section hors bornes");
      const std::array<double, 7>& row = it->second[sec - 1];
      env_.scalars["$nsec"] = static_cast<double>(it->second.size());
      env_.scalars["$xl"] = row[1];
      env_.scalars["$sigp"] = row[2];
      env_.scalars["$dsigp"] = row[3];
      env_.scalars["$x"] = row[4];
      env_.scalars["$y"] = row[5];
      env_.scalars["$z"] = row[6];
      return;
    }

    if (what == "DEPLA" && i < st.size() && upper(st[i].s) == "NOEUD") {
      ++i;
      Id nid = static_cast<Id>(num(st, i++));
      std::string kind = upper(st[i++].s);
      Id cid = static_cast<Id>(num(st, i++));
      if (kind == "FLAMBEMENT") {
        const BucklingResults& bk = store_.buckling;
        require(store_.has_buckling && cid >= 1 && cid <= bk.modes.size(),
                "GET DEPLA NOEUD — mode critique " + std::to_string(cid) + " absent (EXEC FLAMBEMENT)");
        const std::size_t k = cid - 1;
        const double gk = k < bk.gen_stiffness.size() ? bk.gen_stiffness[k] : 0.0;
        std::size_t ni = model_node_index(nid);
        require(ni < bk.modes[k].size(), "GET DEPLA — noeud hors du mode");
        set6(kD, bk.modes[k][ni] * (gk > 0 ? 1.0 / std::sqrt(gk) : 1.0));
        return;
      }
      require(kind != "SURCH" &&
                  !(kind == "ENV" && env_full.count(cid) && env_full.at(cid).contains_surch),
              "GET DEPLA NOEUD — deplacements des noeuds non etudies (" + kind + " " +
                  std::to_string(cid) + " : surcharge)");
      const CaseResult* r = pick(kind, cid);
      std::size_t ni = model_node_index(nid);
      require(ni < r->node_disp.size(), "GET DEPLA — noeud hors du resultat");
      set6(kD, r->node_disp[ni]);
      return;
    }
    if (what == "REAC") {
      require(i < st.size() && upper(st[i].s) == "APPUI", "GET REAC APPUI i ...");
      ++i;
      Id aid = static_cast<Id>(num(st, i++));
      std::string kind = upper(st[i++].s);
      Id cid = static_cast<Id>(num(st, i++));
      const CaseResult* r = pick(kind, cid);
      Id nid = appui_.count(aid) ? appui_.at(aid).node : aid;
      for (const Reaction& re : r->reactions)
        if (re.node == nid) {
          set6(kF, re.R);
          return;
        }
      fail("GET REAC — appui " + std::to_string(aid) + " sans reaction");
    }
    if (what == "EFFORT" || what == "DEPLA" || what == "CONTR" || what == "PRESS" ||
        what == "CONTRG") {
      require(i < st.size() && upper(st[i].s) == "BARRE", "GET ... BARRE i SEC n ...");
      ++i;
      Id bid = static_cast<Id>(num(st, i++));
      require(i + 1 < st.size() && same_keyword(upper(st[i].s), "SEC"), "GET — SEC n requis");
      ++i;
      std::size_t sec = static_cast<std::size_t>(num(st, i++));
      std::string kind = upper(st[i++].s);
      Id cid = static_cast<Id>(num(st, i++));
      const EnvResult* envp = kind == "ENV" && env_full.count(cid) ? &env_full.at(cid) : nullptr;
      const bool concomitant = (envp && envp->has_priv) || kind == "SURCH";
      const bool effort_priv = envp ? envp->what == EnvWhat::Effort
                                    : surch_effort_priv.count(cid) && surch_effort_priv.at(cid);
      const int asked = side;
      if (concomitant ? effort_priv : what == "EFFORT") side = -side;
      const CaseResult* r = pick(kind, cid);
      const BarResult* br = nullptr;
      if (const int bx = model_has_bar(model_, bid); bx >= 0 && static_cast<std::size_t>(bx) < r->bars.size() &&
                                                   r->bars[static_cast<std::size_t>(bx)].bar == bid)
        br = &r->bars[static_cast<std::size_t>(bx)];
      else
        for (const BarResult& b : r->bars)
          if (b.bar == bid) br = &b;
      require(br, "GET — barre " + std::to_string(bid) + " absente du resultat");
      require(sec >= 1 && sec <= br->stations.size(), "GET — section hors bornes");
      Station s = br->stations[sec - 1];
      env_.scalars["$xl"] = s.x;
      env_.scalars["$nsec"] = static_cast<double>(br->stations.size());
      edit_families_ = families_of(kind, cid);
      const bool computed =
          in_study_family(bid, s.x, what == "DEPLA" ? StudyFamily::Depla : StudyFamily::Effort);
      edit_families_ = nullptr;
      require(computed,
              "GET — barre " + std::to_string(bid) + " section " + std::to_string(sec) +
                  " : les resultats demandes n'ont pas ete calcules (section d'etude " +
                  (what == "DEPLA" ? "des efforts" : "des deplacements") + ")");
      if (kind == "ENV") {
        auto it = env_full.find(cid);
        if (it != env_full.end() && it->second.has_priv)
          for (const EnvPoint& p : it->second.points)
            if (p.bar == bid && p.station == sec - 1) s = side < 0 ? p.st_min : p.st_max;
      }
      env_.scalars["$xl"] = s.x;
      env_.scalars["$nsec"] = static_cast<double>(br->stations.size());
      if (what == "EFFORT") {
        env_.scalars["$n"] = -s.N;
        env_.scalars["$ty"] = -s.Vy;
        env_.scalars["$tz"] = -s.Vz;
        env_.scalars["$mx"] = -s.T;
        env_.scalars["$my"] = -s.My;
        env_.scalars["$mz"] = -s.Mz;
      } else if (what == "DEPLA") {
        Mat3 Rt = Mat3::Identity();
        if (const int bx = model_has_bar(model_, bid); bx >= 0) {
          const Bar& mb = model_.bars[static_cast<std::size_t>(bx)];
          Rt = bar_rotation(model_.node(mb.ni).x, model_.node(mb.nj).x, mb.roll).transpose();
        } else if (auto rb = bars_.find(bid); rb != bars_.end()) {
          Rt = bar_rotation(nodes_.at(rb->second.n1), nodes_.at(rb->second.n2), 0.0).transpose();
        }
        Vec6 g;
        g << Rt * s.defl, Rt * s.rot;
        if ((kind == "ENV" || kind == "SURCH") && !concomitant) {
          side = -asked;
          const CaseResult* o = pick(kind, cid);
          side = asked;
          const BarResult* ob = nullptr;
          for (const BarResult& b : o->bars)
            if (b.bar == bid) ob = &b;
          if (ob && sec <= ob->stations.size()) {
            const Station& t = ob->stations[sec - 1];
            Vec6 h;
            h << Rt * t.defl, Rt * t.rot;
            for (int c = 0; c < 6; ++c) g(c) = asked > 0 ? std::max(g(c), h(c)) : std::min(g(c), h(c));
          }
        }
        set6(kD, g);
      } else if (what == "CONTR") {
        require(cara_.count(bid), "GET CONTR — CARA absent");
        const CaraProps& cp = cara_.at(bid);
        double A = cp.sx, iy = cp.iy, iz = cp.iz;
        require(A > 0, "GET CONTR — SX nul");
        auto sigma = [&](double y, double z) {
          double sg = -s.N / A;
          if (iy > 0) sg += -s.My * z / iy;
          if (iz > 0) sg += s.Mz * y / iz;
          return sg;
        };
        env_.scalars["$vy"] = sigma(cp.vy, 0);
        env_.scalars["$wy"] = sigma(-cp.wy, 0);
        env_.scalars["$vz"] = sigma(0, cp.vz);
        env_.scalars["$wz"] = sigma(0, -cp.wz);
        env_.scalars["$vyvz"] = sigma(cp.vy, cp.vz);
        env_.scalars["$vywz"] = sigma(cp.vy, -cp.wz);
        env_.scalars["$wyvz"] = sigma(-cp.wy, cp.vz);
        env_.scalars["$wywz"] = sigma(-cp.wy, -cp.wz);
      } else if (what == "CONTRG") {
        auto it = contrgs.find(contrg_id);
        require(it != contrgs.end(),
                "GET CONTRG " + std::to_string(contrg_id) + " — non definie");
        require(it->second.defined_for(bid),
                "GET CONTRG — non definie sur la barre " + std::to_string(bid) +
                    " (manuel p.101)");
        double L = bar_axis_length(model_, model_.bar(bid));
        bool cst = kind != "SURCH";
        env_.scalars["$contrg"] = contrg_at(it->second, bid, L > 0 ? s.x / L : 0.0, s, cst);
      } else {
        Vec3 p = Vec3::Zero();
        double mx = 0;
        bool found = false;
        if (sec - 1 < br->soil_p.size()) {
          p = br->soil_p[sec - 1];
          mx = br->soil_m[sec - 1];
          found = true;
        } else {
          auto it = pse_soil.find(cid);
          if (it != pse_soil.end())
            for (const PseBarSoil& bs : it->second)
              if (bs.bar == bid && sec - 1 < bs.soil_p.size()) {
                p = bs.soil_p[sec - 1];
                mx = bs.soil_m[sec - 1];
                found = true;
              }
        }
        require(found, "GET PRESS — barre " + std::to_string(bid) +
                           " sans sol elastique (CARA PSE requis)");
        env_.scalars["$px"] = p.x();
        env_.scalars["$py"] = p.y();
        env_.scalars["$pz"] = p.z();
        env_.scalars["$mx"] = mx;
      }
      return;
    }
    fail("GET '" + what + "' non reconnu");
  } catch (const Error& e) {
    env_.scalars["$err"] = 1.0;
    warn(std::string("GET en erreur — ") + e.what());
  }
}

std::size_t LegacyRuntime::model_node_index(Id nid) const {
  for (std::size_t k = 0; k < model_.nodes.size(); ++k)
    if (model_.nodes[k].id == nid) return k;
  fail("noeud " + std::to_string(nid) + " inconnu");
}

void LegacyRuntime::cmd_sortie(const Statement& st) {
  require(st.size() >= 2, "SORTIE incomplet");
  if (st[1].str) {
    bool suite = false;
    for (std::size_t i = 2; i < st.size(); ++i) {
      std::string k = st[i].str ? "" : upper(st[i].s);
      if (k == "SUITE") suite = true;
      else if (k != "NON" && k != "PAGINATION" && k != "PAGINE") {
        error("erreur de syntaxe definition fichier de sortie");
        return;
      }
    }
    if (!opt_.write_files) {
      out_.file.reset();
      out_.to_file = false;
      return;
    }
    const std::string path = legacy_path(st[1].s);
    out_.file = std::make_unique<std::ofstream>(path, suite ? std::ios::app : std::ios::trunc);
    require(out_.file->good(), "SORTIE — impossible d'ouvrir '" + st[1].s + "'");
    out_.last_file_path = path;
    out_.to_file = true;
    return;
  }
  std::string k = upper(st[1].s);
  if (k == "CONSOLE") out_.to_file = false;
  else if (k == "FICHIER") {
    if (!opt_.write_files) return;
    require(!out_.last_file_path.empty(), "SORTIE FICHIER sans fichier prealable");
    out_.file = std::make_unique<std::ofstream>(out_.last_file_path, std::ios::app);
    out_.to_file = true;
  } else warn("SORTIE — forme non reconnue");
}

void LegacyRuntime::cmd_projet(const Statement& st, bool save) {
  std::string name;
  for (std::size_t i = 1; i < st.size(); ++i)
    if (st[i].str) name = st[i].s;
  if (save) {
    require(!name.empty(), "ENREGISTRER — nom de projet requis");
    build_model();
    if (!opt_.write_files) {
      out_.line("PROJET '" + name + "' (fichier non ecrit)");
    } else {
      save_model_json(name);
      out_.line("PROJET '" + name + "' enregistre (" + name + ".json)");
    }
  } else {
    if (name.empty()) {
      out_.line("PROJET COURANT : " + (project_.empty() ? "(aucun)" : project_));
      return;
    }
    warn("PROJET '" + name + "' — relecture de base non tenue (recharger le jeu de donnees)");
  }
  project_ = name;
}

void LegacyRuntime::save_model_json(const std::string& name) {
  std::ofstream f(name + ".json");
  require(f.good(), "ENREGISTRER — impossible d'ecrire '" + name + ".json'");
  f << "{ \"projet\": \"" << name << "\", \"noeuds\": " << nodes_.size()
    << ", \"barres\": " << bars_.size() << " }\n";
}

void LegacyRuntime::cmd_lister(const Statement& st) {
  std::string what = st.size() > 1 && !st[1].str ? upper(st[1].s) : "GEOM";
  auto& o = out_;
  std::size_t li = 2;
  std::vector<Id> want = st.size() > 2 ? id_list(st, li, {}) : std::vector<Id>{};
  auto wanted = [&](Id id) { return want.empty() || std::count(want.begin(), want.end(), id); };
  if (what == "PROJET") {
    o.line("LISTER PROJET : " + (project_.empty() ? "(aucun)" : project_));
    return;
  }
  if (what == "GEOM" || what == "NOEUD") {
    o.line("NOEUDS (" + std::to_string(nodes_.size()) + ")");
    for (Id n : node_order_) {
      if (what == "NOEUD" && !wanted(n)) continue;
      const Vec3& c = nodes_.at(n);
      o.line("  " + std::to_string(n) + "  " + fmt(c.x()) + "  " + fmt(c.y()) + "  " +
             fmt(c.z()));
    }
    if (what == "NOEUD") return;
  }
  if (what == "GEOM" || what == "BARRE") {
    o.line("BARRES (" + std::to_string(bars_.size()) + ")");
    for (Id b : bar_order_) {
      if (what == "BARRE" && !wanted(b)) continue;
      const RawBar& rb = bars_.at(b);
      o.line("  " + std::to_string(b) + "  DE " + std::to_string(rb.n1) + " A " +
             std::to_string(rb.n2));
    }
    if (what == "BARRE") return;
  }
  if (what == "GEOM" || what == "APPUI") {
    o.line("APPUIS (" + std::to_string(appui_.size()) + ")");
    for (Id a : appui_order_) {
      if (what == "APPUI" && !wanted(a)) continue;
      const SupportDef& s = appui_.at(a);
      std::string ddl;
      const char* names[6] = {"DX", "DY", "DZ", "RX", "RY", "RZ"};
      for (int c = 0; c < 6; ++c)
        if (s.fix[static_cast<std::size_t>(c)]) ddl += std::string(" ") + names[c];
      if (!s.spring_lt.empty()) ddl += s.spring_di ? " EL DI" : " EL";
      for (int c = 0; c < 6; ++c)
        if (s.spring[static_cast<std::size_t>(c)] != 0)
          ddl += " K" + std::string(names[c]) + " " + fmt(s.spring[static_cast<std::size_t>(c)]);
      if (s.rot != 0) ddl += " ROT " + fmt(s.rot);
      if (s.decol != 0) ddl += std::string(" DECOL") + (s.decol > 0 ? " POS" : " NEG");
      o.line("  " + std::to_string(a) + " NOEUD " + std::to_string(s.node) + ddl);
    }
    return;
  }
  if (what == "CARA") {
    for (auto& [b, p] : cara_) {
      if (!wanted(b)) continue;
      std::string line = "CARA " + std::to_string(b) + " SX " + fmt(p.sx) + " IY " + fmt(p.iy) +
                         " IZ " + fmt(p.iz) + " IX " + fmt(p.ix) + " SY " + fmt(p.sy) + " SZ " +
                         fmt(p.sz);
      auto v = cara_var_.find(b);
      if (v != cara_var_.end())
        line += std::string(" VAR ") + (v->second.law == TaperLaw::Para
                                            ? "PARA"
                                            : (v->second.law == TaperLaw::LinY ? "LIN Y" : "LIN Z"));
      auto sz = soil_zones_.find(b);
      if (sz != soil_zones_.end())
        line += " PSE " + std::to_string(sz->second.zones.size()) + " zone(s)" +
                (sz->second.plastic && sz->second.plastic->nonlinear() ? " PLASTIQUE" : "");
      if (cara_special_.count(b)) line += " SPECIAL";
      o.line(line);
      if (v != cara_var_.end()) {
        const CaraVarDef& d = v->second;
        o.line("    OR SX " + fmt(d.orig.sx) + " IY " + fmt(d.orig.iy) + " IZ " + fmt(d.orig.iz));
        if (d.has_mi)
          o.line("    MI SX " + fmt(d.mid.sx) + " IY " + fmt(d.mid.iy) + " IZ " + fmt(d.mid.iz));
        o.line("    EX SX " + fmt(d.ext.sx) + " IY " + fmt(d.ext.iy) + " IZ " + fmt(d.ext.iz));
      }
      if (sz != soil_zones_.end()) {
        for (const SoilZone& z : sz->second.zones)
          o.line("    ZONE KFX " + fmt(z.kfx) + " KFY " + fmt(z.kfy) + " KFZ " + fmt(z.kfz) +
                 " KMX " + fmt(z.kmx) + " XL " + fmt(z.xl_end));
        if (sz->second.plastic) {
          const SoilPlastic& pl = *sz->second.plastic;
          o.line(std::string("    PLASTIQUE") + (pl.pos ? " POS" : "") + (pl.neg ? " NEG" : "") +
                 " KFX " + fmt(pl.ffx) + " KFY " + fmt(pl.ffy) + " KFZ " + fmt(pl.ffz) + " KMX " +
                 fmt(pl.fmx));
        }
      }
      if (cara_special_.count(b)) {
        const SpecialLimits& lim = cara_special_.at(b).lim;
        o.line("    EFFORT " + fmt(lim.cap[0]) + " " + fmt(lim.cap[1]) + " " + fmt(lim.cap[2]) +
               " " + fmt(lim.cap[3]) + " " + fmt(lim.cap[4]) + " " + fmt(lim.cap[5]));
      }
    }
    return;
  }
  if (what == "CONTRG") {
    for (const auto& [id, def] : contrgs) {
      if (!wanted(id)) continue;
      o.line("CONTRG " + std::to_string(id) + " '" + def.title + "' (" +
             std::to_string(def.bars.size()) + " barre(s))");
      for (const auto& [bid, rule] : def.bars) {
        const char* kind = rule.kind == ContrgKind::Cte
                               ? "CTE"
                               : (rule.kind == ContrgKind::VarLin ? "VAR LIN" : "VAR PARA");
        o.line("  BARRE " + std::to_string(bid) + " " + kind + " N " + fmt(rule.or_.cfn) +
               " TY " + fmt(rule.or_.cfty) + " TZ " + fmt(rule.or_.cftz) + " MX " +
               fmt(rule.or_.cfmx) + " MY " + fmt(rule.or_.cfmy) + " MZ " + fmt(rule.or_.cfmz) +
               " CST " + fmt(rule.or_.cst));
      }
    }
    return;
  }
  if (what == "MASSE") {
    o.line("MASSES PROPRES");
    for (const NodalMass& nm : masse_.nodal) {
      std::string d;
      for (int c = 0; c < 6; ++c) d += " " + fmt(nm.m(c, c));
      o.line(std::string("  NOEUD ") + std::to_string(nm.node) + (nm.add ? " SUP" : "") +
             " DIAG" + d);
    }
    for (const BarMass& bm : masse_.bars) {
      if (bm.kind == BarMassKind::Auto) {
        o.line("  BARRE " + std::to_string(bm.bar) + " MASSE AUTOMATIQUE");
        continue;
      }
      const char* k = bm.kind == BarMassKind::Nul
                          ? "NUL"
                          : (bm.kind == BarMassKind::Uni
                                 ? "UNI"
                                 : (bm.kind == BarMassKind::Lin ? "LIN" : "PARABOL"));
      o.line("  BARRE " + std::to_string(bm.bar) + " MASSE " + k + " " + fmt(bm.m1) + " " +
             fmt(bm.m2) + " " + fmt(bm.m3));
    }
    o.line(std::string("  MASSES AUTOMATIQUES : ") + (masse_.diagonal() ? "DIAGONALES" : "CONSISTANTES"));
    return;
  }
  if (what == "ENV") {
    for (const auto& [id, def] : envs) {
      if (!wanted(id)) continue;
      o.line("ENV " + std::to_string(id) + (def.comb ? " COMB '" : " '") + def.name + "' (" +
             std::to_string(def.sources.size()) + " source(s))" +
             (env_full.count(id) ? " calculee" : " non calculee"));
    }
    return;
  }
  if (what == "CHARG" || what == "CHARGE") {
    for (Id c : charg_order_) {
      if (!wanted(c)) continue;
      o.line("CHARG " + std::to_string(c) + " '" + chargs_.at(c).name + "' (" +
             std::to_string(chargs_.at(c).loads.size()) + " charges)");
    }
    return;
  }
  if (what == "ETUDE") {
    const std::map<Id, std::vector<double>>* m = etude_stations_ref();
    if (!m) {
      o.line("ETUDE : sections par defaut (extremites de barre)");
      return;
    }
    for (const auto& [bid, xs] : *m) {
      if (!wanted(bid)) continue;
      std::string line = "ETUDE BARRE " + std::to_string(bid) + " SE";
      for (double x : xs) line += " " + fmt(x);
      o.line(line);
    }
    return;
  }
  if (what == "ACTIVATION") {
    o.line(selective_activation_ ? "ACTIVATION SELECTIVE" : "ACTIVATION PAR DEFAUT (TOUT)");
    std::string bl = "  BARRES ACTIVES :";
    for (Id b : all_bar_ids()) bl += " " + std::to_string(b);
    o.line(bl);
    std::string al = "  APPUIS ACTIFS  :";
    for (Id a : all_appui_ids()) al += " " + std::to_string(a);
    o.line(al);
    return;
  }
  warn("LISTER " + what + " — famille listee a l'integration");
}

void LegacyRuntime::cmd_resu_line(const Statement& st) {
  std::string head = upper(st[0].s);
  if (head == "FIN") {
    static const std::set<std::string> kKinds = {"CHARG", "CHARGE", "COMB", "ENV", "SURCH",
                                                 "ETAT", "PHASAGE", "SPECTRE", "INCENDIE",
                                                 "HISTORIQUE", "MODE", "FLAMBEMENT"};
    static const std::set<std::string> kTables = {"NOEUD", "APPUI", "BARRE", "EFFORT", "DEPLA",
                                                  "CONTR", "CONTRG", "PRESS", "CABLE", "FREQUENCE"};
    bool any_kind = false;
    for (const auto& line : resu_req_)
      for (const std::string& w : line)
        any_kind = any_kind || kKinds.count(w) > 0 || w == "FEU" || w == "DUREE";
    if (!any_kind) {
      resu_req_.clear();
      mode_ = Mode::Top;
      return;
    }
    std::vector<std::vector<std::vector<std::string>>> groups(1);
    bool tables = false;
    for (const auto& line : resu_req_) {
      const bool kind_line = !line.empty() && kKinds.count(line[0]);
      if (opt_.legacy_edition && kind_line && tables && !groups.back().empty()) {
        groups.emplace_back();
        tables = false;
      }
      groups.back().push_back(line);
      for (std::size_t k = kind_line ? 1 : 0; k < line.size(); ++k)
        if (kTables.count(line[k])) tables = true;
    }
    const auto all = resu_req_;
    for (const auto& g : groups) {
      resu_req_ = g;
      render_resu();
    }
    resu_req_ = all;
    resu_req_.clear();
    mode_ = Mode::Top;
    return;
  }
  if (head == "LISTER") {
    cmd_lister(st);
    return;
  }
  std::vector<std::string> toks;
  for (const Tok& t : st) toks.push_back(t.str ? t.s : upper(t.s));
  resu_req_.push_back(toks);
}

namespace {

struct ResuReq {
  std::map<std::string, std::vector<Id>> kinds;
  std::vector<Id> nodes, appuis, bars;
  bool has_nodes = false, has_appuis = false, has_bars = false;
  bool appui_loc = false;
  std::vector<double> xs;
  bool has_xs = false, xs_rel = false;
  bool effort = false, depla = false, contr = false, press = false;
  bool vitesse = false, acceleration = false;
  std::vector<Id> contrg;
  bool contrg_all = false;
  bool mode_freq = false, mode_depla = false;
  std::vector<Id> modes;
  bool any_comp() const { return effort || depla || contr || press || contrg_all || !contrg.empty(); }
};

}

bool LegacyRuntime::in_study_family(Id bid, double x, StudyFamily fam) {
  if (fam == StudyFamily::Any) return true;
  const StudyFamilies* f = edit_families_;
  if (f ? !f->any : !etude_.any()) return true;
  if (!f && !etude_family_valid_) {
    etude_family_[0] = etude_stations_for(model_, StudyFamily::Effort);
    etude_family_[1] = etude_stations_for(model_, StudyFamily::Depla);
    etude_family_valid_ = true;
  }
  const auto& m = (f ? f->fam : etude_family_)[fam == StudyFamily::Effort ? 0 : 1];
  const auto& other = (f ? f->fam : etude_family_)[fam == StudyFamily::Effort ? 1 : 0];
  auto it = m.find(bid);
  if (it == m.end()) return !other.count(bid);
  const double L = it->second.empty() ? 1.0 : std::max(1.0, std::fabs(it->second.back()));
  for (double xi : it->second)
    if (std::fabs(xi - x) <= 1e-5 * L) return true;
  return false;
}

void LegacyRuntime::render_resu() {
  for (const auto& line : resu_req_)
    if (!line.empty() && line[0] == "FEU" && domain_resu && domain_resu(resu_req_)) return;
  struct FamReset {
    const StudyFamilies*& p;
    ~FamReset() { p = nullptr; }
  } fam_reset{edit_families_};
  const std::unordered_map<Id, const Bar*> model_bar = bars_by_id(model_);
  auto& o = out_;
  ResuReq req;
  std::string cur;
  static const std::set<std::string> kResultKinds = {
      "CHARG", "CHARGE", "COMB", "ENV", "SURCH", "ETAT", "PHASAGE", "SPECTRE",
      "INCENDIE", "HISTORIQUE", "MODE", "FLAMBEMENT", "CABLE"};
  auto canonical = [](std::string k) { return k == "CHARGE" ? "CHARG" : k; };
  for (const auto& line : resu_req_) {
    for (std::size_t k = 0; k < line.size(); ++k) {
      const std::string& t = line[k];
      if (t == "," ) continue;
      if (cur == "XS") {
        if (t == "REL" || t == "ABS") {
          req.xs_rel = t == "REL";
          continue;
        }
        if (is_legacy_number(t)) {
          req.xs.push_back(legacy_num(t));
          continue;
        }
        if (t == "A" && k + 1 < line.size() && is_legacy_number(line[k + 1]) && !req.xs.empty()) {
          const double a = req.xs.back(), b = legacy_num(line[k + 1]);
          double step = b > a ? b - a : 0;
          std::size_t k2 = k + 1;
          if (k + 3 < line.size() && line[k + 2] == "PAS" && is_legacy_number(line[k + 3])) {
            step = legacy_num(line[k + 3]);
            k2 = k + 3;
          }
          if (step > 0)
            for (double x = a + step; x <= b + 1e-9 * (1 + std::fabs(b)); x += step)
              req.xs.push_back(x);
          k = k2;
          continue;
        }
      }
      auto target = [&]() -> std::vector<Id>* {
        if (cur == "NOEUD") return &req.nodes;
        if (cur == "APPUI") return &req.appuis;
        if (cur == "BARRE") return &req.bars;
        if (cur == "CONTRG") return &req.contrg;
        if (cur == "MODE" || cur == "FLAMBEMENT") return &req.modes;
        if (!cur.empty() && kResultKinds.count(cur)) return &req.kinds[canonical(cur)];
        return nullptr;
      };
      if (t == "A" && k + 1 < line.size() && is_integer(line[k + 1]) && line[k + 1][0] != '-') {
        std::vector<Id>* v = target();
        if (v && !v->empty()) {
          const long long a = v->back(), b = std::stoll(line[k + 1]);
          long long step = 1;
          std::size_t k2 = k + 1;
          if (k + 3 < line.size() && line[k + 2] == "PAS" && is_integer(line[k + 3]) &&
              std::stoll(line[k + 3]) > 0) {
            step = std::stoll(line[k + 3]);
            k2 = k + 3;
          }
          for (long long x = a + step; x <= b; x += step) v->push_back(static_cast<Id>(x));
          k = k2;
          continue;
        }
      }
      if (is_integer(t) && t[0] != '-') {
        Id id = static_cast<Id>(std::stoll(t));
        if (cur == "NOEUD") req.nodes.push_back(id);
        else if (cur == "APPUI") req.appuis.push_back(id);
        else if (cur == "BARRE") req.bars.push_back(id);
        else if (cur == "CONTRG") req.contrg.push_back(id);
        else if (cur == "MODE" || cur == "FLAMBEMENT") req.modes.push_back(id);
        else if (!cur.empty() && kResultKinds.count(cur)) req.kinds[canonical(cur)].push_back(id);
        continue;
      }
      if (same_keyword(t, "LOC") && cur == "APPUI") { req.appui_loc = true; continue; }
      if (t == "XS" && cur == "CABLE") {
        cur = t;
        req.has_xs = true;
        continue;
      }
      if (t == "A" || t == "TOUT" || t == "TOUTES" || t == "PAS" || same_keyword(t, "LOC") ||
          t == "REL" || t == "ABS" || t == "XS")
        continue;
      if (kResultKinds.count(t)) {
        if (t == "MODE" && (cur == "FLAMBEMENT" || cur == "SPECTRE")) {
          cur = t;
          continue;
        }
        cur = t;
        req.kinds[canonical(t)];
        continue;
      }
      if (t == "NOEUD") { cur = t; req.has_nodes = true; continue; }
      if (t == "APPUI") { cur = t; req.has_appuis = true; continue; }
      if (t == "BARRE") { cur = t; req.has_bars = true; continue; }
      if (t == "EFFORT") { req.effort = true; continue; }
      if (t == "DEPLA") {
        if (cur == "MODE" || cur == "FLAMBEMENT") req.mode_depla = true;
        else req.depla = true;
        continue;
      }
      if (t == "CONTR") { req.contr = true; continue; }
      if (t == "PRESS") { req.press = true; continue; }
      if (t == "CONTRG") { cur = t; req.contrg_all = true; continue; }
      if (t == "FREQUENCE") { req.mode_freq = true; continue; }
      if (t == "VITESSE") { req.vitesse = true; continue; }
      if (t == "ACCELERATION") { req.acceleration = true; continue; }
      warn("RESU — mot '" + t + "' ignore");
    }
  }
  bool comps = req.any_comp();
  auto bar_wanted = [&](Id b) {
    return !req.has_bars || req.bars.empty() || std::count(req.bars.begin(), req.bars.end(), b);
  };
  auto node_wanted = [&](Id n) {
    return !req.has_nodes || req.nodes.empty() || std::count(req.nodes.begin(), req.nodes.end(), n);
  };
  auto appui_frame = [&](Id aid, Vec6 R) {
    auto ad = appui_.find(aid);
    if (!req.appui_loc || ad == appui_.end() || ad->second.rot == 0) return R;
    const double c = std::cos(ad->second.rot), sn = std::sin(ad->second.rot);
    for (int k : {0, 3}) {
      const double x = R(k), y = R(k + 1);
      R(k) = c * x + sn * y;
      R(k + 1) = -sn * x + c * y;
    }
    return R;
  };
  auto appui_wanted = [&](Id n) {
    if (!req.has_appuis || req.appuis.empty()) return true;
    for (Id a : req.appuis) {
      Id nid = appui_.count(a) ? appui_.at(a).node : a;
      if (nid == n) return true;
    }
    return false;
  };

  auto fibre_line = [&](Id bid, const Station& s) {
    auto it = cara_.find(bid);
    if (it == cara_.end() || it->second.sx <= 0) return std::string();
    const CaraProps& cp = it->second;
    auto sigma = [&](double y, double z) {
      double sg = -s.N / cp.sx;
      if (cp.iy > 0) sg += -s.My * z / cp.iy;
      if (cp.iz > 0) sg += s.Mz * y / cp.iz;
      return sg;
    };
    if (option_ == 0)
      return "  VY " + fmt(sigma(cp.vy, 0)) + " WY " + fmt(sigma(-cp.wy, 0));
    if (option_ == 1)
      return "  VZ " + fmt(sigma(0, cp.vz)) + " WZ " + fmt(sigma(0, -cp.wz));
    return "  VYVZ " + fmt(sigma(cp.vy, cp.vz)) + " VYWZ " + fmt(sigma(cp.vy, -cp.wz)) +
           " WYVZ " + fmt(sigma(-cp.wy, cp.vz)) + " WYWZ " + fmt(sigma(-cp.wy, -cp.wz));
  };

  auto tabulate = [&](const CaseResult& r, const std::string& tag,
                      const std::vector<PseBarSoil>* soil) {
    o.line("== " + tag + " '" + r.name + "' ==");
    if (!comps || req.depla || req.has_nodes) {
      o.line("  DEPLACEMENTS DES NOEUDS");
      for (std::size_t k = 0; k < r.node_disp.size(); ++k) {
        Id nid = model_.nodes[k].id;
        if (!node_wanted(nid)) continue;
        const Vec6& d = r.node_disp[k];
        o.line("    NOEUD " + std::to_string(nid) + "  " + fmt(d(0)) + " " + fmt(d(1)) + " " +
               fmt(d(2)) + " " + fmt(d(3)) + " " + fmt(d(4)) + " " + fmt(d(5)));
      }
    }
    if (!comps) {
      o.line("  REACTIONS D'APPUI");
      for (const Reaction& re : r.reactions) {
        if (!appui_wanted(re.node)) continue;
        o.line("    NOEUD " + std::to_string(re.node) + "  " + fmt(re.R(0)) + " " +
               fmt(re.R(1)) + " " + fmt(re.R(2)) + " " + fmt(re.R(3)) + " " + fmt(re.R(4)) +
               " " + fmt(re.R(5)));
      }
    } else if (req.has_appuis) {
      o.line("  REACTIONS D'APPUI");
      for (const Reaction& re : r.reactions) {
        if (!appui_wanted(re.node)) continue;
        o.line("    NOEUD " + std::to_string(re.node) + "  " + fmt(re.R(0)) + " " +
               fmt(re.R(1)) + " " + fmt(re.R(2)) + " " + fmt(re.R(3)) + " " + fmt(re.R(4)) +
               " " + fmt(re.R(5)));
      }
    }
    if (!comps || req.effort) {
      o.line("  EFFORTS (N positif en compression)");
      for (const BarResult& b : r.bars) {
        if (!bar_wanted(b.bar)) continue;
        for (const Station& s : b.stations)
          o.line("    BARRE " + std::to_string(b.bar) + " XL " + fmt(s.x) + "  N " + fmt(-s.N) +
                 " TY " + fmt(s.Vy) + " TZ " + fmt(s.Vz) + " MX " + fmt(s.T) + " MY " +
                 fmt(s.My) + " MZ " + fmt(s.Mz));
      }
    }
    if (comps && req.depla && req.has_bars) {
      o.line("  DEFORMEES DES SECTIONS D'ETUDE (repere global)");
      for (const BarResult& b : r.bars) {
        if (!bar_wanted(b.bar)) continue;
        Mat3 Rt;
        if (auto it = model_bar.find(b.bar); it != model_bar.end()) {
          const Bar* mb = it->second;
          Rt = bar_rotation(model_.node(mb->ni).x, model_.node(mb->nj).x, mb->roll).transpose();
        } else {
          auto rb = bars_.find(b.bar);
          if (rb == bars_.end()) continue;
          Rt = bar_rotation(nodes_.at(rb->second.n1), nodes_.at(rb->second.n2), 0.0).transpose();
        }
        for (const Station& s : b.stations) {
          Vec3 d = Rt * s.defl, w = Rt * s.rot;
          o.line("    BARRE " + std::to_string(b.bar) + " XL " + fmt(s.x) + "  DX " + fmt(d.x()) +
                 " DY " + fmt(d.y()) + " DZ " + fmt(d.z()) + " RX " + fmt(w.x()) + " RY " +
                 fmt(w.y()) + " RZ " + fmt(w.z()));
        }
      }
    }
    if (req.contr) {
      o.line("  CONTRAINTES NORMALES (positives en compression)");
      for (const BarResult& b : r.bars) {
        if (!bar_wanted(b.bar)) continue;
        for (const Station& s : b.stations) {
          std::string f = fibre_line(b.bar, s);
          if (f.empty()) continue;
          o.line("    BARRE " + std::to_string(b.bar) + " XL " + fmt(s.x) + f);
        }
      }
    }
    if (req.contrg_all || !req.contrg.empty()) {
      for (const auto& [cid, def] : contrgs) {
        if (!req.contrg.empty() && !std::count(req.contrg.begin(), req.contrg.end(), cid))
          continue;
        o.line("  CONTRAINTE GENERALISEE " + std::to_string(cid) + " '" + def.title + "'");
        for (const BarResult& b : r.bars) {
          if (!bar_wanted(b.bar) || !def.defined_for(b.bar)) continue;
          double L = bar_axis_length(model_, model_.bar(b.bar));
          for (const Station& s : b.stations)
            o.line("    BARRE " + std::to_string(b.bar) + " XL " + fmt(s.x) + "  CONTRG " +
                   fmt(contrg_at(def, b.bar, L > 0 ? s.x / L : 0.0, s)));
        }
      }
    }
    if (req.press) {
      o.line("  PRESSIONS DU SOL");
      for (const BarResult& b : r.bars) {
        if (!bar_wanted(b.bar)) continue;
        const std::vector<Vec3>* p = &b.soil_p;
        const std::vector<double>* mm = &b.soil_m;
        if (p->empty() && soil)
          for (const PseBarSoil& bs : *soil)
            if (bs.bar == b.bar) {
              p = &bs.soil_p;
              mm = &bs.soil_m;
            }
        for (std::size_t k = 0; k < p->size() && k < b.stations.size(); ++k)
          o.line("    BARRE " + std::to_string(b.bar) + " XL " + fmt(b.stations[k].x) + "  PX " +
                 fmt((*p)[k].x()) + " PY " + fmt((*p)[k].y()) + " PZ " + fmt((*p)[k].z()) +
                 " MX " + fmt(k < mm->size() ? (*mm)[k] : 0.0));
      }
    }
  };

  std::vector<int> cols;
  if (option_ == 0) cols = {0, 1, 5};
  else if (option_ == 1) cols = {3, 2, 4};
  else cols = {0, 1, 2, 3, 4, 5};
  static const char* const kDofName[6] = {"Dx", "Dy", "Dz", "Rx", "Ry", "Rz"};
  static const char* const kReacName[6] = {"Fx", "Fy", "Fz", "Mx", "My", "Mz"};
  static const char* const kEffName[6] = {"N", "Ty", "Tz", "Mx", "My", "Mz"};
  const bool want_cable = req.kinds.count("CABLE") > 0;
  const bool none = !req.has_nodes && !req.has_appuis && !req.has_bars && !comps && !want_cable;
  const bool want_nodes = req.has_nodes || none;
  const bool want_appuis = req.has_appuis || none;
  const bool want_effort = req.effort || none || (req.has_bars && !comps);
  const bool want_depla = req.depla;
  auto at = [](std::string s, std::size_t pos, const std::string& name) {
    if (s.size() < pos) s.append(pos - s.size(), ' ');
    else s += ' ';
    return s + name;
  };
  auto eff_legacy = [](const Station& s, int c) {
    switch (c) {
      case 0: return -s.N;
      case 1: return -s.Vy;
      case 2: return -s.Vz;
      case 3: return -s.T;
      case 4: return -s.My;
      default: return -s.Mz;
    }
  };
  auto depl_legacy = [&](Id bar, const Station& s) {
    Mat3 Rt = Mat3::Identity();
    if (auto it = model_bar.find(bar); it != model_bar.end()) {
      const Bar* mb = it->second;
      Rt = bar_rotation(model_.node(mb->ni).x, model_.node(mb->nj).x, mb->roll).transpose();
    } else if (auto rb = bars_.find(bar); rb != bars_.end()) {
      Rt = bar_rotation(nodes_.at(rb->second.n1), nodes_.at(rb->second.n2), 0.0).transpose();
    }
    const Vec3 d = Rt * s.defl, w = Rt * s.rot;
    return std::array<double, 6>{d.x(), d.y(), d.z(), w.x(), w.y(), w.z()};
  };
  std::vector<std::string> contr_names;
  if (option_ == 0) contr_names = {"Ctr Vy", "Ctr Wy"};
  else if (option_ == 1) contr_names = {"Ctr Vz", "Ctr Wz"};
  else contr_names = {"Ctr VyVz", "Ctr WyVz", "Ctr VyWz", "Ctr WyWz"};
  const std::vector<PseBarSoil>* legacy_soil = nullptr;
  std::vector<std::string> press_names;
  if (option_ == 0) press_names = {"Px", "Py"};
  else if (option_ == 1) press_names = {"Mx", "Pz"};
  else press_names = {"Px", "Py", "Pz", "Mx"};
  auto press_at = [&](const BarResult& b, std::size_t k) -> std::optional<std::vector<double>> {
    const std::vector<Vec3>* p = &b.soil_p;
    const std::vector<double>* mm = &b.soil_m;
    if (p->empty() && legacy_soil)
      for (const PseBarSoil& bs : *legacy_soil)
        if (bs.bar == b.bar) {
          p = &bs.soil_p;
          mm = &bs.soil_m;
        }
    if (k >= p->size()) return std::nullopt;
    const Vec3& q = (*p)[k];
    const double mx = k < mm->size() ? (*mm)[k] : 0.0;
    if (option_ == 0) return std::vector<double>{q.x(), q.y()};
    if (option_ == 1) return std::vector<double>{mx, q.z()};
    return std::vector<double>{q.x(), q.y(), q.z(), mx};
  };
  const std::map<Id, CaraProps>* res_cara = &cara_;
  auto use_cara_of = [&](const std::string& kind, Id id) { res_cara = &cara_of(kind, id); };
  const std::map<Id, std::vector<EnvResult::ContrBound>>* env_contr = nullptr;
  const std::map<Id, std::map<Id, std::vector<EnvResult::ContrBound>>>* env_contrg = nullptr;
  bool contrg_cst = true;
  const std::map<Id, std::pair<Vec6, Vec6>>* appui_lohi = nullptr;
  std::string appui_head;
  const EnvResult* env_concom = nullptr;
  std::array<std::string, 2> surch_head{};
  bool surch_swap = false;
  const DeplaConcom* env_depla = nullptr;
  static const char* const kDeplaName[6] = {"Dx", "Dy", "Dz", "Rx", "Ry", "Rz"};
  std::map<Id, std::pair<Vec6, Vec6>> appui_tmp;
  std::map<Id, SupportDef> appui_print = appui_;
  auto appui_single = [&](const CaseResult& r, const std::string& kind, Id id) {
    appui_tmp.clear();
    appui_print = appui_defs_of(kind, id);
    for (const auto& [aid, v] : appui_reactions(r, appuis_of(kind, id), false, &appui_print))
      appui_tmp[aid] = {v, v};
    appui_lohi = &appui_tmp;
  };
  const std::vector<CableTable>* cable_tabs = nullptr;
  bool cable_var = false;
  auto contr_legacy = [&](Id bid, const Station& s) { return contr_fibres(*res_cara, bid, s); };
  auto appui_of = [&](Id node) {
    Id best = 0;
    for (const auto& [aid, sd] : appui_)
      if (sd.node == node && (best == 0 || aid < best)) best = aid;
    return best;
  };
  auto denoise = [](std::vector<double> v, double abs_tol = 0.0, bool inclusive = false) {
    double big = 0;
    for (double x : v) big = std::max(big, std::fabs(x));
    for (double& x : v)
      if (std::fabs(x) < 1e-11 * big || (inclusive ? std::fabs(x) <= abs_tol : std::fabs(x) < abs_tol))
        x = 0.0;
    return v;
  };
  auto denoise_node = [&](std::vector<double> v) { return denoise(std::move(v), 1e-8, true); };
  auto denoise_reac = [&](std::vector<double> v) { return denoise(std::move(v), 1e-6, true); };
  auto denoise_bar = [&](std::vector<double> v) { return denoise(std::move(v), 1e-9, false); };
  bool legacy_blocks = false;
  int nodes_unstudied = 0;
  auto legacy_block = [&](const std::string& label, Id id, const std::string& title,
                       const CaseResult& lo, const CaseResult* hi) {
    const bool pair = hi != nullptr;
    o.line(" --- RESULTATS " + label + " :" + legacy::fortran_i(id, 9) + " ---");
    if (!title.empty()) {
      o.line(" ");
      o.line(" Titre : " + title);
    }
    o.line("  ");
    auto bounds = [&](double a, double b) { return std::make_pair(std::min(a, b), std::max(a, b)); };
    if (want_nodes) {
      std::string h = "    Noeud";
      for (std::size_t i = 0; i < cols.size(); ++i)
        h = at(h, 17 + 12 * i, kDofName[cols[i]]);
      if (env_depla && nodes_unstudied == 0)
        o.line(" ==> Resultats concomitants des extrema du deplacement " +
               std::string(kDeplaName[std::clamp(env_depla->comp, 0, 5)]));
      o.line(h);
      if (nodes_unstudied > 0) {
        o.line("");
        o.line("   - Deplacements des noeuds non etudies -");
        if (nodes_unstudied == 2) o.line("    ( Enveloppe contenant une surcharge )");
      }
      std::unordered_set<Id> carried;
      for (const CaseResult* r : {&lo, hi}) {
        if (!r) continue;
        for (const BarResult& br : r->bars) {
          auto rb = bars_.find(br.bar);
          if (rb == bars_.end()) continue;
          carried.insert(rb->second.n1);
          carried.insert(rb->second.n2);
        }
        for (const Reaction& re : r->reactions) carried.insert(re.node);
      }
      for (std::size_t k = 0; nodes_unstudied == 0 && k < lo.node_disp.size(); ++k) {
        const Id nid = model_.nodes.size() > k ? model_.nodes[k].id : static_cast<Id>(k + 1);
        if (!node_wanted(nid)) continue;
        if (!lo.bars.empty() && !carried.count(nid)) continue;
        std::vector<double> va, vb;
        for (int c : cols) {
          va.push_back(lo.node_disp[k](c));
          vb.push_back(pair ? hi->node_disp[k](c) : 0.0);
        }
        if (env_depla && pair) {
          auto dn = env_depla->nodes.find(nid);
          if (dn == env_depla->nodes.end()) continue;
          std::string l1 = legacy::fortran_i(nid, 11) + " Min", l2 = std::string(11, ' ') + " Max";
          std::vector<double> mn, mx;
          for (int c : cols) {
            mn.push_back(dn->second.first(c));
            mx.push_back(dn->second.second(c));
          }
          for (double v : denoise_node(mn)) l1 += " " + legacy::fortran_g(v, 11, 5);
          for (double v : denoise_node(mx)) l2 += " " + legacy::fortran_g(v, 11, 5);
          o.line(l1);
          o.line(l2);
          continue;
        }
        if (!pair) {
          std::string ln = legacy::fortran_i(nid, 11) + "    ";
          for (double v : denoise_node(va)) ln += " " + legacy::fortran_g(v, 11, 5);
          o.line(ln);
        } else {
          std::vector<double> mn(va.size()), mx(va.size());
          for (std::size_t c = 0; c < va.size(); ++c)
            std::tie(mn[c], mx[c]) = bounds(va[c], vb[c]);
          std::string l1 = legacy::fortran_i(nid, 11) + " Min", l2 = std::string(11, ' ') + " Max";
          for (double v : denoise_node(mn)) l1 += " " + legacy::fortran_g(v, 11, 5);
          for (double v : denoise_node(mx)) l2 += " " + legacy::fortran_g(v, 11, 5);
          o.line(l1);
          o.line(l2);
        }
      }
      o.line("");
    }
    if (want_appuis && appui_lohi) {
      if (!appui_head.empty()) o.line(appui_head);
      std::string h = "    Appui    Noeud";
      for (std::size_t i = 0; i < cols.size(); ++i)
        h = at(h, 26 + 12 * i, kReacName[cols[i]]);
      o.line(h);
      std::vector<Id> appui_rows;
      for (Id a : appui_order_)
        if (appui_lohi->count(a)) appui_rows.push_back(a);
      for (const auto& [a, b] : *appui_lohi)
        if (std::find(appui_rows.begin(), appui_rows.end(), a) == appui_rows.end()) appui_rows.push_back(a);
      for (Id aid : appui_rows) {
        const std::pair<Vec6, Vec6>& b = appui_lohi->at(aid);
        auto ad = appui_print.find(aid);
        if (ad == appui_print.end() || !appui_wanted(ad->second.node)) continue;
        const std::string lead = legacy::fortran_i(aid, 11) + legacy::fortran_i(ad->second.node, 11);
        const Vec6 b1 = appui_frame(aid, b.first), b2 = appui_frame(aid, b.second);
        std::vector<double> mn, mx;
        const bool concom_rows = !appui_head.empty();
        for (int c : cols) {
          mn.push_back(concom_rows ? b1(c) : std::min(b1(c), b2(c)));
          mx.push_back(concom_rows ? b2(c) : std::max(b1(c), b2(c)));
        }
        if (!pair) {
          std::string ln = lead + "    ";
          for (double v : denoise_reac(mn)) ln += " " + legacy::fortran_g(v, 11, 5);
          o.line(ln);
          continue;
        }
        std::string l1 = lead + " Min", l2 = std::string(22, ' ') + " Max";
        for (double v : denoise_reac(mn)) l1 += " " + legacy::fortran_g(v, 11, 5);
        for (double v : denoise_reac(mx)) l2 += " " + legacy::fortran_g(v, 11, 5);
        o.line(l1);
        o.line(l2);
      }
      o.line("");
    } else if (want_appuis) {
      std::string h = "    Appui    Noeud";
      for (std::size_t i = 0; i < cols.size(); ++i)
        h = at(h, 26 + 12 * i, kReacName[cols[i]]);
      o.line(h);
      std::vector<std::pair<Id, std::size_t>> rows;
      for (std::size_t r = 0; r < lo.reactions.size(); ++r)
        if (appui_wanted(lo.reactions[r].node)) rows.push_back({appui_of(lo.reactions[r].node), r});
      std::stable_sort(rows.begin(), rows.end(),
                       [](const auto& a, const auto& b) { return a.first < b.first; });
      for (const auto& [aid, r] : rows) {
        const Reaction& ra = lo.reactions[r];
        const std::string lead = legacy::fortran_i(aid, 11) + legacy::fortran_i(ra.node, 11);
        const Vec6 Ra = appui_frame(aid, ra.R);
        std::vector<double> va;
        for (int c : cols) va.push_back(Ra(c));
        if (!pair) {
          std::string ln = lead + "    ";
          for (double v : denoise_reac(va)) ln += " " + legacy::fortran_g(v, 11, 5);
          o.line(ln);
          continue;
        }
        const Reaction* rb = nullptr;
        for (const Reaction& x : hi->reactions)
          if (x.node == ra.node) rb = &x;
        std::vector<double> mn(va.size()), mx(va.size());
        for (std::size_t c = 0; c < va.size(); ++c)
          std::tie(mn[c], mx[c]) = bounds(va[c], rb ? appui_frame(aid, rb->R)(cols[c]) : va[c]);
        std::string l1 = lead + " Min", l2 = std::string(22, ' ') + " Max";
        for (double v : denoise_reac(mn)) l1 += " " + legacy::fortran_g(v, 11, 5);
        for (double v : denoise_reac(mx)) l2 += " " + legacy::fortran_g(v, 11, 5);
        o.line(l1);
        o.line(l2);
      }
      o.line("");
    }
    using FixFn = std::function<void(Id, double, std::vector<double>&, std::vector<double>&)>;
    const BarResult* tab_bar = nullptr;
    std::size_t tab_k = 0;
    StudyFamily tab_family = StudyFamily::Any;
    std::unordered_map<Id, std::size_t> bar_rank;
    for (std::size_t r = 0; r < bar_order_.size(); ++r) bar_rank.emplace(bar_order_[r], r);
    auto in_bar_order = [&](std::size_t n, auto&& bar_of) {
      std::vector<std::size_t> idx(n);
      for (std::size_t q = 0; q < n; ++q) idx[q] = q;
      auto rank = [&](std::size_t q) {
        auto it = bar_rank.find(bar_of(q));
        return it == bar_rank.end() ? bar_order_.size() : it->second;
      };
      std::stable_sort(idx.begin(), idx.end(), [&](std::size_t a, std::size_t b) { return rank(a) < rank(b); });
      return idx;
    };
    auto bar_table = [&](const std::string& header, auto&& vals, const FixFn& fix = nullptr,
                         const std::function<bool(Id)>& only = nullptr) {
      const std::string& shead = surch_head[tab_family == StudyFamily::Depla ? 1 : 0];
      const bool crows = pair && !shead.empty();
      const bool cswap = crows && surch_swap && tab_family != StudyFamily::Depla;
      if (crows) o.line(shead);
      o.line(header);
      for (std::size_t j : in_bar_order(lo.bars.size(), [&](std::size_t q) { return lo.bars[q].bar; })) {
        const BarResult& ba = lo.bars[j];
        if (!bar_wanted(ba.bar) || ba.stations.empty() || (only && !only(ba.bar))) continue;
        bool any_row = false;
        for (const Station& q : ba.stations) any_row = any_row || in_study_family(ba.bar, q.x, tab_family);
        if (!any_row) continue;
        const BarResult* bb = pair && j < hi->bars.size() ? &hi->bars[j] : nullptr;
        for (std::size_t k = 0; k < ba.stations.size(); ++k) {
          if (!in_study_family(ba.bar, ba.stations[k].x, tab_family)) continue;
          tab_bar = &ba;
          tab_k = k;
          const std::vector<double> va = vals(ba.bar, ba.stations[k]);
          const std::string lead = legacy::fortran_i(ba.bar, 11) + legacy::fortran_f(ba.stations[k].x, 11, 3);
          if (!pair) {
            std::string ln = lead + "    ";
            for (double v : denoise_bar(va)) ln += legacy::fortran_g(v, 13, 5);
            o.line(ln);
            continue;
          }
          tab_bar = bb;
          const std::vector<double> vb =
              bb && k < bb->stations.size() ? vals(bb->bar, bb->stations[k]) : va;
          std::vector<double> mn(va.size()), mx(va.size());
          for (std::size_t c = 0; c < va.size(); ++c) {
            const double b = c < vb.size() ? vb[c] : va[c];
            if (crows) std::tie(mn[c], mx[c]) = cswap ? std::make_pair(b, va[c]) : std::make_pair(va[c], b);
            else std::tie(mn[c], mx[c]) = bounds(va[c], b);
          }
          if (fix) {
            if (cswap) std::swap(mn, mx);
            fix(ba.bar, ba.stations[k].x, mn, mx);
            if (cswap) std::swap(mn, mx);
          }
          std::string l1 = lead + " Min", l2 = std::string(22, ' ') + " Max";
          for (double v : denoise_bar(mn)) l1 += legacy::fortran_g(v, 13, 5);
          for (double v : denoise_bar(mx)) l2 += legacy::fortran_g(v, 13, 5);
          o.line(l1);
          o.line(l2);
        }
        o.line("");
      }
    };
    const bool contr_inline = req.contr && option_ != 2;
    FixFn contr_fix = req.contr && env_contr ? FixFn([&](Id bar, double x, std::vector<double>& mn,
                                                         std::vector<double>& mx) {
      auto b = env_contr->find(bar);
      if (b == env_contr->end()) return;
      for (const EnvResult::ContrBound& cb : b->second) {
        if (std::fabs(cb.x - x) > 1e-6 * (1.0 + std::fabs(x))) continue;
        const std::size_t off = mn.size() - cb.lo.size();
        for (std::size_t k = 0; k < cb.lo.size(); ++k) {
          mn[off + k] = cb.lo[k];
          mx[off + k] = cb.hi[k];
        }
        return;
      }
    }) : FixFn();
    std::string concom_line;
    bool concom_swap = false;
    if (env_concom) {
      static const char* const kFib[8] = {"Vy", "Wy", "Vz", "Wz", "VyVz", "VyWz", "WyVz", "WyWz"};
      if (env_concom->what == EnvWhat::Effort) {
        concom_line = " ==> Resultats concomitants des extrema de l'effort " +
                      std::string(kEffName[std::clamp(env_concom->comp, 0, 5)]);
        concom_swap = true;
      } else if (env_concom->what == EnvWhat::Depla) {
        concom_line = " ==> Resultats concomitants des extrema du deplacement " +
                      std::string(kDeplaName[std::clamp(env_concom->comp, 0, 5)]);
      } else if (env_concom->what == EnvWhat::Contr) {
        concom_line = " ==> Resultats concomitants des extrema de la contrainte Ctr " +
                      std::string(kFib[std::clamp(static_cast<int>(env_concom->fiber), 0, 7)]);
      } else {
        concom_line = " ==> Resultats concomitants des extrema de la contrainte generalisee :" +
                      legacy::fortran_i(env_concom->contrg, 10);
      }
    }
    auto concom_table = [&](const std::string& header, auto&& vals) {
      o.line(concom_line);
      o.line(header);
      Id last = 0;
      const std::vector<EnvPoint>& pts = env_concom->points;
      for (std::size_t q : in_bar_order(pts.size(), [&](std::size_t r) { return pts[r].bar; })) {
        const EnvPoint& p = pts[q];
        if (!bar_wanted(p.bar) || !in_study_family(p.bar, p.x, tab_family)) continue;
        if (last != 0 && p.bar != last) o.line("");
        last = p.bar;
        const EnvPoint* pp = &p;
        std::string l1 = legacy::fortran_i(p.bar, 11) + legacy::fortran_f(p.x, 11, 3) + " Min";
        std::string l2 = std::string(22, ' ') + " Max";
        for (double v : denoise_bar(vals(*pp, concom_swap ? p.st_max : p.st_min)))
          l1 += legacy::fortran_g(v, 13, 5);
        for (double v : denoise_bar(vals(*pp, concom_swap ? p.st_min : p.st_max)))
          l2 += legacy::fortran_g(v, 13, 5);
        o.line(l1);
        o.line(l2);
      }
      if (last != 0) o.line("");
    };
    tab_family = StudyFamily::Effort;
    if (want_effort && env_concom) {
      std::string h = "    Barre   Abscisse";
      for (std::size_t i = 0; i < cols.size(); ++i) h = at(h, 26 + 13 * i, kEffName[cols[i]]);
      if (req.contr && option_ != 2) {
        h += "         " + contr_names[0];
        for (std::size_t i = 1; i < contr_names.size(); ++i) h += "      " + contr_names[i];
        h += "   ";
      } else {
        h += "      ";
      }
      concom_table(h, [&](const EnvPoint& p, const Station& s) {
        std::vector<double> v;
        for (int c : cols) v.push_back(eff_legacy(s, c));
        if (req.contr && option_ != 2)
          for (double x : contr_legacy(p.bar, s)) v.push_back(x);
        return v;
      });
      if (req.contr && option_ == 2) {
        std::string hc = "    Barre   Abscisse   " + contr_names[0];
        for (std::size_t i = 1; i < contr_names.size(); ++i) hc += "    " + contr_names[i];
        concom_table(hc + "  ", [&](const EnvPoint& p, const Station& s) { return contr_legacy(p.bar, s); });
      }
    } else if (want_effort) {
      std::string h = "    Barre   Abscisse";
      for (std::size_t i = 0; i < cols.size(); ++i) h = at(h, 26 + 13 * i, kEffName[cols[i]]);
      if (contr_inline) {
        h += "         " + contr_names[0];
        for (std::size_t i = 1; i < contr_names.size(); ++i) h += "      " + contr_names[i];
        h += "   ";
      } else {
        h += "      ";
      }
      bar_table(h, [&](Id bar, const Station& s) {
        std::vector<double> v;
        for (int c : cols) v.push_back(eff_legacy(s, c));
        if (contr_inline)
          for (double x : contr_legacy(bar, s)) v.push_back(x);
        return v;
      }, contr_inline ? contr_fix : FixFn());
    }
    if (req.contr && !contr_inline) {
      std::string h = "    Barre   Abscisse   " + contr_names[0];
      for (std::size_t i = 1; i < contr_names.size(); ++i) h += "    " + contr_names[i];
      bar_table(h + "  ", [&](Id bar, const Station& s) { return contr_legacy(bar, s); }, contr_fix);
    }
    tab_family = StudyFamily::Depla;
    if (want_depla && env_concom) {
      std::string h = "    Barre   Abscisse";
      for (std::size_t i = 0; i < cols.size(); ++i) h = at(h, 26 + 13 * i, kDofName[cols[i]]);
      concom_table(h + "      ", [&](const EnvPoint& p, const Station& s) {
        const std::array<double, 6> d = depl_legacy(p.bar, s);
        std::vector<double> v;
        for (int c : cols) v.push_back(d[static_cast<std::size_t>(c)]);
        return v;
      });
    } else if (want_depla) {
      std::string h = "    Barre   Abscisse";
      for (std::size_t i = 0; i < cols.size(); ++i) h = at(h, 26 + 13 * i, kDofName[cols[i]]);
      if (req.press) {
        std::size_t pos = 26 + 13 * cols.size() + 2;
        for (std::size_t i = 0; i < press_names.size(); ++i, pos += 12) h = at(h, pos, press_names[i]);
        h += "   ";
      } else {
        h += "      ";
      }
      bar_table(h, [&](Id bar, const Station& s) {
        const std::array<double, 6> d = depl_legacy(bar, s);
        std::vector<double> v;
        for (int c : cols) v.push_back(d[static_cast<std::size_t>(c)]);
        if (req.press && tab_bar)
          if (auto p = press_at(*tab_bar, tab_k))
            for (double x : *p) v.push_back(x);
        return v;
      });
    }
    tab_family = StudyFamily::Effort;
    if (req.contrg_all || !req.contrg.empty()) {
      std::vector<Id> cgs;
      for (Id cid : req.contrg.empty() ? std::vector<Id>{} : req.contrg)
        if (contrgs.count(cid)) cgs.push_back(cid);
        else warn("RESU CONTRG " + std::to_string(cid) + " — non definie");
      if (req.contrg.empty())
        for (const auto& [cid, cd] : contrgs) cgs.push_back(cid);
      if (!cgs.empty()) {
        for (Id cid : cgs)
          o.line(" Contrainte" + legacy::fortran_i(cid, 10) + " " + contrgs.at(cid).title);
        o.line(" ");
        std::string h = "    Barre Abscisse" + legacy::fortran_i(cgs.front(), 16);
        for (std::size_t k = 1; k < cgs.size(); ++k) h += legacy::fortran_i(cgs[k], 12);
        if (env_concom) {
          concom_table(h + " ", [&](const EnvPoint& p, const Station& s) {
            const double L = bar_length(p.bar);
            const double xx = L > 0 ? std::clamp(s.x / L, 0.0, 1.0) : 0.0;
            std::vector<double> v;
            for (Id cid : cgs) {
              const ContrgDef& cd = contrgs.at(cid);
              v.push_back(cd.defined_for(p.bar) ? contrg_at(cd, p.bar, xx, s, contrg_cst) : 0.0);
            }
            return v;
          });
        } else
        bar_table(h + " ",
                  [&](Id bar, const Station& s) {
                    const double L = bar_length(bar);
                    const double xx = L > 0 ? std::clamp(s.x / L, 0.0, 1.0) : 0.0;
                    std::vector<double> v;
                    for (Id cid : cgs) {
                      const ContrgDef& cd = contrgs.at(cid);
                      v.push_back(cd.defined_for(bar) ? contrg_at(cd, bar, xx, s, contrg_cst) : 0.0);
                    }
                    return v;
                  },
                  env_contrg ? FixFn([&](Id bar, double x, std::vector<double>& mn,
                                         std::vector<double>& mx) {
                    for (std::size_t k = 0; k < cgs.size(); ++k) {
                      auto g = env_contrg->find(cgs[k]);
                      if (g == env_contrg->end()) continue;
                      auto b = g->second.find(bar);
                      if (b == g->second.end()) continue;
                      for (const EnvResult::ContrBound& cb : b->second)
                        if (std::fabs(cb.x - x) <= 1e-6 * (1.0 + std::fabs(x))) {
                          mn[k] = cb.lo[0];
                          mx[k] = cb.hi[0];
                          break;
                        }
                    }
                  })
                             : FixFn(),
                  [&](Id bar) {
                    return std::any_of(cgs.begin(), cgs.end(),
                                       [&](Id cid) { return contrgs.at(cid).defined_for(bar); });
                  });
      }
    }
    if (want_cable && cable_tabs && !cable_tabs->empty()) {
      o.line(cable_var ? "  Cable       X           Y           Z          Tension      Var.Tension"
                       : "  Cable       X           Y           Z          Tension");
      for (const CableTable& ct : *cable_tabs) {
        std::vector<CableRow> rows = ct.rows;
        if (req.has_xs && ct.rows.size() >= 2) {
          std::vector<double> sc{0.0};
          for (std::size_t k = 1; k < ct.rows.size(); ++k)
            sc.push_back(sc.back() + std::hypot(ct.rows[k].x - ct.rows[k - 1].x,
                                                ct.rows[k].y - ct.rows[k - 1].y,
                                                ct.rows[k].z - ct.rows[k - 1].z));
          const double len = sc.back();
          rows.clear();
          for (double x : req.xs) {
            const double sx = req.xs_rel ? x * len : x;
            if (sx < -1e-9 || sx > len * (1 + 1e-9)) continue;
            std::size_t k = 1;
            while (k + 1 < sc.size() && sc[k] < sx) ++k;
            const double t = sc[k] > sc[k - 1] ? std::clamp((sx - sc[k - 1]) / (sc[k] - sc[k - 1]), 0.0, 1.0) : 0.0;
            const CableRow &a = ct.rows[k - 1], &b = ct.rows[k];
            CableRow r;
            r.x = a.x + t * (b.x - a.x);
            r.y = a.y + t * (b.y - a.y);
            r.z = a.z + t * (b.z - a.z);
            r.sigma = a.sigma + t * (b.sigma - a.sigma);
            r.dsigma = a.dsigma + t * (b.dsigma - a.dsigma);
            rows.push_back(r);
          }
        }
        for (const CableRow& r : rows) {
          std::string ln = legacy::fortran_i(ct.cable, 7);
          for (double v : {r.x, r.y, r.z, r.sigma}) ln += legacy::fortran_g(v, 14, 5);
          if (cable_var) ln += legacy::fortran_g(r.dsigma, 14, 5);
          o.line(ln);
        }
        o.line(" ");
      }
      o.line("");
    }
    legacy_blocks = true;
  };
  auto legacy_title = [](const std::string& name, const std::string& kind, Id id) {
    return (name.empty() || name == kind + " " + std::to_string(id)) ? std::string() : name;
  };
  static const std::map<std::string, std::string> kLegacyLabel = {
      {"CHARG", "DU CHARGEMENT"},  {"COMB", "DE LA COMBINAISON"}, {"ETAT", "DE L'ETAT"},
      {"PHASAGE", "DU PHASAGE"},   {"SURCH", "DE LA SURCHARGE"},  {"ENV", "DE L'ENVELOPPE"},
      {"INCENDIE", "CHARGE INCENDIE"}};
  const bool legacy_ed = opt_.legacy_edition;

  bool any = false;
  for (const auto& [kind, ids_in] : req.kinds) {
    if (kind == "MODE" && legacy_ed) {
      require(store_.has_modal, "RESU MODE — EXEC MODE prealable requis");
      const ModalResults& mr = store_.modal;
      const std::vector<int> dirs = option_ == 0   ? std::vector<int>{0, 1}
                                    : option_ == 1 ? std::vector<int>{2}
                                                   : std::vector<int>{0, 1, 2};
      double mass_d = 0;
      for (int d : dirs) mass_d += mr.total_mass[static_cast<std::size_t>(d)];
      std::vector<double> g_all;
      {
        const Assembled asm_all = assemble_elements(model_);
        const SpMat M = assemble_mass(model_, asm_all, masse_.diagonal());
        const VecX Mr = M * VecX::Ones(M.rows());
        bool ok = !mr.modes_free.empty();
        for (const VecX& phi : mr.modes_free) ok = ok && phi.size() == Mr.size();
        if (ok) {
          mass_d = Mr.sum();
          for (const VecX& phi : mr.modes_free) g_all.push_back(phi.dot(Mr));
        }
      }
      auto pad = [](std::string s, std::size_t n) {
        if (s.size() < n) s.append(n - s.size(), ' ');
        return s;
      };
      auto pct = [](double a, double b) { return b > 0 ? 100.0 * a / b : 0.0; };
      double cum_d = 0;
      std::array<double, 6> cum{};
      static const char* const kAxis[3] = {"X", "Y", "Z"};
      for (std::size_t k = 0; k < mr.frequencies_hz.size(); ++k) {
        double g = 0;
        if (k < g_all.size()) g = g_all[k];
        else
          for (int d : dirs) g += k < mr.participation.size() ? mr.participation[k][static_cast<std::size_t>(d)] : 0.0;
        const bool null_g = std::fabs(g) <= 1e-9 * std::sqrt(std::max(mass_d, 1e-300));
        if (null_g) g = 0;
        const double orient = g < 0 ? -1.0 : 1.0;
        g *= orient;
        cum_d += g * g;
        for (int d : dirs)
          if (k < mr.effective_mass.size())
            cum[static_cast<std::size_t>(d)] += mr.effective_mass[k][static_cast<std::size_t>(d)];
        if (!req.modes.empty() &&
            !std::count(req.modes.begin(), req.modes.end(), static_cast<Id>(k + 1)))
          continue;
        const double f = mr.frequencies_hz[k];
        o.line(" --- RESULTATS DU MODE PROPRE :" + legacy::fortran_i(static_cast<long long>(k + 1), 9) + " ---");
        o.line("  ");
        {
          o.line(pad(pad("  Periode", 30) + legacy::fortran_g(f > 0 ? 1.0 / f : 0.0, 11, 5) + " sec", 54) +
                 "Frequence    :  " + legacy::fortran_g(f, 12, 5) + " Hz");
          o.line(pad(pad("  Facteur Participation Mod", 30) + legacy::fortran_g(g, 11, 5), 54) +
                 "Masse Modale :  " + legacy::fortran_g(g * g, 12, 5));
          o.line(pad("  Masse Modale Generalisee", 30) + legacy::fortran_g(1.0, 11, 5));
          o.line(pad(pad("  Taux Participation Modale", 30) + legacy::fortran_g(pct(g * g, mass_d), 11, 5) + "  %", 54) +
                 "Cumul        :  " + legacy::fortran_g(pct(cum_d, mass_d), 12, 5) + "  %");
          o.line(" ");
          for (int d : dirs) {
            const std::size_t du = static_cast<std::size_t>(d);
            const double md = mr.total_mass[du];
            double eff = k < mr.effective_mass.size() ? mr.effective_mass[k][du] : 0.0;
            if (eff <= 1e-18 * std::max(md, 1e-300)) eff = 0;
            o.line(std::string("                ---> Direction :  ") + kAxis[d]);
            o.line("            Taux Participation Modale   " + legacy::fortran_g(pct(eff, md), 11, 5) +
                   " %   Cumul : " + legacy::fortran_g(pct(cum[du], md), 11, 5) +
                   " %   Masse mobile cumulee : " + legacy::fortran_g(cum[du], 11, 5));
          }
          o.line(" ");
        }
        if (req.mode_depla && k < mr.modes.size()) {
          std::string h = "  Noeud";
          for (std::size_t i = 0; i < cols.size(); ++i) {
            std::string nm = kDofName[cols[i]];
            for (char& ch : nm) ch = static_cast<char>(std::toupper(static_cast<unsigned char>(ch)));
            h = at(h, 14 + 13 * i, nm);
          }
          o.line(h);
          const double c = k < mr.modes_free.size() && mr.modes_free[k].size() > 0
                               ? mr.modes_free[k].cwiseAbs().maxCoeff()
                               : 1.0;
          for (std::size_t n = 0; n < mr.modes[k].size(); ++n) {
            const Id nid = model_.nodes.size() > n ? model_.nodes[n].id : static_cast<Id>(n + 1);
            if (!node_wanted(nid)) continue;
            std::string ln = legacy::fortran_i(nid, 10);
            std::vector<double> v;
            for (int col : cols) v.push_back(orient * c * mr.modes[k][n](col));
            for (double x : denoise(v)) ln += legacy::fortran_g(x, 13, 5);
            o.line(ln);
          }
        }
        o.line("");
      }
      legacy_blocks = true;
      any = true;
      continue;
    }
    if (kind == "FLAMBEMENT" && legacy_ed) {
      require(store_.has_buckling, "RESU FLAMBEMENT — EXEC FLAMBEMENT requis");
      const BucklingResults& br = store_.buckling;
      auto pad = [](std::string s, std::size_t n) {
        if (s.size() < n) s.append(n - s.size(), ' ');
        return s;
      };
      double cum = 0;
      for (std::size_t k = 0; k < br.load_factors.size(); ++k) {
        const double gam = k < br.participation.size() ? br.participation[k] : 0.0;
        const double rate = br.total_kg > 0 ? 100.0 * gam * gam / br.total_kg : 0.0;
        cum += rate;
        if (!req.modes.empty() &&
            !std::count(req.modes.begin(), req.modes.end(), static_cast<Id>(k + 1)))
          continue;
        o.line(" --- RESULTATS DU MODE CRITIQUE :" + legacy::fortran_i(static_cast<long long>(k + 1), 5) + " ---");
        o.line("  ");
        o.line("  Coeff critique (val propre)  :" + legacy::fortran_g(br.load_factors[k], 14, 5) + "    ");
        o.line(pad("  Facteur Participation Modale :" + legacy::fortran_g(gam, 14, 5), 59) +
               "Rigidite Modale :" + legacy::fortran_g(gam * gam, 14, 5));
        o.line("  Rigidite Modale Generalisee   " + legacy::fortran_g(1.0, 14, 5));
        o.line(pad("  Taux Participation Modale    :" + legacy::fortran_g(rate, 14, 5) + "  %", 62) +
               "Cumul        :" + legacy::fortran_g(cum, 14, 5) + "  %");
        o.line(" ");
        if (req.mode_depla && k < br.modes.size()) {
          std::string h = "  Noeud";
          for (std::size_t i = 0; i < cols.size(); ++i) {
            std::string nm = kDofName[cols[i]];
            for (char& ch : nm) ch = static_cast<char>(std::toupper(static_cast<unsigned char>(ch)));
            h = at(h, 14 + 13 * i, nm);
          }
          o.line(h);
          const double gk = k < br.gen_stiffness.size() ? br.gen_stiffness[k] : 0.0;
          const double scale = gk > 0 ? 1.0 / std::sqrt(gk) : 1.0;
          for (std::size_t n = 0; n < br.modes[k].size(); ++n) {
            const Id nid = model_.nodes.size() > n ? model_.nodes[n].id : static_cast<Id>(n + 1);
            if (!node_wanted(nid)) continue;
            std::string ln = legacy::fortran_i(nid, 10);
            std::vector<double> v;
            for (int col : cols) v.push_back(scale * br.modes[k][n](col));
            for (double x : denoise(v)) ln += legacy::fortran_g(x, 14, 5);
            o.line(ln);
          }
        }
        o.line("");
      }
      legacy_blocks = true;
      any = true;
      continue;
    }
    if (kind == "SPECTRE" && legacy_ed) {
      std::vector<Id> ids = ids_in;
      if (ids.empty()) ids = spectre_last;
      if (ids.empty())
        for (const auto& [sid, r] : store_.spectre) ids.push_back(sid);
      static const char* const kSpecReac[6] = {"Rx", "Ry", "Rz", "Mx", "My", "Mz"};
      for (Id id : ids) {
        auto it = store_.spectre.find(id);
        if (it == store_.spectre.end()) {
          warn("RESU — SPECTRE " + std::to_string(id) + " non calcule");
          continue;
        }
        const CaseResult& r = it->second;
        const bool signed_sum = spectre_linear.count(id) > 0;
        auto mag = [signed_sum](double v) { return signed_sum ? v : std::fabs(v); };
        const bool signed_depl = signed_sum || opt_.spectre_legacy;
        auto mag_depl = [signed_depl](double v) { return signed_depl ? v : std::fabs(v); };
        o.line(" --- RESULTATS REPONSE SPECTRALE :" + legacy::fortran_i(id, 9) + " ---");
        o.line("  ");
        auto right = [](std::string s, std::size_t end, const std::string& name) {
          const std::size_t pos = end > name.size() ? end - name.size() : 0;
          if (s.size() < pos) s.append(pos - s.size(), ' ');
          else s += ' ';
          return s + name;
        };
        if (want_appuis) {
          std::string h = "   Appui";
          for (std::size_t i = 0; i < cols.size(); ++i) h = right(h, 16 + 13 * i, kSpecReac[cols[i]]);
          o.line(h);
          for (const auto& [aid, ad] : appui_) {
            if (!appui_wanted(ad.node)) continue;
            Vec6 R = Vec6::Zero();
            for (const Reaction& re : r.reactions)
              if (re.node == ad.node) R = re.R;
            std::string ln = legacy::fortran_i(aid, 10);
            std::vector<double> rv;
            for (int col : cols) rv.push_back(mag(R(col)));
            for (double v : denoise(rv)) ln += legacy::fortran_g(v, 13, 4);
            o.line(ln);
            o.line(" ");
          }
        }
        auto bar_rows = [&](const std::string& h0, auto&& names, auto&& vals, bool depl = false) {
          std::string h = h0;
          for (std::size_t i = 0; i < cols.size(); ++i) h = right(h, 26 + 13 * i, names(cols[i]));
          o.line(h);
          for (const BarResult& ba : r.bars) {
            if (!bar_wanted(ba.bar) || ba.stations.empty()) continue;
            for (std::size_t q = 0; q < ba.stations.size(); ++q) {
              if (q != 0 && q + 1 != ba.stations.size()) continue;
              const Station& stn = ba.stations[q];
              std::string ln = legacy::fortran_i(ba.bar, 10) + legacy::fortran_f(stn.x, 8, 3) + "    ";
              std::vector<double> bv;
              for (double v : vals(ba.bar, stn)) bv.push_back(depl ? mag_depl(v) : mag(v));
              for (double v : denoise(bv)) ln += legacy::fortran_g(v, 13, 4);
              o.line(ln);
            }
            o.line(" ");
          }
        };
        if (want_effort)
          bar_rows("   Barre  Abscisse", [&](int c) { return std::string(kEffName[c]); },
                   [&](Id, const Station& stn) {
                     std::vector<double> v;
                     const bool flip_mz = opt_.spectre_legacy && signed_sum;
                     for (int c : cols) v.push_back(flip_mz && c == 5 ? -eff_legacy(stn, c) : eff_legacy(stn, c));
                     return v;
                   });
        if (want_depla)
          bar_rows("   Barre  Abscisse", [&](int c) { return std::string(kDofName[c]); },
                   [&](Id bar, const Station& stn) {
                     const std::array<double, 6> d = depl_legacy(bar, stn);
                     std::vector<double> v;
                     for (int c : cols) v.push_back(d[static_cast<std::size_t>(c)]);
                     return v;
                   }, true);
      }
      legacy_blocks = true;
      any = true;
      continue;
    }
    if (kind == "HISTORIQUE" && legacy_ed) {
      std::vector<Id> ids = ids_in;
      if (ids.empty())
        for (const auto& [hid, hs] : historique_series) ids.push_back(hid);
      auto pad = [](std::string s, std::size_t n) {
        if (s.size() < n) s.append(n - s.size(), ' ');
        return s;
      };
      for (Id id : ids) {
        auto it = historique_series.find(id);
        if (it == historique_series.end() || it->second.states.empty() || !it->second.kept) {
          warn("RESU HISTORIQUE " + std::to_string(id) +
               " — serie temporelle non calculee (EXEC HISTORIQUE, TEMPS OUI)");
          continue;
        }
        const HistorySeries& hs = it->second;
        o.line(" --- RESULTATS DE L HISTORIQUE :" + legacy::fortran_i(id, 9) + " --- " + hs.title);
        o.line("  ");
        if (req.has_nodes) {
          const std::vector<int> ncols =
              option_ == 2 ? std::vector<int>{0, 1, 2, 3, 4, 5} : std::vector<int>{0, 1, 5};
          static const char* kDof[] = {"DX", "DY", "DZ", "RX", "RY", "RZ"};
          std::vector<int> what;
          if (req.depla || (!req.vitesse && !req.acceleration)) what.push_back(0);
          if (req.vitesse) what.push_back(1);
          if (req.acceleration) what.push_back(2);
          for (int w : what) {
            if (w > 0 && (w == 1 ? hs.vel : hs.acc).size() != hs.states.size()) continue;
            for (const auto& [nid, xyz] : nodes_) {
              (void)xyz;
              if (!node_wanted(nid)) continue;
              const int ni = static_cast<int>(model_node_index(nid));
              o.line("  Noeud :" + legacy::fortran_i(nid, 10));
              std::string h = "     Temps";
              for (std::size_t c = 0; c < ncols.size(); ++c)
                h = pad(h, 35 + 13 * c) + std::string(w == 1 ? "V" : (w == 2 ? "A" : "")) +
                    kDof[ncols[c]];
              o.line(h);
              for (std::size_t s = 0; s < hs.states.size(); ++s) {
                const std::size_t nx = static_cast<std::size_t>(ni);
                const Vec6 u = w == 0 ? (nx < hs.states[s].node_disp.size() ? hs.states[s].node_disp[nx]
                                                                               : Vec6::Zero())
                                      : (nx < (w == 1 ? hs.vel : hs.acc)[s].size() ? (w == 1 ? hs.vel : hs.acc)[s][nx]
                                                                                   : Vec6::Zero());
                std::vector<double> v;
                for (int c : ncols) v.push_back(u(c));
                std::string ln = pad("   " + legacy::fortran_g(hs.times[s], 11, 5), 29);
                for (double x : denoise(v)) ln += legacy::fortran_g(x, 13, 5);
                o.line(ln);
              }
              o.line("");
            }
          }
        }
        if (req.has_appuis) {
          for (const auto& [aid, ad] : appui_) {
            if (!appui_wanted(ad.node)) continue;
            o.line("  Appui :" + legacy::fortran_i(aid, 10));
            std::string h = "     Temps";
            for (std::size_t c = 0; c < cols.size(); ++c) {
              std::string nm = kReacName[cols[c]];
              for (char& ch : nm) ch = static_cast<char>(std::toupper(static_cast<unsigned char>(ch)));
              h = pad(h, 35 + 13 * c) + nm;
            }
            o.line(h);
            for (std::size_t s = 0; s < hs.states.size(); ++s) {
              Vec6 R = Vec6::Zero();
              for (const Reaction& re : hs.states[s].reactions)
                if (re.node == ad.node) R = re.R;
              std::vector<double> v;
              for (int c : cols) v.push_back(R(c));
              std::string ln = pad("   " + legacy::fortran_g(hs.times[s], 11, 5), 30);
              for (double x : denoise(v)) ln += legacy::fortran_g(x, 13, 5);
              o.line(ln);
            }
            o.line("");
          }
        }
        const bool efforts = req.has_bars && (req.effort || !comps);
        std::vector<Id> cgs = req.contrg;
        if (cgs.empty() && req.contrg_all)
          for (const auto& [cid, cd] : contrgs) cgs.push_back(cid);
        if (req.has_bars && (efforts || !cgs.empty())) {
          o.line("           Sollicitation  :  K*DU+C*VU+M*AU ");
          const CaseResult& s0 = hs.states.front();
          {
            std::vector<Id> order;
            for (const BarResult& br : s0.bars)
              if (bar_wanted(br.bar) && !br.stations.empty()) order.push_back(br.bar);
            if (const Id b = history_short_bar(hs, order))
              warn("RESU HISTORIQUE " + std::to_string(id) + " BARRE — la barre " +
                   std::to_string(b) +
                   " a moins de sections d'etude que d'autres : l'original (v2.24) arrete cette edition "
                   "apres son en-tete (anomalie de l'original) ; keta edite toutes les barres");
          }
          for (std::size_t j = 0; j < s0.bars.size(); ++j) {
            const Id bar = s0.bars[j].bar;
            if (!bar_wanted(bar) || s0.bars[j].stations.empty()) continue;
            o.line("  Barre :" + legacy::fortran_i(bar, 10));
            double L = 0;
            if (auto rb = bars_.find(bar); rb != bars_.end())
              L = (nodes_.at(rb->second.n2) - nodes_.at(rb->second.n1)).norm();
            const std::size_t ns = s0.bars[j].stations.size();
            auto lead = [&](std::size_t s, double x) {
              return "   " + legacy::fortran_g(hs.times[s], 11, 5) + "   " + legacy::fortran_g(x, 11, 5);
            };
            if (efforts)
              for (std::size_t k = 0; k < ns; ++k) {
                std::string h = "         Temps   Abscisse";
                for (std::size_t c = 0; c < cols.size(); ++c) h = pad(h, 35 + 13 * c) + kEffName[cols[c]];
                o.line(h + "   ");
                for (std::size_t s = 0; s < hs.states.size(); ++s) {
                  const Station& st = hs.states[s].bars[j].stations[k];
                  std::vector<double> v;
                  for (int c : cols) v.push_back(eff_legacy(st, c));
                  std::string ln = pad(lead(s, st.x), 34);
                  for (double x : denoise(v)) ln += legacy::fortran_g(x, 13, 5);
                  o.line(ln);
                }
                o.line("");
              }
            for (Id cid : cgs) {
              auto cg = contrgs.find(cid);
              if (cg == contrgs.end() || !cg->second.defined_for(bar)) continue;
              for (std::size_t k = 0; k < ns; ++k) {
                o.line("   Temps  Abscisse   contrainte gen" + legacy::fortran_i(cid, 12));
                for (std::size_t s = 0; s < hs.states.size(); ++s) {
                  const Station& st = hs.states[s].bars[j].stations[k];
                  const double xx = L > 0 ? std::clamp(st.x / L, 0.0, 1.0) : 0.0;
                  o.line(pad(lead(s, st.x), 39) +
                         legacy::fortran_g(contrg_at(cg->second, bar, xx, st), 13, 5));
                }
                o.line("");
              }
            }
          }
        }
        o.line("");
      }
      legacy_blocks = true;
      any = true;
      continue;
    }
    if (kind == "MODE") {
      require(store_.has_modal, "RESU MODE — EXEC MODE prealable requis");
      o.line("== MODES PROPRES ==");
      for (std::size_t k = 0; k < store_.modal.frequencies_hz.size(); ++k) {
        if (!req.modes.empty() &&
            !std::count(req.modes.begin(), req.modes.end(), static_cast<Id>(k + 1)))
          continue;
        o.line("  MODE " + std::to_string(k + 1) + "  F " +
               fmt(store_.modal.frequencies_hz[k]) + " Hz");
      }
      any = true;
      continue;
    }
    if (kind == "FLAMBEMENT") {
      require(store_.has_buckling, "RESU FLAMBEMENT — EXEC FLAMBEMENT requis");
      o.line("== MODES CRITIQUES ==");
      for (std::size_t k = 0; k < store_.buckling.load_factors.size(); ++k) {
        if (!req.modes.empty() &&
            !std::count(req.modes.begin(), req.modes.end(), static_cast<Id>(k + 1)))
          continue;
        o.line("  MODE " + std::to_string(k + 1) + "  ALPHA " +
               fmt(store_.buckling.load_factors[k]));
        if (req.mode_depla && k < store_.buckling.modes.size())
          for (std::size_t n = 0; n < store_.buckling.modes[k].size(); ++n)
            o.line("    NOEUD " + std::to_string(model_.nodes[n].id) + "  " +
                   fmt(store_.buckling.modes[k][n](0)) + " " +
                   fmt(store_.buckling.modes[k][n](1)) + " " +
                   fmt(store_.buckling.modes[k][n](2)));
      }
      any = true;
      continue;
    }
    if (kind == "ENV") {
      std::vector<Id> ids = ids_in;
      if (ids.empty())
        for (const auto& [id, r] : env_full) ids.push_back(id);
      for (Id id : ids) {
        auto it = env_full.find(id);
        if (it == env_full.end()) {
          warn("RESU — ENV " + std::to_string(id) + " non calculee");
          continue;
        }
        const EnvResult& er = it->second;
        if (legacy_ed) {
          use_cara_of("ENV", id);
          env_contr = &er.contr;
          env_contrg = &er.contrg_b;
          appui_print = appui_;
          appui_lohi = &er.appui_bounds;
          if (er.has_priv && !er.points.empty() &&
              (er.what == EnvWhat::Effort || er.what == EnvWhat::Contr ||
               er.what == EnvWhat::Contrg || er.what == EnvWhat::Depla))
            env_concom = &er;
          if (er.has_depla) env_depla = &er.depla;
          if (!er.reac_concom.empty()) {
            static const char* const kR[6] = {"Fx", "Fy", "Fz", "Mx", "My", "Mz"};
            appui_lohi = &er.reac_concom;
            appui_head = " ==> Resultats concomitants des extrema de la reaction " +
                         std::string(kR[std::clamp(er.reac_comp, 0, 5)]);
          }
          nodes_unstudied = er.contains_surch ? 2 : 0;
          edit_families_ = families_of("ENV", id);
          legacy_block(kLegacyLabel.at("ENV"), id, legacy_title(er.name, "ENV", id), er.bounds.lo.value,
                    &er.bounds.hi.value);
          nodes_unstudied = 0;
          env_contr = nullptr;
          env_contrg = nullptr;
          appui_lohi = nullptr;
          appui_head.clear();
          env_concom = nullptr;
          env_depla = nullptr;
          any = true;
          continue;
        }
        o.line("== ENV " + std::to_string(id) + " '" + er.name + "' ==");
        if (er.has_priv)
          o.line("  ==> Resultats concomitants des extremes de la composante privilegiee");
        edit_families_ = families_of("ENV", id);
        tabulate(er.bounds.hi.value, "ENV " + std::to_string(id) + " MAX", nullptr);
        tabulate(er.bounds.lo.value, "ENV " + std::to_string(id) + " MIN", nullptr);
        any = true;
      }
      continue;
    }
    if (kind == "CABLE" && legacy_ed) continue;
    if (kind == "SURCH" || kind == "HISTORIQUE" || kind == "CABLE") {
      if (kind != "SURCH") {
        warn("RESU " + kind + " — edition assuree par l'extension de domaine");
        continue;
      }
      std::vector<Id> ids = ids_in;
      if (ids.empty())
        for (const auto& [id, r] : surch_results) ids.push_back(id);
      for (Id id : ids) {
        if (!surch_results.count(id)) {
          warn("RESU — SURCH " + std::to_string(id) + " non calculee");
          continue;
        }
        const Envelope& e = surch_bounds(id);
        if (legacy_ed) {
          auto t = surch_titles.find(id);
          use_cara_of("SURCH", id);
          auto sc = surch_contr.find(id);
          env_contr = sc != surch_contr.end() ? &sc->second : nullptr;
          auto sg = surch_contrg.find(id);
          env_contrg = sg != surch_contrg.end() ? &sg->second : nullptr;
          contrg_cst = false;
          {
            const std::set<Id> act = appuis_of("SURCH", id);
            const std::map<Id, Vec6> lo = appui_reactions(e.lo.value, act),
                                     hi = appui_reactions(e.hi.value, act);
            appui_tmp.clear();
            for (const auto& [aid, v] : lo) appui_tmp[aid] = {v, hi.count(aid) ? hi.at(aid) : v};
            appui_lohi = &appui_tmp;
            auto rp = surch_reac_priv.find(id);
            auto se = surch_envelopes.find(id);
            if (rp != surch_reac_priv.end() && rp->second >= 0 && se != surch_envelopes.end()) {
              static const char* const kR[6] = {"Fx", "Fy", "Fz", "Mx", "My", "Mz"};
              for (const SurchEnvRow& row : se->second.reactions)
                for (auto& [aid, b] : appui_tmp)
                  if (appui_print.count(aid) && appui_print.at(aid).node == row.id) {
                    for (int c = 0; c < 6; ++c) {
                      b.first(c) = row.lo[static_cast<std::size_t>(c)];
                      b.second(c) = row.hi[static_cast<std::size_t>(c)];
                    }
                  }
              appui_head = " ==> Resultats concomitants des extrema de la reaction " +
                           std::string(kR[std::clamp(rp->second, 0, 5)]);
            }
          }
          nodes_unstudied = 1;
          if (auto sh = surch_heads.find(id); sh != surch_heads.end()) {
            surch_head = {sh->second.effort, sh->second.depla};
            surch_swap = sh->second.effort_swap;
          }
          edit_families_ = families_of("SURCH", id);
          legacy_block(kLegacyLabel.at("SURCH"), id, t != surch_titles.end() ? t->second : std::string(),
                    e.lo.value, &e.hi.value);
          nodes_unstudied = 0;
          surch_head = {};
          surch_swap = false;
          appui_head.clear();
          env_contr = nullptr;
          env_contrg = nullptr;
          contrg_cst = true;
          appui_lohi = nullptr;
          any = true;
          continue;
        }
        edit_families_ = families_of("SURCH", id);
        tabulate(e.hi.value, "SURCH " + std::to_string(id) + " MAX", nullptr);
        tabulate(e.lo.value, "SURCH " + std::to_string(id) + " MIN", nullptr);
        any = true;
      }
      continue;
    }
    const std::map<Id, CaseResult>* m = nullptr;
    if (kind == "CHARG") m = &store_.charg;
    else if (kind == "COMB") m = &store_.comb;
    else if (kind == "ETAT") m = &store_.etat;
    else if (kind == "PHASAGE") m = &store_.phasage;
    else if (kind == "SPECTRE") m = &store_.spectre;
    else if (kind == "INCENDIE") m = &store_.incendie;
    if (!m) continue;
    std::vector<Id> ids = ids_in;
    if (ids.empty())
      for (auto& [id, r] : *m) ids.push_back(id);
    for (Id id : ids) {
      auto it = m->find(id);
      if (it == m->end()) {
        warn("RESU — " + kind + " " + std::to_string(id) + " non calcule");
        continue;
      }
      const std::vector<PseBarSoil>* soil = nullptr;
      auto ps = pse_soil.find(id);
      if (kind == "CHARG" && ps != pse_soil.end()) soil = &ps->second;
      if (legacy_ed && kLegacyLabel.count(kind)) {
        use_cara_of(kind, id);
        auto ct = cable_tables.find({kind, id});
        cable_tabs = ct != cable_tables.end() ? &ct->second : nullptr;
        cable_var = kind != "CHARG";
        appui_single(it->second, kind, id);
        legacy_soil = soil;
        edit_families_ = families_of(kind, id);
        legacy_block(kLegacyLabel.at(kind), id, legacy_title(it->second.name, kind, id), it->second, nullptr);
        legacy_soil = nullptr;
        cable_tabs = nullptr;
        appui_lohi = nullptr;
      }
      else
      {
        edit_families_ = families_of(kind, id);
        tabulate(it->second, kind + " " + std::to_string(id), soil);
      }
      any = true;
    }
  }
  if (!any && req.kinds.empty()) {
    for (auto& [id, r] : store_.charg) {
      const std::vector<PseBarSoil>* soil = nullptr;
      auto ps = pse_soil.find(id);
      if (ps != pse_soil.end()) soil = &ps->second;
      if (legacy_ed) {
        use_cara_of("CHARG", id);
        auto ct = cable_tables.find({"CHARG", id});
        cable_tabs = ct != cable_tables.end() ? &ct->second : nullptr;
        cable_var = false;
        appui_single(r, "CHARG", id);
        legacy_soil = soil;
        edit_families_ = families_of("CHARG", id);
        legacy_block(kLegacyLabel.at("CHARG"), id, legacy_title(r.name, "CHARG", id), r, nullptr);
        legacy_soil = nullptr;
        cable_tabs = nullptr;
        appui_lohi = nullptr;
      }
      else
      {
        edit_families_ = families_of("CHARG", id);
        tabulate(r, "CHARG " + std::to_string(id), soil);
      }
    }
  }
  if (legacy_blocks) o.line("");
}

constexpr double kLegacyDefaultGDyn = 9.81;

void LegacyRuntime::build_model() {
  if (built_) return;
  Model m;
  m.bar_rotary_inertia = false;
  for (Id n : node_order_) m.nodes.push_back({n, nodes_.at(n)});

  std::map<CaraProps, Id> sec_ids;
  std::map<ConsProps, Id> mat_ids;
  for (Id bid : bar_order_) {
    if (selective_activation_ && !active_bars_.count(bid)) continue;
    const RawBar& rb = bars_.at(bid);
    require(cara_.count(bid), "barre " + std::to_string(bid) + " sans CARA");
    require(cons_.count(bid), "barre " + std::to_string(bid) + " sans CONS");
    const CaraProps& cp = cara_.at(bid);
    ConsProps mp = cons_.at(bid);
    if (mp.mat != 0) {
      auto mt = mat_props_.find(mp.mat);
      require(mt != mat_props_.end(),
              "barre " + std::to_string(bid) + " — MAT " + std::to_string(mp.mat) +
                  " non defini (bloc MAT/MATERIAU requis avant CONS)");
      const ConsProps& src = mt->second;
      if (mp.E == 0) mp.E = src.E;
      if (mp.ro == 0) mp.ro = src.ro;
      if (mp.alpha == 0) mp.alpha = src.alpha;
      if (mp.g_dyn == 0) mp.g_dyn = src.g_dyn;
      if (mp.nu == 0 && src.nu != 0) mp.nu = src.nu;
      if (mp.amortissement == 0) mp.amortissement = src.amortissement;
    }
    require(mp.E > 0, "barre " + std::to_string(bid) + " — module E non defini");
    if (!sec_ids.count(cp)) {
      Section s;
      s.name = "CARA" + std::to_string(sec_ids.size() + 1);
      s.shape = ShapeGeneric{};
      s.props.A = cp.sx > 0 || option_ != 1 ? cp.sx : 1.0;
      s.props.Avy = cp.sy;
      s.props.Avz = cp.sz;
      s.props.Iz = cp.iz > 0 ? cp.iz : cp.iy;
      s.props.Iy = cp.iy > 0 ? cp.iy : cp.iz;
      s.props.J = cp.ix > 0 ? cp.ix : std::max(s.props.Iy, s.props.Iz);
      s.props.Ip = cp.ipol;
      s.props.ysc = cp.exty;
      s.props.zsc = cp.extz;
      if (cp.vy > 0 || cp.wy > 0 || cp.vz > 0 || cp.wz > 0)
        for (double y : {cp.vy, -cp.wy})
          for (double z : {cp.vz, -cp.wz}) {
            StressPoint sp;
            sp.y = y;
            sp.z = z;
            s.stress_points.push_back(sp);
          }
      sec_ids[cp] = m.add_section(s);
    }
    if (!mat_ids.count(mp)) {
      Material mt;
      mt.name = "CONS" + std::to_string(mat_ids.size() + 1);
      mt.E = mp.E;
      mt.nu = mp.nu;
      const double gd = mp.g_dyn > 0 ? mp.g_dyn : kLegacyDefaultGDyn;
      mt.rho = mp.ro / gd;
      mt.alpha = mp.alpha;
      mat_ids[mp] = m.add_material(mt);
    }
    Bar b;
    b.id = bid;
    b.ni = rb.n1;
    b.nj = rb.n2;
    b.material = mat_ids[mp];
    b.section = sec_ids[cp];
    if (exc_.count(bid)) b.ecc = exc_.at(bid);
    if (art_.count(bid)) b.releases = art_.at(bid);
    if (beta_.count(bid)) b.roll = beta_.at(bid);
    m.bars.push_back(b);
  }

  std::array<bool, 6> auto_block{};
  if (option_ == 0) auto_block = {false, false, true, true, true, false};
  else if (option_ == 1) auto_block = {true, true, false, false, false, true};
  std::vector<Id> support_order;
  std::map<Id, Support> merged;
  for (Id aid : appui_order_) {
    if (selective_activation_ && !active_appuis_.count(aid)) continue;
    const SupportDef& s = appui_.at(aid);
    std::array<bool, 6> fix = auto_block;
    for (int c = 0; c < 6; ++c)
      fix[static_cast<std::size_t>(c)] =
          fix[static_cast<std::size_t>(c)] || s.fix[static_cast<std::size_t>(c)];
    const std::optional<Mat6> k6 = support_spring6(s);
    bool any = false;
    for (bool f : fix) any |= f;
    for (double k : s.spring) any |= (k != 0);
    if (k6 && k6->squaredNorm() > 0) any = true;
    if (!any) continue;
    if (!merged.count(s.node)) {
      support_order.push_back(s.node);
      merged[s.node].node = s.node;
    }
    Support& sup = merged[s.node];
    for (int c = 0; c < 6; ++c) {
      sup.fixed[static_cast<std::size_t>(c)] =
          sup.fixed[static_cast<std::size_t>(c)] || fix[static_cast<std::size_t>(c)];
      sup.spring[static_cast<std::size_t>(c)] += s.spring[static_cast<std::size_t>(c)];
    }
    if (k6 && k6->squaredNorm() > 0) {
      require(!sup.spring6 || sup.rot == s.rot,
              "noeud " + std::to_string(s.node) +
                  " — deux appuis elastiques de rotations ROT differentes ne sont pas cumulables");
      sup.spring6 = sup.spring6 ? Mat6(*sup.spring6 + *k6) : *k6;
      sup.rot = s.rot;
    }
    if (s.decol != 0) {
      if (s.decol_axis >= 0) {
        sup.decol_axis = s.decol_axis;
        sup.decol_sign = s.decol;
      } else {
        for (int c = 0; c < 6; ++c)
          if (s.fix[static_cast<std::size_t>(c)])
            sup.oneside[static_cast<std::size_t>(c)] = s.decol;
      }
    }
  }
  for (Id nid : support_order) m.supports.push_back(merged.at(nid));
  if (option_ != 2) {
    for (const Node& n : m.nodes) {
      if (merged.count(n.id)) continue;
      m.add_support(n.id, auto_block, {});
      m.supports.back().implicit = true;
    }
  }
  for (const NodalMass& nm : masse_.nodal) {
    if (!nodes_.count(nm.node)) {
      warn("MASSE PROPRE — noeud " + std::to_string(nm.node) + " inconnu, ignore");
      continue;
    }
    m.nodal_masses.push_back(nm);
  }
  m.bar_mass_selective = masse_.selective;
  std::unordered_map<Id, std::size_t> bar_pos;
  for (std::size_t k = 0; k < m.bars.size(); ++k) bar_pos.emplace(m.bars[k].id, k);
  for (const BarMass& bm : masse_.bars) {
    const bool active = bar_pos.count(bm.bar) > 0;
    if (!active) continue;
    m.bar_masses.push_back(bm);
  }

  for (const auto& [bid, d] : cara_var_) {
    const bool active = bar_pos.count(bid) > 0;
    if (!active) continue;
    require(d.has_or && d.has_ex,
            "CARA VAR barre " + std::to_string(bid) + " — stations OR et EX requises");
    require(d.law != TaperLaw::Para || d.has_mi,
            "CARA VAR PARA barre " + std::to_string(bid) + " — station MI requise");
    TaperedVar var;
    var.law = d.law;
    var.orig = cara_to_props(d.orig);
    var.mid = cara_to_props(d.mid);
    var.ext = cara_to_props(d.ext);
    if (option_ == 1 && (var.orig.A > 0 || var.ext.A > 0 || (d.law == TaperLaw::Para && var.mid.A > 0)))
      warn("CARA VAR barre " + std::to_string(bid) + " — SX en GRILL : keta applique la variation "
           "de IX et IY ; l'original l'abandonne (IX, IY de l'origine sur toute la barre) quand SX est donne");
    if (option_ == 1 && var.orig.A <= 0 && var.ext.A <= 0 && var.mid.A <= 0) {
      var.orig.A = var.ext.A = 1.0;
      if (d.law == TaperLaw::Para) var.mid.A = 1.0;
    }
    install_tapered(m, bid, var);
  }

  bef_bars_.clear();
  for (const auto& [bid, bs] : soil_zones_) {
    const auto pos = bar_pos.find(bid);
    if (pos == bar_pos.end() || bs.zones.empty()) continue;
    const auto it = m.bars.begin() + static_cast<std::ptrdiff_t>(pos->second);
    std::string why;
    if (m.tapered.count(bid)) why = "CARA VAR";
    for (bool r : it->releases)
      if (r) why = "liberation";
    if (!why.empty()) {
      warn("CARA PSE barre " + std::to_string(bid) + " (" + why +
           ") — lit de Hermite par zones au lieu de l'element exact sur sol elastique");
      continue;
    }
    std::vector<BefZone> zs;
    for (const SoilZone& z : bs.zones) zs.push_back({z.xl_end, z.kfx, z.kfy, z.kfz, z.kmx});
    install_bef(m, bid, zs);
    bef_bars_.insert(bid);
  }

  m.validate();
  model_ = std::move(m);
  built_ = true;
}

std::vector<Load> LegacyRuntime::self_weight_loads(const std::vector<Id>& list, const Vec3& dir) {
  std::vector<Load> out;
  const std::vector<Id> active = all_bar_ids();
  if (list.empty() || std::set<Id>(list.begin(), list.end()) ==
                          std::set<Id>(active.begin(), active.end())) {
    out.push_back(Load::self_weight(dir * opt_.gravity));
    return out;
  }
  for (Id b : list) {
    require(cara_.count(b) && cons_.count(b),
            "POIDS PROPRE — CARA/CONS manquants pour la barre " + std::to_string(b));
    Load l = Load::self_weight(dir * opt_.gravity);
    l.bar = b;
    out.push_back(l);
  }
  return out;
}

Model& LegacyRuntime::snapshot() {
  build_model();
  return model_;
}

std::optional<Mat6> LegacyRuntime::support_spring6(const SupportDef& s) const {
  if (s.spring_lt.empty()) return std::nullopt;
  const bool plane = option_ != 2;
  Mat6 kk = s.spring_di ? spring_from_diagonal(s.spring_lt, plane) : spring_from_lower_triangle(s.spring_lt, plane);
  if (option_ == 1) kk = to_grill_frame(kk);
  return kk;
}

Model LegacyRuntime::snapshot_exact_bars(const std::set<Id>& bars) {
  const unsigned long gen = description_gen_;
  const std::set<Id> saved = active_bars_;
  const bool saved_sel = selective_activation_;
  active_bars_.clear();
  for (Id b : bars)
    if (bars_.count(b)) active_bars_.insert(b);
  selective_activation_ = true;
  invalidate();
  build_model();
  Model m = model_;
  active_bars_ = saved;
  selective_activation_ = saved_sel;
  invalidate();
  build_model();
  description_gen_ = gen;
  return m;
}

std::vector<Load> LegacyRuntime::lower_loads(const std::vector<Load>& loads, const Model* target,
                                             bool say) {
  build_model();
  const Model& tm = target ? *target : model_;
  auto gdyn = [&](Id bid) {
    ConsProps cp = cons_.at(bid);
    if (cp.g_dyn == 0 && cp.mat != 0 && mat_props_.count(cp.mat)) cp.g_dyn = mat_props_.at(cp.mat).g_dyn;
    return cp.g_dyn > 0 ? cp.g_dyn : kLegacyDefaultGDyn;
  };
  std::set<double> gds;
  for (const Bar& b : tm.bars) gds.insert(gdyn(b.id));
  {
    auto ro_of = [&](Id bid) {
      ConsProps cp = cons_.count(bid) ? cons_.at(bid) : ConsProps{};
      if (cp.ro == 0 && cp.mat != 0 && mat_props_.count(cp.mat)) cp.ro = mat_props_.at(cp.mat).ro;
      return cp.ro;
    };
    std::set<Id> said;
    for (const Load& l : loads) {
      if (l.kind != Load::Kind::SelfWeight) continue;
      std::vector<Id> on;
      if (l.bar != 0) on.push_back(l.bar);
      else
        for (const Bar& b : tm.bars) on.push_back(b.id);
      for (Id b : on)
        if (say && ro_of(b) <= 0 && said.insert(b).second)
          warn("barre : " + std::to_string(b) + " valeur du poids volumique negatif ou nul");
    }
  }
  std::vector<Load> out;
  out.reserve(loads.size());
  std::set<Id> present;
  for (const Bar& b : tm.bars) present.insert(b.id);
  for (const Load& l : loads) {
    const bool on_bar = l.bar != 0 && l.kind != Load::Kind::NodalForce &&
                        l.kind != Load::Kind::SupportDisp;
    if (on_bar && !present.count(l.bar)) continue;
    if (l.kind != Load::Kind::SelfWeight) {
      out.push_back(l);
      continue;
    }
    if (l.bar != 0) {
      const Id b = l.bar;
      ConsProps cp = cons_.at(b);
      if (cp.ro == 0 && cp.mat != 0 && mat_props_.count(cp.mat)) cp.ro = mat_props_.at(cp.mat).ro;
      auto v = cara_var_.find(b);
      if (v != cara_var_.end() && v->second.has_or && v->second.has_ex) {
        TaperedVar var;
        var.law = v->second.law;
        var.orig = cara_to_props(v->second.orig);
        var.mid = cara_to_props(v->second.mid);
        var.ext = cara_to_props(v->second.ext);
        out.push_back(Load::linear(b, l.g * (cp.ro * tapered_props_at(var, 0.0).A),
                                   l.g * (cp.ro * tapered_props_at(var, 1.0).A), LoadFrame::Global));
        continue;
      }
      out.push_back(Load::udl(b, l.g * (cp.ro * cara_.at(b).sx), LoadFrame::Global));
      continue;
    }
    if (gds.size() <= 1) {
      Load w = l;
      w.g *= gds.empty() ? 1.0 : *gds.begin();
      out.push_back(w);
      continue;
    }
    for (const Bar& b : tm.bars) {
      require(!tm.tapered.count(b.id),
              "POIDS PROPRE — barre CARA VAR " + std::to_string(b.id) +
                  " dans un modele dont les materiaux ont des G_DYN differents (non tenu)");
      const double rhoA = tm.material(b.material).rho * gdyn(b.id) * tm.section(b.section).props.A;
      out.push_back(Load::udl(b.id, rhoA * l.g, LoadFrame::Global));
    }
  }
  return out;
}

namespace {

bool line_command(const std::string& c) {
  return c == "ART" || c == "BETA" || c == "ACTIVER" || c == "DESACTIVER";
}

Statement prefixed(const char* word, const Statement& st) {
  Statement out;
  Tok t{word, false};
  t.line = st.empty() ? 0 : st[0].line;
  out.push_back(t);
  out.insert(out.end(), st.begin(), st.end());
  return out;
}

bool top_command(const std::string& kw) {
  static const std::set<std::string> k = {
      "OPTION", "TITRE", "NOEUD", "GENER", "BARRE", "APPUI", "EXC", "ART", "BETA", "CARA", "CONS",
      "CHARG", "COMB", "ETUDE", "CONTRG", "ENV", "MASSE", "ACTIVER", "DESACTIVER", "EXEC", "GET",
      "SORTIE", "MESSAGE", "PAGINATION", "ENREGISTRER", "PROJET", "LISTER", "RESU", "QUITTER",
      "QUIT", "FIN", "MAT", "MATERIAU", "PARA_STRUCTURE", "MX_ETUDE", "PREC", "CABLE", "TABLIER",
      "SURCH", "EUROCODE", "ALG", "AL", "CONV", "CONVOI", "PHASAGE", "AMORTISSEMENT", "SPECTRE",
      "ACCELEROGRAMME", "ACCELEROGRAM", "DYNAMIQUE", "EXPOSITION", "SECTION", "ACIER", "ARMATURE",
      "FEU", "INCENDIE", "ANALYSE", "DESS", "LONG", "LONGUEUR", "SEP_LISTE", "ERREUR", "LG_CHAINE",
      "LG_LISTE", "FIN_PARA", "PARA_DESS", "SYSTEME", "DETRUIRE", "FERMER", "PAUSE"};
  return k.count(kw) > 0;
}

bool keyword_after_list(const std::string& cmd) {
  return cmd == "CARA" || cmd == "CONS" || cmd == "APPUI" || cmd == "ART" || cmd == "EXC" ||
         cmd == "CONTRG";
}

std::string fmt_values(const std::vector<std::string>& v) {
  std::string out;
  for (const std::string& s : v) out += " " + s;
  return out;
}

}

void LegacyRuntime::execute(const Statement& in) {
  if (finished || in.empty()) return;
  line_ = read_line_ = in[0].line;
  if (!open_.cmd && domain_block) {
    const std::string b = domain_block();
    if (!b.empty() && !command_syntax(b)) {
      dispatch(in);
      return;
    }
  }
  if (keyword_of(in[0]) == "GET") {
    flush_pending();
    const Mode saved = mode_;
    mode_ = Mode::Top;
    dispatch(in);
    mode_ = saved;
    return;
  }
  Statement st = in;
  while (!st.empty() && !finished) {
    if (open_.cmd) {
      OpenBlock trial = open_;
      const Accept a = block_accepts(trial, st);
      if (a != Accept::No) {
        Statement rest;
        if (open_.cmd->stream) {
          const std::size_t e = stream_end(*open_.cmd, st);
          if (e < st.size()) {
            rest.assign(st.begin() + static_cast<long>(e), st.end());
            st.resize(e);
          }
        }
        const std::string sub_before = open_.sub;
        open_ = trial;
        if (a == Accept::Continue && !pending_.empty()) {
          pending_.insert(pending_.end(), st.begin(), st.end());
        } else {
          flush_pending();
          if (!open_.cmd) {
            if (!rest.empty()) st.insert(st.end(), rest.begin(), rest.end());
            continue;
          }
          if (open_.cmd->name == "CARA" && !sub_before.empty() && open_.sub != sub_before) {
            Tok f{"FIN", false};
            dispatch({f});
            mode_ = Mode::Cara;
          }
          pending_ = st;
          pending_sub_ = a == Accept::SubList ? open_.sub : std::string();
        }
        if (rest.empty()) return;
        close_block();
        st = rest;
        continue;
      }
      close_block();
    }
    top_level(st);
    return;
  }
}

void LegacyRuntime::top_level(Statement st) {
  while (!st.empty() && !finished) {
    const std::string kw = keyword_of(st[0]);
    if (kw == "FIN") {
      st.erase(st.begin());
      continue;
    }
    if (kw.empty() || !top_command(kw)) {
      misplaced(st);
      return;
    }
    if (kw == "EXEC") {
      if (st.size() == 1) return;
      require(!error_flag_, "des erreurs ont ete generees : arret avant le calcul (" +
                                first_error() + ")");
    }
    const CommandSyntax* c = command_syntax(kw);
    if (kw == "CARA" && st.size() > 1 && keyword_of(st[1]) == "FEU") c = nullptr;
    if (!c || !c->block || (c->block_if_alone && st.size() > 1)) {
      dispatch(st);
      return;
    }
    const std::size_t h = header_length(*c, st);
    Statement head(st.begin(), st.begin() + static_cast<long>(h));
    Statement rest(st.begin() + static_cast<long>(h), st.end());
    if (c->header == CommandSyntax::Header::NumberTitleLine && !rest.empty()) {
      if (c->header_message.empty()) {
        st = rest;
        continue;
      }
      std::string m = c->header_message;
      const std::string n = h > 1 && !st[1].str && is_legacy_number(st[1].s) ? st[1].s : "1";
      if (auto p = m.find("%n"); p != std::string::npos) m.replace(p, 2, n);
      error(m);
      return;
    }
    open_ = OpenBlock{};
    open_.cmd = c;
    if (!line_command(c->name)) dispatch(head);
    if (rest.empty()) return;
    execute(rest);
    return;
  }
}

void LegacyRuntime::misplaced(const Statement& st) {
  std::vector<std::string> nums;
  auto flush_nums = [&] {
    if (nums.empty()) return;
    error("variable mal placee");
    error("variables mal placees :" + fmt_values(nums));
    nums.clear();
  };
  for (std::size_t i = 0; i < st.size(); ++i) {
    const Tok& t = st[i];
    if (!t.str && t.s == ",") continue;
    if (!t.str && is_legacy_number(t.s)) {
      nums.push_back(t.s);
      continue;
    }
    const std::string kw = keyword_of(t);
    if (!kw.empty() && kw != "FIN" && top_command(kw) && i > 0) {
      flush_nums();
      top_level(Statement(st.begin() + static_cast<long>(i), st.end()));
      return;
    }
    if (kw == "FIN") continue;
    if (!t.str) {
      const unsigned char c0 = static_cast<unsigned char>(t.s[0]);
      if (!std::isalnum(c0) && c0 != '_' && c0 != '$') continue;
    }
    if (t.str) {
      error("chaine de caractere mal place");
      error("chaine de caracteres mal placee : " + t.s);
    } else if (kw.empty()) {
      error("terme inconnu");
      error("mot inconnu : " + (t.raw.empty() ? t.s : t.raw));
    } else {
      error("mot clef mal place");
      error("mot cle mal place : " + (t.raw.empty() ? t.s : t.raw));
    }
  }
  flush_nums();
}

bool LegacyRuntime::number_after_list(const Statement& st) const {
  if (!open_.cmd || !open_.sub.empty() || !keyword_after_list(open_.cmd->name) || st.empty() ||
      !starts_list(st[0]))
    return false;
  if (open_.cmd->name == "APPUI" && appui_el_open_) return false;
  std::size_t i = 1;
  while (i + 1 < st.size()) {
    const std::string k = keyword_of(st[i]);
    if (st[i].s != "," && k != "A" && k != "PAS") break;
    i += 2;
  }
  return i < st.size() && !st[i].str && is_legacy_number(st[i].s);
}

void LegacyRuntime::flush_pending() {
  if (pending_.empty()) return;
  Statement st = std::move(pending_);
  pending_.clear();
  const std::string sub = pending_sub_;
  pending_sub_.clear();
  if (!open_.cmd) return;
  const CommandSyntax& c = *open_.cmd;
  struct LineScope {
    int& slot;
    int saved;
    ~LineScope() { slot = saved; }
  } scope{line_, line_};
  if (st[0].line > 0) line_ = st[0].line;
  if (foreign_word(open_, st) < st.size() || number_after_list(st)) {
    error(syntax_message(open_, st));
    return;
  }
  if (!sub.empty()) {
    Statement full = prefixed(sub.c_str(), st);
    if (sub == "POIDS") {
      Tok p{"PROPRE", false};
      p.line = full[0].line;
      full.insert(full.begin() + 1, p);
    }
    st = std::move(full);
  }
  if (line_command(c.name)) {
    const Mode saved = mode_;
    mode_ = Mode::Top;
    dispatch(prefixed(c.name.c_str(), st));
    mode_ = saved;
    return;
  }
  if (c.name == "CARA" && open_.sub.empty()) {
    for (const Tok& t : st)
      if (keyword_of(t) == "SECTION" || keyword_of(t) == "ARMATURE") {
        mode_ = Mode::Top;
        dispatch(prefixed("CARA", st));
        mode_ = Mode::Cara;
        return;
      }
    if (keyword_of(st[0]) != "CTE") mode_ = Mode::Cara;
  }
  if (c.name == "CARA" && !open_.sub.empty() && open_.sub == keyword_of(st[0])) {
    mode_ = Mode::Top;
    cmd_cara(prefixed("CARA", st));
    return;
  }
  if (c.name == "CHARG" && open_charg_) mode_ = Mode::Charg;
  dispatch(st);
  if (block_failed_) close_block();
}

void LegacyRuntime::close_block() {
  if (!open_.cmd) return;
  flush_pending();
  if (!open_.cmd) return;
  const CommandSyntax* c = open_.cmd;
  open_ = OpenBlock{};
  if (line_command(c->name)) return;
  Tok f{"FIN", false};
  dispatch({f});
  mode_ = Mode::Top;
}

void LegacyRuntime::end_of_input() {
  if (!finished) close_block();
  require(!error_flag_, "des erreurs ont ete generees (" + first_error() + ")");
}

std::string LegacyRuntime::first_error() const {
  for (std::size_t k = 0; k < warnings_.size(); ++k)
    if (is_error(k)) {
      std::string m = warnings_[k];
      if (k + 1 < warnings_.size() && is_error(k + 1) && message_line(k + 1) == message_line(k) &&
          (m == "mot clef mal place" || m == "terme inconnu" || m == "variable mal placee" ||
           m == "chaine de caractere mal place"))
        m = warnings_[k + 1];
      return (message_line(k) > 0 ? "ligne " + std::to_string(message_line(k)) + " : " : std::string()) + m;
    }
  return "";
}

void LegacyRuntime::dispatch(const Statement& st) {
  if (finished || st.empty()) return;
  struct LineScope {
    int& slot;
    int saved;
    ~LineScope() { slot = saved; }
  } scope{line_, line_};
  if (st[0].line > 0) line_ = st[0].line;
  try {
    dispatch_routed(st);
  } catch (...) {
    if (failed_line_ == 0) failed_line_ = line_;
    throw;
  }
}

void LegacyRuntime::dispatch_routed(const Statement& st) {
  std::string head = st[0].str ? "" : upper(st[0].s);
  if (head == "CHARGE") head = "CHARG";
  if (head == "TOUTES") head = "TOUT";

  if (mode_ == Mode::Nodes || mode_ == Mode::Bars) {
    if (is_uid_tok(st[0]) || head == "TOUT") {
      Statement full;
      full.push_back({mode_ == Mode::Nodes ? "NOEUD" : "BARRE", false});
      for (const Tok& t : st) full.push_back(t);
      if (mode_ == Mode::Nodes) cmd_noeud(full);
      else cmd_barre(full);
      return;
    }
    mode_ = Mode::Top;
  }
  if (mode_ == Mode::Charg || mode_ == Mode::ChargBars || mode_ == Mode::ChargNodes ||
      mode_ == Mode::ChargDefor || mode_ == Mode::ChargTemp || mode_ == Mode::ChargAppui) {
    if (mode_ != Mode::Charg && !is_uid_tok(st[0]) && head != "TOUT") {
      if (head == "NOEUD" && st.size() == 1) {
        mode_ = Mode::ChargNodes;
        return;
      }
      if (head == "BARRE" && st.size() == 1) {
        mode_ = Mode::ChargBars;
        return;
      }
      mode_ = Mode::Charg;
    }
    charg_stmt(st);
    return;
  }
  if (mode_ == Mode::Comb) {
    comb_stmt(st);
    return;
  }
  if (mode_ == Mode::Etude) {
    etude_stmt(st);
    return;
  }
  if (mode_ == Mode::Cara) {
    cara_stmt(st);
    return;
  }
  if (mode_ == Mode::Exc) {
    if (is_uid_tok(st[0]) || (!st[0].str && (upper(st[0].s) == "TOUT" ||
                                             upper(st[0].s) == "TOUTES"))) {
      Statement full;
      full.push_back({"EXC", false});
      for (const Tok& t : st) full.push_back(t);
      Mode saved = mode_;
      mode_ = Mode::Top;
      cmd_exc(full);
      mode_ = saved;
      return;
    }
    mode_ = Mode::Top;
    return;
  }
  if (mode_ == Mode::Cons) {
    cons_stmt(st);
    return;
  }
  if (mode_ == Mode::Appui) {
    appui_stmt(st);
    return;
  }
  if (mode_ == Mode::CaraVar) {
    cara_var_stmt(st);
    return;
  }
  if (mode_ == Mode::CaraPse) {
    cara_pse_stmt(st);
    return;
  }
  if (mode_ == Mode::CaraSpecial) {
    cara_special_stmt(st);
    return;
  }
  if (mode_ == Mode::Masse) {
    masse_stmt(st);
    return;
  }
  if (mode_ == Mode::Contrg) {
    contrg_stmt(st);
    return;
  }
  if (mode_ == Mode::Env) {
    env_stmt(st);
    return;
  }
  if (mode_ == Mode::Mat) {
    mat_stmt(st);
    return;
  }
  if (mode_ == Mode::Pagination) {
    if (head == "FIN") mode_ = Mode::Top;
    return;
  }
  if (mode_ == Mode::Resu) {
    cmd_resu_line(st);
    return;
  }

  if (domain_handler && domain_handler(st)) return;

  if (!pending_block_.empty()) {
    if (head == "FIN") pending_block_.clear();
    return;
  }

  if (head == "OPTION") {
    std::string o = st.size() > 1 ? upper(st[1].s) : "SPATIALE";
    option_ = o == "PLANE" ? 0 : (o == "GRILL" ? 1 : 2);
    invalidate();
  } else if (head == "TITRE") {
    if (st.size() > 2 || (st.size() == 2 && !st[1].str))
      error("definition de noeuds, erreur de syntaxe");
    else
      title_ = st.size() > 1 ? st[1].s : "";
  } else if (head == "NOEUD") cmd_noeud(st);
  else if (head == "GENER") cmd_gener(st);
  else if (head == "BARRE") cmd_barre(st);
  else if (head == "APPUI") cmd_appui(st);
  else if (head == "EXC") cmd_exc(st);
  else if (head == "ART") cmd_art(st);
  else if (head == "BETA") cmd_beta(st);
  else if (head == "CARA") cmd_cara(st);
  else if (head == "CONS") cmd_cons(st);
  else if (head == "CHARG") cmd_charg_open(st);
  else if (head == "COMB") cmd_comb(st);
  else if (head == "ETUDE") cmd_etude(st);
  else if (head == "CONTRG") cmd_contrg(st);
  else if (head == "ENV") cmd_env(st);
  else if (head == "MASSE") cmd_masse(st);
  else if (head == "ACTIVER") cmd_activer(st, true);
  else if (head == "DESACTIVER") cmd_activer(st, false);
  else if (head == "EXEC") {
    cmd_exec(st);
    release_free_memory();
  }
  else if (head == "GET") cmd_get(st);
  else if (head == "SORTIE") cmd_sortie(st);
  else if (head == "MESSAGE") {
    std::string lvl = st.size() > 1 ? upper(st[1].s) : "TOUT";
    out_.message_level = lvl == "AUCUN" ? 0 : (lvl == "REDUIT" ? 1 : 2);
  } else if (head == "PAGINATION") {
    mode_ = Mode::Pagination;
  } else if (head == "ENREGISTRER") cmd_projet(st, true);
  else if (head == "PROJET") cmd_projet(st, false);
  else if (head == "LISTER") cmd_lister(st);
  else if (head == "RESU") {
    resu_req_.clear();
    mode_ = Mode::Resu;
    if (st.size() > 1) {
      Statement rest(st.begin() + 1, st.end());
      cmd_resu_line(rest);
    }
  } else if (head == "QUITTER" || head == "QUIT") {
    finished = true;
  } else if (head == "FIN") {
    mode_ = Mode::Top;
  } else if (head == "MAT" || head == "MATERIAU") {
    require(st.size() >= 2 && is_uid_tok(st[1]), "MAT i ('titre')");
    open_mat_ = static_cast<int>(num(st, 1));
    mat_props_[open_mat_] = ConsProps{};
    mode_ = Mode::Mat;
  } else if (head == "PARA_STRUCTURE" || head == "MX_ETUDE") {
  } else if (head == "PREC" || head == "CABLE" || head == "TABLIER" || head == "SURCH" ||
             head == "EUROCODE" || head == "ALG" || head == "CONV" || head == "CONVOI" ||
             head == "PHASAGE" || head == "AMORTISSEMENT" || head == "SPECTRE" ||
             head == "ACCELEROGRAMME" || head == "ACCELEROGRAM" || head == "DYNAMIQUE" ||
             head == "EXPOSITION" || head == "SECTION" || head == "ACIER" ||
             head == "ARMATURE" || head == "FEU" || head == "INCENDIE" ||
             head == "ANALYSE" || head == "DESS") {
    warn(head + " — famille reconnue, cablage moteur a l'integration");
    pending_block_ = head;
  } else {
    warn("instruction '" + st[0].s + "' non reconnue");
  }
}

LegacySession::LegacySession(const LegacyOptions& opt) {
  runtime = std::make_unique<LegacyRuntime>(env, opt);
  interp = std::make_unique<Interp>(env, [this](const Statement& st) {
    const Interp::Where at = interp->where();
    last_where = at;
    if (on_statement) on_statement(st, at, false);
    runtime->execute(st);
    for (std::size_t k = warning_where.size(); k < runtime->warnings().size(); ++k)
      warning_where.push_back(
          {at.file, runtime->message_line(k) > 0 ? runtime->message_line(k) : at.line});
    if (on_statement) on_statement(st, at, true);
  });
  interp->set_echo([this](const std::string& l) { runtime->output().line(l); });
  interp->set_warn([this](const std::string& w) { runtime->warn(w); });
  interp->set_error([this](int line, const std::string& m) {
    const int at = runtime->line_;
    runtime->line_ = line;
    runtime->error(m);
    runtime->line_ = at;
  });
  if (opt.files_latin1) interp->set_read_filter(latin1_to_utf8_if_needed);
  install_legacy_domains(*runtime);
}

Interp::Where LegacySession::failure_where() const {
  const std::vector<Interp::Where>& e = interp->error_where();
  Interp::Where w = e.empty() ? Interp::Where{} : e[0];
  if (runtime->failed_line_ > 0) w.line = runtime->failed_line_;
  return w;
}

Interp::Where LegacySession::after_end(std::size_t k) const {
  const int line = runtime->message_line(k);
  return {last_where.file, line > 0 ? line : last_where.line};
}

void LegacySession::run(const std::string& text, const std::string& file) {
  ToleratedMechanisms tolerated([this](const std::string& m) { runtime->warn(m); });
  if (runtime->opt_.read_ahead) {
    bool depla = false, dess = false, etude = false;
    auto has = [](const std::string& w, const char* k) { return upper(w).find(k) != std::string::npos; };
    const bool seen = interp->scan(text, [&](const Statement& st) {
      const std::string h = st[0].str ? std::string() : upper(st[0].s);
      if (etude) {
        if (h == "FIN") {
          etude = false;
          return;
        }
        const bool line = h == "EFFORT" || h == "DEPLA" || h == "TOUT" || h == "TOUTES" ||
                          (!h.empty() && std::isdigit(static_cast<unsigned char>(h[0])));
        if (line) return;
        etude = false;
      }
      if (h == "ETUDE") {
        etude = true;
        return;
      }
      for (const Tok& k : st) {
        if (k.str) continue;
        for (const std::string* w : {&k.s, &k.raw}) {
          if (has(*w, "DESS")) dess = true;
          if (has(*w, "DEPLA") || has(*w, "DISPLA") || has(*w, "PRESS")) depla = true;
        }
      }
    });
    runtime->surch_sweep_read = !seen || dess;
    runtime->surch_depla_read = !seen || dess || depla;
  }
  try {
    interp->run(text, file);
    runtime->end_of_input();
    for (std::size_t k = warning_where.size(); k < runtime->warnings().size(); ++k)
      warning_where.push_back(after_end(k));
  } catch (...) {
    const Interp::Where failed = failure_where();
    const bool none = failed.line == 0 && failed.file.empty();
    for (std::size_t k = warning_where.size(); k < runtime->warnings().size(); ++k)
      warning_where.push_back(none ? after_end(k) : failed);
    throw;
  }
}

void ErreurLog::header(const std::string& deck) {
  sink_(" keta - execution du jeu " + deck + "\n" +
        "                      RAPPEL DES MESSAGES D'ERREUR\n" +
        " " + std::string(79, '-') + "\n \n");
}

void ErreurLog::step(const std::string& text) {
  sink_(" \n - " + text + " - \n \n");
  line_ = -1;
}

void ErreurLog::elapsed(double seconds) {
  char buf[64];
  std::snprintf(buf, sizeof buf, "  Temps de calcul : %.2f s\n", seconds);
  sink_(buf);
}

void ErreurLog::message(const Interp::Where& at, bool error, const std::string& text) {
  std::string out;
  if (at.file != file_ || !file_known_) {
    out += " --- Fichier : >" + at.file + "\n";
    file_ = at.file;
    file_known_ = true;
    line_ = -1;
  }
  if (at.line != line_ && at.line > 0) {
    char buf[48];
    std::snprintf(buf, sizeof buf, " --- Ligne : %5d ---\n", at.line);
    out += buf;
  }
  line_ = at.line;
  std::string m = text;
  for (char& c : m)
    if (c == '\n' || c == '\r') c = ' ';
  out += std::string(" ") + (error ? "erreur" : "attention") + " : " + m + "\n";
  sink_(out);
}

}
