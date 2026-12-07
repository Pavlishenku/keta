#include "keta/script.h"

#include "keta/catalog.h"

#include <charconv>
#include <cmath>
#include <cstdio>
#include <optional>
#include <sstream>

namespace keta {

namespace {

std::string f(double x) {
  char buf[64];
  auto r = std::to_chars(buf, buf + sizeof buf, x);
  std::string s(buf, r.ptr);
  if (s.find_first_of(".eEni") == std::string::npos) s += ".0";
  return s;
}

std::string id(Id i) { return std::to_string(i); }

std::string py_str(const std::string& s) {
  std::string out = "\"";
  for (std::size_t i = 0; i < s.size();) {
    const unsigned char c = static_cast<unsigned char>(s[i]);
    if (c < 0x80) {
      switch (c) {
        case '\\': out += "\\\\"; break;
        case '"': out += "\\\""; break;
        case '\n': out += "\\n"; break;
        case '\r': out += "\\r"; break;
        case '\t': out += "\\t"; break;
        default: out += static_cast<char>(c);
      }
      ++i;
      continue;
    }
    int len = c >= 0xF0 ? 4 : c >= 0xE0 ? 3 : c >= 0xC0 ? 2 : 1;
    std::uint32_t cp = len == 1 ? c : c & (0xFF >> (len + 1));
    bool ok = len > 1 && i + static_cast<std::size_t>(len) <= s.size();
    for (int k = 1; ok && k < len; ++k) {
      const unsigned char cc = static_cast<unsigned char>(s[i + static_cast<std::size_t>(k)]);
      ok = (cc & 0xC0) == 0x80;
      cp = (cp << 6) | (cc & 0x3F);
    }
    if (!ok) {
      cp = c;
      len = 1;
    }
    char buf[16];
    if (cp <= 0xFF)
      std::snprintf(buf, sizeof buf, "\\x%02x", static_cast<unsigned>(cp));
    else if (cp <= 0xFFFF)
      std::snprintf(buf, sizeof buf, "\\u%04x", static_cast<unsigned>(cp));
    else
      std::snprintf(buf, sizeof buf, "\\U%08x", static_cast<unsigned>(cp));
    out += buf;
    i += static_cast<std::size_t>(len);
  }
  return out + "\"";
}

const char* frame_str(LoadFrame fr) {
  switch (fr) {
    case LoadFrame::Global: return "global";
    case LoadFrame::Local: return "local";
    case LoadFrame::GlobalProjected: return "projected";
  }
  return "global";
}

std::string join(const std::vector<std::string>& v) {
  std::string s;
  for (const std::string& x : v) s += (s.empty() ? "" : ", ") + x;
  return s;
}

std::string feat(std::size_t n, const char* sing, const char* plur, const char* why) {
  return std::to_string(n) + " " + (n == 1 ? sing : plur) + " (" + why + ")";
}

bool is_bar_load(Load::Kind k) {
  return k == Load::Kind::BarUdl || k == Load::Kind::BarLinear || k == Load::Kind::BarParabolic ||
         k == Load::Kind::BarPoint;
}

std::vector<std::string> blockers(const Model& m) {
  std::vector<std::string> out;
  std::size_t n = 0;
  for (const Bar& b : m.bars) n += b.kind == BarKind::Cable;
  if (n)
    out.push_back(feat(n, "elastic-catenary cable", "elastic-catenary cables",
                       "linear analyze() rejects cables; use the separate cable_static solver"));
  if (!m.tendons.empty())
    out.push_back(feat(m.tendons.size(), "prestress tendon", "prestress tendons", "no keta Python surface"));
  n = m.slabs.size() + m.shells.size();
  for (const LoadCase& c : m.cases)
    for (const Load& l : c.loads)
      n += l.kind == Load::Kind::SurfacePressure || l.kind == Load::Kind::SurfaceThermal;
  if (n)
    out.push_back(feat(n, "facet slab / shell / surface load", "facet slabs / shells / surface loads",
                       "no keta Python surface"));
  if (!m.tapered.empty())
    out.push_back(feat(m.tapered.size(), "tapered bar", "tapered bars", "no keta Python surface"));
  n = 0;
  for (const LoadCase& c : m.cases)
    for (const Load& l : c.loads)
      n += l.kind == Load::Kind::Prestrain || l.kind == Load::Kind::PrestrainPoint ||
           l.kind == Load::Kind::PrestrainLinear || l.kind == Load::Kind::PrestrainParabolic;
  if (n) out.push_back(feat(n, "prestrain load", "prestrain loads", "no keta Python surface"));
  n = m.nodal_masses.size() + m.bar_masses.size();
  if (n) out.push_back(feat(n, "nodal / bar mass record", "nodal / bar mass records", "no keta Python surface"));
  n = 0;
  for (const Support& s : m.supports) {
    bool odd = s.rot != 0 || s.decol_axis >= 0 || s.spring6.has_value();
    for (int k : s.oneside) odd = odd || k != 0;
    n += odd;
  }
  if (n)
    out.push_back(feat(n, "rotated / unilateral / coupled support", "rotated / unilateral / coupled supports",
                       "the Python builder has rigid and diagonal-spring supports only"));
  n = 0;
  for (const Bar& b : m.bars)
    for (int k : {0, 1, 2, 3, 6, 7, 8, 9}) {
      if (b.releases[static_cast<std::size_t>(k)]) {
        ++n;
        break;
      }
    }
  if (n)
    out.push_back(feat(n, "bar with releases other than ry / rz", "bars with releases other than ry / rz",
                       "set_releases covers the bending rotations only"));
  n = 0;
  for (const Bar& b : m.bars) n += (b.ecc[0] - b.ecc[1]).squaredNorm() > 0;
  if (n)
    out.push_back(feat(n, "bar with unequal end eccentricities", "bars with unequal end eccentricities",
                       "add_beam(ecc=) offsets both ends alike"));
  n = 0;
  for (const LoadCase& c : m.cases)
    for (const Load& l : c.loads) n += is_bar_load(l.kind) && l.M.squaredNorm() > 0;
  if (n) out.push_back(feat(n, "span moment load", "span moment loads", "no keta Python surface"));

  std::vector<double> v;
  auto add3 = [&](const Vec3& x) { v.insert(v.end(), {x.x(), x.y(), x.z()}); };
  for (const Node& nd : m.nodes) add3(nd.x);
  for (const Material& x : m.materials) v.insert(v.end(), {x.E, x.nu, x.rho, x.alpha});
  for (const Section& s : m.sections) v.insert(v.end(), {s.props.A, s.props.Iy, s.props.Iz, s.props.J, s.props.Avy, s.props.Avz});
  for (const Bar& b : m.bars) {
    v.push_back(b.roll);
    add3(b.ecc[0]);
    v.insert(v.end(), {b.soil.kfx, b.soil.kfy, b.soil.kfz, b.soil.kmx});
  }
  for (const PointMass& p : m.point_masses) {
    v.push_back(p.mass);
    add3(p.inertia);
  }
  for (const Support& s : m.supports) v.insert(v.end(), s.spring.begin(), s.spring.end());
  for (const LoadCase& c : m.cases)
    for (const Load& l : c.loads) {
      add3(l.F);
      add3(l.M);
      add3(l.F2);
      add3(l.g);
      v.insert(v.end(), {l.a, l.b, l.dt, l.gy, l.gz});
      for (const auto& d : l.disp)
        if (d) v.push_back(*d);
    }
  for (const Combination& c : m.combos)
    for (const auto& t : c.terms) v.push_back(t.second);
  n = 0;
  for (double x : v) n += !std::isfinite(x);
  if (n) out.push_back(std::to_string(n) + " non-finite numeric value(s) (NaN or infinity has no faithful re-solve)");
  return out;
}

std::pair<double, double> rel_range(const Model& m, const Load& l) {
  if (l.relative) return {l.a, l.b < 0 ? 1.0 : l.b};
  const double L = m.bar_chord_length(m.bar(l.bar));
  return {L > 0 ? l.a / L : 0.0, l.b < 0 ? 1.0 : (L > 0 ? l.b / L : 1.0)};
}

std::string t3(const Vec3& w) { return "(" + f(w.x()) + ", " + f(w.y()) + ", " + f(w.z()) + ")"; }

std::string range_kw(double x1, double x2) {
  if (x1 == 0 && x2 == 1) return "";
  return ", x1=" + f(x1) + ", x2=" + f(x2);
}

void emit_load(std::ostream& s, const Model& m, const Load& l, const std::string& c) {
  switch (l.kind) {
    case Load::Kind::NodalForce: {
      std::vector<std::string> kw;
      const char* names[] = {"fx", "fy", "fz", "mx", "my", "mz"};
      for (int k = 0; k < 6; ++k) {
        const double x = k < 3 ? l.F(k) : l.M(k - 3);
        if (x != 0) kw.push_back(std::string(names[k]) + "=" + f(x));
      }
      s << c << ".point(n" << l.node << (kw.empty() ? std::string() : ", " + join(kw)) << ")\n";
      break;
    }
    case Load::Kind::BarParabolic: {
      const auto [x1, x2] = rel_range(m, l);
      s << c << ".parabolic(b" << l.bar << ", w1=" << t3(l.F) << ", wmid=" << t3(l.Fmid) << ", w2=" << t3(l.F2)
        << ", frame=" << py_str(frame_str(l.frame)) << range_kw(x1, x2) << ")\n";
      break;
    }
    case Load::Kind::BarUdl: {
      const auto [x1, x2] = rel_range(m, l);
      std::vector<std::string> kw;
      const char* names[] = {"wx", "wy", "wz"};
      for (int k = 0; k < 3; ++k)
        if (l.F(k) != 0) kw.push_back(std::string(names[k]) + "=" + f(l.F(k)));
      kw.push_back(std::string("frame=") + py_str(frame_str(l.frame)));
      s << c << ".udl(b" << l.bar << ", " << join(kw) << range_kw(x1, x2) << ")\n";
      break;
    }
    case Load::Kind::BarLinear: {
      const auto [x1, x2] = rel_range(m, l);
      s << c << ".linear(b" << l.bar << ", w1=" << t3(l.F) << ", w2=" << t3(l.F2)
        << ", frame=" << py_str(frame_str(l.frame)) << range_kw(x1, x2) << ")\n";
      break;
    }
    case Load::Kind::BarPoint: {
      const double at = rel_range(m, l).first;
      std::vector<std::string> kw{"at=" + f(at)};
      const char* names[] = {"fx", "fy", "fz"};
      for (int k = 0; k < 3; ++k)
        if (l.F(k) != 0) kw.push_back(std::string(names[k]) + "=" + f(l.F(k)));
      kw.push_back(std::string("frame=") + py_str(frame_str(l.frame)));
      s << c << ".bar_point(b" << l.bar << ", " << join(kw) << ")\n";
      break;
    }
    case Load::Kind::BarThermal: {
      std::vector<std::string> kw{"dt=" + f(l.dt)};
      if (l.gy != 0) kw.push_back("gy=" + f(l.gy));
      if (l.gz != 0) kw.push_back("gz=" + f(l.gz));
      s << c << ".thermal(b" << l.bar << ", " << join(kw) << ")\n";
      break;
    }
    case Load::Kind::SelfWeight:
      s << c << ".self_weight(g=" << t3(l.g) << ")\n";
      break;
    case Load::Kind::SupportDisp: {
      std::vector<std::string> kw;
      const char* names[] = {"dx", "dy", "dz", "rx", "ry", "rz"};
      for (std::size_t k = 0; k < 6; ++k)
        if (l.disp[k]) kw.push_back(std::string(names[k]) + "=" + f(*l.disp[k]));
      s << c << ".support_displacement(n" << l.node << ", " << join(kw) << ")\n";
      break;
    }
    default:
      throw std::logic_error("export_script: a blocked load reached emission");
  }
}

void case_asserts(std::ostream& s, const CaseResult& cr, const std::string& state) {
  s << "cr = r[" << state << "]\n";
  Vec3 sum = Vec3::Zero();
  double scale = 0;
  for (const Reaction& r : cr.reactions) {
    sum += r.R.head<3>();
    for (int k = 0; k < 3; ++k) scale = std::max(scale, std::fabs(r.R(k)));
  }
  const std::string tol = f(std::max(1e-6 * scale, 1e-30));
  s << "sr = cr.sum_reactions()\n";
  const char* comp[] = {"fx", "fy", "fz"};
  for (int k = 0; k < 3; ++k)
    s << "assert abs(sr." << comp[k] << " - " << f(sum(k)) << ") <= " << tol << ", sr." << comp[k] << "\n";
  double md = 0;
  for (const Vec6& d : cr.node_disp) md = std::max(md, d.head<3>().norm());
  if (md != 0) {
    s << "md = cr.max_displacement()\n";
    s << "assert abs(md - " << f(md) << ") <= " << f(1e-6 * md) << ", md\n";
  }
  struct Best {
    Id bar = 0;
    std::size_t idx = 0;
    double v = 0;
    bool set = false;
  } my, nn;
  for (const BarResult& b : cr.bars)
    for (std::size_t i = 0; i < b.stations.size(); ++i) {
      const Station& st = b.stations[i];
      if (!my.set || std::fabs(st.My) > std::fabs(my.v)) my = {b.bar, i, st.My, true};
      if (!nn.set || std::fabs(st.N) > std::fabs(nn.v)) nn = {b.bar, i, st.N, true};
    }
  auto spot = [&](const Best& b, const char* col) {
    if (!b.set || std::fabs(b.v) == 0) return;
    const std::string at = std::string("bf.") + col + "[" + std::to_string(b.idx) + "]";
    s << "bf = cr.forces(b" << b.bar << ")\n";
    s << "assert abs(" << at << " - " << f(b.v) << ") <= " << f(std::max(1e-6 * std::fabs(b.v), 1e-30)) << ", " << at
      << "\n";
  };
  spot(my, "My");
  spot(nn, "N");
}

std::optional<std::string> designation(const Section& x) {
  const auto* i = std::get_if<ShapeI>(&x.shape);
  if (!i || x.name.empty()) return std::nullopt;
  const std::optional<Section> c = catalog_section(x.name);
  if (!c) return std::nullopt;
  const auto* ci = std::get_if<ShapeI>(&c->shape);
  if (!ci || ci->h != i->h || ci->b != i->b || ci->tw != i->tw || ci->tf != i->tf || ci->r != i->r) return std::nullopt;
  return c->name;
}

std::string emit_script(const Model& m, const StaticResults* results, const ScriptOptions& opt) {
  std::ostringstream s;
#ifdef KETA_VERSION
  s << "# Generated by keta v" << KETA_VERSION << "\n";
#else
  s << "# Generated by keta\n";
#endif
  s << "#\n"
       "# A frozen model-level snapshot: the solved model as currently parameterized,\n"
       "# every slider and rule baked into concrete nodes, bars and loads. It re-solves\n"
       "# headlessly to the same numbers; it does not reproduce a parametric graph.\n"
       "#\n"
       "# Units are SI throughout: m, N, Pa, kg, rad. Catalogue sections keep their\n"
       "# designation; the others are given by their properties (A, Iy, Iz, J, and the\n"
       "# shear areas Avy, Avz when not rigid in shear).\n"
       "\n"
       "import keta\n"
       "\n"
       "m = keta.Model("
    << opt.model_args << ")\n";

  s << "\n# --- nodes ---\n";
  for (const Node& n : m.nodes)
    s << "n" << n.id << " = m.nodes.add(" << f(n.x.x()) << ", " << f(n.x.y()) << ", " << f(n.x.z()) << ")\n";

  s << "\n# --- materials ---\n";
  for (const Material& x : m.materials) {
    std::vector<std::string> kw{"E=" + f(x.E), "nu=" + f(x.nu)};
    if (x.rho != 0) kw.push_back("rho=" + f(x.rho));
    if (x.alpha != 0) kw.push_back("alpha=" + f(x.alpha));
    if (x.G_given > 0) kw.push_back("G=" + f(x.G_given));
    if (!x.name.empty()) kw.push_back("name=" + py_str(x.name));
    s << "mat" << x.id << " = m.materials.add(" << join(kw) << ")\n";
  }

  s << "\n# --- sections ---\n";
  for (const Section& x : m.sections) {
    if (const auto d = designation(x)) {
      s << "s" << x.id << " = m.sections.catalog(" << py_str(*d) << ")\n";
      continue;
    }
    const SectionProps& p = x.props;
    std::vector<std::string> kw{"A=" + f(p.A), "Iy=" + f(p.Iy), "Iz=" + f(p.Iz), "J=" + f(p.J)};
    if (p.Avy > 0) kw.push_back("Avy=" + f(p.Avy));
    if (p.Avz > 0) kw.push_back("Avz=" + f(p.Avz));
    if (p.Iw != 0) kw.push_back("Iw=" + f(p.Iw));
    if (!x.name.empty()) kw.push_back("name=" + py_str(x.name));
    s << "s" << x.id << " = m.sections.props(" << join(kw) << ")\n";
  }

  s << "\n# --- bars ---\n";
  for (const Bar& b : m.bars) {
    s << "b" << b.id << " = m.bars.add(n" << b.ni << ", n" << b.nj << ", section=s" << b.section << ", material=mat"
      << b.material;
    if (b.kind == BarKind::Truss) s << ", kind=\"truss\"";
    if (b.roll != 0) s << ", roll=" << f(b.roll);
    s << ")\n";
  }
  for (const Bar& b : m.bars)
    if (b.has_ecc()) s << "m.bars.eccentricity(b" << b.id << ", origin=" << t3(b.ecc[0]) << ", end=" << t3(b.ecc[1]) << ")\n";
  for (const Bar& b : m.bars) {
    std::vector<std::string> o, e;
    if (b.releases[4]) o.push_back("ry");
    if (b.releases[5]) o.push_back("rz");
    if (b.releases[10]) e.push_back("ry");
    if (b.releases[11]) e.push_back("rz");
    if (o.empty() && e.empty()) continue;
    auto words = [](const std::vector<std::string>& v) {
      std::string r;
      for (const std::string& w : v) r += (r.empty() ? "" : " ") + w;
      return r;
    };
    s << "m.bars.release(b" << b.id;
    if (!o.empty()) s << ", origin=" << py_str(words(o));
    if (!e.empty()) s << ", end=" << py_str(words(e));
    s << ")\n";
  }
  for (const Bar& b : m.bars) {
    if (!b.soil.any()) continue;
    std::vector<std::string> kw;
    const std::pair<const char*, double> mod[] = {
        {"kfx", b.soil.kfx}, {"kfy", b.soil.kfy}, {"kfz", b.soil.kfz}, {"kmx", b.soil.kmx}};
    for (const auto& [name, v] : mod)
      if (v != 0) kw.push_back(std::string(name) + "=" + f(v));
    s << "m.bars.foundation(b" << b.id << ", " << join(kw) << ")\n";
  }

  if (!m.point_masses.empty()) {
    s << "\n# --- point masses ---\n";
    for (const PointMass& p : m.point_masses) {
      s << "m.masses.add(n" << p.node << ", " << f(p.mass);
      if (p.inertia.squaredNorm() > 0) s << ", inertia=" << t3(p.inertia);
      s << ")\n";
    }
  }

  bool any_sup = false;
  for (const Support& sp : m.supports) {
    if (!sp.any()) continue;
    if (!any_sup) s << "\n# --- supports ---\n";
    any_sup = true;
    bool springs = false;
    for (int k = 0; k < 6; ++k)
      springs = springs || (sp.spring[static_cast<std::size_t>(k)] != 0 && !sp.fixed[static_cast<std::size_t>(k)]);
    const std::array<bool, 6> all{true, true, true, true, true, true}, pin{true, true, true, false, false, false};
    if (!springs && sp.fixed == all) {
      s << "m.supports.fix(n" << sp.node << ")\n";
    } else if (!springs && sp.fixed == pin) {
      s << "m.supports.pin(n" << sp.node << ")\n";
    } else {
      const char* names[] = {"dx", "dy", "dz", "rx", "ry", "rz"};
      std::string block;
      std::vector<std::string> ks;
      for (std::size_t k = 0; k < 6; ++k) {
        if (sp.fixed[k]) block += (block.empty() ? "" : " ") + std::string(names[k]);
        else if (sp.spring[k] != 0) ks.push_back(py_str(names[k]) + ": " + f(sp.spring[k]));
      }
      s << "m.supports.add(n" << sp.node;
      if (!block.empty()) s << ", block=" << py_str(block);
      if (!ks.empty()) s << ", springs={" << join(ks) << "}";
      s << ")\n";
    }
  }

  s << "\n# --- load cases ---\n";
  for (const LoadCase& c : m.cases) {
    const auto k = opt.case_kinds.find(c.id);
    const std::string kind = k == opt.case_kinds.end() ? "permanent" : k->second;
    const std::string name = c.name.empty() ? "LC" + std::to_string(c.id) : c.name;
    s << "\nc" << c.id << " = m.cases.add(" << py_str(name) << ", " << py_str(kind) << ")\n";
    for (const Load& l : c.loads) emit_load(s, m, l, "c" + std::to_string(c.id));
  }

  if (!m.combos.empty()) {
    s << "\n# --- combinations ---\n";
    for (const Combination& c : m.combos) {
      std::vector<std::string> terms;
      for (const auto& [cs, fac] : c.terms) terms.push_back("c" + id(cs) + ": " + f(fac));
      const std::string name = c.name.empty() ? "C" + std::to_string(c.id) : c.name;
      s << "k" << c.id << " = m.combinations.add(" << py_str(name) << ", {" << join(terms) << "})\n";
    }
  }

  s << "\n# --- validate and solve ---\n"
       "problems = m.validate()\n"
       "assert not problems, problems\n"
       "r = m.analyze(stations="
    << opt.stations_per_bar << ")\n";

  if (results) {
    s << "\n# --- assertions: the numbers this model solved to ---\n"
         "# Each tolerance is 1e-6 of the scale of that quantity in this case (largest\n"
         "# reaction for the sums, the value itself for a peak).\n";
    for (const CaseResult& c : results->cases) {
      s << "\n# case " << c.id << "\n";
      case_asserts(s, c, "c" + id(c.id));
    }
    for (const CaseResult& c : results->combos) {
      s << "\n# combination " << c.id << "\n";
      case_asserts(s, c, "k" + id(c.id));
    }
    s << "\nprint(\"OK - model re-solved with matching numbers\")\n";
  }
  return s.str();
}

}

std::string export_script(const Model& m, const StaticResults* results, const ScriptOptions& opt) {
  const std::vector<std::string> feats = blockers(m);
  if (!feats.empty()) {
    std::string msg = "cannot export to Python script: " + std::to_string(feats.size()) +
                      " unsupported model feature(s)\n";
    for (const std::string& x : feats) msg += "  - " + x + "\n";
    ScriptError e(msg);
    e.features = feats;
    throw e;
  }
  if (results)
    for (const auto* list : {&results->cases, &results->combos})
      for (const CaseResult& c : *list)
        for (const BarResult& b : c.bars)
          if (static_cast<int>(b.stations.size()) != opt.stations_per_bar)
            throw ScriptError("cannot export to Python script: results station-count mismatch — options request " +
                              std::to_string(opt.stations_per_bar) + " station(s) per bar but the results carry " +
                              std::to_string(b.stations.size()) +
                              "; re-solve and export with the same stations_per_bar");
  return emit_script(m, results, opt);
}

}
