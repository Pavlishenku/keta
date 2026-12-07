#include "keta/legacy.h"

#include <algorithm>
#include <fstream>
#include <memory>
#include <sstream>

#include "keta/legacy_domains.h"
#include "keta/legacy_run.h"

namespace keta {

namespace {

std::string read_file(const std::string& path) {
  std::ifstream f(path);
  require(f.good(), "cannot open '" + path + "'");
  std::stringstream ss;
  ss << f.rdbuf();
  return ss.str();
}

LegacyImport run_deck_with(const std::string& text, const std::string& base_dir,
                        const LegacyOptions& opt) {
  legacy::LegacySession session(opt);
  if (!base_dir.empty()) {
    session.interp->set_file_loader([base_dir](const std::string& p) {
      std::ifstream direct(legacy::legacy_path(p));
      if (direct.good()) {
        std::stringstream ss;
        ss << direct.rdbuf();
        return ss.str();
      }
      return read_file(legacy::legacy_path(p, base_dir));
    });
  }
  if (opt.hooks) {
    const SolveHooks* h = opt.hooks;
    const int lines = static_cast<int>(std::count(text.begin(), text.end(), '\n')) + 1;
    const legacy::Interp* ip = session.interp.get();
    session.on_statement = [h, lines, ip](const legacy::Statement&, const legacy::Interp::Where& at, bool done) {
      if (done) return;
      h->check();
      h->report(static_cast<double>(ip->deck_where().line) / lines,
                "ligne " + std::to_string(at.line) + (at.file.empty() ? "" : " de " + at.file));
    };
  }
  try {
    session.run(text);
  } catch (const Cancelled&) {
    throw;
  } catch (const std::exception& e) {
    const legacy::LegacyRuntime& r = *session.runtime;
    legacy::Interp::Where at = session.failure_where();
    const std::string first = r.first_error();
    if (!first.empty() && std::string(e.what()).find(first) != std::string::npos)
      for (std::size_t k = 0; k < r.warnings().size(); ++k)
        if (r.is_error(k)) {
          if (k < session.warning_where.size()) at = session.warning_where[k];
          break;
        }
    throw LegacyImportError(e.what(), at.file, at.line);
  }
  legacy::LegacyRuntime& rt = *session.runtime;
  LegacyImport out;
  if (legacy::LegacyDomains* dom = legacy::legacy_domains(rt)) out.model = dom->snapshot();
  else out.model = rt.snapshot();
  out.model.cases.clear();
  for (Id cid : rt.charg_order_) {
    const legacy::ChargDef& c = rt.chargs_.at(cid);
    if (c.is_comb) continue;
    LoadCase lc;
    lc.id = c.id;
    lc.name = c.name;
    lc.loads = rt.lower_loads(c.loads);
    out.model.cases.push_back(lc);
  }
  for (const auto& [id, cb] : rt.combs_) {
    Combination k;
    k.id = id;
    k.name = cb.name;
    for (const auto& t : cb.terms)
      if (t.kind == "CHARG") k.terms.emplace_back(t.id, t.coef);
    out.model.combos.push_back(k);
  }
  out.model.invalidate_index();
  out.title = rt.title();
  out.warnings = rt.warnings();
  out.exec_requested = rt.exec_charg_requested;
  out.exec_modal = rt.exec_modal_requested;
  out.exec_buckling = rt.exec_buckling_requested;
  out.etude_pas = rt.etude_pas_hint;
  return out;
}

bool valid_utf8(const std::string& s) {
  std::size_t i = 0;
  while (i < s.size()) {
    const auto c = static_cast<unsigned char>(s[i]);
    std::size_t n = c < 0x80 ? 0 : (c >> 5) == 0x6 ? 1 : (c >> 4) == 0xE ? 2 : (c >> 3) == 0x1E ? 3 : 4;
    if (n == 4 || (n > 0 && c < 0xC2)) return false;
    if (i + n >= s.size() && n > 0) return false;
    for (std::size_t k = 1; k <= n; ++k)
      if ((static_cast<unsigned char>(s[i + k]) >> 6) != 0x2) return false;
    i += n + 1;
  }
  return true;
}

}

std::string latin1_to_utf8_if_needed(const std::string& text) {
  if (valid_utf8(text)) return text;
  std::string out;
  out.reserve(text.size() + text.size() / 8);
  for (char ch : text) {
    const auto c = static_cast<unsigned char>(ch);
    if (c < 0x80) {
      out += ch;
    } else {
      out += static_cast<char>(0xC0 | (c >> 6));
      out += static_cast<char>(0x80 | (c & 0x3F));
    }
  }
  return out;
}

std::string utf8_to_latin1(const std::string& text) {
  std::string out;
  out.reserve(text.size());
  for (std::size_t i = 0; i < text.size();) {
    const auto c = static_cast<unsigned char>(text[i]);
    std::size_t n = c < 0x80 ? 0 : (c >> 5) == 0x6 ? 1 : (c >> 4) == 0xE ? 2 : (c >> 3) == 0x1E ? 3 : 0;
    bool ok = c < 0x80 || (n > 0 && i + n < text.size());
    for (std::size_t k = 1; ok && k <= n; ++k)
      ok = (static_cast<unsigned char>(text[i + k]) >> 6) == 0x2;
    if (!ok) {
      out += text[i++];
      continue;
    }
    unsigned cp = n == 0 ? c : n == 1 ? (c & 0x1Fu) : n == 2 ? (c & 0x0Fu) : (c & 0x07u);
    for (std::size_t k = 1; k <= n; ++k) cp = (cp << 6) | (static_cast<unsigned char>(text[i + k]) & 0x3Fu);
    i += n + 1;
    if (cp <= 0xFF) {
      out += static_cast<char>(cp);
      continue;
    }
    switch (cp) {
      case 0x2013: case 0x2014: case 0x2212: out += '-'; break;
      case 0x2018: case 0x2019: out += '\''; break;
      case 0x201C: case 0x201D: out += '"'; break;
      case 0x2026: out += "..."; break;
      default: out += '?';
    }
  }
  return out;
}

LegacyImport import_legacy(const std::string& text, const LegacyOptions& opt) {
  return run_deck_with(text, "", opt);
}

LegacyImport import_legacy_file(const std::string& path, const LegacyOptions& opt) {
  std::string base;
  auto slash = path.find_last_of("/\\");
  if (slash != std::string::npos) base = path.substr(0, slash);
  const std::string text = read_file(path);
  return run_deck_with(opt.files_latin1 ? latin1_to_utf8_if_needed(text) : text, base, opt);
}

}
