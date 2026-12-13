#include <cctype>
#include <chrono>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <sstream>
#include <string>

#include "keta/diagnostics.h"
#include "keta/eigsolve.h"
#include "keta/io.h"
#include "keta/param/document.h"
#include "keta/script.h"
#include "keta/legacy.h"
#include "keta/legacy_run.h"

using namespace keta;

namespace {

int usage() {
  std::printf(
      "keta 2.1.0 — bar-structure analysis kernel\n"
      "usage:\n"
      "  keta run <model.json> [--out results.json] [--stations N]\n"
      "  keta legacy <deck> [--gravity G] [--out model.json] [--run]\n"
      "  keta session <deck> [--gravity G] [--edition legacy|keta] [--pas-conv]\n"
      "                           [--fluage-legacy] [--pertes-legacy] [--spectre-legacy] [--cables-legacy]\n"
      "                           [--feu-legacy] [--fin-barre-legacy] [--threads N] [--tout-calculer]\n"
      "                           [--erreur FILE] [--progress]\n"
      "                           (full legacy session: the deck drives\n"
      "                            EXEC/RESU/SORTIE/GET/graphics)\n"
      "      --gravity G: POIDS PROPRE weighs G x RO x A (legacy decks: RO is a weight\n"
      "                   density, G = 1, the default)\n"
      "      --edition: RESU tables in the legacy layout (legacy, the default) or\n"
      "                 keta's own tables (keta)\n"
      "      --pas-conv: SURCH convoys moved on the PAS_CONV grid only, as the original\n"
      "                  (default: grid + exact influence-line breakpoints)\n"
      "      --fluage-legacy: PHASAGE creep by the original's equivalent-time method\n"
      "                  (default: the exact linear superposition)\n"
      "      --pertes-legacy: PHASAGE tendon losses in one pass: the K = 1 loss\n"
      "                  of an increment not fed back, the deferred ones by\n"
      "                  the EN 1992-1-1 eq. 5.46 section formula on each\n"
      "                  interval (default: solved by the structure, iterated)\n"
      "      --spectre-legacy: SPECTRE REPONSE as the original computes it, its anomalies\n"
      "                  included (default: EN 1998-1 exactly)\n"
      "      --cables-legacy: the original's own cable rules where they differ from keta's\n"
      "                  physical reading: NON SIMUL share (n - 1) / (2 n),\n"
      "                  the cable as the original's polygon (vertex loads, editions),\n"
      "                  PSE soil in its final state, PERTE RELAX gains\n"
      "      --feu-legacy: EXEC INCENDIE as the original computes it: every fire bar on\n"
      "                  rigid arms at the hot centroid of bar 1, its results\n"
      "                  edited on that axis (default: each bar on the node\n"
      "                  line with its own hot centroid)\n"
      "      --fin-barre-legacy: the end section of a bar read where the original reads\n"
      "                  it, a millionth of the length before the end: a load in that\n"
      "                  last millionth is left out (default: at the end exactly)\n"
      "      --threads N: workers of the PHASAGE station recovery (default 0 =\n"
      "                  all cores; results identical for any N)\n"
      "      --tout-calculer: compute what no statement of the deck reads too (by\n"
      "                  default a reading ahead of the deck and its LIRE files skips\n"
      "                  the EXEC SURCH station sweep without DESS and its displacement\n"
      "                  targets without DEPLA, PRESS or DESS; results identical)\n"
      "      --erreur FILE: the run's log and messages, located by file and\n"
      "                  line, as the original's erreur.txt (default erreur.txt in the\n"
      "                  working directory; \"\" writes none)\n"
      "      --progress: report each EXEC/RESU/SORTIE on stderr as it starts\n"
      "                  (and each EXEC as it ends): `progress: ligne N : ...`\n"
      "  keta modal <model.json> [--modes N]\n"
      "  keta buckling <model.json> [--modes N]\n"
      "  keta diagnose <model.json>\n"
      "  keta script <model.json | document.json> [--out script.py] [--stations N]\n"
      "            (export a self-checking Python script of a model or of a parametric document)\n");
  return 2;
}

const char* opt_value(int argc, char** argv, const char* name) {
  for (int i = 0; i + 1 < argc; ++i)
    if (std::strcmp(argv[i], name) == 0) return argv[i + 1];
  return nullptr;
}
bool has_flag(int argc, char** argv, const char* name) {
  for (int i = 0; i < argc; ++i)
    if (std::strcmp(argv[i], name) == 0) return true;
  return false;
}

void print_static_summary(const Model& m, const StaticResults& r) {
  for (const CaseResult& c : r.cases) {
    double wmax = 0;
    for (const Vec6& d : c.node_disp) wmax = std::max(wmax, d.segment<3>(0).norm());
    Vec3 rsum = Vec3::Zero();
    for (const Reaction& re : c.reactions) rsum += re.R.segment<3>(0);
    std::printf("case %lld '%s': |u|max = %.6g m, sum R = (%.6g, %.6g, %.6g)\n",
                static_cast<long long>(c.id), c.name.c_str(), wmax, rsum.x(), rsum.y(), rsum.z());
  }
  (void)m;
}

}

int main(int argc, char** argv) {
  if (argc < 3) return usage();
  std::string cmd = argv[1];
  std::string path = argv[2];
  try {
    if (cmd == "run") {
      Model m = load_model_file(path);
      StaticOptions so;
      if (const char* s = opt_value(argc, argv, "--stations")) so.stations_per_bar = std::atoi(s);
      StaticResults r = solve_static(m, so);
      print_static_summary(m, r);
      if (const char* o = opt_value(argc, argv, "--out")) {
        save_json_file(o, results_to_json(r, {"", "keta run " + path}));
        std::printf("results written to %s\n", o);
      }
    } else if (cmd == "legacy") {
      LegacyOptions so;
      if (const char* g = opt_value(argc, argv, "--gravity")) so.gravity = std::atof(g);
      LegacyImport imp = import_legacy_file(path, so);
      std::printf("deck '%s': %zu nodes, %zu bars, %zu cases\n", imp.title.c_str(),
                  imp.model.nodes.size(), imp.model.bars.size(), imp.model.cases.size());
      for (const std::string& w : imp.warnings) std::printf("  warning: %s\n", w.c_str());
      if (const char* o = opt_value(argc, argv, "--out")) {
        save_json_file(o, model_to_json(imp.model));
        std::printf("model written to %s\n", o);
      }
      if (has_flag(argc, argv, "--run") || imp.exec_requested) {
        StaticResults r = solve_static(imp.model);
        print_static_summary(imp.model, r);
      }
    } else if (cmd == "session") {
      LegacyOptions so;
      if (const char* g = opt_value(argc, argv, "--gravity")) so.gravity = std::atof(g);
      so.legacy_edition = true;
      if (const char* e = opt_value(argc, argv, "--edition")) {
        require(std::strcmp(e, "legacy") == 0 || std::strcmp(e, "keta") == 0,
                "--edition: legacy or keta");
        so.legacy_edition = std::strcmp(e, "legacy") == 0;
      }
      so.pas_conv_grid_only = has_flag(argc, argv, "--pas-conv");
      so.creep_superposition = !has_flag(argc, argv, "--fluage-legacy");
      so.exact_losses = !has_flag(argc, argv, "--pertes-legacy");
      so.spectre_legacy = has_flag(argc, argv, "--spectre-legacy");
      so.cables_legacy = has_flag(argc, argv, "--cables-legacy");
      so.feu_legacy = has_flag(argc, argv, "--feu-legacy");
      so.bar_end_legacy = has_flag(argc, argv, "--fin-barre-legacy");
      if (const char* t = opt_value(argc, argv, "--threads")) so.threads = std::atoi(t);
      so.read_ahead = !has_flag(argc, argv, "--tout-calculer");
      std::ifstream f(path);
      require(f.good(), "cannot open '" + path + "'");
      std::stringstream ss;
      ss << f.rdbuf();
      legacy::LegacySession session(so);
      session.runtime->deck_path = path;
      {
        std::string base;
        auto slash = path.find_last_of("/\\");
        if (slash != std::string::npos) base = path.substr(0, slash);
        if (!base.empty())
          session.interp->set_file_loader([base](const std::string& p) {
            std::ifstream direct(legacy::legacy_path(p));
            std::stringstream buf;
            if (direct.good()) { buf << direct.rdbuf(); return buf.str(); }
            std::ifstream rel(legacy::legacy_path(p, base));
            require(rel.good(), "LIRE — fichier introuvable '" + p + "'");
            buf << rel.rdbuf();
            return buf.str();
          });
      }
      session.runtime->output().on_console = [](const std::string& l) {
        std::fputs(l.c_str(), stdout);
        std::fputc('\n', stdout);
        std::fflush(stdout);
      };
      const char* erreur_opt = opt_value(argc, argv, "--erreur");
      const std::string erreur_path = erreur_opt ? erreur_opt : "erreur.txt";
      std::ofstream erreur;
      if (!erreur_path.empty()) {
        erreur.open(erreur_path, std::ios::binary | std::ios::trunc);
        if (!erreur) std::fprintf(stderr, "  warning: cannot write '%s'\n", erreur_path.c_str());
      }
      legacy::ErreurLog log([&erreur](const std::string& text) {
        if (erreur.is_open()) erreur << text << std::flush;
      });
      log.header(path);
      const bool progress = has_flag(argc, argv, "--progress");
      std::size_t warnings_logged = 0;
      auto log_warnings = [&]() {
        const auto& w = session.runtime->warnings();
        for (; warnings_logged < w.size(); ++warnings_logged)
          log.message(warnings_logged < session.warning_where.size()
                          ? session.warning_where[warnings_logged]
                          : legacy::Interp::Where{path, 0},
                      session.runtime->is_error(warnings_logged), w[warnings_logged]);
      };
      using clock = std::chrono::steady_clock;
      const auto t0 = clock::now();
      auto t_step = t0;
      session.on_statement = [&](const legacy::Statement& st, const legacy::Interp::Where& at,
                                 bool done) {
        std::string head = st.empty() || st[0].str ? "" : st[0].s;
        for (char& c : head) c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
        const bool step = head == "EXEC" || head == "RESU" || head == "SORTIE";
        if (!step) {
          if (done) log_warnings();
          return;
        }
        std::string what;
        for (const legacy::Tok& t : st) {
          if (t.s == ",") {
            what += ',';
            continue;
          }
          if (!what.empty() && what.back() != ',') what += ' ';
          if (t.str) {
            what += "'" + t.s + "'";
          } else {
            for (char c : t.raw.empty() ? t.s : t.raw)
              what += static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
          }
        }
        if (what.size() > 80) what = what.substr(0, 77) + "...";
        const std::string label = head == "EXEC"   ? "Execution " + what
                                  : head == "RESU" ? "Ecriture des resultats (RESU)"
                                                   : what;
        if (!done) {
          t_step = clock::now();
          log.step(label);
          if (progress) {
            std::fprintf(stderr, "progress: ligne %d : %s\n", at.line, label.c_str());
            std::fflush(stderr);
          }
          return;
        }
        log_warnings();
        if (head != "EXEC") return;
        const double dt = std::chrono::duration<double>(clock::now() - t_step).count();
        log.elapsed(dt);
        if (progress) {
          std::fprintf(stderr, "progress: ligne %d : %s terminee en %.2f s\n", at.line,
                       label.c_str(), dt);
          std::fflush(stderr);
        }
      };
      try {
        session.run(ss.str(), path);
      } catch (const std::exception& e) {
        log_warnings();
        legacy::Interp::Where at = session.failure_where();
        if (at.file.empty()) at.file = path;
        log.message(at, true, e.what());
        for (std::size_t k = 0; k < session.runtime->warnings().size(); ++k)
          std::printf("  %s: %s\n", session.runtime->is_error(k) ? "erreur" : "warning",
                      session.runtime->warnings()[k].c_str());
        std::fflush(stdout);
        if (at.line > 0)
          throw std::runtime_error("ligne " + std::to_string(at.line) +
                                   (at.file != path ? " de " + at.file : std::string()) +
                                   " : " + e.what());
        throw;
      }
      log_warnings();
      log.elapsed(std::chrono::duration<double>(clock::now() - t0).count());
      for (std::size_t k = 0; k < session.runtime->warnings().size(); ++k)
        std::printf("  %s: %s\n", session.runtime->is_error(k) ? "erreur" : "warning",
                    session.runtime->warnings()[k].c_str());
      if (progress) std::fprintf(stderr, "progress: fin\n");
    } else if (cmd == "modal") {
      Model m = load_model_file(path);
      ModalOptions mo;
      if (const char* n = opt_value(argc, argv, "--modes")) mo.n_modes = std::atoi(n);
      ModalResults r = solve_modal(m, mo);
      for (std::size_t i = 0; i < r.frequencies_hz.size(); ++i)
        std::printf("mode %zu: f = %.6g Hz (Meff z = %.4g)\n", i + 1, r.frequencies_hz[i],
                    r.effective_mass[i][2]);
    } else if (cmd == "buckling") {
      Model m = load_model_file(path);
      BucklingOptions bo;
      if (const char* n = opt_value(argc, argv, "--modes")) bo.n_modes = std::atoi(n);
      BucklingResults r = solve_buckling(m, bo);
      if (r.load_factors.empty())
        std::printf("no positive buckling factor (all-tension or zero axial state)\n");
      for (std::size_t i = 0; i < r.load_factors.size(); ++i)
        std::printf("mode %zu: lambda = %.6g\n", i + 1, r.load_factors[i]);
    } else if (cmd == "script") {
      std::ifstream in(path, std::ios::binary);
      if (!in) throw std::runtime_error("cannot open " + path);
      std::stringstream ss;
      ss << in.rdbuf();
      const json::Value root = json::Value::parse(ss.str());
      ScriptOptions so;
      std::string text;
      if (root.has("nodes") && root.has("wires")) {
        param::Registry reg = param::standard_registry();
        param::LoadedDocument d = param::load_document(ss.str(), reg);
        d.graph.evaluate(param::SolveCtx{});
        const param::AnalyzedModel* am = nullptr;
        for (param::NodeId id : d.graph.node_ids()) {
          if (d.graph.node_ref(id).component->info().type_id != "keta.analyze") continue;
          if (const auto* outs = d.graph.outputs(id); outs && !outs->empty() && !(*outs)[0].empty())
            if (const auto* r = (*outs)[0].first()->get<param::ResultsRef>()) am = r->get();
          if (am) break;
        }
        if (am) {
          for (const CaseResult& c : am->results.cases)
            if (!c.bars.empty()) {
              so.stations_per_bar = static_cast<int>(c.bars[0].stations.size());
              break;
            }
          text = export_script(*am->model, &am->results, so);
        } else {
          const Model* model = nullptr;
          for (param::NodeId id : d.graph.node_ids()) {
            if (d.graph.node_ref(id).component->info().type_id != "keta.assemble") continue;
            if (const auto* outs = d.graph.outputs(id); outs && !outs->empty() && !(*outs)[0].empty())
              if (const auto* mr = (*outs)[0].first()->get<param::ModelRef>()) model = mr->get();
            if (model) break;
          }
          if (!model) throw std::runtime_error("the document has no solved Analyze or Assemble node");
          if (const char* st = opt_value(argc, argv, "--stations")) so.stations_per_bar = std::atoi(st);
          (void)export_script(*model, nullptr, so);
          StaticOptions o;
          o.stations_per_bar = so.stations_per_bar;
          const StaticResults r = solve_static(*model, o);
          text = export_script(*model, &r, so);
        }
      } else {
        Model m = model_from_json(root);
        if (const char* st = opt_value(argc, argv, "--stations")) so.stations_per_bar = std::atoi(st);
        (void)export_script(m, nullptr, so);
        StaticOptions o;
        o.stations_per_bar = so.stations_per_bar;
        const StaticResults r = solve_static(m, o);
        text = export_script(m, &r, so);
      }
      if (const char* o = opt_value(argc, argv, "--out")) {
        std::ofstream out(o, std::ios::binary);
        out << text;
      } else {
        std::fwrite(text.data(), 1, text.size(), stdout);
      }
    } else if (cmd == "diagnose") {
      Model m = load_model_file(path);
      auto diags = diagnose(m);
      if (diags.empty()) std::printf("no findings\n");
      for (const auto& d : diags)
        std::printf("[%s] %s\n        -> %s\n",
                    d.severity == Severity::Error ? "ERROR" : "warn", d.message.c_str(),
                    d.suggestion.c_str());
      return diags.empty() ? 0 : 1;
    } else {
      return usage();
    }
  } catch (const std::exception& e) {
    std::fprintf(stderr, "error: %s\n", e.what());
    return 1;
  }
  return 0;
}
