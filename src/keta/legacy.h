#pragma once
#include <string>

#include "keta/hooks.h"
#include "keta/model.h"

namespace keta {

struct LegacyImport {
  Model model;
  std::string title;
  std::vector<std::string> warnings;
  bool exec_requested = false;
  bool exec_modal = false;
  bool exec_buckling = false;
  double etude_pas = 0;
};

struct LegacyOptions {
  double gravity = 1.0;
  bool legacy_edition = false;
  bool pas_conv_grid_only = false;
  bool creep_superposition = true;
  bool exact_losses = true;
  int threads = 0;
  bool spectre_legacy = false;
  bool cables_legacy = false;
  bool feu_legacy = false;
  bool write_files = true;
  bool files_latin1 = false;
  const SolveHooks* hooks = nullptr;
  bool read_ahead = false;
  bool bar_end_legacy = false;
};

class LegacyImportError : public Error {
 public:
  LegacyImportError(const std::string& what, std::string file_, int line_)
      : Error(what), file(std::move(file_)), line(line_) {}
  std::string file;
  int line = 0;
};

std::string latin1_to_utf8_if_needed(const std::string& text);
std::string utf8_to_latin1(const std::string& text);

LegacyImport import_legacy(const std::string& text, const LegacyOptions& opt = {});
LegacyImport import_legacy_file(const std::string& path, const LegacyOptions& opt = {});

}
