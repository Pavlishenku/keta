#pragma once
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

#include "keta/statics.h"

namespace keta {

struct ScriptOptions {
  int stations_per_bar = 11;
  std::map<Id, std::string> case_kinds;
  std::string model_args;
};

class ScriptError : public std::runtime_error {
 public:
  using std::runtime_error::runtime_error;
  std::vector<std::string> features;
};

std::string export_script(const Model& model, const StaticResults* results = nullptr,
                          const ScriptOptions& opt = {});

}
