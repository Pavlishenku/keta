#pragma once
#include "keta/json.h"
#include "keta/statics.h"

namespace keta {

json::Value model_to_json(const Model& model);
Model model_from_json(const json::Value& v);

inline constexpr int kResultsSchemaVersion = 1;
extern const char* const kResultsSignConvention;

struct ResultsProvenance {
  std::string generator;
  std::string note;
};
struct StoredResults {
  int schema_version = kResultsSchemaVersion;
  ResultsProvenance provenance;
  std::string sign_convention;
  StaticResults results;
};
json::Value results_to_json(const StaticResults& results, const ResultsProvenance& provenance = {});
StoredResults results_from_json(const json::Value& v);

Model load_model_file(const std::string& path);
StoredResults load_results_file(const std::string& path);
void save_json_file(const std::string& path, const json::Value& v, int indent = 1);

}
