#pragma once
#include <array>
#include <set>
#include <string>
#include <utility>
#include <vector>

#include "keta/param/components.h"
#include "keta/param/units.h"

namespace keta::param {

inline constexpr int kCurrentSchema = 3;

struct MigrationReport {
  int from_schema = kCurrentSchema;
  std::vector<std::string> steps;
};

class DocError : public std::runtime_error {
 public:
  enum class Kind { NewerSchema, Parse, UnknownType, Wire, Cluster };
  DocError(Kind k, std::string msg) : std::runtime_error(std::move(msg)), kind_(k) {}
  static DocError newer_schema(int found, int supported);
  static DocError unknown_type(const std::string& type_id);
  Kind kind() const { return kind_; }

 private:
  Kind kind_;
};

struct CanvasGroup {
  std::string name;
  std::array<int, 3> color{128, 128, 128};
  std::vector<NodeId> nodes;
};

struct CanvasNote {
  std::string text;
  std::pair<float, float> pos{0.f, 0.f};
};

struct DocSettings {
  DisplayUnits units;
  std::optional<json::Value> view;
  std::vector<CanvasGroup> groups;
  std::vector<CanvasNote> notes;
  json::Members extra;
};

struct LoadedDocument {
  Graph<Value> graph;
  DocSettings settings;
  MigrationReport report;
};

MigrationReport migrate(json::Value& doc);

LoadedDocument load_document(const std::string& text, const Registry& reg);

std::string to_json(const Graph<Value>& g);
std::string to_json_with_settings(const Graph<Value>& g, const DocSettings& s);
std::string subset_to_json(const Graph<Value>& g, const std::set<NodeId>& ids);
std::vector<NodeId> paste_from_json(Graph<Value>& g, const Registry& reg, const std::string& text,
                                    std::pair<float, float> at);

inline constexpr int kMaxClusterDepth = 8;
void hydrate_clusters(Graph<Value>& g, const Registry& reg);

class FoldError : public std::runtime_error {
 public:
  using std::runtime_error::runtime_error;
};

NodeId fold_selection(Graph<Value>& g, const std::set<NodeId>& selection, const std::string& name);

}
