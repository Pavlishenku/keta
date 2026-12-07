#pragma once
#include <functional>
#include <map>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include "keta/hooks.h"
#include "keta/param/graph.h"
#include "keta/param/value.h"

namespace keta::param {

using Tree = DataTree<Value>;
using Comp = Component<Value>;

Tree map_items(const std::vector<std::pair<std::string, const Tree*>>& inputs,
               const std::function<Value(const std::vector<const Value*>&)>& f);

inline SolveHooks ctx_hooks(const SolveCtx& ctx, const std::string& node_label) {
  SolveHooks h;
  h.cancel = ctx.cancel;
  if (ctx.progress)
    h.progress = [sink = ctx.progress, node_label](double frac, const std::string& phase) {
      sink->report(node_label, phase, frac);
    };
  return h;
}

inline Tree single(Value v) { return Tree::item(std::move(v)); }

Tree number_or(const Tree& t, double dflt);

std::optional<double> first_number(const Tree& t);
std::optional<std::int64_t> first_int(const Tree& t);
std::optional<Vec3> first_vector(const Tree& t);
std::optional<std::string> first_text(const Tree& t);
std::optional<bool> first_bool(const Tree& t);
std::optional<Vec3> first_point(const Tree& t);

class BranchIndex {
 public:
  explicit BranchIndex(const Tree& t) {
    for (const auto& kv : t.branches()) b_.push_back(&kv.second);
  }
  const Branch<Value>* at(std::size_t bi) const { return b_.empty() ? nullptr : b_[std::min(bi, b_.size() - 1)]; }

 private:
  std::vector<const Branch<Value>*> b_;
};
std::vector<bool> pattern_of(const Branch<Value>* b);

inline const Tree& input_or_empty(const std::vector<Tree>& in, std::size_t i) {
  static const Tree empty;
  return i < in.size() ? in[i] : empty;
}
inline bool has_values(const Tree& t) { return t.first() != nullptr; }

template <class T>
const T* first_of(const Tree& t) {
  for (const auto& kv : t.branches())
    for (const auto& o : kv.second)
      if (o)
        if (const T* x = o->template get<T>()) return x;
  return nullptr;
}
template <class T>
const T* first_of(const Tree&&) = delete;

std::vector<Line> beam_lines(const Tree& t, bool accept_lines = false);

[[noreturn]] void wrong_type(const std::string& pin, const std::string& expected, const Value& got);

class NodeMerger {
 public:
  explicit NodeMerger(double tol) : tol_(tol) {}
  Id id_for(const Vec3& p);
  std::optional<Id> find(const Vec3& p) const;
  const std::vector<Vec3>& positions() const { return pos_; }
  double tol() const { return tol_; }

 private:
  using Cell = std::tuple<std::int64_t, std::int64_t, std::int64_t>;
  Cell cell_of(const Vec3& p) const;
  std::vector<std::uint32_t> candidates(const Vec3& p) const;

  double tol_;
  std::vector<Vec3> pos_;
  std::map<Cell, std::vector<std::uint32_t>> grid_;
};

struct BarMatch {
  std::size_t index = 0;
  bool reversed = false;
};
std::optional<BarMatch> find_bar(const Model& m, const Line& l, double tol);

}
