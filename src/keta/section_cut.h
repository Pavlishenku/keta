#pragma once
#include <vector>

#include "keta/statics.h"

namespace keta {

struct CutResultant {
  Vec3 F = Vec3::Zero();
  Vec3 M = Vec3::Zero();
  int n_bars = 0, n_shells = 0;
};

class SectionCutter {
 public:
  SectionCutter(const Model& model, const CaseResult& result, const Vec3& dir, double tol = 1e-9);
  CutResultant cut(const Vec3& point, const Vec3& strip_dir = Vec3::Zero(), double half_width = -1) const;

 private:
  const Model& model_;
  Vec3 n_;
  double tol_;
  std::vector<Vec3> x_;
  std::vector<std::pair<double, int>> along_;
  struct Elem {
    std::vector<int> nodes;
    std::vector<Vec6> f;
  };
  std::vector<Elem> elems_;
  std::vector<std::vector<int>> node_elems_;
};

}
