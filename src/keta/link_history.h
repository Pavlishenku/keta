#pragma once
#include <memory>

#include "keta/link_nl.h"

namespace keta {

struct PlasticLink {
  double k = 0;
  double fy = 0;
  double kp = 0;
};

class LinkHistory {
 public:
  struct Component {
    Id link = 0;
    int comp = 0;
    PlasticLink law;
  };
  LinkHistory(const Model& model, const std::vector<Component>& plastic);
  void set_law(Id link, int comp, const PlasticLink& law);
  void apply(Id case_id, int steps = 10);
  CaseResult result(int stations = 11) const;
  double force(Id link, int comp) const;
  double slip(Id link, int comp) const;
  double deformation(Id link, int comp) const;

 private:
  struct State {
    PlasticLink law;
    double up = 0, beta = 0;
  };
  std::size_t index(Id link, int comp) const;
  LinkLaw step_law(const State& s) const;
  void step(const VecX& rhs, const std::vector<double>& d0);

  std::shared_ptr<const Model> model_;
  std::shared_ptr<const LinkLawCore> core_;
  std::size_t n_elastic_ = 0;
  std::vector<State> st_;
  std::vector<Id> applied_;
  VecX rhs_, v_;
  std::vector<double> d0_;
};

}
