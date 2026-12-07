#pragma once
#include "keta/model.h"

namespace keta {

struct HingeLawFamily {
  std::vector<double> N;
  std::vector<LinkLaw> laws;
  void validate() const;
  LinkLaw at(double n) const;
  double moment(double theta, double n) const { return at(n).force(theta); }
};

}
