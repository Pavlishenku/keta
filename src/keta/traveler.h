#pragma once
#include <vector>

#include "keta/model.h"

namespace keta {

struct TravelerSupport {
  Id node = 0;
  double x = 0, y = 0;
  bool anchor = false;
};
struct FormTraveler {
  double weight = 0;
  double cg_x = 0, cg_y = 0;
  std::vector<TravelerSupport> supports;
  int gravity = 2;
};
struct TravelerStability {
  std::vector<double> reactions;
  std::vector<Id> uplifting;
  bool stable() const { return uplifting.empty(); }
};

std::vector<double> traveler_reactions(const FormTraveler& t);
TravelerStability traveler_stability(const FormTraveler& t);
std::vector<Load> traveler_loads(const FormTraveler& t);
std::vector<Load> traveler_move_loads(const FormTraveler& from, const FormTraveler& to);

}
