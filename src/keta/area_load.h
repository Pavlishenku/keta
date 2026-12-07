#pragma once
#include "keta/model.h"

namespace keta {

struct AreaLoadZone {
  std::vector<Vec3> poly;
  Vec3 q = Vec3::Zero();
  enum class Mode { TwoWay, OneWay } mode = Mode::TwoWay;
  Vec3 span = Vec3::UnitX();
  std::vector<Id> bars;
};

std::vector<Load> area_load_to_bars(const Model& model, const AreaLoadZone& zone);

}
