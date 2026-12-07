#pragma once
#include "keta/statics.h"

namespace keta {

struct BefZone {
  double x1 = 0;
  double kx = 0, ky = 0, kz = 0, kt = 0;
};

struct BefBar {
  double L = 0;
  double EA = 0, EIy = 0, EIz = 0, GJ = 0;
  std::vector<BefZone> zones;
};

Mat12 bef_ke(const BefBar& bar);
Vec12 bef_f0(const BefBar& bar, const BarSpanLoads& sp);

void install_bef(Model& model, Id bar_id, const std::vector<BefZone>& zones);

bool exact_bed_applies(const Model& model, const Bar& bar);
int install_exact_beds(Model& model);

}
