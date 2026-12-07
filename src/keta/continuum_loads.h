#pragma once
#include "keta/continuum.h"

namespace keta {

std::vector<Load> continuum_edge_load_linear(const Model& model, Id element, int edge, const Vec3& ta, const Vec3& tb);

}
