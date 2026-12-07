#pragma once
#include <vector>

#include "keta/influence_surface.h"

namespace keta {

std::vector<double> courbon_coefficients(const std::vector<double>& girder_y, const std::vector<double>& weights,
                                         double y);

InfluenceSurface separable_surface(const InfluenceLine& il, const std::vector<double>& ky,
                                   const std::vector<double>& k);

}
