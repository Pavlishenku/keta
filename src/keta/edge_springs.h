#pragma once
#include "keta/model.h"

namespace keta {

Id add_straight_edge(Model& model, const std::vector<Id>& line);

std::vector<Id> add_edge_springs(Model& model, const std::vector<Id>& line, const std::vector<Id>& other,
                                 const Mat6& k_per_length, const Vec3& up = Vec3::UnitZ());

}
