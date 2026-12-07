#pragma once
#include <string>
#include <vector>

#include "keta/mesh2d.h"
#include "keta/model.h"

namespace keta {

struct SlabMeshOptions {
  double weld_tol = 1e-6;
  double min_angle_deg = 30.0;
  bool allow_partial = false;
};

struct SlabMeshWarning {
  enum class Kind { RefinementIncomplete };
  Kind kind = Kind::RefinementIncomplete;
  std::string message;
};

struct SplitBarRecord {
  Id original = 0;
  std::vector<Id> segments;
  std::vector<Id> chain_nodes;
  std::vector<double> s;
};

struct SlabMeshResult {
  Id slab = 0;
  Vec3 origin = Vec3::Zero();
  Mat3 frame = Mat3::Identity();
  mesh2::TriMesh mesh;
  std::vector<Id> nodes;
  std::size_t welded_nodes = 0;
  std::vector<Id> shells;
  std::vector<SplitBarRecord> split_bars;
  bool refinement_complete = true;
  std::vector<SlabMeshWarning> warnings;
};

SlabMeshResult mesh_slab(Model& model, Id slab, const SlabMeshOptions& opt = {});

}
