#pragma once
#include "keta/eigsolve.h"

namespace keta {

struct Substructure {
  std::vector<Id> bars, shells;
  int n_modes = 0;
};

struct SubstructureInfo {
  int n_interior = 0;
  std::vector<double> fixed_interface_hz;
};

struct SubstructuredModal {
  ModalResults modal;
  int n_boundary = 0;
  int n_reduced = 0;
  std::vector<SubstructureInfo> subs;
  MatX K, M;
  SpMat T;
  std::vector<int> boundary_free;
};

SubstructuredModal solve_modal_substructured(const Model& model, const std::vector<Substructure>& subs,
                                             const std::vector<Id>& masters = {},
                                             const ModalOptions& opt = {});

}
