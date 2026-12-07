#pragma once
#include "keta/eigsolve.h"

namespace keta {

struct Spin {
  Vec3 point = Vec3::Zero();
  Vec3 axis = Vec3(1, 0, 0);
  double omega = 0;
  bool stiffening = true;
  bool softening = true;
};

struct RotatingModal {
  ModalResults modal;
  CaseResult steady;
};

RotatingModal solve_modal_rotating(const Model& model, const Spin& spin, const ModalOptions& opt = {});

}
