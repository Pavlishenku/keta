#pragma once
#include <vector>

#include "keta/core.h"

namespace keta {

struct ResalChord {
  double area = 0;
  double y = 0, z = 0;
  double dy_dx = 0, dz_dx = 0;
};

struct ResalSection {
  double A = 0, Iy = 0, Iz = 0;
  std::vector<ResalChord> chords;
};

struct ResalFactors {
  Vec3 y = Vec3::Zero(), z = Vec3::Zero();
};
ResalFactors resal_factors(const ResalSection& s);

struct WebShear {
  double Vy = 0, Vz = 0;
  double relief_y = 0, relief_z = 0;
};
WebShear resal_web_shear(const ResalFactors& k, double N, double Vy, double Vz, double My, double Mz);

}
