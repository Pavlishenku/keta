#pragma once
#include <complex>
#include <vector>

#include "keta/wind.h"

namespace keta {

struct ScanlanDerivatives {
  std::vector<std::array<double, 9>> rows;
  std::array<double, 8> at(double K) const;
};
ScanlanDerivatives scanlan_from_theodorsen(double a, const std::vector<double>& Ks);

struct FlutterStrip {
  double L = 1;
  Eigen::Matrix<double, 2, Eigen::Dynamic> T;
  enum class Kind { Theodorsen, Scanlan } kind = Kind::Theodorsen;
  double b = 1, a = 0;
  double B = 2;
  ScanlanDerivatives der;
};
struct MultimodalFlutter {
  std::vector<double> omega, zeta;
  std::vector<FlutterStrip> strips;
  double rho = 1.225;
};
FlutterResult multimodal_flutter(const MultimodalFlutter& f, double u_min, double u_max, int n_sweep = 60,
                                 const SolveHooks* hooks = nullptr);
std::vector<std::pair<double, double>> multimodal_branches(const MultimodalFlutter& f, double U);

std::vector<FlutterStrip> flutter_strips(const Model& model, const ModalResults& modal, const Vec3& wind_dir,
                                         const FlutterStrip& prototype);

}
