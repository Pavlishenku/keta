#pragma once
#include <optional>
#include <vector>

#include "keta/ec2_design.h"
#include "keta/fiber.h"
#include "keta/statics.h"

namespace keta {
using Vec2 = Eigen::Vector2d;
}

namespace keta::ec2 {

struct RcPolySection {
  std::vector<std::vector<Vec2>> rings;
  struct Bar {
    double y = 0, z = 0, w = 1;
    double eps0 = 0;
  };
  std::vector<Bar> bars;
  double fck = 30e6, fcd = 0.85 * 30e6 / 1.5;
  SteelDesign steel;
  struct Tendon {
    double y = 0, z = 0, Ap = 0;
    double eps_p0 = 0;
    bool bonded = true;
    double dsigma_uls = 100e6;
    double displaced_area = 0, displaced_dy = 0, displaced_dz = 0;
  };
  std::vector<Tendon> tendons;
  UniaxialLaw strand = UniaxialLaw::strand(195e9, 1640e6, 1860e6, 0.035, 0.0315);
  std::optional<UniaxialLaw> concrete;
  bool deduct_displaced = false;
};

UniaxialLaw bilinear_concrete(double fck, double fcd);

struct StrainPlane {
  double e0 = 0, ky = 0, kz = 0;
  double at(double y, double z) const { return e0 + ky * z - kz * y; }
};

Vec3 section_resultants(const RcPolySection& s, double omega, const StrainPlane& p);

StrainPlane ultimate_plane(const RcPolySection& s, double alpha, double tau);

struct SectionDesign {
  bool feasible = false;
  double omega = 0;
  double As = 0;
  double alpha = 0, tau = 0;
  StrainPlane plane;
  Vec3 R = Vec3::Zero();
};
SectionDesign moment_resistance(const RcPolySection& s, double omega, double NEd, double theta);
SectionDesign design_section(const RcPolySection& s, double NEd, double MyEd, double MzEd,
                             double omega_max = 1.0);

double tendon_stress(const RcPolySection& s, const RcPolySection::Tendon& t, const StrainPlane& p);
double tendon_initial_strain(const UniaxialLaw& law, double sigma_pm, double sigma_cp = 0.0, double Ecm = 0.0);
Vec3 prestress_isostatic_action(const RcPolySection& s);
struct PrestressDecomposition {
  Vec3 total = Vec3::Zero(), isostatic = Vec3::Zero(), hyperstatic = Vec3::Zero();
};
PrestressDecomposition decompose_prestress(const RcPolySection& s, const Vec3& total);

std::vector<Vec3> interaction_diagram(const RcPolySection& s, double omega, double alpha, int n_points = 61);

struct ShellDesignInput {
  double h = 0.2;
  double d = 0;
  double z = 0;
  double fck = 30e6, fcd = 0.85 * 30e6 / 1.5, gamma_c = 1.5;
  double fyd = 500e6 / 1.15;
  double fywd = 500e6 / 1.15;
  double cot_theta = 1.0;
  double rho_l = 0;
};
struct ShellReinforcement {
  double asx_top = 0, asy_top = 0, asx_bot = 0, asy_bot = 0;
  double asw = 0;
  double v0 = 0, vrdc = 0;
};
ShellReinforcement design_shell_point(double nx, double ny, double nxy, double mx, double my, double mxy,
                                      double qx, double qy, const ShellDesignInput& in);

}
