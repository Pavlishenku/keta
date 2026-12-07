#pragma once
#include <array>
#include <memory>
#include <string>
#include <vector>

#include "keta/mesh2d.h"
#include "keta/sections.h"

namespace keta {

using Vec2 = Eigen::Vector2d;

struct ExactMaterial {
  std::string name;
  double E = 1.0;
  double nu = 0.3;
};

struct ExactRegion {
  std::vector<Vec2> outline;
  int material = 0;
};

struct ExactInput {
  std::vector<Vec2> outline;
  std::vector<std::vector<Vec2>> holes;
  std::vector<ExactMaterial> materials;
  std::vector<ExactRegion> regions;
  double target_h = 0;
  int max_nodes = 400000;
  bool smooth = true;
};

struct Tri6Mesh {
  std::vector<Vec2> nodes;
  std::vector<std::array<int, 6>> tris;
  std::vector<int> mat;
  std::vector<int> boundary_nodes;
  double area() const;
};

Tri6Mesh mesh_section(const ExactInput& in);

Tri6Mesh tri6_upgrade(const mesh2::TriMesh& linear, const ExactInput& in);

struct SectionActions {
  double N = 0, Vy = 0, Vz = 0, T = 0, My = 0, Mz = 0, B = 0;
};

struct StressState {
  double sig = 0;
  double tau_y = 0, tau_z = 0;
  double tau = 0;
  double vm = 0;
};

struct SigmaExtreme {
  double value = 0;
  double y = 0, z = 0;
};
struct SigmaRange {
  SigmaExtreme min, max;
};

struct ExactSection {
  Tri6Mesh mesh;
  std::vector<ExactMaterial> materials;
  double E_ref = 1;
  double nu_ref = 0;

  double A = 0;
  double EA_ref = 0;
  double yc = 0, zc = 0;
  double Iy = 0, Iz = 0, Iyz = 0;
  double I1 = 0, I2 = 0;
  double phi = 0;
  double J = 0;
  double Iw = 0;
  double y_sc = 0, z_sc = 0;
  double y_st = 0, z_st = 0;
  double Avy = 0, Avz = 0;
  double Avyz = 0;
  double zmax = 0, ymax = 0;

  std::vector<double> omega;
  std::vector<double> psi_y;
  std::vector<double> psi_z;
  double omega_mean = 0;
  double delta_s = 0;

  double omega_sc(int node) const;

  int locate(double y, double z) const;
  StressState stress_at(double y, double z, const SectionActions& a) const;
  double sigma_at(double y, double z, const SectionActions& a) const;
  SigmaRange sigma_extremes(const SectionActions& a) const;
  double von_mises_max(const SectionActions& a) const;
  std::vector<StressState> nodal_stresses(const SectionActions& a) const;
  std::array<std::vector<StressState>, 6> nodal_unit_stresses() const;

  SectionProps props() const;
};

ExactSection analyze_exact(const ExactInput& in);
ExactSection analyze_exact(const Tri6Mesh& mesh, const std::vector<ExactMaterial>& materials);

void attach_exact(Section& s, const ExactInput& in);
void attach_exact(Section& s, std::shared_ptr<const ExactSection> ex);

bool energy_shear_areas(const Shape& shape, double nu, double& Avy, double& Avz);

std::shared_ptr<const ExactSection> exact_of(const Section& s);

StressState exact_stress_at(const Section& s, double y, double z, const SectionActions& a);
SigmaRange exact_sigma_extremes(const Section& s, const SectionActions& a);

struct DxfOptions {
  double scale = 1.0;
  double arc_sagitta = 0.0;
};
struct DxfSection {
  std::vector<Vec2> outline;
  std::vector<std::vector<Vec2>> holes;
};
DxfSection import_dxf(const std::string& text, const DxfOptions& opt);
DxfSection load_dxf(const std::string& path, const DxfOptions& opt);
DxfSection import_dxf(const std::string& text, double scale = 1.0);
DxfSection load_dxf(const std::string& path, double scale = 1.0);

double polygon_area(const std::vector<Vec2>& ring);
bool point_in_polygon(const std::vector<Vec2>& ring, const Vec2& p);

}
