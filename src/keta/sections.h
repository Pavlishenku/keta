#pragma once
#include <limits>
#include <memory>
#include <variant>

#include "keta/core.h"

namespace keta {

struct ExactSection;

struct SectionProps {
  double A = 0;
  double Avy = 0;
  double Avz = 0;
  double Iy = 0;
  double Iz = 0;
  double J = 0;
  double Wely = 0;
  double Welz = 0;
  double Wply = 0;
  double Wplz = 0;
  double Ip = 0;
  double Iw = 0;
  double beta_x = 0;
  double ysc = 0;
  double zsc = 0;
};

struct StressPoint {
  std::string name;
  double y = 0, z = 0;
  double tau_factor_y = 0;
  double tau_factor_z = 0;
};

struct ShapeRect { double b = 0, h = 0; };
struct ShapeTube { double d = 0, t = 0; };
struct ShapeCircle { double d = 0; };
struct ShapeI { double h = 0, b = 0, tw = 0, tf = 0, r = 0; };
struct ShapeBox { double h = 0, b = 0, tw = 0, tf = 0; };
struct ShapeT { double h = 0, b = 0, tw = 0, tf = 0; };
struct ShapePolygon {
  std::vector<Vec3> outer;
  std::vector<std::vector<Vec3>> holes;
};
struct ShapeGeneric {};

using Shape =
    std::variant<ShapeGeneric, ShapeRect, ShapeCircle, ShapeTube, ShapeI, ShapeBox, ShapeT,
                 ShapePolygon>;

struct Section {
  Id id = 0;
  std::string name;
  Shape shape = ShapeGeneric{};
  SectionProps props;
  std::vector<StressPoint> stress_points;

  std::shared_ptr<const ExactSection> exact;

  double shear_nu = std::numeric_limits<double>::quiet_NaN();
  double avy_shape = -1, avz_shape = -1;
  Id shear_base = 0;

  void finalize();
};

enum class ShearAreas { Energy, ShapeFactor };
void set_default_shear_areas(ShearAreas s);
ShearAreas default_shear_areas();

SectionProps props_rect(const ShapeRect&);
SectionProps props_circle(const ShapeCircle&);
SectionProps props_tube(const ShapeTube&);
SectionProps props_i(const ShapeI&);
SectionProps props_box(const ShapeBox&);
SectionProps props_t(const ShapeT&);
SectionProps props_polygon(const ShapePolygon&);

}
