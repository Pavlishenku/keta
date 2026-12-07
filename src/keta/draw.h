#pragma once
#include <array>
#include <functional>
#include <string>
#include <vector>

#include "keta/envelope.h"
#include "keta/statics.h"

namespace keta {

enum class Screen { W800_600, W1024_768, W1280_1024 };

struct Canvas {
  int width = 1024;
  int height = 768;
};

Canvas canvas_of(Screen s);
Screen screen_from_name(const std::string& name);

inline constexpr double kPixelsPerCm = 100.0 / 2.54;

enum class Plotter { Post, PostP, Post3, Post3P, Dxf, Calc };

Plotter plotter_from_name(const std::string& name);
std::string plotter_buffer_name(Plotter p);
bool plotter_is_dxf(Plotter p);

enum class Color {
  Noir,
  Indigo,
  Vert,
  Cyan,
  Rouge,
  Magenta,
  Marron,
  Neutre,
  Gris,
  Bleu,
  Pistache,
  Ciel,
  Corail,
  Mauve,
  Jaune,
  Blanc
};

struct Rgb {
  unsigned char r = 0, g = 0, b = 0;
};

Color color_from_name(const std::string& name);
const char* color_name(Color c);
Rgb color_rgb(Color c);
int color_aci(Color c);

enum class Family { Geom, Num, Effort, Depla, Contr, Contrg, Press };
inline constexpr int kFamilyCount = 7;

const char* family_name(Family f);
Family family_from_name(const std::string& name);

struct Selection {
  bool all = true;
  std::vector<Id> bars;
  std::vector<Id> nodes;

  bool has_bar(const Bar& b) const;
  static Selection everything() { return Selection{}; }
  static Selection of_bars(std::vector<Id> ids);
  static Selection of_nodes(std::vector<Id> ids);
};

using Pt = Eigen::Vector2d;

enum class PrimKind { Segment, Polyline, Text };

struct Prim {
  PrimKind kind = PrimKind::Polyline;
  Family family = Family::Geom;
  Color color = Color::Noir;
  std::vector<Pt> pts;
  std::string text;
  double text_size = 0;
};

struct ViewBasis {
  Vec3 right = Vec3(1, 0, 0);
  Vec3 up = Vec3(0, 0, 1);
  Vec3 normal = Vec3(0, 1, 0);

  Pt project(const Vec3& p) const { return Pt(right.dot(p), up.dot(p)); }
};
ViewBasis view_basis(const Vec3& view_dir);

struct ViewWindow {
  bool valid = false;
  Pt center = Pt::Zero();
  double scale = 1.0;
  double extent_px = 0;
};

struct DrawState {
  Screen screen = Screen::W1024_768;
  Plotter plotter = Plotter::Post;
  bool monochrome = true;

  Vec3 view = Vec3(1, 1, 1);
  double zoom = 1.0;
  double zoom_cx = 0.5;
  double zoom_cy = 0.5;

  Selection sel;
  ViewWindow window;

  std::array<Color, kFamilyCount> color = default_colors();
  std::array<double, kFamilyCount> max_cm{};

  double text_size = 11.0;
  double glyph_size = 0.018;

  std::vector<Prim> items;

  Canvas canvas() const { return canvas_of(screen); }
  ViewBasis basis() const { return view_basis(view); }
  Pt to_device(const Vec3& p) const;
  Pt device_of_screen(const Pt& s) const;

  static std::array<Color, kFamilyCount> default_colors();
};

void ecran(DrawState& st, Screen s);
void tra(DrawState& st, Plotter p, bool color);
void vue(DrawState& st, const Vec3& dir);
void zoom(DrawState& st, double cf);
void zoom(DrawState& st, double cf, double xc, double yc);
void selec(DrawState& st, const Selection& sel);
void cls(DrawState& st);
void coul(DrawState& st, Family f, Color c);

void centr(DrawState& st, const Model& m);
void centr_geom(DrawState& st, const Model& m);
void centr_max(DrawState& st, Family f, double xmax_cm);

void draw_geom(DrawState& st, const Model& m);

struct NumOptions {
  bool nodes = true;
  bool bars = true;
};
void draw_num(DrawState& st, const Model& m, const NumOptions& opt = {});

enum class DispComp { All, DX, DY, DZ, RX, RY, RZ };
DispComp disp_comp_from_name(const std::string& name);
void draw_depla(DrawState& st, const Model& m, const CaseResult& r, DispComp comp = DispComp::All);
void draw_depla(DrawState& st, const Model& m, const Envelope& env,
                DispComp comp = DispComp::All);

enum class ForceComp { N, TY, TZ, MX, MY, MZ };
ForceComp force_comp_from_name(const std::string& name);
void draw_effort(DrawState& st, const Model& m, const CaseResult& r, ForceComp comp);
void draw_effort(DrawState& st, const Model& m, const Envelope& env, ForceComp comp);

enum class StressFiber { VY, WY, VZ, WZ, VYVZ, VYWZ, WYVZ, WYWZ };
StressFiber fiber_from_name(const std::string& name);
void draw_contr(DrawState& st, const Model& m, const CaseResult& r, StressFiber fib);
void draw_contr(DrawState& st, const Model& m, const Envelope& env, StressFiber fib);

enum class PressComp { PX, PY, PZ, MX };
PressComp press_comp_from_name(const std::string& name);
void draw_press(DrawState& st, const Model& m, const CaseResult& r, PressComp comp);
void draw_press(DrawState& st, const Model& m, const Envelope& env, PressComp comp);

using ScalarField = std::function<double(const Model&, const BarResult&, std::size_t station)>;
void draw_contrg(DrawState& st, const Model& m, const CaseResult& r, const ScalarField& value);
void draw_contrg(DrawState& st, const Model& m, const Envelope& env, const ScalarField& value);

void draw_bar_diagram(DrawState& st, const Model& m, const std::vector<const CaseResult*>& sources,
                      Family fam, const ScalarField& value);

std::string render_svg(const DrawState& st);
std::string render_dxf(const DrawState& st);
std::string render(const DrawState& st);

std::string sauv(const DrawState& st, const std::string& dir = ".");
void save_drawing(const DrawState& st, const std::string& path);

}
