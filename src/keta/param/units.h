#pragma once
#include <string>

#include "keta/json.h"

namespace keta::param {

enum class ForceUnit { N, Kn, Mn };
enum class MomentUnit { Nm, Knm, Mnm };
enum class LengthUnit { M, Mm, Cm };
enum class RotationUnit { Mrad, Rad, Deg };
enum class StressUnit { Pa, Kpa, Mpa, Gpa };
enum class LineForceUnit { Npm, Knpm, Mnpm };
enum class LineMomentUnit { Nmpm, Knmpm, Mnmpm };

double factor(ForceUnit);
double factor(MomentUnit);
double factor(LengthUnit);
double factor(RotationUnit);
double factor(StressUnit);
double factor(LineForceUnit);
double factor(LineMomentUnit);
const char* suffix(ForceUnit);
const char* suffix(MomentUnit);
const char* suffix(LengthUnit);
const char* suffix(RotationUnit);
const char* suffix(StressUnit);
const char* suffix(LineForceUnit);
const char* suffix(LineMomentUnit);
int decimals(ForceUnit);
int decimals(MomentUnit);
int decimals(LengthUnit);
int decimals(RotationUnit);
int decimals(StressUnit);
int decimals(LineForceUnit);
int decimals(LineMomentUnit);
int glyph_decimals(ForceUnit);
int glyph_decimals(MomentUnit);
int glyph_decimals(LengthUnit);
int glyph_decimals(StressUnit);

struct DisplayUnits {
  ForceUnit force = ForceUnit::Kn;
  MomentUnit moment = MomentUnit::Knm;
  LengthUnit length = LengthUnit::Mm;
  RotationUnit rotation = RotationUnit::Mrad;
  StressUnit stress = StressUnit::Mpa;
  LineForceUnit line_force = LineForceUnit::Knpm;
  LineMomentUnit line_moment = LineMomentUnit::Knmpm;
  friend bool operator==(const DisplayUnits&, const DisplayUnits&) = default;

  json::Value to_json() const;
  static DisplayUnits from_json(const json::Value& v);
};

}
