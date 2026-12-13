#pragma once
#include <vector>

#include "keta/model.h"
#include "keta/prestress.h"

namespace keta::legacy {

struct LegacyPolygon {
  std::vector<double> s;
  std::vector<Vec3> x;
  std::vector<double> chord, xl;
  std::vector<Vec3> g;
  std::vector<double> dalpha;
  std::vector<char> free_run;
};

LegacyPolygon legacy_polygon(const Model& model, const Tendon& t, std::vector<double> breaks,
                       double pas, bool pretension, bool exterieur);

LegacyPolygon legacy_polygon_spatial(const Model& model, const Tendon& t, const std::vector<Vec3>& g);

std::vector<double> legacy_reading_abscissae(const LegacyPolygon& poly);

std::vector<double> legacy_vertex_forces(const ForceProfile& fp, const std::vector<double>& s,
                                         double fraction = 1.0);

std::vector<Load> legacy_polygon_loads(const Model& model, const Tendon& t, const LegacyPolygon& poly,
                                    const std::vector<double>& T, bool pretension = false,
                                    const std::vector<char>* usable = nullptr,
                                    std::vector<char>* recorded = nullptr);

std::vector<double> legacy_chord_coefficients(const LegacyPolygon& poly, const TendonLosses& lo);

std::vector<double> legacy_vertex_tensions(const std::vector<double>& chord, const std::vector<double>& c,
                                        double P0, int anchor, double slip, double EA,
                                        bool* ok = nullptr);

int legacy_rebalance_unbonded(std::vector<double>& N, const std::vector<double>& chord,
                           const std::vector<double>& c);

}
