#pragma once
#include "keta/assembly.h"

namespace keta {

Mat6 sym_from_lower_triangle(const std::vector<double>& values, bool plane);

Mat6 sym_from_diagonal(const std::vector<double>& values, bool plane);

Mat6 spring_from_lower_triangle(const std::vector<double>& values, bool plane);
Mat6 spring_from_diagonal(const std::vector<double>& values, bool plane);

Mat6 mass_from_lower_triangle(const std::vector<double>& values, bool plane);
Mat6 mass_from_diagonal(const std::vector<double>& values, bool plane);

Mat3 rot_z_frame(double alpha);

Mat6 rotate_support_stiffness(const Mat6& k_support, double alpha);

Mat6 support_stiffness_global(const Support& s);

bool has_full_spring(const Model& model);
bool has_decol(const Model& model);

void scatter_full_springs(const Assembled& asm_, std::vector<Triplet>& trips);

double line_mass_at(const BarMass& bm, double xi);
double line_mass_total(const BarMass& bm, double L);

Mat12 line_mass_local(const BarMass& bm, double L);

Mat12 line_mass_lumped_local(const BarMass& bm, double L);

Mat12 line_mass_nodal(const BarElement& el, const BarMass& bm, bool lumped = false);

bool bar_mass_is_null(const Model& model, Id bar);
bool bar_mass_is_auto(const Model& model, Id bar);

bool bar_mass_lumped(const Model& model, Id bar, bool lumped);

bool bar_mass_full_diagonal(const Model& model, Id bar);

std::vector<std::pair<int, Mat6>> effective_nodal_masses(const Model& model);

void scatter_bar_line_masses(const Model& model, const Assembled& asm_,
                             std::vector<Triplet>& trips);
void scatter_nodal_masses(const Model& model, const Assembled& asm_, std::vector<Triplet>& trips);

}
