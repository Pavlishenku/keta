#pragma once
#include "keta/model.h"

namespace keta {

double ec2_phi(double t, double t0, const ConcreteTime& c);
double ec2_beta_h(const ConcreteTime& c);
double ec2_t0_adjusted(double t0, double cement_s);

double ec2_shrinkage(double t, const ConcreteTime& c);

double ec2_ecm(double fck);

double aaem_modulus(double E, double dphi, double chi = 0.8);

double ec2_relaxation_ratio(double t_hours, double sigma_pi, double fpk, int relaxation_class,
                            double rho1000);

double bpel_relaxation(double t_days, double sigma, double fprg, double rho1000);
double ip2_relaxation(double t_hours, double sigma_pi, double rg, double rho1000, double rho3000);
double bpel_relaxation_step(double dt_days, double sigma, double cum, double fprg,
                            double rho1000);
double ec2_relaxation_step(double dt_hours, double sigma, double cum, double fpk,
                           int relaxation_class, double rho1000);

double ec2_2027_rho1000(double mu, const std::array<double, 3>& taux, const std::array<double, 3>& r);
double ec2_2027_relaxation_step(double dt_hours, double sigma, double cum, double fpk, double kp,
                                const std::array<double, 3>& taux, const std::array<double, 3>& r,
                                bool rho_at_current = false);

double ec2_deferred_loss(double eps_cs, double Ep, double d_sigma_pr, double Ecm, double phi,
                         double sigma_c, double Ap, double Ac, double Ic, double zcp);

}
