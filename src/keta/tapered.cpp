#include "keta/tapered.h"
#include "keta/element.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <memory>
#include <mutex>
#include <tuple>

namespace keta {

namespace {

struct GaussRule {
  std::vector<double> x, w;
};

GaussRule gauss_legendre_01(int n) {
  require(n >= 2 && n <= 256, "tapered: Gauss-Legendre order must be in [2, 256]");
  GaussRule g;
  g.x.resize(static_cast<std::size_t>(n));
  g.w.resize(static_cast<std::size_t>(n));
  for (int i = 0; i < n; ++i) {
    double z = std::cos(kPi * (i + 0.75) / (n + 0.5));
    double p0 = 1, dp = 1;
    for (int it = 0; it < 100; ++it) {
      p0 = 1;
      double p1 = 0;
      for (int j = 0; j < n; ++j) {
        double p2 = p1;
        p1 = p0;
        p0 = ((2 * j + 1) * z * p1 - j * p2) / (j + 1);
      }
      dp = n * (z * p0 - p1) / (z * z - 1);
      double dz = p0 / dp;
      z -= dz;
      if (std::fabs(dz) <= 1e-16) break;
    }
    g.x[static_cast<std::size_t>(i)] = 0.5 * (1.0 - z);
    g.w[static_cast<std::size_t>(i)] = 1.0 / ((1.0 - z * z) * dp * dp);
  }
  return g;
}

struct Exponents {
  double A, Avy, Avz, Iy, Iz, J, Wely, Welz;
};

Exponents exponents_for(TaperLaw law) {
  if (law == TaperLaw::LinY) return {1, 1, 1, 1, 3, 2, 1, 2};
  return {1, 1, 1, 3, 1, 2, 2, 1};
}

double lin_c(double c0, double c1, double t, double p, const char* what) {
  if (c0 == 0.0 && c1 == 0.0) return 0.0;
  if (!(finite(c0) && finite(c1) && c0 > 0 && c1 > 0))
    fail(std::string("CARA VAR LIN: ") + what +
         " must be > 0 at both OR and EX (or 0 at both to leave it undefined)");
  if (p == 1.0) return (1.0 - t) * c0 + t * c1;
  if (p == 3.0) {
    double r = (1.0 - t) * std::cbrt(c0) + t * std::cbrt(c1);
    return r * r * r;
  }
  double r0 = std::pow(c0, 1.0 / p), r1 = std::pow(c1, 1.0 / p);
  return std::pow((1.0 - t) * r0 + t * r1, p);
}

double para_c(double c0, double cm, double c1, double t, const char* what) {
  if (c0 == 0.0 && cm == 0.0 && c1 == 0.0) return 0.0;
  if (!(finite(c0) && finite(cm) && finite(c1) && c0 > 0 && cm > 0 && c1 > 0))
    fail(std::string("CARA VAR PARA: ") + what +
         " must be > 0 at OR, MI and EX (or 0 at all three to leave it undefined)");
  double l0 = (1 - t) * (1 - 2 * t), l1 = 4 * t * (1 - t), l2 = t * (2 * t - 1);
  double inv = l0 / c0 + l1 / cm + l2 / c1;
  if (!(inv > 0))
    fail(std::string("CARA VAR PARA: the interpolated 1/") + what +
         " parabola becomes non-positive inside the bar (OR/MI/EX are "
         "not interpolable by a parabola on their inverse)");
  return 1.0 / inv;
}

Mat6 rigid_G(double L) {
  Mat6 g = Mat6::Identity();
  g(4, 2) = -L;
  g(5, 1) = L;
  return g;
}

Mat6 unit_fields(double L, double x) {
  Mat6 u = Mat6::Identity();
  double xi = L - x;
  u(4, 2) = -xi;
  u(5, 1) = xi;
  return u;
}

template <class Rows>
void torsion_about_centre(Rows& u, double ysc, double zsc) {
  if (ysc == 0.0 && zsc == 0.0) return;
  u.row(3) += zsc * u.row(1) - ysc * u.row(2);
}

std::vector<double> load_breakpoints(const std::vector<TaperedSpanLoad>& loads, double L) {
  std::vector<double> br{0.0, L};
  for (const TaperedSpanLoad& ld : loads) {
    double a = ld.a;
    double b = ld.kind == TaperedSpanLoad::Kind::Point ? ld.a : (ld.b < 0 ? L : ld.b);
    br.push_back(std::clamp(a, 0.0, L));
    br.push_back(std::clamp(b, 0.0, L));
  }
  std::sort(br.begin(), br.end());
  double tol = 1e-12 * std::max(L, 1.0);
  br.erase(std::unique(br.begin(), br.end(),
                       [tol](double p, double q) { return std::fabs(p - q) <= tol; }),
           br.end());
  return br;
}

}

SectionProps tapered_props_at(const TaperedVar& var, double t) {
  require(finite(t) && t >= -1e-9 && t <= 1.0 + 1e-9,
          "tapered: normalized abscissa t = x/L outside [0, 1]");
  t = std::clamp(t, 0.0, 1.0);
  SectionProps p;
  if (var.law == TaperLaw::Para) {
    const SectionProps &o = var.orig, &m = var.mid, &e = var.ext;
    p.A = para_c(o.A, m.A, e.A, t, "SX");
    p.Avy = para_c(o.Avy, m.Avy, e.Avy, t, "SY");
    p.Avz = para_c(o.Avz, m.Avz, e.Avz, t, "SZ");
    p.Iy = para_c(o.Iy, m.Iy, e.Iy, t, "IY");
    p.Iz = para_c(o.Iz, m.Iz, e.Iz, t, "IZ");
    p.J = para_c(o.J, m.J, e.J, t, "IX");
    p.Wely = para_c(o.Wely, m.Wely, e.Wely, t, "Wely");
    p.Welz = para_c(o.Welz, m.Welz, e.Welz, t, "Welz");
    p.Wply = para_c(o.Wply, m.Wply, e.Wply, t, "Wply");
    p.Wplz = para_c(o.Wplz, m.Wplz, e.Wplz, t, "Wplz");
    const double l0 = (1 - t) * (1 - 2 * t), l1 = 4 * t * (1 - t), l2 = t * (2 * t - 1);
    p.ysc = l0 * o.ysc + l1 * m.ysc + l2 * e.ysc;
    p.zsc = l0 * o.zsc + l1 * m.zsc + l2 * e.zsc;
  } else {
    Exponents x = exponents_for(var.law);
    const SectionProps &o = var.orig, &e = var.ext;
    p.A = lin_c(o.A, e.A, t, x.A, "SX");
    p.Avy = lin_c(o.Avy, e.Avy, t, x.Avy, "SY");
    p.Avz = lin_c(o.Avz, e.Avz, t, x.Avz, "SZ");
    p.Iy = lin_c(o.Iy, e.Iy, t, x.Iy, "IY");
    p.Iz = lin_c(o.Iz, e.Iz, t, x.Iz, "IZ");
    p.J = lin_c(o.J, e.J, t, x.J, "IX");
    p.Wely = lin_c(o.Wely, e.Wely, t, x.Wely, "Wely");
    p.Welz = lin_c(o.Welz, e.Welz, t, x.Welz, "Welz");
    p.Wply = lin_c(o.Wply, e.Wply, t, x.Wely, "Wply");
    p.Wplz = lin_c(o.Wplz, e.Wplz, t, x.Welz, "Wplz");
    p.ysc = o.ysc + (e.ysc - o.ysc) * t;
    p.zsc = o.zsc + (e.zsc - o.zsc) * t;
  }
  return p;
}

std::function<SectionProps(double)> tapered_props_law(const TaperedVar& var) {
  if (var.law == TaperLaw::Para) return [var](double t) { return tapered_props_at(var, t); };
  struct Root {
    double c0 = 0, c1 = 0, p = 1, r0 = 0, r1 = 0;
    bool zero = false;
    double at(double t) const {
      if (zero) return 0.0;
      if (p == 1.0) return (1.0 - t) * c0 + t * c1;
      const double r = (1.0 - t) * r0 + t * r1;
      if (p == 3.0) return r * r * r;
      return std::pow(r, p);
    }
  };
  auto root = [](double c0, double c1, double p, bool& ok) {
    Root r;
    r.c0 = c0;
    r.c1 = c1;
    r.p = p;
    if (c0 == 0.0 && c1 == 0.0) {
      r.zero = true;
      return r;
    }
    if (!(finite(c0) && finite(c1) && c0 > 0 && c1 > 0)) ok = false;
    if (p == 3.0) {
      r.r0 = std::cbrt(c0);
      r.r1 = std::cbrt(c1);
    } else if (p != 1.0) {
      r.r0 = std::pow(c0, 1.0 / p);
      r.r1 = std::pow(c1, 1.0 / p);
    }
    return r;
  };
  const Exponents x = exponents_for(var.law);
  const SectionProps &o = var.orig, &e = var.ext;
  bool ok = true;
  const std::array<Root, 10> rs{root(o.A, e.A, x.A, ok),          root(o.Avy, e.Avy, x.Avy, ok),
                                root(o.Avz, e.Avz, x.Avz, ok),    root(o.Iy, e.Iy, x.Iy, ok),
                                root(o.Iz, e.Iz, x.Iz, ok),       root(o.J, e.J, x.J, ok),
                                root(o.Wely, e.Wely, x.Wely, ok), root(o.Welz, e.Welz, x.Welz, ok),
                                root(o.Wply, e.Wply, x.Wely, ok), root(o.Wplz, e.Wplz, x.Welz, ok)};
  if (!ok) return [var](double t) { return tapered_props_at(var, t); };
  return [rs, var](double t) {
    require(finite(t) && t >= -1e-9 && t <= 1.0 + 1e-9,
            "tapered: normalized abscissa t = x/L outside [0, 1]");
    t = std::clamp(t, 0.0, 1.0);
    const SectionProps &o = var.orig, &e = var.ext;
    SectionProps p;
    p.A = rs[0].at(t);
    p.Avy = rs[1].at(t);
    p.Avz = rs[2].at(t);
    p.Iy = rs[3].at(t);
    p.Iz = rs[4].at(t);
    p.J = rs[5].at(t);
    p.Wely = rs[6].at(t);
    p.Welz = rs[7].at(t);
    p.Wply = rs[8].at(t);
    p.Wplz = rs[9].at(t);
    p.ysc = o.ysc + (e.ysc - o.ysc) * t;
    p.zsc = o.zsc + (e.zsc - o.zsc) * t;
    return p;
  };
}

Vec6 tapered_compliance(const TaperedVar& var, const Material& mat, double t) {
  require(finite(mat.E) && mat.E > 0, "tapered: material E must be > 0");
  double G = mat.G();
  require(finite(G) && G > 0, "tapered: material G = E/(2(1+nu)) must be > 0");
  SectionProps s = tapered_props_at(var, t);
  require(s.A > 0, "CARA VAR: SX must be > 0 everywhere along the bar");
  require(s.Iy > 0 && s.Iz > 0, "CARA VAR: IY and IZ must be > 0 everywhere along the bar");
  require(s.J > 0,
          "CARA VAR: IX (torsion constant) must be > 0 — the flexibility-integrated tapered "
          "stiffness inverts the end flexibility, and a zero torsion constant makes it singular");
  Vec6 d;
  d(0) = 1.0 / (mat.E * s.A);
  d(1) = s.Avy > 0 ? 1.0 / (G * s.Avy) : 0.0;
  d(2) = s.Avz > 0 ? 1.0 / (G * s.Avz) : 0.0;
  d(3) = 1.0 / (G * s.J);
  d(4) = 1.0 / (mat.E * s.Iy);
  d(5) = 1.0 / (mat.E * s.Iz);
  return d;
}

namespace {
TaperedTable::Vec table_components(const TaperedVar& var, double t) {
  const SectionProps p = tapered_props_at(var, t);
  auto inv = [](double c) { return c != 0.0 ? 1.0 / c : 0.0; };
  TaperedTable::Vec v;
  v << inv(p.A), inv(p.Avy), inv(p.Avz), inv(p.J), inv(p.Iy), inv(p.Iz), p.ysc, p.zsc;
  return v;
}
}

TaperedTable::TaperedTable(const TaperedVar& var, double tol) {
  require(finite(tol) && tol > 0, "tapered: table tolerance must be > 0");
  const GaussRule g = gauss_legendre_01(kGauss);
  for (int q = 0; q < kGauss; ++q) {
    gx_[static_cast<std::size_t>(q)] = g.x[static_cast<std::size_t>(q)];
    gw_[static_cast<std::size_t>(q)] = g.w[static_cast<std::size_t>(q)];
  }
  const TaperedTable::Vec probe = table_components(var, 0.5);
  for (int c = 0; c < 6; ++c) defined_[static_cast<std::size_t>(c)] = probe(c) != 0.0;
  constexpr int n = kDeg + 1;
  std::array<double, n> z{};
  for (int j = 0; j < n; ++j) z[static_cast<std::size_t>(j)] = std::cos(kPi * (j + 0.5) / n);
  auto fit = [&](double a, double b, std::array<double, kComp * n>& cf) {
    std::array<TaperedTable::Vec, n> f;
    TaperedTable::Vec vmax = TaperedTable::Vec::Zero();
    for (int j = 0; j < n; ++j) {
      f[static_cast<std::size_t>(j)] =
          table_components(var, a + (b - a) * 0.5 * (z[static_cast<std::size_t>(j)] + 1.0));
      vmax = vmax.cwiseMax(f[static_cast<std::size_t>(j)].cwiseAbs());
    }
    for (int c = 0; c < kComp; ++c)
      for (int k = 0; k < n; ++k) {
        double sum = 0;
        for (int j = 0; j < n; ++j)
          sum += f[static_cast<std::size_t>(j)](c) * std::cos(kPi * k * (j + 0.5) / n);
        cf[static_cast<std::size_t>(k * kComp + c)] = (k == 0 ? 1.0 : 2.0) * sum / n;
      }
    constexpr int kCheck = 64;
    std::array<TaperedTable::Vec, kCheck> ex;
    for (int i = 0; i < kCheck; ++i) {
      ex[static_cast<std::size_t>(i)] = table_components(var, a + (b - a) * (i + 0.5) / kCheck);
      vmax = vmax.cwiseMax(ex[static_cast<std::size_t>(i)].cwiseAbs());
    }
    TaperedTable::Vec slope = TaperedTable::Vec::Zero();
    for (int i = 0; i + 1 < kCheck; ++i)
      slope = slope.cwiseMax((ex[static_cast<std::size_t>(i + 1)] - ex[static_cast<std::size_t>(i)])
                                 .cwiseAbs() *
                             (kCheck / (b - a)));
    const double ulp = 8.0 * std::numeric_limits<double>::epsilon() * std::max(std::fabs(a), std::fabs(b));
    for (int i = 0; i < kCheck; ++i) {
      const double u = 2.0 * (i + 0.5) / kCheck - 1.0;
      for (int c = 0; c < kComp; ++c) {
        double b1 = 0, b2 = 0;
        for (int k = n - 1; k >= 1; --k) {
          const double b0 = 2.0 * u * b1 - b2 + cf[static_cast<std::size_t>(k * kComp + c)];
          b2 = b1;
          b1 = b0;
        }
        const double v = u * b1 - b2 + cf[static_cast<std::size_t>(c)];
        if (std::fabs(v - ex[static_cast<std::size_t>(i)](c)) > tol * vmax(c) + ulp * slope(c))
          return false;
      }
    }
    return true;
  };
  struct Piece {
    double a, b;
    int depth;
  };
  std::vector<Piece> todo{{0.0, 1.0, 0}};
  cut_.push_back(0.0);
  while (!todo.empty()) {
    const Piece p = todo.back();
    todo.pop_back();
    std::array<double, kComp * n> cf{};
    if (fit(p.a, p.b, cf)) {
      coef_.push_back(cf);
      cut_.push_back(p.b);
      continue;
    }
    require(p.depth < 30, "tapered: the section table does not converge (characteristics too steep)");
    const double m = 0.5 * (p.a + p.b);
    todo.push_back({m, p.b, p.depth + 1});
    todo.push_back({p.a, m, p.depth + 1});
  }
  cut_.back() = 1.0;
}

std::size_t TaperedTable::cell_of(double t) const {
  const auto it = std::upper_bound(cut_.begin(), cut_.end(), t);
  const std::size_t k = it == cut_.begin() ? 0 : static_cast<std::size_t>(it - cut_.begin()) - 1;
  return std::min(k, cut_.size() - 2);
}

TaperedTable::Vec TaperedTable::eval(std::size_t k, double t) const {
  constexpr int n = kDeg + 1;
  const double a = cut_[k], b = cut_[k + 1];
  const double u = std::clamp(2.0 * (t - a) / (b - a) - 1.0, -1.0, 1.0);
  const std::array<double, kComp * n>& cf = coef_[k];
  using Map = Eigen::Map<const Vec>;
  Vec b1 = Vec::Zero(), b2 = Vec::Zero();
  for (int j = n - 1; j >= 1; --j) {
    const Vec b0 = 2.0 * u * b1 - b2 + Map(cf.data() + j * kComp);
    b2 = b1;
    b1 = b0;
  }
  return u * b1 - b2 + Map(cf.data());
}

TaperedTable::Vec TaperedTable::at(double t) const {
  require(finite(t) && t >= -1e-9 && t <= 1.0 + 1e-9, "tapered: normalized abscissa t = x/L outside [0, 1]");
  t = std::clamp(t, 0.0, 1.0);
  return eval(cell_of(t), t);
}

namespace {

std::array<double, 3> lin_bernstein_moments(double c0, double c1, double p) {
  const double r0 = p == 1.0 ? c0 : (p == 3.0 ? std::cbrt(c0) : std::pow(c0, 1.0 / p));
  const double r1 = p == 1.0 ? c1 : (p == 3.0 ? std::cbrt(c1) : std::pow(c1, 1.0 / p));
  const bool rising = r1 >= r0;
  const double a = rising ? r0 : r1, b = std::fabs(r1 - r0);
  std::array<double, 3> m{};
  if (b < a) {
    static const GaussRule g = gauss_legendre_01(kTaperedGauss);
    for (std::size_t i = 0; i < g.x.size(); ++i) {
      const double tau = g.x[i], w = g.w[i] / std::pow(a + b * tau, p);
      m[0] += w;
      m[1] += w * tau;
      m[2] += w * tau * tau;
    }
  } else {
    auto J = [&](double q) {
      if (q == -1.0) return std::log1p(b / a);
      return (std::pow(a + b, q + 1) - std::pow(a, q + 1)) / (q + 1);
    };
    const double j0 = J(-p), j1 = J(1 - p), j2 = J(2 - p);
    m[0] = j0 / b;
    m[1] = (j1 - a * j0) / (b * b);
    m[2] = (j2 - 2 * a * j1 + a * a * j0) / (b * b * b);
  }
  const std::array<double, 3> bt{m[0] - 2 * m[1] + m[2], 2 * (m[1] - m[2]), m[2]};
  return rising ? bt : std::array<double, 3>{bt[2], bt[1], bt[0]};
}

Mat6 lin_flexibility_exact(const TaperedVar& var, const Material& mat, double L) {
  tapered_compliance(var, mat, 0.0);
  tapered_compliance(var, mat, 1.0);
  const Exponents x = exponents_for(var.law);
  const SectionProps &o = var.orig, &e = var.ext;
  const double G = mat.G();
  struct Term {
    double c0, c1, p, mod;
  };
  const std::array<Term, 6> terms{Term{o.A, e.A, x.A, mat.E},   Term{o.Avy, e.Avy, x.Avy, G},
                                  Term{o.Avz, e.Avz, x.Avz, G}, Term{o.J, e.J, x.J, G},
                                  Term{o.Iy, e.Iy, x.Iy, mat.E}, Term{o.Iz, e.Iz, x.Iz, mat.E}};
  std::array<Mat6, 3> u;
  const double tt[3] = {0.0, 0.5, 1.0};
  for (int i = 0; i < 3; ++i) {
    u[static_cast<std::size_t>(i)] = unit_fields(L, tt[i] * L);
    const SectionProps sc = tapered_props_at(var, tt[i]);
    torsion_about_centre(u[static_cast<std::size_t>(i)], sc.ysc, sc.zsc);
  }
  Mat6 F = Mat6::Zero();
  for (int c = 0; c < 6; ++c) {
    const Term& t = terms[static_cast<std::size_t>(c)];
    if (t.c0 == 0.0 && t.c1 == 0.0) continue;
    const std::array<double, 3> beta = lin_bernstein_moments(t.c0, t.c1, t.p);
    Mat6 P[3];
    for (int i = 0; i < 3; ++i) {
      const auto row = u[static_cast<std::size_t>(i)].row(c);
      P[i] = row.transpose() * row;
    }
    F += (L / t.mod) * (beta[0] * P[0] + beta[1] * (2.0 * P[1] - 0.5 * (P[0] + P[2])) +
                        beta[2] * P[2]);
  }
  return F;
}

}

Mat6 tapered_flexibility(const TaperedVar& var, const Material& mat, double L, int gauss) {
  require(finite(L) && L > 0, "tapered: bar length must be > 0");
  if (var.law != TaperLaw::Para) {
    const Mat6 F = lin_flexibility_exact(var, mat, L);
    return 0.5 * (F + F.transpose());
  }
  GaussRule g = gauss_legendre_01(gauss);
  Mat6 F = Mat6::Zero();
  for (std::size_t k = 0; k < g.x.size(); ++k) {
    double t = g.x[k], w = g.w[k] * L, x = t * L;
    Vec6 d = tapered_compliance(var, mat, t);
    Mat6 u = unit_fields(L, x);
    const SectionProps sc = tapered_props_at(var, t);
    torsion_about_centre(u, sc.ysc, sc.zsc);
    Mat6 ud = u.transpose() * d.asDiagonal();
    F += w * (ud * u);
  }
  return 0.5 * (F + F.transpose());
}

Mat6 tapered_end_stiffness(const TaperedVar& var, const Material& mat, double L, int gauss) {
  Mat6 F = tapered_flexibility(var, mat, L, gauss);
  Eigen::LLT<Mat6> llt(F);
  require(llt.info() == Eigen::Success,
          "tapered: the end flexibility is not positive definite — check that SX, SY/SZ, IX, IY "
          "and IZ stay physical along the bar");
  Mat6 K = llt.solve(Mat6::Identity());
  return 0.5 * (K + K.transpose());
}

Mat12 tapered_ke(const TaperedVar& var, const Material& mat, double L, int gauss) {
  Mat6 Kjj = tapered_end_stiffness(var, mat, L, gauss);
  Eigen::Matrix<double, 6, 12> B = Eigen::Matrix<double, 6, 12>::Zero();
  B.block<6, 6>(0, 0) = -rigid_G(L).transpose();
  B.block<6, 6>(0, 6) = Mat6::Identity();
  Mat12 k = B.transpose() * Kjj * B;
  return 0.5 * (k + k.transpose());
}

TaperedSpanLoad TaperedSpanLoad::udl(const Vec3& q, double a, double b, const Vec3& c) {
  TaperedSpanLoad l;
  l.kind = Kind::Udl;
  l.qa = l.qb = q;
  l.ca = l.cb = c;
  l.a = a;
  l.b = b;
  return l;
}

TaperedSpanLoad TaperedSpanLoad::linear(const Vec3& qa, const Vec3& qb, double a, double b,
                                        const Vec3& ca, const Vec3& cb) {
  TaperedSpanLoad l;
  l.kind = Kind::Linear;
  l.qa = qa;
  l.qb = qb;
  l.ca = ca;
  l.cb = cb;
  l.a = a;
  l.b = b;
  return l;
}

TaperedSpanLoad TaperedSpanLoad::point(double a, const Vec3& F, const Vec3& M) {
  TaperedSpanLoad l;
  l.kind = Kind::Point;
  l.qa = F;
  l.ma = M;
  l.a = a;
  l.b = a;
  return l;
}

SpanResultant tapered_reduce_loads(const std::vector<TaperedSpanLoad>& loads, double L, double s0,
                                   double s1, double x, bool open_at_s1) {
  require(finite(L) && L > 0, "tapered: bar length must be > 0");
  double tol = 1e-12 * std::max(L, 1.0);
  SpanResultant out;
  for (const TaperedSpanLoad& ld : loads) {
    require(finite(ld.a) && ld.qa.allFinite() && ld.qb.allFinite() && ld.ma.allFinite() &&
                ld.ca.allFinite() && ld.cb.allFinite(),
            "tapered span load: non-finite abscissa or intensity");
    if (ld.kind == TaperedSpanLoad::Kind::Point) {
      require(ld.a >= -tol && ld.a <= L + tol, "tapered span load: point abscissa outside the bar");
      bool inside = ld.a >= s0 - tol && (open_at_s1 ? ld.a < s1 - tol : ld.a <= s1 + tol);
      if (!inside) continue;
      out.F += ld.qa;
      out.M += Vec3(ld.a - x, 0, 0).cross(ld.qa) + ld.ma;
      continue;
    }
    double a = ld.a, b = ld.b < 0 ? L : ld.b;
    require(finite(b) && a >= -tol && b <= L + tol && b >= a - tol,
            "tapered span load: abscissa range outside the bar");
    a = std::clamp(a, 0.0, L);
    b = std::clamp(b, 0.0, L);
    double len = b - a;
    if (len <= tol) continue;
    double lo = std::max(a, s0), hi = std::min(b, s1);
    if (hi <= lo) continue;
    Vec3 slope = (ld.kind == TaperedSpanLoad::Kind::Udl ? Vec3::Zero().eval()
                                                        : ((ld.qb - ld.qa) / len).eval());
    double u0 = lo - a, u1 = hi - a, x0 = x - a;
    double i0 = u1 - u0;
    double i1 = (u1 * u1 - u0 * u0) / 2.0;
    double i2 = (u1 * u1 * u1 - u0 * u0 * u0) / 3.0;
    Vec3 f = ld.qa * i0 + slope * i1;
    Vec3 lever = ld.qa * (i1 - x0 * i0) + slope * (i2 - x0 * i1);
    out.F += f;
    out.M += Vec3(0, -lever.z(), lever.y());
    const Vec3 cslope =
        ld.kind == TaperedSpanLoad::Kind::Udl ? Vec3::Zero().eval() : ((ld.cb - ld.ca) / len).eval();
    out.M += ld.ca * i0 + cslope * i1;
  }
  return out;
}

namespace {
Vec12 tapered_f0_on_table(const TaperedVar& var, const Material& mat, double L,
                          const std::vector<TaperedSpanLoad>& loads, int gauss);
}

Vec12 tapered_f0(const TaperedVar& var, const Material& mat, double L,
                 const std::vector<TaperedSpanLoad>& loads, int gauss) {
  require(finite(L) && L > 0, "tapered: bar length must be > 0");
  return tapered_f0_on_table(var, mat, L, loads, gauss);
}

Vec12 tapered_f0_strain(const TaperedVar& var, const Material& mat, double L, const Vec3& ea,
                        const Vec3& eb, int gauss) {
  require(finite(L) && L > 0, "tapered: bar length must be > 0");
  require(ea.allFinite() && eb.allFinite(), "tapered: non-finite imposed strain");
  Mat6 Kjj = tapered_end_stiffness(var, mat, L, gauss);
  GaussRule g = gauss_legendre_01(gauss);
  Vec6 d0 = Vec6::Zero();
  for (std::size_t k = 0; k < g.x.size(); ++k) {
    const double x = g.x[k] * L, w = g.w[k] * L, t = g.x[k];
    const Vec3 e = (1 - t) * ea + t * eb;
    Vec6 ev;
    ev << e(0), 0, 0, 0, -e(1), -e(2);
    d0 += w * (unit_fields(L, x).transpose() * ev);
  }
  Vec6 pj = -(Kjj * d0);
  Vec6 pi = -(rigid_G(L) * pj);
  Vec12 f0;
  f0 << -pi, -pj;
  return f0;
}

Vec12 tapered_f0_udl(const TaperedVar& var, const Material& mat, double L, const Vec3& q, double a,
                     double b, int gauss) {
  return tapered_f0(var, mat, L, {TaperedSpanLoad::udl(q, a, b)}, gauss);
}

Vec12 tapered_f0_linear(const TaperedVar& var, const Material& mat, double L, const Vec3& qa,
                        const Vec3& qb, double a, double b, int gauss) {
  return tapered_f0(var, mat, L, {TaperedSpanLoad::linear(qa, qb, a, b)}, gauss);
}

Vec12 tapered_f0_point(const TaperedVar& var, const Material& mat, double L, double a,
                       const Vec3& F, const Vec3& M, int gauss) {
  return tapered_f0(var, mat, L, {TaperedSpanLoad::point(a, F, M)}, gauss);
}

namespace {

struct TaperedKernel {
  Material mat;
  Mat6 Kjj;
  int gauss = kTaperedGauss;
  std::vector<double> t, wt, x, w;
  std::vector<Vec6> d;
  std::vector<Mat6> u;
  std::vector<double> ysc, zsc;
  std::shared_ptr<const TaperedTable> table;
};

TaperedKernel tapered_kernel(const TaperedVar& var, const Material& mat, double L,
                             int gauss = kTaperedGauss) {
  require(finite(L) && L > 0, "tapered: bar length must be > 0");
  TaperedKernel k;
  k.mat = mat;
  k.Kjj = tapered_end_stiffness(var, mat, L, gauss);
  k.gauss = gauss;
  const GaussRule g = gauss_legendre_01(gauss);
  for (std::size_t i = 0; i < g.x.size(); ++i) {
    const double x = g.x[i] * L;
    k.t.push_back(g.x[i]);
    k.wt.push_back(g.w[i]);
    k.x.push_back(x);
    k.w.push_back(g.w[i] * L);
    k.d.push_back(tapered_compliance(var, mat, x / L));
    Mat6 u = unit_fields(L, x);
    const SectionProps sc = tapered_props_at(var, x / L);
    torsion_about_centre(u, sc.ysc, sc.zsc);
    k.u.push_back(u);
    k.ysc.push_back(sc.ysc);
    k.zsc.push_back(sc.zsc);
  }
  return k;
}

Vec12 tapered_f0_kernel(const TaperedKernel& k, const TaperedVar& var, double L,
                        const std::vector<TaperedSpanLoad>& loads) {
  const std::vector<double> br = load_breakpoints(loads, L);
  Vec6 d0 = Vec6::Zero();
  if (!k.table && br.size() == 2) {
    for (std::size_t i = 0; i < k.x.size(); ++i) {
      SpanResultant r = tapered_reduce_loads(loads, L, k.x[i], L, k.x[i]);
      Vec6 s;
      s << r.F, r.M;
      s(3) += k.zsc[i] * s(1) - k.ysc[i] * s(2);
      d0 += k.w[i] * (k.u[i].transpose() * (k.d[i].asDiagonal() * s));
    }
  } else if (k.table) {
    const double iE = 1.0 / k.mat.E, iG = 1.0 / k.mat.G();
    for (std::size_t seg = 0; seg + 1 < br.size(); ++seg) {
      const double s0 = br[seg], s1 = br[seg + 1];
      if (s1 - s0 <= 0) continue;
      k.table->integrate(s0 / L, s1 / L, [&](double t, const TaperedTable::Vec& cc, double w) {
        const double x = t * L;
        Vec6 d;
        d << cc(0) * iE, cc(1) * iG, cc(2) * iG, cc(3) * iG, cc(4) * iE, cc(5) * iE;
        Mat6 u = unit_fields(L, x);
        torsion_about_centre(u, cc(6), cc(7));
        SpanResultant r = tapered_reduce_loads(loads, L, x, L, x);
        Vec6 sv;
        sv << r.F, r.M;
        sv(3) += cc(7) * sv(1) - cc(6) * sv(2);
        d0 += (w * L) * (u.transpose() * (d.asDiagonal() * sv));
      });
    }
  } else {
    for (std::size_t seg = 0; seg + 1 < br.size(); ++seg) {
      double s0 = br[seg], s1 = br[seg + 1], len = s1 - s0;
      if (len <= 0) continue;
      for (std::size_t q = 0; q < k.t.size(); ++q) {
        double x = s0 + k.t[q] * len, w = k.wt[q] * len;
        Vec6 d = tapered_compliance(var, k.mat, x / L);
        Mat6 u = unit_fields(L, x);
        SpanResultant r = tapered_reduce_loads(loads, L, x, L, x);
        Vec6 s;
        s << r.F, r.M;
        const SectionProps sc = tapered_props_at(var, x / L);
        torsion_about_centre(u, sc.ysc, sc.zsc);
        s(3) += sc.zsc * s(1) - sc.ysc * s(2);
        d0 += w * (u.transpose() * (d.asDiagonal() * s));
      }
    }
  }
  Vec6 pj = -(k.Kjj * d0);
  SpanResultant qres = tapered_reduce_loads(loads, L, 0.0, L, 0.0);
  Vec6 q;
  q << qres.F, qres.M;
  Vec6 pi = -(rigid_G(L) * pj) - q;
  Vec12 f0;
  f0 << -pi, -pj;
  return f0;
}

Vec12 tapered_f0_on_table(const TaperedVar& var, const Material& mat, double L,
                          const std::vector<TaperedSpanLoad>& loads, int gauss) {
  TaperedKernel k = tapered_kernel(var, mat, L, gauss);
  k.table = std::make_shared<const TaperedTable>(var);
  return tapered_f0_kernel(k, var, L, loads);
}

Vec12 tapered_f0_strain_kernel(const TaperedKernel& k, double L, const Vec3& ea, const Vec3& eb) {
  require(ea.allFinite() && eb.allFinite(), "tapered: non-finite imposed strain");
  Vec6 d0 = Vec6::Zero();
  for (std::size_t i = 0; i < k.t.size(); ++i) {
    const double x = k.t[i] * L, w = k.wt[i] * L, t = k.t[i];
    const Vec3 e = (1 - t) * ea + t * eb;
    Vec6 ev;
    ev << e(0), 0, 0, 0, -e(1), -e(2);
    d0 += w * (unit_fields(L, x).transpose() * ev);
  }
  Vec6 pj = -(k.Kjj * d0);
  Vec6 pi = -(rigid_G(L) * pj);
  Vec12 f0;
  f0 << -pi, -pj;
  return f0;
}

}

std::vector<TaperedStation> tapered_stations(const TaperedVar& var, const Material& mat, double L,
                                             const std::vector<TaperedSpanLoad>& loads,
                                             const Vec12& f_end_local, const Vec12& u_local,
                                             int n_stations) {
  require(finite(L) && L > 0, "tapered: bar length must be > 0");
  require(f_end_local.allFinite() && u_local.allFinite(),
          "tapered stations: non-finite end forces or displacements");
  int n = std::max(1, n_stations);
  std::vector<TaperedStation> st(static_cast<std::size_t>(n));

  const Vec3 Fi = f_end_local.segment<3>(0);
  const Vec3 Mi = f_end_local.segment<3>(3);
  auto cut = [&](double x, bool left) {
    SpanResultant l = tapered_reduce_loads(loads, L, 0.0, x, x, left);
    Vec3 F = Fi + l.F;
    Vec3 M = Mi + Vec3(-x, 0, 0).cross(Fi) + l.M;
    Vec6 s;
    s << -F, -M;
    return s;
  };

  for (int k = 0; k < n; ++k) {
    double x = n == 1 ? L / 2 : L * k / (n - 1);
    Vec6 s = cut(x, false);
    TaperedStation& t = st[static_cast<std::size_t>(k)];
    t.x = x;
    t.N = s(0);
    t.Vy = s(1);
    t.Vz = s(2);
    t.T = s(3);
    t.My = s(4);
    t.Mz = s(5);
  }

  if (n < 2) return st;

  double h = L / (n - 1);
  auto integrate2 = [&](int mom, int shr, double sgn, bool plane_xy, double dend0, double dendL,
                        auto set) {
    std::vector<double> dp(static_cast<std::size_t>(n), 0.0), v(static_cast<std::size_t>(n), 0.0);
    auto curv = [&](double x, bool left) {
      SectionProps s = tapered_props_at(var, x / L);
      double EI = mat.E * (plane_xy ? s.Iz : s.Iy);
      return sgn * cut(x, left)(mom) / EI;
    };
    auto gam = [&](double x, bool left) {
      SectionProps s = tapered_props_at(var, x / L);
      double Av = plane_xy ? s.Avy : s.Avz;
      if (Av <= 0) return 0.0;
      return cut(x, left)(shr) / (mat.G() * Av);
    };
    for (int k = 1; k < n; ++k) {
      std::size_t k0 = static_cast<std::size_t>(k - 1), k1 = static_cast<std::size_t>(k);
      double x0 = st[k0].x, x1 = st[k1].x, xm = 0.5 * (x0 + x1);
      double c0 = curv(x0, false), cm = curv(xm, false), c1 = curv(x1, false);
      v[k1] = v[k0] + h * dp[k0] + h * h / 6.0 * (c0 + 2.0 * cm);
      dp[k1] = dp[k0] + h / 6.0 * (c0 + 4.0 * cm + c1);
      v[k1] += h / 6.0 * (gam(x0, false) + 4.0 * gam(xm, false) + gam(x1, true));
    }
    double a0 = dend0 - v[0];
    double a1 = (dendL - (v[static_cast<std::size_t>(n - 1)] + a0)) / L;
    for (int k = 0; k < n; ++k)
      set(k, v[static_cast<std::size_t>(k)] + a0 + a1 * st[static_cast<std::size_t>(k)].x);
  };
  integrate2(5, 1, +1.0, true, u_local(1), u_local(7), [&](int k, double val) {
    st[static_cast<std::size_t>(k)].defl.y() = val;
  });
  integrate2(4, 2, -1.0, false, u_local(2), u_local(8), [&](int k, double val) {
    st[static_cast<std::size_t>(k)].defl.z() = val;
  });

  auto eps = [&](double x, bool left) {
    SectionProps s = tapered_props_at(var, x / L);
    return cut(x, left)(0) / (mat.E * s.A);
  };
  double u = u_local(0);
  st[0].defl.x() = u;
  for (int k = 1; k < n; ++k) {
    double x0 = st[static_cast<std::size_t>(k - 1)].x, x1 = st[static_cast<std::size_t>(k)].x;
    double xm = 0.5 * (x0 + x1);
    u += h / 6.0 * (eps(x0, false) + 4.0 * eps(xm, false) + eps(x1, true));
    st[static_cast<std::size_t>(k)].defl.x() = u;
  }
  return st;
}

bool SpecialLimits::any() const {
  for (double c : cap)
    if (c != 0.0) return true;
  return false;
}

void SpecialLimits::validate() const {
  for (std::size_t i = 0; i < cap.size(); ++i)
    require(finite(cap[i]) && cap[i] >= 0.0,
            "CARA SPECIAL: force threshold " + std::to_string(i) +
                " must be finite and >= 0 (0 = unlimited, the component stays elastic)");
}

std::array<double, 6> special_demands(const Vec12& f_local) {
  require(f_local.allFinite(), "CARA SPECIAL: non-finite member end forces");
  std::array<double, 6> d{};
  for (int c = 0; c < 6; ++c)
    d[static_cast<std::size_t>(c)] = std::max(std::fabs(f_local(c)), std::fabs(f_local(c + 6)));
  return d;
}

std::array<double, 6> special_ratios(const SpecialLimits& lim, const Vec12& f_local) {
  lim.validate();
  std::array<double, 6> d = special_demands(f_local);
  std::array<double, 6> r{};
  for (std::size_t c = 0; c < 6; ++c) {
    double cap = lim.cap[c];
    r[c] = (cap == 0.0 || d[c] <= cap) ? 1.0 : cap / d[c];
  }
  return r;
}

Vec12 special_clamp(const SpecialLimits& lim, const Vec12& f_local) {
  std::array<double, 6> r = special_ratios(lim, f_local);
  Vec12 out = f_local;
  for (int c = 0; c < 6; ++c) {
    double s = r[static_cast<std::size_t>(c)];
    out(c) *= s;
    out(c + 6) *= s;
  }
  return out;
}

std::array<double, 12> special_dof_scales(const SpecialLimits& lim, const Vec12& f_local) {
  std::array<double, 6> r = special_ratios(lim, f_local);
  std::array<double, 12> s{};
  for (int c = 0; c < 6; ++c) {
    double v = std::sqrt(r[static_cast<std::size_t>(c)]);
    s[static_cast<std::size_t>(c)] = v;
    s[static_cast<std::size_t>(c + 6)] = v;
  }
  return s;
}

Mat12 special_secant_stiffness(const Mat12& k_local, const std::array<double, 12>& scales) {
  for (double s : scales)
    require(finite(s) && s >= 0.0, "CARA SPECIAL: secant scale must be finite and >= 0");
  Mat12 out;
  for (int i = 0; i < 12; ++i)
    for (int j = 0; j < 12; ++j)
      out(i, j) = scales[static_cast<std::size_t>(i)] * scales[static_cast<std::size_t>(j)] *
                  k_local(i, j);
  return out;
}

double special_overshoot(const SpecialLimits& lim, const Vec12& f_local) {
  lim.validate();
  std::array<double, 6> d = special_demands(f_local);
  double worst = 0.0;
  for (std::size_t c = 0; c < 6; ++c) {
    if (lim.cap[c] == 0.0) continue;
    worst = std::max(worst, d[c] / lim.cap[c] - 1.0);
  }
  return worst;
}

void install_tapered(Model& m, Id bid, const TaperedVar& var) {
  const Bar* found = nullptr;
  try {
    const std::size_t ix = static_cast<std::size_t>(m.bar_index(bid));
    if (m.bars[ix].id == bid) found = &m.bars[ix];
  } catch (const Error&) {
  }
  if (!found) {
    auto it = std::find_if(m.bars.begin(), m.bars.end(), [&](const Bar& b) { return b.id == bid; });
    if (it != m.bars.end()) found = &*it;
  }
  require(found, "tapered bar: unknown bar " + std::to_string(bid));
  const Bar& bar = *found;
  const Material& mat = m.material(bar.material);
  double L = (m.node(bar.nj).x + bar.ecc[1] - m.node(bar.ni).x - bar.ecc[0]).norm();
  TaperedBar tb;
  tb.ke = tapered_ke(var, mat, L);
  tb.source.law = var.law == TaperLaw::LinY ? "lin_y" : var.law == TaperLaw::LinZ ? "lin_z" : "para";
  tb.source.orig = var.orig;
  tb.source.mid = var.mid;
  tb.source.ext = var.ext;
  tb.props = tapered_props_law(var);
  Mat3 R = bar_rotation(m.node(bar.ni).x + bar.ecc[0], m.node(bar.nj).x + bar.ecc[1], bar.roll);
  double rho = mat.rho;
  Id id_for_msg = bid;
  tb.table = std::make_shared<const TaperedTable>(var);
  TaperedKernel kern = tapered_kernel(var, mat, L);
  kern.table = tb.table;
  auto kernel = std::make_shared<const TaperedKernel>(std::move(kern));
  struct SpanBasis {
    std::mutex mu;
    std::map<std::tuple<int, double, double>, std::array<Vec12, 6>> by_span;
    std::map<std::pair<double, double>, std::array<Vec12, 6>> couple_by_span;
  };
  auto basis = std::make_shared<SpanBasis>();
  tb.f0 = [var, mat, L, R, rho, id_for_msg, para = var.law == TaperLaw::Para, ke = tb.ke, kernel,
           basis](const Load& l) -> Vec12 {
    const TaperedKernel& K = *kernel;
    auto f0_span = [&](const TaperedSpanLoad& ld) -> Vec12 {
      const bool point = ld.kind == TaperedSpanLoad::Kind::Point;
      const auto key = std::make_tuple(point ? 2 : 1, ld.a, ld.b);
      std::array<Vec12, 6> B;
      bool found = false;
      {
        std::lock_guard<std::mutex> lock(basis->mu);
        if (auto it = basis->by_span.find(key); it != basis->by_span.end()) {
          B = it->second;
          found = true;
        }
      }
      if (!found) {
        for (int c = 0; c < 3; ++c) {
          const Vec3 e = Vec3::Unit(c), z = Vec3::Zero();
          B[c] = tapered_f0_kernel(K, var, L, {point ? TaperedSpanLoad::point(ld.a, e, z)
                                                     : TaperedSpanLoad::linear(e, z, ld.a, ld.b)});
          B[3 + c] = tapered_f0_kernel(K, var, L, {point ? TaperedSpanLoad::point(ld.a, z, e)
                                                         : TaperedSpanLoad::linear(z, e, ld.a, ld.b)});
        }
        std::lock_guard<std::mutex> lock(basis->mu);
        basis->by_span.emplace(key, B);
      }
      const Vec3& second = point ? ld.ma : ld.kind == TaperedSpanLoad::Kind::Udl ? ld.qa : ld.qb;
      Vec12 f = Vec12::Zero();
      for (int c = 0; c < 3; ++c) f += ld.qa(c) * B[c] + second(c) * B[3 + c];
      if (!point && (ld.ca.squaredNorm() > 0 || ld.cb.squaredNorm() > 0)) {
        const auto ckey = std::make_pair(ld.a, ld.b);
        std::array<Vec12, 6> C;
        bool have = false;
        {
          std::lock_guard<std::mutex> lock(basis->mu);
          if (auto it = basis->couple_by_span.find(ckey); it != basis->couple_by_span.end()) {
            C = it->second;
            have = true;
          }
        }
        if (!have) {
          for (int c = 0; c < 3; ++c) {
            const Vec3 e = Vec3::Unit(c), z = Vec3::Zero();
            C[c] = tapered_f0_kernel(K, var, L, {TaperedSpanLoad::linear(z, z, ld.a, ld.b, e, z)});
            C[3 + c] = tapered_f0_kernel(K, var, L, {TaperedSpanLoad::linear(z, z, ld.a, ld.b, z, e)});
          }
          std::lock_guard<std::mutex> lock(basis->mu);
          basis->couple_by_span.emplace(ckey, C);
        }
        const Vec3& cs = ld.kind == TaperedSpanLoad::Kind::Udl ? ld.ca : ld.cb;
        for (int c = 0; c < 3; ++c) f += ld.ca(c) * C[c] + cs(c) * C[3 + c];
      }
      return f;
    };
    auto to_local = [&](const Vec3& v) {
      return l.frame == LoadFrame::Local ? v : Vec3(R * v);
    };
    const Vec3 q_mid = l.kind == Load::Kind::BarLinear ? Vec3(0.5 * (l.F + l.F2)) : l.F;
    const double pf = l.frame == LoadFrame::GlobalProjected
                          ? projected_load_factor(R.row(0), q_mid)
                          : 1.0;
    auto proj = [&](const Vec3& v) { return Vec3(pf * v); };
    double a = l.relative ? l.a * L : l.a;
    double b = l.b < 0 ? -1.0 : (l.relative ? l.b * L : l.b);
    switch (l.kind) {
      case Load::Kind::BarUdl:
        return f0_span(TaperedSpanLoad::udl(to_local(proj(l.F)), a, b, to_local(proj(l.M))));
      case Load::Kind::BarLinear:
        return f0_span(TaperedSpanLoad::linear(to_local(proj(l.F)), to_local(proj(l.F2)), a, b,
                                               to_local(proj(l.M)), to_local(proj(l.M2))));
      case Load::Kind::BarPoint:
        return f0_span(TaperedSpanLoad::point(a, to_local(l.F), to_local(l.M)));
      case Load::Kind::BarThermal: {
        const Vec3 e(mat.alpha * l.dt, -mat.alpha * l.gz, mat.alpha * l.gy);
        return tapered_f0_strain_kernel(K, L, e, e);
      }
      case Load::Kind::Prestrain: {
        require(l.kappa_x == 0, "tapered bar: an imposed twist rate (kappa_x) is not supported on bar " +
                                    std::to_string(id_for_msg));
        const Vec3 e(l.strain, l.kappa_y, l.kappa_z);
        return tapered_f0_strain_kernel(K, L, e, e);
      }
      case Load::Kind::PrestrainLinear:
        require(l.kappa_x == 0 && l.kappa_x2 == 0,
                "tapered bar: an imposed twist rate (kappa_x) is not supported on bar " + std::to_string(id_for_msg));
        return tapered_f0_strain_kernel(K, L, Vec3(l.strain, l.kappa_y, l.kappa_z),
                                        Vec3(l.strain2, l.kappa_y2, l.kappa_z2));
      case Load::Kind::PrestrainParabolic:
        fail("tapered bar: a parabolic imposed strain is not supported on bar " + std::to_string(id_for_msg) +
             " (linear imposed fields only)");
      case Load::Kind::PrestrainPoint:
        if (l.frame == LoadFrame::Local) {
          const double xa = std::clamp(l.relative ? l.a * L : l.a, 0.0, L);
          const double thz = -l.kappa_z, thy = -l.kappa_y;
          Vec6 tip;
          tip << l.strain, l.dvy + thz * (L - xa), l.dvz - thy * (L - xa), l.dthx, thy, thz;
          return Vec12(ke.block<12, 6>(0, 6) * tip);
        }
        fail("tapered bar: a concentrated dislocation in global axes is not carried on bar " +
             std::to_string(id_for_msg) + " non portee");
      case Load::Kind::SelfWeight: {
        if (!para) {
          Vec3 qa = R * (rho * tapered_props_at(var, 0.0).A * l.g);
          Vec3 qb = R * (rho * tapered_props_at(var, 1.0).A * l.g);
          return f0_span(TaperedSpanLoad::linear(qa, qb, 0.0, -1.0));
        }
        Vec12 f0 = Vec12::Zero();
        constexpr int kPieces = 64;
        for (int k = 0; k < kPieces; ++k) {
          const double u0 = static_cast<double>(k) / kPieces, u1 = static_cast<double>(k + 1) / kPieces;
          Vec3 qa = R * (rho * tapered_props_at(var, u0).A * l.g);
          Vec3 qb = R * (rho * tapered_props_at(var, u1).A * l.g);
          f0 += f0_span(TaperedSpanLoad::linear(qa, qb, u0 * L, u1 * L));
        }
        return f0;
      }
      default:
        fail("tapered bar: load kind not carried on bar " + std::to_string(id_for_msg) +
             " (DEFOR CON: documented limitation, tapered.h)");
    }
  };
  m.tapered[bid] = std::move(tb);
}

TaperedBar tapered_at_modulus_scale(const TaperedBar& tb, double s, Id bid) {
  require(std::isfinite(s) && s > 0,
          "tapered bar: modulus scale must be finite and > 0 on bar " + std::to_string(bid));
  require(!tb.source.law.empty() && !tb.f0_span && !tb.recover,
          "tapered bar: a custom member kernel cannot take the modulus of its age on bar " +
              std::to_string(bid));
  if (s == 1.0) return tb;
  TaperedBar out = tb;
  out.ke = s * tb.ke;
  out.f0 = [f0 = tb.f0, s](const Load& l) -> Vec12 {
    switch (l.kind) {
      case Load::Kind::BarThermal:
      case Load::Kind::Prestrain:
      case Load::Kind::PrestrainLinear:
      case Load::Kind::PrestrainParabolic:
      case Load::Kind::PrestrainPoint:
        return s * f0(l);
      default:
        return f0(l);
    }
  };
  return out;
}

}
