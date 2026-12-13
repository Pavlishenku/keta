#include "keta/legacy_trace.h"

#include <algorithm>
#include <cmath>
#include <utility>

namespace keta::legacy {

namespace {

void slope_spline(const std::vector<double>& t, const std::vector<double>& v,
                  const std::vector<int>& type, std::vector<double>& m) {
  const std::size_t n = t.size();
  auto next = [&](std::size_t i) { return i + 1 < n && type[i + 1] == 6 ? i + 2 : i + 1; };
  std::size_t s = 0;
  while (s + 1 < n) {
    std::size_t j = next(s);
    double h1 = t[j] - t[s], d1 = v[j] - v[s];
    require(h1 >= 1e-14, "CABLE TRACE — deux points de passage confondus");
    double E, F;
    if (type[s] < 1) {
      E = 1.5 * d1 / h1;
      F = -0.5;
    } else {
      E = m[s];
      F = 0.0;
    }
    struct Row {
      std::size_t i;
      double E, F;
    };
    std::vector<Row> rows{{s, E, F}};
    while (j + 1 < n && type[j] < 1) {
      const std::size_t k = next(j);
      const double h2 = t[k] - t[j], d2 = v[k] - v[j];
      require(h2 >= 1e-14, "CABLE TRACE — deux points de passage confondus");
      const double a = 1 / h1, b = 1 / h2;
      const double den = F * a + 2 * (a + b);
      require(std::fabs(den) >= 1e-14, "CABLE TRACE — spline singuliere");
      E = (3 * (d2 / (h2 * h2) + d1 / (h1 * h1)) - a * E) / den;
      F = -b / den;
      rows.push_back({j, E, F});
      j = k;
      h1 = h2;
      d1 = d2;
    }
    if (type[j] < 1) m[j] = (-0.5 * E + 1.5 * d1 / h1) / (1 + 0.5 * F);
    double mm = m[j];
    for (auto it = rows.rbegin(); it != rows.rend(); ++it) {
      mm = it->E + it->F * mm;
      m[it->i] = mm;
    }
    s = j;
  }
}

double curvature(const Vec3& d1, const Vec3& d2) {
  const double a2 = d1.squaredNorm();
  if (a2 <= 0) return 0.0;
  return d1.cross(d2).norm() / (a2 * std::sqrt(a2));
}

}

SpatialTrace legacy_spatial_trace(const std::vector<SpatialPoint>& pts_in, bool plane) {
  std::vector<SpatialPoint> pts;
  for (const SpatialPoint& q : pts_in) {
    SpatialPoint x = q;
    if (plane && x.type != 6) {
      if (x.type == 1 || x.type == 2) x.type = 3 - x.type;
      if (x.type >= 1 && x.type <= 3) std::swap(x.a, x.b);
    }
    pts.push_back(x);
    if (x.type == 6)
      for (int k = 0; k < 3; ++k) pts.push_back(SpatialPoint{Vec3::Zero(), 7, 0, 0});
  }
  const std::size_t n = pts.size();
  SpatialTrace tr;
  tr.t.assign(n, 0.0);
  tr.P.resize(n);
  tr.T.assign(n, Vec3::Zero());
  tr.type.resize(n);
  tr.R.assign(n, 0.0);
  for (std::size_t i = 0; i < n; ++i) {
    tr.P[i] = pts[i].p;
    tr.type[i] = pts[i].type;
    if (pts[i].type == 6) tr.R[i] = pts[i].a;
  }
  require(n >= 2, "CABLE TRACE — moins de deux points");
  require(tr.type[0] != 6 && tr.type[n - 1] != 7,
          "CABLE TRACE — un pole RAYON doit etre entre deux points");
  auto& typ = tr.type;
  auto& P = tr.P;
  auto& T = tr.T;
  Vec3 prev = P[0];
  double acc = 0;
  for (std::size_t i = 1; i < n; ++i) {
    if (typ[i] == 7) continue;
    const Vec3 d = P[i] - prev;
    const double L1 = d.norm();
    if (typ[i] != 6) {
      acc += L1;
      tr.t[i] = acc;
      prev = P[i];
      continue;
    }
    require(i + 4 < n && L1 >= 1e-14, "CABLE TRACE — pole RAYON sans point apres lui");
    const Vec3 u1 = d / L1;
    const Vec3 e = P[i + 4] - P[i];
    const double L2 = e.norm();
    require(L2 >= 1e-14, "CABLE TRACE — pole RAYON confondu avec le point suivant");
    const Vec3 u2 = e / L2;
    const double c = u1.dot(u2), R = tr.R[i];
    require(R >= 1e-14 && 1 + c >= 1e-14,
            "CABLE TRACE — pole RAYON : rayon nul ou cable qui rebrousse");
    const double dt = 1 - c > 0 ? R * std::sqrt((1 - c) / (1 + c)) : 0.0;
    require(dt <= std::min(L1, L2) + 1e-14,
            "CABLE TRACE — pole RAYON : le raccordement depasse un cote du pole");
    if (typ[i - 1] == 0) typ[i - 1] = 8;
    if (typ[i - 1] == 7 || typ[i - 1] == 8) T[i - 1] = u1;
    typ[i + 1] = 7;
    P[i + 1] = P[i] - dt * u1;
    T[i + 1] = u1;
    if (typ[i + 4] == 0) typ[i + 4] = 8;
    if (typ[i + 4] == 7 || typ[i + 4] == 8) T[i + 4] = u2;
    typ[i + 3] = 7;
    P[i + 3] = P[i] + dt * u2;
    T[i + 3] = u2;
    const double dm = c < 1 ? std::sqrt(1 - c * c) * R / ((std::sqrt(2 * (1 + c)) + 2) * (1 + c)) : 0.0;
    typ[i + 2] = 7;
    P[i + 2] = P[i] + dm * (u2 - u1);
    T[i + 2] = u1 + u2;
    tr.t[i] = 0;
    for (std::size_t k = i + 1; k <= i + 3; ++k) {
      acc += (P[k] - prev).norm();
      tr.t[k] = acc;
      prev = P[k];
    }
    i += 3;
  }
  bool pente = false;
  for (std::size_t i = 0; i < n; ++i) {
    const double a = pts[i].a, b = pts[i].b;
    if (typ[i] == 1) {
      T[i].x() = std::cos(a);
      T[i].y() = std::sin(a);
    } else if (typ[i] == 2) {
      typ[i] = -2;
      pente = true;
    } else if (typ[i] == 3) {
      T[i] = Vec3(std::cos(a) * std::cos(b), std::sin(a) * std::cos(b), std::sin(b));
    } else if (typ[i] == 4) {
      if (i + 1 == n) {
        typ[i] = 0;
      } else {
        const std::size_t j = i + 1;
        T[i] = (P[j] - P[i]) / (tr.t[j] - tr.t[i]);
        T[j] = T[i];
        typ[j] = 5;
      }
    }
  }
  auto run = [&](int k) {
    std::vector<double> v(n), m(n);
    for (std::size_t i = 0; i < n; ++i) {
      v[i] = P[i][k];
      m[i] = T[i][k];
    }
    slope_spline(tr.t, v, typ, m);
    for (std::size_t i = 0; i < n; ++i) T[i][k] = m[i];
  };
  run(0);
  run(1);
  if (pente) {
    for (std::size_t i = 0; i < n; ++i) {
      if (typ[i] != -2) continue;
      typ[i] = 2;
      const double b = pts[i].b;
      T[i].z() = std::hypot(T[i].x(), T[i].y()) * std::sin(b);
      T[i].x() *= std::cos(b);
      T[i].y() *= std::cos(b);
    }
    run(0);
    run(1);
  }
  for (int& x : typ)
    if (x == 1) x = -1;
  run(2);
  for (int& x : typ)
    if (x == -1) x = 1;
  for (std::size_t i = 0; i + 1 < n; ++i) {
    if (typ[i] == 6) continue;
    const std::size_t j = typ[i + 1] == 6 ? i + 2 : i + 1;
    SpatialTrace::Stretch st;
    st.i = i;
    st.j = j;
    st.h = tr.t[j] - tr.t[i];
    require(st.h >= 1e-14, "CABLE TRACE — deux points de passage confondus");
    const double h = st.h;
    const Vec3 q = (P[j] - P[i]) / h;
    st.c[0] = P[i];
    st.c[1] = T[i];
    st.c[2] = (3 * q - 2 * T[i] - T[j]) / h;
    st.c[3] = (T[i] - 2 * q + T[j]) / (h * h);
    tr.stretches.push_back(st);
  }
  return tr;
}

std::vector<Vec3> legacy_spatial_polygon(const SpatialTrace& tr, double pas, bool pretension,
                                      bool exterieur, std::vector<double>* dalpha,
                                      std::vector<char>* free_run) {
  if (dalpha) dalpha->clear();
  if (free_run) free_run->clear();
  const double p = pas > 0 ? pas : 0.25;
  const double klo = 0.02 / p, khi = 0.1 / p;
  std::vector<Vec3> V;
  if (tr.stretches.empty()) return V;
  V.push_back(tr.P[tr.stretches.front().i]);
  double kap = 0;
  std::size_t si = 0;
  const std::size_t n = tr.t.size();
  for (std::size_t i = 0; i + 1 < n; ++i) {
    if (tr.type[i] == 6) {
      kap = tr.R[i] > 0 ? 1.0 / tr.R[i] : 0.0;
      continue;
    }
    const SpatialTrace::Stretch& st = tr.stretches[si++];
    const double h = st.h;
    bool straight = false;
    if (tr.type[i] != 7) {
      kap = 0;
      for (double u : {0.0, 0.5 * h, h}) kap = std::max(kap, curvature(st.d1(u), st.d2(u)));
    }
    if (exterieur) {
      const Vec3 ta = st.d1(0), tb = st.d1(h);
      double k3 = 0;
      for (double u : {0.0, 0.5 * h, h}) k3 = std::max(k3, curvature(st.d1(u), st.d2(u)));
      straight = (ta - tb).norm() <= 1e-12 * std::max(1.0, ta.norm()) && k3 <= 1e-5;
    }
    double step = kap < klo ? 5 * p : kap > khi ? 0.5 * p : 5 * p - 4.5 * p * (kap - klo) / (khi - klo);
    if (pretension) step = 0.5 * p;
    int m = static_cast<int>(std::floor(h / step + 1e-5)) + 1;
    if (straight) m = 1;
    Vec3 ta = st.d1(0).normalized();
    for (int q = 1; q <= m; ++q) {
      V.push_back(q == m ? tr.P[st.j] : st.at(q * h / m));
      const Vec3 tb = st.d1(q * h / m).normalized();
      if (dalpha) dalpha->push_back(std::acos(std::clamp(ta.dot(tb), -1.0, 1.0)));
      if (free_run) free_run->push_back(straight ? 1 : 0);
      ta = tb;
    }
  }
  return V;
}

}
