#include "keta/legacy_cables.h"

#include <algorithm>
#include <cmath>
#include <string>

#include "keta/element.h"
#include "keta/prestress.h"

namespace keta::legacy {

namespace {

struct Stretch {
  double a = 0, b = 0;
  int kind = 0;
  const PolySegment* g = nullptr;
  double phi0 = 0, phi1 = 0;
  Vec3 r(double u) const {
    if (kind == 1) return g->p[0] + u * (g->p[1] + u * (g->p[2] + u * g->p[3]));
    if (kind == 2) {
      const double f = phi0 + u * (phi1 - phi0);
      return g->C - g->R * std::cos(f) * g->U + g->R * std::sin(f) * g->D;
    }
    return Vec3(a + u * (b - a), 0, 0);
  }
};

Vec3 eval_s(const Tendon& t, double s) { return Vec3(s, tendon_ey(t, s), tendon_ez(t, s)); }

void curvature(const Tendon& t, const Stretch& st, double u, double& k, Vec3& tan) {
  Vec3 d1, d2;
  if (st.kind == 1) {
    const auto& p = st.g->p;
    d1 = p[1] + 2 * u * p[2] + 3 * u * u * p[3];
    d2 = 2 * p[2] + 6 * u * p[3];
  } else if (st.kind == 2) {
    const double f = st.phi0 + u * (st.phi1 - st.phi0), w = st.phi1 - st.phi0;
    d1 = w * st.g->R * (std::sin(f) * st.g->U + std::cos(f) * st.g->D);
    k = 1.0 / st.g->R;
    tan = d1.normalized();
    return;
  } else {
    const double h = st.b - st.a;
    const double s = std::clamp(st.a + u * h, st.a + 1e-9 * h, st.b - 1e-9 * h);
    d1 = Vec3(1.0, tendon_dey(t, s), tendon_dez(t, s));
    d2 = Vec3(0.0, tendon_d2ey(t, s), tendon_d2ez(t, s));
  }
  const double n = d1.norm();
  k = n > 0 ? d1.cross(d2).norm() / (n * n * n) : 0.0;
  tan = n > 0 ? Vec3(d1 / n) : Vec3(1, 0, 0);
}

}

LegacyPolygon legacy_polygon(const Model& model, const Tendon& t, std::vector<double> breaks,
                       double pas, bool pretension, bool exterieur) {
  const double p = pas > 0 ? pas : 0.25;
  const double Lchain = tendon_chain_length(model, t);
  const double sb = std::clamp(t.s_begin, 0.0, Lchain);
  const double se = t.s_end < 0 ? Lchain : std::clamp(t.s_end, sb, Lchain);
  const double tol = 1e-7 * std::max(1.0, Lchain);
  breaks.push_back(sb);
  breaks.push_back(se);
  for (const PolySegment& g : t.profile) {
    if (g.exact == 0) continue;
    breaks.push_back(g.s0);
    breaks.push_back(g.s1);
    if (g.exact == 2) {
      const Vec3 m = g.C - g.R * std::cos(0.5 * g.th) * g.U + g.R * std::sin(0.5 * g.th) * g.D;
      breaks.push_back(m.x());
    }
  }
  std::sort(breaks.begin(), breaks.end());
  std::vector<double> bk;
  for (double x : breaks)
    if (x >= sb - tol && x <= se + tol && (bk.empty() || x > bk.back() + tol))
      bk.push_back(std::clamp(x, sb, se));
  LegacyPolygon poly;
  if (bk.size() < 2) return poly;
  double arc_k = 0;
  poly.s.push_back(bk.front());
  poly.x.push_back(eval_s(t, bk.front()));
  for (std::size_t i = 0; i + 1 < bk.size(); ++i) {
    Stretch st;
    st.a = bk[i];
    st.b = bk[i + 1];
    const double mid = 0.5 * (st.a + st.b);
    for (const PolySegment& g : t.profile) {
      if (mid < g.s0 || mid > g.s1) continue;
      if (g.exact == 1 && std::fabs(g.s0 - st.a) <= tol && std::fabs(g.s1 - st.b) <= tol) {
        st.kind = 1;
        st.g = &g;
      } else if (g.exact == 2) {
        st.kind = 2;
        st.g = &g;
        st.phi0 = std::fabs(g.s0 - st.a) <= tol ? 0.0 : 0.5 * g.th;
        st.phi1 = std::fabs(g.s1 - st.b) <= tol ? g.th : 0.5 * g.th;
      }
      break;
    }
    auto pos = [&](double u) {
      if (st.kind != 0) {
        Vec3 r = st.r(u);
        if (u <= 0) r.x() = st.a;
        if (u >= 1) r.x() = st.b;
        return r;
      }
      return eval_s(t, st.a + u * (st.b - st.a));
    };
    double kmax = 0;
    Vec3 tg[3];
    for (int j = 0; j < 3; ++j) {
      double k;
      curvature(t, st, 0.5 * j, k, tg[j]);
      kmax = std::max(kmax, k);
    }
    const bool straight = kmax <= 1e-5 && (tg[0] - tg[2]).norm() <= 1e-9 && (tg[0] - tg[1]).norm() <= 1e-9;
    if (straight && arc_k > 0) kmax = std::max(kmax, arc_k);
    arc_k = st.kind == 2 && std::fabs(st.b - st.g->s1) <= tol ? 1.0 / st.g->R : 0.0;
    const double klo = 0.02 / p, khi = 0.1 / p;
    double step = kmax < klo ? 5 * p : kmax > khi ? 0.5 * p : 5 * p - 4.5 * p * (kmax - klo) / (khi - klo);
    if (pretension) step = 0.5 * p;
    const double h = (pos(1.0) - pos(0.0)).norm();
    int n = static_cast<int>(std::floor(h / step + 1e-5)) + 1;
    if (exterieur && straight) n = 1;
    for (int j = 1; j <= n; ++j) {
      const Vec3 r = pos(static_cast<double>(j) / n);
      poly.s.push_back(r.x());
      poly.x.push_back(r);
    }
  }
  poly.xl.assign(poly.x.size(), 0.0);
  for (std::size_t k = 0; k + 1 < poly.x.size(); ++k) {
    poly.chord.push_back((poly.x[k + 1] - poly.x[k]).norm());
    poly.xl[k + 1] = poly.xl[k] + poly.chord.back();
  }
  return poly;
}

LegacyPolygon legacy_polygon_spatial(const Model& model, const Tendon& t, const std::vector<Vec3>& g) {
  LegacyPolygon poly;
  const std::size_t nb = t.bars.size();
  if (g.size() < 2 || nb == 0) return poly;
  struct Seg {
    Vec3 a, d;
    Mat3 R;
    double s0 = 0, L = 0;
  };
  std::vector<Seg> sg(nb);
  double acc = 0;
  for (std::size_t bi = 0; bi < nb; ++bi) {
    const Bar& b = model.bar(t.bars[bi]);
    const bool flip = bi < t.flips.size() && t.flips[bi];
    const Vec3 xi = model.node(b.ni).x, xj = model.node(b.nj).x;
    Seg& q = sg[bi];
    q.R = bar_rotation(xi, xj, b.roll);
    if (flip) q.R.row(0) = -q.R.row(0);
    q.a = flip ? xj : xi;
    q.L = (xj - xi).norm();
    q.d = q.R.row(0).transpose();
    q.s0 = acc;
    acc += q.L;
  }
  poly.g = g;
  for (const Vec3& x : g) {
    double best = 1e300, s = 0;
    Vec3 loc = Vec3::Zero();
    for (std::size_t bi = 0; bi < nb; ++bi) {
      const Seg& q = sg[bi];
      if (q.L <= 0) continue;
      const double raw = (x - q.a).dot(q.d);
      double u = std::clamp(raw, 0.0, q.L);
      const double dist = (x - (q.a + u * q.d)).norm();
      if (dist < best) {
        best = dist;
        if ((bi == 0 && raw < 0) || (bi + 1 == nb && raw > q.L)) u = raw;
        const Vec3 off = x - (q.a + u * q.d);
        s = q.s0 + u;
        loc = Vec3(s, q.R.row(1).dot(off), q.R.row(2).dot(off));
      }
    }
    poly.s.push_back(s);
    poly.x.push_back(loc);
  }
  poly.xl.assign(g.size(), 0.0);
  for (std::size_t k = 0; k + 1 < g.size(); ++k) {
    poly.chord.push_back((g[k + 1] - g[k]).norm());
    poly.xl[k + 1] = poly.xl[k] + poly.chord.back();
  }
  return poly;
}

std::vector<double> legacy_reading_abscissae(const LegacyPolygon& poly) {
  std::vector<double> r(poly.s);
  for (std::size_t k = 1; k < r.size(); ++k) r[k] = std::max(r[k], r[k - 1]);
  return r;
}

std::vector<double> legacy_vertex_forces(const ForceProfile& fp, const std::vector<double>& s,
                                         double fraction) {
  std::vector<double> T(s.size());
  const double tol = s.empty() ? 0.0 : 1e-9 * std::max(1.0, std::fabs(s.back() - s.front()));
  std::size_t rank = 0;
  for (std::size_t k = 0; k < s.size(); ++k) {
    rank = k > 0 && std::fabs(s[k] - s[k - 1]) <= tol ? rank + 1 : 0;
    T[k] = fraction * fp.at(s[k], rank);
  }
  return T;
}

std::vector<Load> legacy_polygon_loads(const Model& model, const Tendon& t, const LegacyPolygon& poly,
                                    const std::vector<double>& T, bool pretension,
                                    const std::vector<char>* usable, std::vector<char>* recorded) {
  std::vector<Load> out;
  const std::size_t n = poly.x.size();
  if (recorded) recorded->assign(t.bars.size(), 0);
  if (n < 2 || T.size() != n) return out;
  if (usable && usable->size() != t.bars.size()) usable = nullptr;
  std::vector<double> s0(t.bars.size(), 0.0), L(t.bars.size(), 0.0);
  double acc = 0;
  for (std::size_t bi = 0; bi < t.bars.size(); ++bi) {
    s0[bi] = acc;
    L[bi] = model.bar_chord_length(model.bar(t.bars[bi]));
    acc += L[bi];
  }
  const double tol = 1e-7 * std::max(1.0, acc);
  std::vector<Mat3> C(t.bars.size());
  std::vector<Vec3> A(t.bars.size());
  for (std::size_t bi = 0; bi < t.bars.size(); ++bi) {
    const Bar& b = model.bar(t.bars[bi]);
    const bool flip = bi < t.flips.size() && t.flips[bi];
    const Vec3 xi = model.node(b.ni).x, xj = model.node(b.nj).x;
    C[bi] = bar_rotation(xi, xj, b.roll);
    if (flip) C[bi].row(0) = -C[bi].row(0);
    A[bi] = flip ? xj : xi;
  }
  auto bar_of = [&](double s) {
    std::size_t bi = 0;
    for (std::size_t j = 0; j < t.bars.size(); ++j)
      if (s >= s0[j] - tol) bi = j;
    return bi;
  };
  auto axis = [&](double s) {
    const std::size_t bi = bar_of(s);
    return Vec3(A[bi] + (s - s0[bi]) * C[bi].row(0).transpose());
  };
  struct Chord {
    Vec3 u, pa, pb;
    double T = 0;
  };
  std::vector<Chord> ch(n - 1);
  for (std::size_t k = 0; k + 1 < n; ++k) {
    const double sa = poly.s[k], sb = poly.s[k + 1];
    const std::size_t ba = bar_of(sa);
    Vec3 Y = C[ba].row(1).transpose(), Z = C[ba].row(2).transpose();
    if (bar_of(sb) != ba) {
      Vec3 y = Vec3::Zero(), z = Vec3::Zero();
      for (std::size_t j = 0; j < t.bars.size(); ++j) {
        const double lo = j == 0 ? -1e300 : s0[j], hi = j + 1 == t.bars.size() ? 1e300 : s0[j] + L[j];
        const double w = std::max(0.0, std::min(hi, sb) - std::max(lo, sa));
        y += w * C[j].row(1).transpose();
        z += w * C[j].row(2).transpose();
      }
      if (y.norm() > 0 && z.norm() > 0) {
        Y = y.normalized();
        Z = (z - z.dot(Y) * Y).normalized();
      }
    }
    Chord& c = ch[k];
    if (poly.g.size() == n) {
      c.pa = poly.g[k];
      c.pb = poly.g[k + 1];
    } else {
      c.pa = axis(sa) + poly.x[k].y() * Y + poly.x[k].z() * Z;
      c.pb = axis(sb) + poly.x[k + 1].y() * Y + poly.x[k + 1].z() * Z;
    }
    const Vec3 d = c.pb - c.pa;
    c.u = d.norm() > 0 ? Vec3(d / d.norm()) : Vec3(C[ba].row(0).transpose());
    c.T = 0.5 * (T[k] + T[k + 1]);
    if (pretension && n > 2) {
      if (k == 0) c.T = T[0];
      if (k + 2 == n) c.T = T[n - 1];
    }
  }
  auto emit = [&](std::size_t bi, const Vec3& Fg, const Vec3& Mg, double x, double xa, double xb,
                  bool couple = false) {
    const bool flip = bi < t.flips.size() && t.flips[bi];
    Mat3 R = C[bi];
    if (flip) {
      R.row(0) = -R.row(0);
      x = L[bi] - x;
      const double a = L[bi] - xb, b = L[bi] - xa;
      xa = a;
      xb = b;
    }
    const Vec3 Fl = R * Fg, M = R * Mg;
    const Id bid = t.bars[bi];
    if (xb - xa <= 1e-7) {
      out.push_back(Load::point(bid, std::clamp(x, 0.0, L[bi]), Fl, M, LoadFrame::Local));
      return;
    }
    const double w = 1.0 / (xb - xa);
    Load l = Load::linear(bid, w * Fl, w * Fl, LoadFrame::Local, xa, xb);
    Vec3 m = w * M;
    if (couple) {
      const double lever = 0.5 * (xa + xb) - x;
      m -= w * lever * Vec3(1, 0, 0).cross(Fl);
    }
    l.M = m;
    l.M2 = m;
    out.push_back(l);
  };
  auto vertex_force = [&](std::size_t i, const Vec3& Q, Vec3& F, Vec3& M) {
    F = Vec3::Zero();
    M = Vec3::Zero();
    if (i + 1 < n) {
      F += ch[i].T * ch[i].u;
      M += (ch[i].pa - Q).cross(ch[i].T * ch[i].u);
    }
    if (i > 0) {
      F -= ch[i - 1].T * ch[i - 1].u;
      M -= (ch[i - 1].pb - Q).cross(ch[i - 1].T * ch[i - 1].u);
    }
  };
  if (poly.g.size() == n) {
    const std::size_t nb = t.bars.size();
    auto in_use = [&](std::size_t bi) { return !usable || (*usable)[bi] != 0; };
    std::size_t nuse = 0, last_use = nb - 1;
    for (std::size_t bi = 0; bi < nb; ++bi)
      if (in_use(bi)) {
        ++nuse;
        last_use = bi;
      }
    struct Cand {
      bool node = false;
      std::size_t bi = 0;
      double x = 0, d = 0, xa = 0, xb = 0;
    };
    for (std::size_t i = 0; i < n; ++i) {
      const Vec3 P = poly.g[i];
      const bool end_vertex = i == 0 || i + 1 == n;
      const double hw = end_vertex ? 0.0
                                   : 0.5 * std::min(i > 0 ? poly.chord[i - 1] : 0.0,
                                                    i + 1 < n ? poly.chord[i] : 0.0);
      Cand best, second;
      std::size_t second_by = 0;
      bool has_best = false, has_second = false;
      for (std::size_t bi = 0; bi < nb; ++bi) {
        if (L[bi] <= 0 || !in_use(bi)) continue;
        const Vec3 e = C[bi].row(0).transpose();
        const Vec3 r = P - A[bi];
        double x = r.dot(e);
        if (x > -1e-10 && x < 0) x = 0;
        if (x >= L[bi] && x < L[bi] + 1e-10) x = L[bi];
        const double axis = std::sqrt(std::fabs(r.squaredNorm() - x * x));
        if (end_vertex) {
          const double del = 0.1 * axis;
          if (std::fabs(x) < del) x = 0;
          if (std::fabs(x - L[bi]) < del) x = L[bi];
        }
        const double d0 = r.squaredNorm(), d1 = (P - A[bi] - L[bi] * e).squaredNorm();
        Cand c;
        c.bi = bi;
        if (x >= 0 && x < L[bi] && axis <= std::sqrt(std::min(d0, d1))) {
          c.x = x;
          c.d = axis;
        } else {
          c.node = true;
          c.x = d0 <= d1 ? 0.0 : L[bi];
          c.d = std::sqrt(std::min(d0, d1));
        }
        if (!has_best || c.d < best.d) {
          if (has_best) {
            second = best;
            second_by = best.bi;
            has_second = true;
          }
          const double h = c.node ? 0.0 : std::min({hw, c.x, L[bi] - c.x});
          c.xa = c.x - h;
          c.xb = c.x + h;
          best = c;
          has_best = true;
        } else if (!has_second || c.d < second.d) {
          c.xa = c.node ? c.x : std::max(0.0, c.x - hw);
          c.xb = c.node ? c.x : std::min(L[bi], c.x + hw);
          second = c;
          second_by = best.bi;
          has_second = true;
        }
      }
      if (!has_best) continue;
      bool D = false;
      if (!end_vertex && nuse >= 2) {
        const std::size_t lb = last_use;
        const Vec3 e = C[lb].row(0).transpose();
        D = (P - A[lb]).squaredNorm() <= (P - A[lb] - L[lb] * e).squaredNorm();
      }
      if (has_second && ((!best.node && second.node) || (best.d < second.d && !D))) has_second = false;
      if (recorded) {
        (*recorded)[best.bi] = 1;
        if (has_second && !second.node) (*recorded)[second_by] = 1;
      }
      const double wgt = has_second ? 0.5 : 1.0;
      auto place = [&](const Cand& c) {
        const std::size_t bi = c.bi;
        Vec3 F, M;
        if (c.node) {
          std::size_t b = bi;
          double x = c.x;
          if (x <= 0 && bi > 0) {
            b = bi - 1;
            x = L[b];
          }
          vertex_force(i, A[b] + x * C[b].row(0).transpose(), F, M);
          emit(b, wgt * F, wgt * M, x, x, x);
          return;
        }
        double xa = c.xa, xb = c.xb, xc = 0.5 * (xa + xb);
        if (xb - xa <= 1e-7) {
          xc = c.x <= 1e-5 ? 0.0 : c.x;
          xa = xb = xc;
        }
        vertex_force(i, A[bi] + xc * C[bi].row(0).transpose(), F, M);
        emit(bi, wgt * F, wgt * M, xc, xa, xb);
      };
      place(best);
      if (has_second) place(second);
    }
    return out;
  }
  for (std::size_t i = 0; i < n; ++i) {
    const double s = poly.s[i];
    double hw = 0.5 * std::min(i > 0 ? poly.chord[i - 1] : 0.0, i + 1 < n ? poly.chord[i] : 0.0);
    std::size_t bi = bar_of(s);
    double x = std::clamp(s - s0[bi], 0.0, L[bi]);
    if (i == 0 || i + 1 == n) {
      const double dist = std::hypot(s - s0[bi] - x, poly.x[i].y(), poly.x[i].z());
      if (x <= 0.1 * dist)
        x = 0;
      else if (L[bi] - x <= 0.1 * dist)
        x = L[bi];
    }
    if (x <= tol && bi > 0) {
      --bi;
      x = L[bi];
    }
    const Vec3 Q = A[bi] + x * C[bi].row(0).transpose();
    Vec3 F = Vec3::Zero(), M = Vec3::Zero();
    if (i + 1 < n) {
      F += ch[i].T * ch[i].u;
      M += (ch[i].pa - Q).cross(ch[i].T * ch[i].u);
    }
    if (i > 0) {
      F -= ch[i - 1].T * ch[i - 1].u;
      M -= (ch[i - 1].pb - Q).cross(ch[i - 1].T * ch[i - 1].u);
    }
    if (x >= L[bi] - tol && bi + 1 < t.bars.size()) {
      emit(bi, 0.5 * F, 0.5 * M, L[bi], L[bi], L[bi]);
      emit(bi + 1, 0.5 * F, 0.5 * M, 0.0, 0.0, std::min(hw, L[bi + 1]), true);
      continue;
    }
    double w = std::min({hw, x, L[bi] - x});
    if (w <= 1e-7) {
      if (x < 1e-5) x = 0;
      emit(bi, F, M, x, x, x);
    } else {
      emit(bi, F, M, x, x - w, x + w);
    }
  }
  return out;
}

namespace {

bool jack_from(bool from_origin, double P0, std::vector<double>& tab, const std::vector<double>& l,
               const std::vector<double>& c, double& rise) {
  const std::size_t nc = l.size();
  const std::size_t start = from_origin ? 0 : nc;
  double dprev = P0 - tab[start];
  rise = 0;
  if (dprev < -1e-6 * P0) return false;
  tab[start] = P0;
  double P = P0;
  for (std::size_t step = 1; step <= nc; ++step) {
    const std::size_t v = from_origin ? step : nc - step;
    const std::size_t k = from_origin ? v - 1 : v;
    P *= c[k];
    const double d = P - tab[v];
    if (d <= 0) {
      if (std::fabs(dprev - d) > 1e-10) rise += 0.5 * dprev * dprev * l[k] / (dprev - d);
      return true;
    }
    rise += 0.5 * (dprev + d) * l[k];
    tab[v] = P;
    dprev = d;
  }
  return true;
}

double mirror_area(std::size_t j, double pj, const std::vector<double>& tab, const std::vector<double>& l,
                   const std::vector<double>& c, bool toward_origin) {
  double dprev = tab[j] - pj, P = pj, a = 0;
  if (toward_origin) {
    for (std::size_t v = j; v >= 1; --v) {
      P *= c[v - 1];
      const double d = tab[v - 1] - P;
      a += 0.5 * (d + dprev) * l[v - 1];
      dprev = d;
    }
  } else {
    for (std::size_t v = j + 1; v <= l.size(); ++v) {
      P *= c[v - 1];
      const double d = tab[v] - P;
      a += 0.5 * (d + dprev) * l[v - 1];
      dprev = d;
    }
  }
  return a;
}

void draw_in(bool at_origin, double target, std::vector<double>& tab, const std::vector<double>& l,
             const std::vector<double>& c, double floor) {
  const int nc = static_cast<int>(l.size());
  auto T = [&](int i) -> double& { return tab[static_cast<std::size_t>(i)]; };
  auto area = [&](int j, double pj) {
    return mirror_area(static_cast<std::size_t>(j), pj, tab, l, c, at_origin);
  };
  const double tol = 1e-6 * target;
  int near = at_origin ? 0 : nc, far = at_origin ? nc : 0;
  const int end = far;
  int e = far;
  double val = T(e);
  bool exact = false;
  for (;;) {
    const double a = area(e, val);
    if (std::fabs(a - target) <= tol) {
      exact = true;
      break;
    }
    (a >= target ? far : near) = e;
    e = (far + near) / 2;
    val = T(e);
    if (e == near || e == far) break;
  }
  if (!exact) {
    if (near == end) {
      const double v = T(end), A1 = area(end, v), A0 = area(end, 0.0);
      const double r = std::fabs(A0 - A1) > 1e-5 ? (A0 - target) / (A0 - A1) : 0.0;
      e = end;
      val = r * v < floor ? 0.0 : r * v;
    } else {
      const std::size_t k = static_cast<std::size_t>(at_origin ? far : near) - 1;
      const double a8 = T(near), a0 = T(far) * c[k];
      const double b0 = 0.5 * (a8 - a0) * l[k];
      const double Aa = area(near, a8), Ab = area(near, a0);
      double x = 0;
      if (Ab <= Aa) {
        x = b0 > 0 ? std::sqrt(std::max(0.0, (target - Aa) / b0)) : 0.0;
      } else {
        const double r = 1.0 / (Ab - Aa), q = (target - Aa) * r;
        x = 2 * q / (std::sqrt(4 * b0 * r * q + 1) + 1);
      }
      val = a8 + (a0 - a8) * x;
      e = near;
    }
  }
  T(e) = val;
  if (at_origin)
    for (int v = e; v >= 1; --v) T(v - 1) = T(v) * c[static_cast<std::size_t>(v - 1)];
  else
    for (int v = e; v < nc; ++v) T(v + 1) = T(v) * c[static_cast<std::size_t>(v)];
}

}

std::vector<double> legacy_chord_coefficients(const LegacyPolygon& poly, const TendonLosses& lo) {
  std::vector<double> c;
  if (poly.dalpha.size() != poly.chord.size()) return c;
  const double phi = lo.mu * lo.k + lo.phi_abs;
  for (std::size_t k = 0; k < poly.chord.size(); ++k) {
    const bool fr = k < poly.free_run.size() && poly.free_run[k];
    c.push_back(std::exp(-lo.mu * poly.dalpha[k] - (fr ? 0.0 : phi * poly.chord[k])));
  }
  return c;
}

std::vector<double> legacy_vertex_tensions(const std::vector<double>& chord, const std::vector<double>& c,
                                        double P0, int anchor, double slip, double EA, bool* ok) {
  if (ok) *ok = true;
  const std::size_t nc = chord.size();
  if (nc == 0 || c.size() != nc) return {};
  std::vector<double> tab(nc + 1, 0.0);
  static const char* const kSeq[4] = {"JORO", "JERE", "JOJERORE", "JOJERERO"};
  const std::string seq = kSeq[std::clamp(anchor, 0, 3)];
  double before = 0, after = 0, current = 0;
  bool released = false;
  for (std::size_t i = 0; i + 1 < seq.size(); i += 2) {
    const bool origin = seq[i + 1] == 'O';
    if (seq[i] == 'J') {
      double rise = 0;
      if (!jack_from(origin, P0, tab, chord, c, rise)) {
        if (ok) *ok = false;
        return tab;
      }
      current = released ? (after += rise) : (before += rise);
    } else if (slip > 0 && EA > 0) {
      draw_in(origin, std::min(slip * EA, current), tab, chord, c, 1e-6 * P0);
      released = true;
    }
  }
  return tab;
}

int legacy_rebalance_unbonded(std::vector<double>& N, const std::vector<double>& chord,
                           const std::vector<double>& c) {
  const std::size_t n = N.size();
  if (n < 2 || chord.size() + 1 != n || c.size() + 1 != n) return 0;
  for (int sweep = 1; sweep <= 100000; ++sweep) {
    bool changed = false;
    for (std::size_t i = 0; i + 1 < n; ++i) {
      const double a = N[i], b = N[i + 1];
      double r = 0;
      if (a <= b) {
        if (!(a < c[i] * 0.9999 * b)) continue;
        r = c[i] != 0 ? 1.0 / c[i] : 0.0;
      } else {
        if (!(b < c[i] * 0.9999 * a)) continue;
        r = c[i];
      }
      changed = true;
      const double Wa = chord[i] + (i > 0 ? chord[i - 1] : 0.0);
      const double Wb = chord[i] + (i + 2 < n ? chord[i + 1] : 0.0);
      const double D = r * Wa + Wb;
      if (D <= 1e-5) {
        const double d = 0.5 * (a - b);
        N[i + 1] = b + d;
        N[i] = a - d;
      } else {
        N[i + 1] = b + (a - r * b) * Wa / D;
        N[i] = r * N[i + 1];
      }
    }
    if (!changed) return sweep;
  }
  return -1;
}

}
