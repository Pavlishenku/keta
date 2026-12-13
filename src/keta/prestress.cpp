#include "keta/prestress.h"

#include <algorithm>
#include <iterator>
#include <limits>

#include "keta/element.h"

namespace keta {

namespace {
const PolySegment* find_seg(const Tendon& t, double s) {
  if (t.profile.empty()) return nullptr;
  auto it = std::lower_bound(t.profile.begin(), t.profile.end(), s,
                             [](const PolySegment& seg, double x) { return seg.s1 + 1e-12 < x; });
  if (it != t.profile.end() && s >= it->s0 - 1e-12) {
    if (it != t.profile.begin() && s <= std::prev(it)->s1 + 1e-12) return &*std::prev(it);
    return &*it;
  }
  for (const PolySegment& seg : t.profile)
    if (s >= seg.s0 - 1e-12 && s <= seg.s1 + 1e-12) return &seg;
  return s < t.profile.front().s0 ? &t.profile.front() : &t.profile.back();
}
double poly(const std::array<double, 4>& c, double x) {
  return c[0] + x * (c[1] + x * (c[2] + x * c[3]));
}
double dpoly(const std::array<double, 4>& c, double x) {
  return c[1] + x * (2 * c[2] + x * 3 * c[3]);
}
double d2poly(const std::array<double, 4>& c, double x) { return 2 * c[2] + 6 * c[3] * x; }

struct SegEval {
  double v[3], d1[3], d2[3];
};
SegEval seg_eval(const PolySegment& g, double s) {
  SegEval r{};
  if (g.exact == 0) {
    const double x = s - g.s0;
    r.v[1] = poly(g.cy, x);
    r.d1[1] = dpoly(g.cy, x);
    r.d2[1] = d2poly(g.cy, x);
    r.v[2] = poly(g.cz, x);
    r.d1[2] = dpoly(g.cz, x);
    r.d2[2] = d2poly(g.cz, x);
    return r;
  }
  double lo = 0, hi = g.exact == 1 ? 1.0 : g.th;
  auto curve = [&](double u, Vec3& x, Vec3& dx, Vec3& ddx) {
    if (g.exact == 1) {
      x = g.p[0] + u * (g.p[1] + u * (g.p[2] + u * g.p[3]));
      dx = g.p[1] + u * (2 * g.p[2] + u * 3 * g.p[3]);
      ddx = 2 * g.p[2] + 6 * u * g.p[3];
    } else {
      const double c = std::cos(u), sn = std::sin(u);
      x = g.C - g.R * c * g.U + g.R * sn * g.D;
      dx = g.R * sn * g.U + g.R * c * g.D;
      ddx = g.R * c * g.U - g.R * sn * g.D;
    }
  };
  Vec3 x, dx, ddx;
  const double span = hi - lo;
  double u = lo + span * std::clamp((s - g.s0) / (g.s1 - g.s0), 0.0, 1.0);
  for (int it = 0; it < 100; ++it) {
    curve(u, x, dx, ddx);
    const double f = x.x() - s;
    if (std::abs(f) <= 1e-14 * std::max(1.0, std::abs(s))) break;
    (f > 0 ? hi : lo) = u;
    double un = dx.x() > 0 ? u - f / dx.x() : 0.5 * (lo + hi);
    if (!(un > lo && un < hi)) un = 0.5 * (lo + hi);
    if (std::abs(un - u) <= 1e-15 * span) {
      u = un;
      curve(u, x, dx, ddx);
      break;
    }
    u = un;
  }
  const double xp = dx.x();
  for (int c = 1; c <= 2; ++c) {
    r.v[c] = x[c];
    r.d1[c] = dx[c] / xp;
    r.d2[c] = (ddx[c] * xp - dx[c] * ddx.x()) / (xp * xp * xp);
  }
  return r;
}

std::vector<double> trace_kinks(const Tendon& t, double a, double b) {
  std::vector<double> out;
  const double tol = 1e-9 * std::max(1.0, b - a);
  for (std::size_t i = 0; i + 1 < t.profile.size(); ++i) {
    const PolySegment &l = t.profile[i], &r = t.profile[i + 1];
    if (std::abs(l.s1 - r.s0) > 1e-9 || l.s1 <= a + tol || l.s1 >= b - tol) continue;
    const SegEval el = seg_eval(l, l.s1), er = seg_eval(r, r.s0);
    const double jy = er.d1[1] - el.d1[1], jz = er.d1[2] - el.d1[2];
    if (std::abs(jy) + std::abs(jz) > 1e-9) out.push_back(l.s1);
  }
  std::sort(out.begin(), out.end());
  return out;
}
}

double tendon_ey(const Tendon& t, double s) {
  const PolySegment* g = find_seg(t, s);
  require(g, "tendon: empty profile");
  return seg_eval(*g, s).v[1];
}
double tendon_ez(const Tendon& t, double s) {
  const PolySegment* g = find_seg(t, s);
  require(g, "tendon: empty profile");
  return seg_eval(*g, s).v[2];
}
double tendon_dey(const Tendon& t, double s) { return seg_eval(*find_seg(t, s), s).d1[1]; }
double tendon_dez(const Tendon& t, double s) { return seg_eval(*find_seg(t, s), s).d1[2]; }
double tendon_d2ey(const Tendon& t, double s) { return seg_eval(*find_seg(t, s), s).d2[1]; }
double tendon_d2ez(const Tendon& t, double s) { return seg_eval(*find_seg(t, s), s).d2[2]; }

double tendon_chain_length(const Model& model, const Tendon& t) {
  double L = 0;
  for (Id b : t.bars) L += model.bar_chord_length(model.bar(b));
  return L;
}

double ForceProfile::at(double x) const {
  if (s.empty()) return 0;
  if (x <= s.front()) return P.front();
  if (x >= s.back()) return P.back();
  const std::size_t i = static_cast<std::size_t>(std::lower_bound(s.begin() + 1, s.end(), x) - s.begin());
  if (i < s.size()) {
    double t = (x - s[i - 1]) / (s[i] - s[i - 1]);
    return P[i - 1] + t * (P[i] - P[i - 1]);
  }
  return P.back();
}
double ForceProfile::at(double x, std::size_t rank) const {
  if (rank == 0 || s.size() < 2) return at(x);
  const double tol = 1e-9 * std::max(1.0, std::fabs(s.back() - s.front()));
  const auto lo = std::lower_bound(s.begin(), s.end(), x - tol);
  const auto hi = std::upper_bound(lo, s.end(), x + tol);
  const std::size_t n = static_cast<std::size_t>(hi - lo);
  if (n < 2) return at(x);
  return P[static_cast<std::size_t>(lo - s.begin()) + std::min(rank, n - 1)];
}
double ForceProfile::slope(double x) const {
  if (s.size() < 2) return 0;
  for (std::size_t i = 1; i < s.size(); ++i)
    if (x <= s[i] || i + 1 == s.size()) return (P[i] - P[i - 1]) / (s[i] - s[i - 1]);
  return 0;
}

ForceProfile tendon_force_profile(const Model& model, const Tendon& t, int samples_per_meter) {
  ForceProfile fp;
  if (!t.force_profile.empty()) {
    for (const auto& [ps, pp] : t.force_profile) {
      fp.s.push_back(ps);
      fp.P.push_back(pp);
    }
    return fp;
  }
  const double Lchain = tendon_chain_length(model, t);
  const double sb = std::clamp(t.s_begin, 0.0, Lchain);
  const double se = t.s_end < 0 ? Lchain : std::clamp(t.s_end, sb, Lchain);
  const double L = se - sb;
  require(L > 0, "tendon: anchored length must be > 0");
  std::vector<double> sg;
  {
    const int nu = std::max(4, static_cast<int>(L * samples_per_meter));
    const std::vector<double> kinks = trace_kinks(t, sb, se);
    const double snap = 1e-6 * L / nu;
    std::size_t q = 0;
    for (int i = 0; i <= nu; ++i) {
      const double su = sb + L * i / nu;
      while (q < kinks.size() && kinks[q] <= su + snap) {
        if (!sg.empty() && sg.back() >= kinks[q] - snap && sg.back() < kinks[q]) sg.pop_back();
        sg.push_back(kinks[q]);
        sg.push_back(kinks[q]);
        ++q;
      }
      if (!sg.empty() && std::abs(su - sg.back()) <= snap) continue;
      sg.push_back(su);
    }
  }
  const int n = static_cast<int>(sg.size()) - 1;
  fp.s.resize(static_cast<std::size_t>(n) + 1);
  fp.P.resize(static_cast<std::size_t>(n) + 1);
  const TendonLosses& lo = t.losses;
  auto node = [&](int i) { return sg[static_cast<std::size_t>(i)]; };

  std::vector<double> theta(static_cast<std::size_t>(n) + 1, 0.0);
  {
    const double pad = 1e-9 * std::max(1.0, L);
    auto tangent = [&](double s) {
      s = std::clamp(s, sb + pad, se - pad);
      Vec3 v(1.0, tendon_dey(t, s), tendon_dez(t, s));
      return Vec3(v / v.norm());
    };
    constexpr int kSub = 16;
    Vec3 prev = tangent(sb);
    for (int i = 1; i <= n; ++i) {
      const double a = node(i - 1), b = node(i);
      double acc = 0;
      if (b - a <= 0) {
        const Vec3 cur = tangent(b + pad);
        acc = std::atan2(prev.cross(cur).norm(), prev.dot(cur));
        prev = cur;
      } else {
        for (int k = 1; k <= kSub; ++k) {
          const Vec3 cur = tangent(a + (b - a) * k / kSub);
          acc += std::atan2(prev.cross(cur).norm(), prev.dot(cur));
          prev = cur;
        }
      }
      theta[static_cast<std::size_t>(i)] = theta[static_cast<std::size_t>(i - 1)] + acc;
    }
  }
  std::vector<double> arc(static_cast<std::size_t>(n) + 1, 0.0);
  {
    const double pad = 1e-9 * std::max(1.0, L);
    auto speed = [&](double s) {
      s = std::clamp(s, sb + pad, se - pad);
      const double dy = tendon_dey(t, s), dz = tendon_dez(t, s);
      return std::sqrt(1.0 + dy * dy + dz * dz);
    };
    constexpr int kSub = 8;
    const double g = std::sqrt(0.6);
    for (int i = 1; i <= n; ++i) {
      const double a = node(i - 1), h = (node(i) - a) / kSub;
      double acc = 0;
      for (int k = 0; k < kSub && h > 0; ++k) {
        const double c = a + (k + 0.5) * h;
        acc += h / 18.0 * (5.0 * speed(c - g * h / 2) + 8.0 * speed(c) + 5.0 * speed(c + g * h / 2));
      }
      arc[static_cast<std::size_t>(i)] = arc[static_cast<std::size_t>(i - 1)] + acc;
    }
  }
  auto arc_at = [&](double sx) {
    if (sx <= sg.front()) return arc.front();
    if (sx >= sg.back()) return arc.back();
    const std::size_t j = static_cast<std::size_t>(std::upper_bound(sg.begin(), sg.end(), sx) - sg.begin()) - 1;
    const double h = sg[j + 1] - sg[j];
    return h > 0 ? arc[j] + (sx - sg[j]) / h * (arc[j + 1] - arc[j]) : arc[j];
  };
  std::vector<double> wob(static_cast<std::size_t>(n) + 1, 0.0);
  for (int i = 0; i <= n; ++i) {
    const double si = node(i);
    double free_len = 0;
    for (const auto& [f0, f1] : t.free_runs) {
      const double a = std::max(f0, sb), b = std::min(f1, si);
      if (b > a) free_len += arc_at(b) - arc_at(a);
    }
    wob[static_cast<std::size_t>(i)] = arc[static_cast<std::size_t>(i)] - free_len;
  }
  auto friction_from = [&](double P0, bool from_end) {
    std::vector<double> P(static_cast<std::size_t>(n) + 1);
    for (int i = 0; i <= n; ++i) {
      double th = from_end ? theta[static_cast<std::size_t>(n)] - theta[static_cast<std::size_t>(i)]
                           : theta[static_cast<std::size_t>(i)];
      double x = from_end ? wob[static_cast<std::size_t>(n)] - wob[static_cast<std::size_t>(i)]
                          : wob[static_cast<std::size_t>(i)];
      P[static_cast<std::size_t>(i)] = P0 * std::exp(-lo.mu * (th + lo.k * x) - lo.phi_abs * x);
    }
    return P;
  };
  const std::vector<double> P1 = friction_from(t.jack_force, false);
  const std::vector<double> P2 = friction_from(t.jack_force, true);
  std::vector<double> P = t.jack_both_ends ? P1 : (t.jack_from_end ? P2 : P1);
  if (t.jack_both_ends)
    for (int i = 0; i <= n; ++i)
      P[static_cast<std::size_t>(i)] = std::max(P1[static_cast<std::size_t>(i)], P2[static_cast<std::size_t>(i)]);

  if (lo.slip > 0 && lo.Ap > 0) {
    const double target = lo.slip * lo.Ep * lo.Ap;
    auto release = [&](const std::vector<double>& Ps) {
      auto lost = [&](double C) {
        double sum = 0;
        auto d = [&](int i) {
          const std::size_t u = static_cast<std::size_t>(i);
          return P[u] - C / Ps[u];
        };
        for (int i = 1; i <= n; ++i) {
          const double h = arc[static_cast<std::size_t>(i)] - arc[static_cast<std::size_t>(i - 1)];
          const double a = d(i - 1), b = d(i);
          if (a >= 0 && b >= 0) sum += 0.5 * (a + b) * h;
          else if (a > 0) sum += 0.5 * a * h * a / (a - b);
          else if (b > 0) sum += 0.5 * b * h * b / (b - a);
        }
        return sum;
      };
      if (lost(0.0) <= target) {
        std::fill(P.begin(), P.end(), 0.0);
        return;
      }
      double clo = 0, chi = 0;
      for (int i = 0; i <= n; ++i)
        chi = std::max(chi, P[static_cast<std::size_t>(i)] * Ps[static_cast<std::size_t>(i)]);
      for (int it = 0; it < 100; ++it) {
        double mid = 0.5 * (clo + chi);
        (lost(mid) > target ? clo : chi) = mid;
      }
      const double C = 0.5 * (clo + chi);
      for (int i = 0; i <= n; ++i) {
        const std::size_t u = static_cast<std::size_t>(i);
        P[u] = std::min(P[u], C / Ps[u]);
      }
    };
    if (!t.jack_both_ends) {
      release(t.jack_from_end ? P2 : P1);
    } else if (t.release_end_first) {
      release(P2);
      release(P1);
    } else {
      release(P1);
      release(P2);
    }
  }

  for (int i = 0; i <= n; ++i) {
    fp.s[static_cast<std::size_t>(i)] = node(i);
    fp.P[static_cast<std::size_t>(i)] = P[static_cast<std::size_t>(i)];
  }
  const double eps = 1e-9 * std::max(1.0, Lchain);
  if (sb > eps) {
    fp.s.insert(fp.s.begin(), {0.0, sb - eps});
    fp.P.insert(fp.P.begin(), {0.0, 0.0});
  }
  if (se < Lchain - eps) {
    fp.s.insert(fp.s.end(), {se + eps, Lchain});
    fp.P.insert(fp.P.end(), {0.0, 0.0});
  }
  return fp;
}

std::vector<Load> tendon_loads(const Model& model, const Tendon& t, double fraction, int n_sub) {
  return tendon_loads(model, t, fraction, n_sub, -std::numeric_limits<double>::infinity(),
                      std::numeric_limits<double>::infinity());
}

std::vector<Load> tendon_loads(const Model& model, const Tendon& t, double fraction, int n_sub,
                               double s_lo, double s_hi) {
  require(fraction >= -1.0 && fraction <= 1.0 + 1e-12, "tendon: fraction out of range");
  ForceProfile fp = tendon_force_profile(model, t);
  std::vector<Load> out;
  double s0 = 0;
  double Lchain = tendon_chain_length(model, t);
  const double sb = std::clamp(t.s_begin, 0.0, Lchain);
  const double se = t.s_end < 0 ? Lchain : std::clamp(t.s_end, sb, Lchain);
  const std::vector<double> kinks = trace_kinks(t, sb, se);
  struct Closure {
    bool on = false;
    Vec3 F = Vec3::Zero(), M = Vec3::Zero();
  };
  std::vector<Closure> at_start(t.bars.size()), at_end(t.bars.size());
  std::vector<double> x_end(t.bars.size(), 0.0);
  for (std::size_t bi = 0; bi < t.bars.size(); ++bi) {
    const Bar& b = model.bar(t.bars[bi]);
    double Lb = model.bar_chord_length(b);
    const bool flip = !t.flips.empty() && t.flips[bi];
    const bool idle = s0 + Lb <= s_lo || s0 >= s_hi;
    auto Pax = [&](double s) {
      if (idle) return 0.0;
      if (!t.exact_angle) return fraction * fp.at(s);
      const double dy = tendon_dey(t, s), dz = tendon_dez(t, s);
      return fraction * fp.at(s) / std::sqrt(1.0 + dy * dy + dz * dz);
    };
    auto Pe = [&](double x, int comp) {
      if (idle) return 0.0;
      double s = flip ? s0 + Lb - x : s0 + x;
      double P = Pax(s);
      return comp == 0 ? P : P * (comp == 1 ? tendon_ey(t, s) : tendon_ez(t, s));
    };
    double xa0 = 0, xb0 = Lb;
    auto PdE = [&](double x, int comp) {
      if (idle) return 0.0;
      const double sgn = flip ? -1.0 : 1.0;
      double s = flip ? s0 + Lb - x : s0 + x;
      double P = Pax(s);
      return sgn * P * (comp == 1 ? tendon_dey(t, s) : tendon_dez(t, s));
    };
    const double tol = 1e-9 * std::max(1.0, Lchain);
    auto local_x = [&](double sc) { return flip ? s0 + Lb - sc : sc - s0; };
    const bool has_sb = sb >= s0 - tol && sb <= s0 + Lb + tol;
    const bool has_se = se >= s0 - tol && se <= s0 + Lb + tol;
    if (se < s0 - tol || sb > s0 + Lb + tol) {
      s0 += Lb;
      continue;
    }
    if (has_sb) (flip ? xb0 : xa0) = std::clamp(local_x(sb), 0.0, Lb);
    if (has_se) (flip ? xa0 : xb0) = std::clamp(local_x(se), 0.0, Lb);
    if (xb0 - xa0 <= tol) {
      s0 += Lb;
      continue;
    }
    const bool anchor_lo = flip ? has_se : has_sb;
    const bool anchor_hi = flip ? has_sb : has_se;
    auto G = [&](double x) {
      if (idle) return 0.0;
      const double s = flip ? s0 + Lb - x : s0 + x;
      return tendon_ey(t, s) * PdE(x, 2) - tendon_ez(t, s) * PdE(x, 1);
    };
    {
      const Mat3 R = bar_rotation(model.node(b.ni).x, model.node(b.nj).x, b.roll);
      auto closure = [&](double x, double sign) {
        Closure c;
        c.on = true;
        c.F = R.transpose() * (sign * Vec3(Pe(x, 0), PdE(x, 1), PdE(x, 2)));
        c.M = R.transpose() * (sign * Vec3(G(x), +Pe(x, 2), -Pe(x, 1)));
        return c;
      };
      const double dn = 1e-9 * std::max(1.0, Lb);
      x_end[bi] = flip ? 0.0 : Lb;
      if (se > s0 + Lb + tol && sb < s0 + Lb - tol)
        at_end[bi] = closure(flip ? -dn : Lb + dn, flip ? 1.0 : -1.0);
      if (sb < s0 - tol && se > s0 + tol)
        at_start[bi] = closure(flip ? Lb - dn : dn, flip ? -1.0 : 1.0);
    }
    if (anchor_lo) {
      const double x = xa0, xi = std::min(x + 1e-9 * Lb, xb0);
      Vec3 Fi(Pe(xi, 0), PdE(xi, 1), PdE(xi, 2));
      Vec3 Mi(G(xi), +Pe(xi, 2), -Pe(xi, 1));
      out.push_back(Load::point(b.id, x, Fi, Mi, LoadFrame::Local));
    }
    if (anchor_hi) {
      const double x = xb0, xj = std::max(x - 1e-9 * Lb, xa0);
      Vec3 Fj = -Vec3(Pe(xj, 0), PdE(xj, 1), PdE(xj, 2));
      Vec3 Mj = -Vec3(G(xj), +Pe(xj, 2), -Pe(xj, 1));
      out.push_back(Load::point(b.id, x, Fj, Mj, LoadFrame::Local));
    }
    const double Lo = xb0 - xa0;
    const double dclamp = 1e-9 * Lb;
    const double lo_pull = anchor_lo ? dclamp : 0.0, hi_pull = anchor_hi ? dclamp : 0.0;
    auto cl = [&](double x) { return std::clamp(x, xa0 + lo_pull, xb0 - hi_pull); };
    auto F = [&](double x, int c) { return c == 0 ? Pe(cl(x), 0) : PdE(cl(x), c); };
    auto simpson = [&](double a, double bb, auto g) {
      const int m = 8;
      double acc = 0;
      for (int j = 0; j < m; ++j) {
        double u = a + (bb - a) * j / m, v = a + (bb - a) * (j + 1) / m;
        acc += (v - u) / 6.0 * (g(u) + 4 * g(0.5 * (u + v)) + g(v));
      }
      return acc;
    };
    auto fit = [](double h, double R, double M1, double& wa_, double& wb_) {
      wb_ = 6 * M1 / (h * h) - 2 * R / h;
      wa_ = 2 * R / h - wb_;
    };
    const double dk = 1e-9 * std::max(1.0, Lb);
    std::vector<std::pair<double, bool>> cuts;
    for (int k = 0; k <= n_sub; ++k) cuts.push_back({xa0 + Lo * k / n_sub, false});
    for (double sk : kinks) {
      if (sk < s0 - tol || sk > s0 + Lb + tol) continue;
      const double xk = std::clamp(local_x(sk), 0.0, Lb);
      if (xk < xa0 - tol || xk > xb0 + tol) continue;
      if (sk > s0 + tol) {
        Vec3 Fk, Mk;
        for (int c = 0; c < 3; ++c)
          Fk(c) = c == 0 ? Pe(xk + dk, 0) - Pe(xk - dk, 0) : PdE(xk + dk, c) - PdE(xk - dk, c);
        Mk = Vec3(G(xk + dk) - G(xk - dk), Pe(xk + dk, 2) - Pe(xk - dk, 2),
                  -(Pe(xk + dk, 1) - Pe(xk - dk, 1)));
        out.push_back(Load::point(b.id, xk, Fk, Mk, LoadFrame::Local));
      }
      bool merged = false;
      for (auto& c : cuts)
        if (std::abs(c.first - xk) <= 1e-6 * Lo / n_sub) {
          c = {xk, true};
          merged = true;
        }
      if (!merged) cuts.push_back({xk, true});
    }
    std::sort(cuts.begin(), cuts.end());
    for (std::size_t k = 0; k + 1 < cuts.size() && Lo > tol; ++k) {
      const double xa = cuts[k].first, xb = cuts[k + 1].first;
      const double h = xb - xa;
      if (h <= tol) continue;
      const double ea = cuts[k].second ? dk : 0.0, eb = cuts[k + 1].second ? dk : 0.0;
      auto Fs = [&](double x, int c) {
        if (x <= xa) x = xa + ea;
        if (x >= xb) x = xb - eb;
        return F(x, c);
      };
      auto Pes = [&](double x, int c) {
        if (x <= xa) x = xa + ea;
        if (x >= xb) x = xb - eb;
        return Pe(cl(x), c);
      };
      auto Gs = [&](double x) {
        if (x <= xa) x = xa + ea;
        if (x >= xb) x = xb - eb;
        return G(cl(x));
      };
      Vec3 wa, wb, ma = Vec3::Zero(), mb = Vec3::Zero();
      for (int c = 0; c < 3; ++c) {
        double R = Fs(xb, c) - Fs(xa, c);
        double I = simpson(xa, xb, [&](double x) { return Fs(x, c); });
        fit(h, R, h * Fs(xb, c) - I, wa(c), wb(c));
        if (c == 0) continue;
        const double ipe = simpson(xa, xb, [&](double x) { return Pes(x, c); });
        const double R_d = Pes(xb, c) - Pes(xa, c) - I;
        const double M_d = h * Pes(xb, c) - ipe -
                           simpson(xa, xb, [&](double x) { return (x - xa) * Fs(x, c); });
        double da, db;
        fit(h, R_d, M_d, da, db);
        if (c == 1) {
          ma.z() = -da;
          mb.z() = -db;
        } else {
          ma.y() = da;
          mb.y() = db;
        }
      }
      {
        auto Gc = Gs;
        const double R = Gc(xb) - Gc(xa);
        const double I = simpson(xa, xb, Gc);
        fit(h, R, h * Gc(xb) - I, ma.x(), mb.x());
      }
      Load l = Load::linear(b.id, wa, wb, LoadFrame::Local, xa, xb);
      l.M = ma;
      l.M2 = mb;
      out.push_back(l);
    }
    s0 += Lb;
  }
  for (std::size_t bi = 0; bi + 1 < t.bars.size(); ++bi) {
    const Closure &a = at_end[bi], &c = at_start[bi + 1];
    if (!a.on || !c.on) continue;
    const Bar& b = model.bar(t.bars[bi]);
    const Bar& bn = model.bar(t.bars[bi + 1]);
    const Mat3 R = bar_rotation(model.node(b.ni).x, model.node(b.nj).x, b.roll);
    const Mat3 Rn = bar_rotation(model.node(bn.ni).x, model.node(bn.nj).x, bn.roll);
    if (R.row(0).cross(Rn.row(0)).norm() <= 1e-12 && std::abs(R.row(1).dot(Rn.row(1))) >= 1.0 - 1e-12) continue;
    const Vec3 F = a.F + c.F, M = a.M + c.M;
    out.push_back(Load::point(b.id, x_end[bi], R * F, R * M, LoadFrame::Local));
  }
  return out;
}

}
