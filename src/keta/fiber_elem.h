#pragma once
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

#include "keta/assembly.h"
#include "keta/errors.h"
#include "keta/fiber_frame.h"
#include "keta/fiber_hyst.h"

namespace keta::fiberel {

using Vec5 = Eigen::Matrix<double, 5, 1>;
using Mat5 = Eigen::Matrix<double, 5, 5>;
using Mat35 = Eigen::Matrix<double, 3, 5>;
using Mat612 = Eigen::Matrix<double, 6, 12>;

struct SpanParticular {
  std::vector<Vec3> sp;
  Vec12 p_ss = Vec12::Zero();
  double tor_int = 0;
};
inline Mat612 basic_transform6(double L);
template <class LoadsUpto>
SpanParticular span_particular_core(double L, const std::vector<double>& xs, const std::vector<char>* incl,
                                    LoadsUpto&& loads_upto, double torque_lm = 0);
inline void release_statics(SpanParticular& sp, const std::array<bool, 12>& rl, double L,
                            const std::vector<double>& xs);
inline Mat35 b_basic(double x, double L) {
  Mat35 b = Mat35::Zero();
  const double xi = x / L;
  b(0, 0) = 1.0;
  b(1, 1) = 1.0 - xi;
  b(1, 2) = -xi;
  b(2, 3) = 1.0 - xi;
  b(2, 4) = -xi;
  return b;
}

struct FiberElement3D {
  const HystFiberSection* sec = nullptr;
  std::vector<const HystFiberSection*> secs;
  std::vector<Mat3> k0s;
  std::vector<Vec3> sp;
  std::array<bool, 6> rel{};
  bool shear_y = false, shear_z = false;
  std::array<bool, 12> rel_local{};
  Eigen::MatrixXd Cq;
  Mat5 Pq = Mat5::Identity();
  std::vector<Vec3> e0;
  Vec6 vshift = Vec6::Zero();
  bool tor_external = false;
  std::vector<double> breaks;
  std::vector<char> incl;
  std::vector<int> sub_of;
  std::vector<std::pair<double, double>> subs;
  double L = 0;
  double GJ_L = 0;
  std::vector<double> xg, wg;
  Mat3 k0 = Mat3::Zero();
  double floor = 1e-6;
  double v_noise_len = 0, v_noise_ang = 0;
  int max_iter = 30;
  double tol = 1e-10;

  Vec5 q = Vec5::Zero();
  double qT = 0;
  Mat6 kb = Mat6::Identity();
  Mat5 kb_ref = Mat5::Identity();
  std::vector<Vec3> d, s;
  std::vector<Mat3> fsk;
  std::vector<std::vector<HystState>> committed;

  Mat35 b_of(double x) const { return b_basic(x, L); }

  void init(const HystFiberSection& section, double length, double gj, int n_ip,
            double tangent_floor, int element_iter, double element_tol) {
    sec = &section;
    L = length;
    GJ_L = gj / length;
    floor = tangent_floor;
    max_iter = element_iter;
    tol = element_tol;
    std::vector<double> x01, w01;
    gauss_lobatto01(n_ip, x01, w01);
    xg.clear();
    wg.clear();
    incl.clear();
    sub_of.clear();
    subs.clear();
    std::vector<double> cuts{0.0};
    for (double c : breaks)
      if (c > 1e-12 * L && c < L * (1 - 1e-12)) cuts.push_back(c);
    cuts.push_back(L);
    std::sort(cuts.begin(), cuts.end());
    cuts.erase(std::unique(cuts.begin(), cuts.end()), cuts.end());
    for (std::size_t sgi = 0; sgi + 1 < cuts.size(); ++sgi) {
      const double a = cuts[sgi], h = cuts[sgi + 1] - a;
      subs.emplace_back(a, cuts[sgi + 1]);
      for (std::size_t i = 0; i < x01.size(); ++i) {
        sub_of.push_back(static_cast<int>(sgi));
        const bool last = i + 1 == x01.size();
        xg.push_back(i == 0 ? a : (last ? cuts[sgi + 1] : a + x01[i] * h));
        wg.push_back(w01[i] * h);
        incl.push_back(sgi > 0 && i == 0 ? 1 : 0);
      }
    }
    if (secs.size() != xg.size()) secs.assign(xg.size(), sec);
    k0s.clear();
    committed.clear();
    for (const HystFiberSection* sk : secs) {
      k0s.push_back(sk->sup_stiffness());
      Eigen::FullPivLU<Mat3> lu(k0s.back());
      require(lu.isInvertible(), "fiber_frame: degenerate fiber section (fibers on a line?)");
      committed.push_back(sk->virgin_states());
    }
    k0 = k0s.front();
    d.assign(xg.size(), Vec3::Zero());
    s.assign(xg.size(), Vec3::Zero());
    fsk.assign(xg.size(), Mat3::Zero());
    if (sp.size() != xg.size()) sp.assign(xg.size(), Vec3::Zero());
    if (e0.size() != xg.size()) e0.assign(xg.size(), Vec3::Zero());
    build_constraints();
    kb_ref = basic5_ref();
    kb.setZero();
    kb.block<5, 5>(0, 0) = free_inverse(kb_ref.inverse());
    kb(5, 5) = torsion_stiffness();
  }
  void set_releases(const std::array<bool, 12>& rl) {
    rel_local = rl;
    rel = {};
    rel[0] = rl[0] || rl[6];
    rel[1] = rl[4];
    rel[2] = rl[10];
    rel[3] = rl[5];
    rel[4] = rl[11];
    rel[5] = rl[3] || rl[9];
    shear_y = rl[1] || rl[7];
    shear_z = rl[2] || rl[8];
  }
  void build_constraints() {
    std::vector<Vec5> rows;
    for (int c = 0; c < 5; ++c)
      if (rel[static_cast<std::size_t>(c)]) {
        Vec5 r = Vec5::Zero();
        r(c) = 1;
        rows.push_back(r);
      }
    if (shear_y) rows.push_back((Vec5() << 0, 0, 0, 1, 1).finished());
    if (shear_z) rows.push_back((Vec5() << 0, 1, 1, 0, 0).finished());
    if (rows.empty()) {
      Cq = Eigen::MatrixXd::Identity(5, 5);
    } else {
      Eigen::MatrixXd A(static_cast<Eigen::Index>(rows.size()), 5);
      for (std::size_t i = 0; i < rows.size(); ++i) A.row(static_cast<Eigen::Index>(i)) = rows[i].transpose();
      Eigen::FullPivLU<Eigen::MatrixXd> lu(A);
      Eigen::MatrixXd N = lu.kernel();
      if (lu.rank() == 5) N.resize(5, 0);
      Eigen::HouseholderQR<Eigen::MatrixXd> qr(N);
      Cq = N.cols() == 0 ? Eigen::MatrixXd(5, 0)
                         : Eigen::MatrixXd(qr.householderQ() * Eigen::MatrixXd::Identity(5, N.cols()));
    }
    Pq = Cq * Cq.transpose();
  }
  void set_sections(const std::vector<const HystFiberSection*>& per_point) { secs = per_point; }

  Mat5 free_inverse(const Mat5& fb) const {
    if (Cq.cols() == 0) return Mat5::Zero();
    const Eigen::MatrixXd fQ = Cq.transpose() * fb * Cq;
    Eigen::FullPivLU<Eigen::MatrixXd> lu(fQ);
    require(lu.isInvertible(), "fiber_frame: singular element flexibility");
    return Cq * lu.inverse() * Cq.transpose();
  }
  double torsion_stiffness() const { return (rel[5] || tor_external) ? 0.0 : GJ_L; }
  Mat5 basic5_ref() const {
    Mat5 fb = Mat5::Zero();
    for (std::size_t k = 0; k < xg.size(); ++k) {
      Eigen::FullPivLU<Mat3> lu(k0s[k]);
      const Mat3 fs = lu.inverse();
      const Mat35 b = b_of(xg[k]);
      fb += wg[k] * (b.transpose() * fs * b);
    }
    Eigen::FullPivLU<Mat5> lub(fb);
    require(lub.isInvertible(), "fiber_frame: singular basic flexibility");
    return lub.inverse();
  }

  bool eval_stations(Vec5& v_cur, Mat5& fb) {
    v_cur.setZero();
    fb.setZero();
    try {
      for (std::size_t k = 0; k < xg.size(); ++k) {
        Mat35 b = b_of(xg[k]);
        Vec3 sk = b * q + sp[k];
        if (!sp_bed.empty()) sk += sp_bed[k];
        Vec3 e = secs[k]->solve_state(sk, committed[k], d[k], 100, std::max(1e-13, 0.1 * tol));
        d[k] = e;
        s[k] = sk;
        Mat3 ks = secs[k]->tangent(e, committed[k]) + floor * k0s[k];
        Eigen::FullPivLU<Mat3> lu(ks);
        require(lu.isInvertible(), "fiber_frame: singular section tangent");
        Mat3 fs = lu.inverse();
        fsk[k] = fs;
        v_cur += wg[k] * (b.transpose() * (e + e0[k]));
        fb += wg[k] * (b.transpose() * fs * b);
      }
    } catch (const NonConvergence&) {
      throw;
    } catch (const Error&) {
      return false;
    }
    return true;
  }

  void determine(const Vec6& v_in) {
    const Vec6 v = v_in - vshift;
    qT = torsion_stiffness() * v(5);
    const Vec5 vt = Pq * v.head<5>();
    q = Pq * q;
    double e_v = vt.dot(kb_ref * vt);
    double e_floor = kb_ref(0, 0) * v_noise_len * v_noise_len;
    for (int c = 1; c < 5; ++c) e_floor += kb_ref(c, c) * v_noise_ang * v_noise_ang;
    Vec5 q_good = q;
    bool good_valid = false;
    double e_r_prev = std::numeric_limits<double>::max();
    int rescue = 0, damped = 0, stall = 0, it = 0;
    double best_rel = std::numeric_limits<double>::max();
    Vec5 best_q = q;
    Mat6 best_kb = kb;
    std::vector<Vec3> best_d, best_s;
    std::vector<Mat3> best_fs;
    while (true) {
      Vec5 v_cur;
      Mat5 fb;
      if (!eval_stations(v_cur, fb)) {
        if (++rescue > 60)
          throw NonConvergence("fiber_frame: section target outside capacity in element");
        if (!good_valid) {
          if (q.norm() == 0)
            throw NonConvergence("fiber_frame: section infeasible at zero element force");
          q.setZero();
        } else if ((q - q_good).norm() == 0) {
          throw NonConvergence("fiber_frame: section target outside capacity in element");
        } else {
          q = 0.5 * (q + q_good);
        }
        continue;
      }
      Mat5 kb5;
      try {
        kb5 = free_inverse(fb);
      } catch (const Error&) {
        throw NonConvergence("fiber_frame: singular element flexibility");
      }
      kb.setZero();
      kb.block<5, 5>(0, 0) = kb5;
      kb(5, 5) = torsion_stiffness();
      const Vec5 res = Pq * (vt - v_cur);
      double e_r = res.dot(kb_ref * res);
      double rel = e_v > 0 ? std::sqrt(std::fabs(e_r / e_v))
                           : std::sqrt(std::fabs(e_r));
      const Vec5 vsec = section_noise();
      const double e_sec = vsec.dot(kb_ref.diagonal().cwiseProduct(vsec));
      bool ok = e_v > 0 ? (rel < tol || e_r <= e_floor + e_sec) : (std::fabs(e_r) < 1e-30);
      if (ok) return;
      if (e_r > e_r_prev && good_valid && damped < 20 && (q - q_good).norm() > 0) {
        ++damped;
        q = 0.5 * (q + q_good);
        continue;
      }
      if (rel < 0.99 * best_rel) {
        best_rel = rel;
        best_q = q;
        best_kb = kb;
        best_d = d;
        best_s = s;
        best_fs = fsk;
        stall = 0;
      } else {
        ++stall;
      }
      if (stall >= 6 || it >= max_iter) {
        if (best_rel < 1e3 * tol && !best_d.empty()) {
          q = best_q;
          kb = best_kb;
          d = best_d;
          s = best_s;
          fsk = best_fs;
          return;
        }
        throw NonConvergence("fiber_frame: element state determination did not converge");
      }
      ++it;
      e_r_prev = e_r;
      q_good = q;
      good_valid = true;
      q += kb5 * res;
      if (!q.allFinite()) throw NonConvergence("fiber_frame: element forces diverged");
    }
  }

  Vec3 strain_noise(std::size_t k) const {
    const double tol_s = std::max(1e-13, 0.1 * tol);
    Vec3 de;
    for (int c = 0; c < 3; ++c) {
      const double kc = k0s[k](c, c);
      de(c) = 10 * tol_s * std::max(std::fabs(s[k](c)), std::max(1.0, 1e-4 * kc)) / kc;
    }
    return de;
  }
  Vec5 section_noise() const {
    Vec5 vn = Vec5::Zero();
    for (std::size_t k = 0; k < xg.size(); ++k) vn += wg[k] * (b_of(xg[k]).cwiseAbs().transpose() * strain_noise(k));
    return vn;
  }

  Vec5 sp_compliance(const std::vector<Vec3>& dsp) const {
    Vec5 g = Vec5::Zero();
    for (std::size_t k = 0; k < xg.size(); ++k) g += wg[k] * (b_of(xg[k]).transpose() * (fsk[k] * dsp[k]));
    return Pq * g;
  }

  Vec3 kbed = Vec3::Zero();
  Eigen::MatrixXd Sop, Rop, Dop, Cop;
  Eigen::VectorXd Pbed;
  std::vector<Vec3> sp_bed;
  bool has_bed() const { return kbed.squaredNorm() > 0; }

  static void gauss_legendre01(int n, std::vector<double>& x, std::vector<double>& w) {
    x.assign(static_cast<std::size_t>(n), 0.0);
    w.assign(static_cast<std::size_t>(n), 0.0);
    for (int i = 0; i < n; ++i) {
      double t = std::cos(3.14159265358979323846 * (i + 0.75) / (n + 0.5));
      double dp = 1;
      for (int it = 0; it < 100; ++it) {
        double p0 = 1, p1 = t;
        for (int k = 2; k <= n; ++k) {
          const double p2 = ((2 * k - 1) * t * p1 - (k - 1) * p0) / k;
          p0 = p1;
          p1 = p2;
        }
        dp = n * (t * p1 - p0) / (t * t - 1);
        const double dt = p1 / dp;
        t -= dt;
        if (std::fabs(dt) < 1e-16) break;
      }
      x[static_cast<std::size_t>(i)] = 0.5 * (1 - t);
      w[static_cast<std::size_t>(i)] = 1.0 / ((1 - t * t) * dp * dp);
    }
  }

  void init_bed(const Vec3& k) {
    kbed = k;
    const std::size_t np = xg.size();
    const int n3 = static_cast<int>(3 * np);
    Sop = Eigen::MatrixXd::Zero(n3, n3);
    Rop = Eigen::MatrixXd::Zero(12, n3);
    Dop = Eigen::MatrixXd::Zero(n3, n3);
    Cop = Eigen::MatrixXd::Zero(n3, 12);
    Pbed = Eigen::VectorXd::Zero(n3);
    sp_bed.assign(np, Vec3::Zero());
    if (!has_bed()) return;
    std::vector<std::vector<std::size_t>> pts(subs.size());
    for (std::size_t j = 0; j < np; ++j) pts[static_cast<std::size_t>(sub_of[j])].push_back(j);
    auto lag = [&](std::size_t j, double t) {
      double v = 1;
      for (std::size_t m : pts[static_cast<std::size_t>(sub_of[j])])
        if (m != j) v *= (t - xg[m]) / (xg[j] - xg[m]);
      return v;
    };
    std::vector<double> gx, gw;
    gauss_legendre01(static_cast<int>(pts.front().size()) + 2, gx, gw);
    auto integ = [&](std::size_t j, double a, double c, auto&& f) {
      double acc = 0;
      if (c <= a) return acc;
      for (std::size_t g = 0; g < gx.size(); ++g) {
        const double t = a + gx[g] * (c - a);
        acc += gw[g] * (c - a) * f(t) * lag(j, t);
      }
      return acc;
    };
    for (std::size_t j = 0; j < np; ++j) {
      const double sa = subs[static_cast<std::size_t>(sub_of[j])].first, sb = subs[static_cast<std::size_t>(sub_of[j])].second;
      for (int c = 0; c < 3; ++c) {
        auto loads_upto = [&](double x, double x0, Vec3& Fq, Vec3& Mq, bool = false) {
          const double cc = std::min(sb, x);
          const double F0 = integ(j, sa, cc, [](double) { return 1.0; });
          const double F1 = integ(j, sa, cc, [&](double t) { return t - x0; });
          Vec3 e = Vec3::Zero();
          e(c) = 1;
          Fq = F0 * e;
          Mq = F1 * Vec3(0, -e.z(), e.y());
        };
        SpanParticular spp = span_particular_core(L, xg, &incl, loads_upto);
        release_statics(spp, rel_local, L, xg);
        for (std::size_t k = 0; k < np; ++k)
          Sop.block<3, 1>(static_cast<Eigen::Index>(3 * k), static_cast<Eigen::Index>(3 * j + c)) = spp.sp[k];
        Rop.col(static_cast<Eigen::Index>(3 * j + c)) = spp.p_ss;
      }
    }
    for (std::size_t i = 0; i < np; ++i) {
      const double x = xg[i], xi = x / L;
      for (std::size_t j = 0; j < np; ++j) {
        const double sa = subs[static_cast<std::size_t>(sub_of[j])].first, sb = subs[static_cast<std::size_t>(sub_of[j])].second;
        const double c = std::min(sb, x);
        const double A = integ(j, sa, c, [&](double t) { return x - t; }) - xi * integ(j, sa, sb, [&](double t) { return L - t; });
        const double Ax = integ(j, sa, c, [](double) { return 1.0; }) - xi * integ(j, sa, sb, [](double) { return 1.0; });
        Dop(static_cast<Eigen::Index>(3 * i), static_cast<Eigen::Index>(3 * j)) = Ax;
        Dop(static_cast<Eigen::Index>(3 * i + 1), static_cast<Eigen::Index>(3 * j + 2)) = -A;
        Dop(static_cast<Eigen::Index>(3 * i + 2), static_cast<Eigen::Index>(3 * j + 1)) = A;
      }
      for (int c = 0; c < 3; ++c) {
        Cop(static_cast<Eigen::Index>(3 * i + c), c) = 1 - xi;
        Cop(static_cast<Eigen::Index>(3 * i + c), 6 + c) = xi;
      }
    }
  }

  Eigen::MatrixXd bed_J, bed_Wb, bed_Fs, bed_MD;
  Eigen::VectorXd bed_delta;
  Eigen::VectorXd bed_pnoise;
  void solve_bed(const Vec6& v_in, const Mat3& Mloc, const Eigen::VectorXd& g0) {
    const Vec6 v = v_in - vshift;
    qT = torsion_stiffness() * v(5);
    const int nf = static_cast<int>(Cq.cols());
    q = Pq * q;
    const std::size_t np = xg.size();
    const int n3 = static_cast<int>(3 * np);
    Eigen::MatrixXd Mblk = Eigen::MatrixXd::Zero(n3, n3);
    for (std::size_t k = 0; k < np; ++k) Mblk.block<3, 3>(static_cast<Eigen::Index>(3 * k), static_cast<Eigen::Index>(3 * k)) = Mloc;
    const Eigen::MatrixXd Mabs = Mblk.cwiseAbs();
    const Vec5 vt = Pq * v.head<5>();
    const double e_v = vt.dot(kb_ref * vt);
    Eigen::MatrixXd& J = bed_J;
    J = Eigen::MatrixXd::Zero(nf + n3, nf + n3);
    Eigen::VectorXd r(nf + n3);
    Eigen::MatrixXd Bst = Eigen::MatrixXd::Zero(n3, 5);
    Eigen::MatrixXd& Fs = bed_Fs;
    Fs = Eigen::MatrixXd::Zero(n3, n3);
    Eigen::MatrixXd& Wb = bed_Wb;
    Wb = Eigen::MatrixXd::Zero(5, n3);
    bed_MD = Mblk * Dop;
    const Eigen::MatrixXd& MD = bed_MD;
    Mat5 fb;
    Vec5 vabs = Vec5::Zero();
    Eigen::VectorXd r2abs;
    const Eigen::MatrixXd CqT = Cq.transpose();
    auto evaluate = [&]() -> bool {
      for (std::size_t k = 0; k < np; ++k) sp_bed[k] = Sop.middleRows(static_cast<Eigen::Index>(3 * k), 3) * Pbed;
      Vec5 v_cur;
      if (!eval_stations(v_cur, fb)) return false;
      Eigen::VectorXd E(n3);
      for (std::size_t k = 0; k < np; ++k) {
        const Eigen::Index o = static_cast<Eigen::Index>(3 * k);
        E.segment<3>(o) = d[k] + e0[k];
        Fs.block<3, 3>(o, o) = fsk[k];
        Bst.middleRows(o, 3) = b_of(xg[k]);
        Wb.middleCols(o, 3) = wg[k] * b_of(xg[k]).transpose();
      }
      vabs = Wb.cwiseAbs() * E.cwiseAbs();
      const Eigen::MatrixXd FsS = Fs * Sop, FsB = Fs * Bst;
      const Eigen::MatrixXd G = Wb * FsS;
      r.head(nf) = CqT * (vt - v_cur);
      J.topLeftCorner(nf, nf) = -CqT * fb * Cq;
      J.block(0, nf, nf, n3) = -CqT * G;
      J.block(nf, 0, n3, nf) = MD * FsB * Cq;
      J.block(nf, nf, n3, n3) = Eigen::MatrixXd::Identity(n3, n3) + MD * FsS;
      bed_delta = Dop * E;
      r.tail(n3) = Pbed + g0 + Mblk * bed_delta;
      Eigen::VectorXd en(n3);
      for (std::size_t k = 0; k < np; ++k) en.segment<3>(static_cast<Eigen::Index>(3 * k)) = strain_noise(k);
      r2abs = Pbed.cwiseAbs() + g0.cwiseAbs() + Mabs * (Dop.cwiseAbs() * (E.cwiseAbs() + en / (64 * std::numeric_limits<double>::epsilon())));
      return true;
    };
    const double tol1 = std::max(tol, 1e-12);
    auto measures = [&](double& m1, double& m2) {
      const double eps64 = 64 * std::numeric_limits<double>::epsilon();
      const Vec5 rf = Cq * r.head(nf);
      const Vec5 vsec = section_noise();
      Vec5 r1 = Vec5::Zero();
      for (int c = 0; c < 5; ++c) r1(c) = std::max(0.0, std::fabs(rf(c)) - eps64 * (vabs(c) + std::fabs(vt(c))) - vsec(c));
      const double e_s = std::max({e_v, vabs.dot(kb_ref.diagonal().cwiseProduct(vabs)), 1e-300});
      m1 = std::sqrt(r1.dot(kb_ref * r1) / e_s);
      const double sc2 = std::max({g0.lpNorm<Eigen::Infinity>(), Pbed.lpNorm<Eigen::Infinity>(), 1e-300});
      m2 = 0;
      for (int i = 0; i < n3; ++i) m2 = std::max(m2, std::max(0.0, std::fabs(r(nf + i)) - eps64 * r2abs(i)) / sc2);
    };
    if (!evaluate()) throw NonConvergence("fiber bar on a bed: section infeasible at the warm start");
    for (int it = 0;; ++it) {
      double m1, m2;
      measures(m1, m2);
      if (m1 < tol1 && m2 < tol) break;
      if (it >= 60) throw NonConvergence("fiber bar on a bed: element state determination did not converge");
      const Eigen::FullPivLU<Eigen::MatrixXd> lu(J);
      if (!lu.isInvertible()) throw NonConvergence("fiber bar on a bed: singular element system");
      const Eigen::VectorXd dz = -lu.solve(r);
      const double merit0 = std::max(m1 / tol1, m2 / tol);
      const Vec5 q0 = q;
      const Eigen::VectorXd P0 = Pbed;
      double a = 1;
      bool ok = false;
      for (int back = 0; back < 30 && !ok; ++back, a *= 0.5) {
        q = q0 + a * (Cq * dz.head(nf));
        Pbed = P0 + a * dz.tail(n3);
        if (!evaluate()) continue;
        double t1, t2;
        measures(t1, t2);
        ok = std::max(t1 / tol1, t2 / tol) < merit0;
      }
      if (!ok) throw NonConvergence("fiber bar on a bed: element state determination failed");
    }
    kb.setZero();
    kb.block<5, 5>(0, 0) = free_inverse(fb);
    kb(5, 5) = torsion_stiffness();
    bed_pnoise = 64 * std::numeric_limits<double>::epsilon() * r2abs;
  }
  Eigen::MatrixXd bed_sensitivity(const Eigen::MatrixXd& rhs) const {
    return -Eigen::FullPivLU<Eigen::MatrixXd>(bed_J).solve(rhs);
  }
  Eigen::MatrixXd bed_dr_dsp(const Eigen::MatrixXd& dsp) const {
    const int nf = static_cast<int>(Cq.cols());
    Eigen::MatrixXd out(nf + dsp.rows(), dsp.cols());
    out.topRows(nf) = -Cq.transpose() * (bed_Wb * (bed_Fs * dsp));
    out.bottomRows(dsp.rows()) = bed_MD * (bed_Fs * dsp);
    return out;
  }

  void determine_bed(const Vec12& ul, Vec12& f, Mat12& K) {
    const Mat612 a6 = basic_transform6(L);
    const std::size_t np = xg.size();
    const int n3 = static_cast<int>(3 * np);
    const int nf = static_cast<int>(Cq.cols());
    Eigen::VectorXd kf(n3);
    for (std::size_t k = 0; k < np; ++k) kf.segment<3>(static_cast<Eigen::Index>(3 * k)) = kbed;
    solve_bed(a6 * ul, kbed.asDiagonal().toDenseMatrix(), kf.cwiseProduct(Cop * ul));
    Eigen::MatrixXd rhs(nf + n3, 12);
    rhs.topRows(nf) = Cq.transpose() * a6.topRows<5>();
    rhs.bottomRows(n3) = kf.asDiagonal() * Cop;
    const Eigen::MatrixXd dz = bed_sensitivity(rhs);
    const Eigen::Matrix<double, 5, 12> dq = Cq * dz.topRows(nf);
    K = a6.topRows<5>().transpose() * dq + Rop * dz.bottomRows(n3);
    K += torsion_stiffness() * a6.row(5).transpose() * a6.row(5);
    f = a6.transpose() * q6() + Rop * Pbed;
  }

  Vec6 q6() const {
    Vec6 o;
    o << q(0), q(1), q(2), q(3), q(4), qT;
    return o;
  }

  void commit_states() {
    for (std::size_t k = 0; k < xg.size(); ++k) secs[k]->commit(d[k], committed[k]);
  }
};

inline Mat612 basic_transform6(double L) {
  Mat612 a = Mat612::Zero();
  a(0, 0) = -1;
  a(0, 6) = 1;
  a(1, 2) = -1.0 / L;
  a(1, 4) = 1.0;
  a(1, 8) = 1.0 / L;
  a(2, 2) = -1.0 / L;
  a(2, 8) = 1.0 / L;
  a(2, 10) = 1.0;
  a(3, 1) = 1.0 / L;
  a(3, 5) = 1.0;
  a(3, 7) = -1.0 / L;
  a(4, 1) = 1.0 / L;
  a(4, 7) = -1.0 / L;
  a(4, 11) = 1.0;
  a(5, 3) = -1.0;
  a(5, 9) = 1.0;
  return a;
}

inline Mat6 elastic_basic6(const Mat12& k_local, double L) {
  Mat612 a = basic_transform6(L);
  Mat6 M = a * a.transpose();
  Eigen::FullPivLU<Mat6> lu(M);
  require(lu.isInvertible(), "fiber_frame: degenerate basic transform");
  Mat6 Mi = lu.inverse();
  return Mi * a * k_local * a.transpose() * Mi;
}

template <class LoadsUpto>
SpanParticular span_particular_core(double L, const std::vector<double>& xs, const std::vector<char>* incl,
                                    LoadsUpto&& loads_upto, double torque_lm) {
  auto ex_cross = [](const Vec3& F) { return Vec3(0, -F.z(), F.y()); };
  SpanParticular out;
  Vec3 Q, Mo;
  loads_upto(L * (1 + 1e-15) + 1e-300, 0.0, Q, Mo);
  const Vec3 Rj(0, -Mo.z() / L, Mo.y() / L);
  const Vec3 Ri = -Q - Rj;
  out.p_ss.segment<3>(0) = Ri;
  out.p_ss.segment<3>(6) = Rj;
  out.p_ss(3) = -Mo.x();
  {
    const Mat612 a6t = basic_transform6(L);
    const double sgT = -a6t(5, 3);
    out.tor_int = sgT * -(L * out.p_ss(3) + torque_lm);
  }
  auto raw = [&](double x, const Vec3& Fi, const Vec3& Mi, bool with_loads, bool at_x = false) {
    Vec3 Fq = Vec3::Zero(), Mq = Vec3::Zero();
    if (with_loads) loads_upto(x, x, Fq, Mq, at_x);
    const Vec3 R = -(Fi + Fq);
    const Vec3 Mr = -(Mi + (0.0 - x) * ex_cross(Fi) + Mq);
    return Vec3(R.x(), Mr.y(), Mr.z());
  };
  const Mat612 a6 = basic_transform6(L);
  Vec3 sg = Vec3::Zero();
  const double xc = 0.37 * L;
  for (int k = 0; k < 5; ++k) {
    const Vec12 f = a6.transpose().col(k);
    const Vec3 r = raw(xc, f.segment<3>(0), f.segment<3>(3), false);
    Vec5 ek = Vec5::Zero();
    ek(k) = 1;
    const double xi = xc / L;
    const Vec3 bq((k == 0) ? 1.0 : 0.0, k == 1 ? 1 - xi : (k == 2 ? -xi : 0.0), k == 3 ? 1 - xi : (k == 4 ? -xi : 0.0));
    for (int c = 0; c < 3; ++c)
      if (std::fabs(bq(c)) > 1e-12) {
        const double sgn = r(c) / bq(c);
        require(std::fabs(std::fabs(sgn) - 1) < 1e-9, "fiber bar: span-load statics calibration failed");
        if (sg(c) == 0) sg(c) = sgn > 0 ? 1.0 : -1.0;
        require(sg(c) * sgn > 0, "fiber bar: inconsistent span-load sign convention");
      }
  }
  for (std::size_t k = 0; k < xs.size(); ++k) {
    const bool at_x = incl != nullptr && k < incl->size() && (*incl)[k] != 0;
    const Vec3 r = raw(xs[k], Ri, Vec3::Zero(), true, at_x);
    out.sp.push_back(r.cwiseProduct(sg));
  }
  return out;
}

inline SpanParticular span_particular(const BarSpanLoads& sl, double L, const std::vector<double>& xs,
                                      const std::vector<char>* incl = nullptr) {
  double torque_lm = 0;
  require_linear_span(sl.segs, "fibre element");
  for (const DistSeg& g : sl.segs) {
    if (g.b <= g.a) continue;
    const double h = g.b - g.a, mid = 0.5 * (g.a + g.b);
    torque_lm += h / 6 * ((L - g.a) * g.ma.x() + 4 * (L - mid) * 0.5 * (g.ma.x() + g.mb.x()) + (L - g.b) * g.mb.x());
  }
  for (const PointAt& pt : sl.points) torque_lm += (L - pt.a) * pt.M.x();
  auto ex_cross = [](const Vec3& F) { return Vec3(0, -F.z(), F.y()); };
  auto loads_upto = [&](double x, double x0, Vec3& Fq, Vec3& Mq, bool at_x = false) {
    Fq.setZero();
    Mq.setZero();
    for (const DistSeg& g : sl.segs) {
      const double a = g.a, b = std::min(g.b, x);
      if (b <= a) continue;
      auto q_at = [&](double t) { return Vec3(g.qa + (g.qb - g.qa) * ((t - g.a) / (g.b - g.a))); };
      auto m_at = [&](double t) { return Vec3(g.ma + (g.mb - g.ma) * ((t - g.a) / (g.b - g.a))); };
      const double mid = 0.5 * (a + b), h = b - a;
      const Vec3 qa = q_at(a), qm = q_at(mid), qb = q_at(b);
      Fq += h / 6 * (qa + 4 * qm + qb);
      Mq += h / 6 * ((a - x0) * ex_cross(qa) + 4 * (mid - x0) * ex_cross(qm) + (b - x0) * ex_cross(qb));
      Mq += h / 6 * (m_at(a) + 4 * m_at(mid) + m_at(b));
    }
    for (const PointAt& pt : sl.points) {
      if (at_x ? pt.a > x : pt.a >= x) continue;
      Fq += pt.F;
      Mq += (pt.a - x0) * ex_cross(pt.F) + pt.M;
    }
  };
  return span_particular_core(L, xs, incl, loads_upto, torque_lm);
}

inline void release_statics(SpanParticular& sp, const std::array<bool, 12>& rl, double L,
                            const std::vector<double>& xs) {
  std::vector<int> R;
  for (int i = 0; i < 12; ++i)
    if (rl[static_cast<std::size_t>(i)]) R.push_back(i);
  if (R.empty()) return;
  const Mat612 a6 = basic_transform6(L);
  Eigen::MatrixXd M(static_cast<Eigen::Index>(R.size()), 6);
  Eigen::VectorXd rhs(static_cast<Eigen::Index>(R.size()));
  for (std::size_t i = 0; i < R.size(); ++i) {
    M.row(static_cast<Eigen::Index>(i)) = a6.col(R[i]).transpose();
    rhs(static_cast<Eigen::Index>(i)) = -sp.p_ss(R[i]);
  }
  const Eigen::VectorXd qc = M.completeOrthogonalDecomposition().solve(rhs);
  require_regular((M * qc - rhs).norm() <= 1e-9 * (rhs.norm() + sp.p_ss.norm()) + 1e-300,
          "fiber bar: the released member cannot carry its span load (mechanism)");
  const Vec6 q6 = qc;
  sp.p_ss += a6.transpose() * q6;
  for (std::size_t k = 0; k < xs.size() && k < sp.sp.size(); ++k) sp.sp[k] += b_basic(xs[k], L) * q6.head<5>();
  sp.tor_int += L * q6(5);
}

inline void imposed_fields(const BarSpanLoads& sl, double L, const std::vector<double>& xs, std::vector<Vec3>& e0,
                           Vec6& vkink) {
  e0.assign(xs.size(), Vec3::Zero());
  for (std::size_t k = 0; k < xs.size(); ++k)
    e0[k] = Vec3(sl.eps0 + (sl.deps0 + sl.c2eps0 * xs[k]) * xs[k], sl.kappa_y + (sl.dkappa_y + sl.c2kappa_y * xs[k]) * xs[k],
                 sl.kappa_z + (sl.dkappa_z + sl.c2kappa_z * xs[k]) * xs[k]);
  vkink.setZero();
  for (const KinkAt& kk : sl.kinks) {
    vkink.head<5>() += b_basic(kk.a, L).transpose() * Vec3(kk.dux, kk.theta_y, kk.theta_z);
    vkink(3) += -kk.dvy / L;
    vkink(4) += -kk.dvy / L;
    vkink(1) += kk.dvz / L;
    vkink(2) += kk.dvz / L;
    vkink(5) += kk.dthx;
  }
}

}
