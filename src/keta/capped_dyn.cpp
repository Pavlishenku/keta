#include "keta/capped_dyn.h"

#include "keta/element.h"
#include "keta/linsolve.h"

namespace keta {

Eigen::Matrix<double, 6, 12> natural_map(double L) {
  require(L > 0, "natural_map: bar of zero length");
  Eigen::Matrix<double, 6, 12> B = Eigen::Matrix<double, 6, 12>::Zero();
  B(0, 0) = -1;
  B(0, 6) = 1;
  B(1, 3) = -1;
  B(1, 9) = 1;
  for (int r : {2, 3}) {
    B(r, r == 2 ? 4 : 10) = 1;
    B(r, 8) = 1 / L;
    B(r, 2) = -1 / L;
  }
  for (int r : {4, 5}) {
    B(r, r == 4 ? 5 : 11) = 1;
    B(r, 7) = -1 / L;
    B(r, 1) = 1 / L;
  }
  return B;
}

Mat6 natural_stiffness(const Mat12& k_local, double L) {
  const Eigen::Matrix<double, 6, 12> B = natural_map(L);
  const Mat6 G = B * B.transpose();
  const Mat6 Gi = G.inverse();
  return Gi * B * k_local * B.transpose() * Gi;
}

void clamp_natural(const Mat6& kn, const Vec6& e, const Vec6& ep_old, const Vec6& cap_n, Vec6& q,
                   Vec6& ep_new) {
  q = kn * (e - ep_old);
  bool clamped = false;
  for (int c = 0; c < 6; ++c) {
    const double cap = cap_n(c);
    if (!(cap > 0)) continue;
    if (q(c) > cap) {
      q(c) = cap;
      clamped = true;
    } else if (q(c) < -cap) {
      q(c) = -cap;
      clamped = true;
    }
  }
  ep_new = clamped ? Vec6(e - kn.ldlt().solve(q)) : ep_old;
}

namespace {

struct CappedElem {
  int index = 0;
  Mat12 T;
  Mat12 kloc;
  Eigen::Matrix<double, 6, 12> B;
  Mat6 kn;
  Vec6 cap;
  std::array<int, 12> dof{};
};

}

CappedHistory time_integrate_capped(const Model& model, const std::vector<CappedBar>& bars, int n_steps,
                                    double dt, const std::function<VecX(int)>& force,
                                    const DampingSpec& damping, const IntegrationScheme& scheme,
                                    bool lumped_mass, const CappedHistoryOptions& opt) {
  require(dt > 0 && n_steps > 0, "time_integrate_capped: bad dt or step count");
  require(opt.tol > 0 && opt.max_iterations > 0, "time_integrate_capped: bad tolerance or iteration cap");
  model.validate();
  Assembled asm_ = assemble_elements(model, true);
  require(!asm_.red.active, "time_integrate_capped: rigid links are not supported");
  require(asm_.dofs.n_free > 0, "time_integrate_capped: no free DOFs");
  SpMat K = assemble_stiffness(model, asm_);
  SpMat M = assemble_mass(model, asm_, lumped_mass);
  require(M.nonZeros() > 0, "time_integrate_capped: model has no mass");
  require(damping.kind == DampingSpec::Kind::Rayleigh || damping.zeta == 0,
          "time_integrate_capped: Rayleigh damping only (direct integration)");
  const double ca = damping.kind == DampingSpec::Kind::Rayleigh ? damping.alpha : 0.0;
  const double cb = damping.kind == DampingSpec::Kind::Rayleigh ? damping.beta : 0.0;
  const SpMat C = (ca * M + cb * K).eval();
  const int n = static_cast<int>(K.rows());

  CappedHistory out;
  std::vector<CappedElem> ce;
  for (const CappedBar& cb_ : bars) {
    const int bx = [&] {
      for (std::size_t e = 0; e < model.bars.size(); ++e)
        if (model.bars[e].id == cb_.bar) return static_cast<int>(e);
      return -1;
    }();
    require(bx >= 0, "time_integrate_capped: unknown bar " + std::to_string(cb_.bar));
    const Bar& b = model.bars[static_cast<std::size_t>(bx)];
    require(b.kind != BarKind::Cable, "time_integrate_capped: a cable cannot be capped");
    for (bool r : b.releases)
      require(!r, "time_integrate_capped: capped bar " + std::to_string(b.id) + " carries end releases");
    require(!(cb_.cap[1] > 0) && !(cb_.cap[2] > 0),
            "time_integrate_capped: shear caps are not modelled (bar " + std::to_string(b.id) + ")");
    const BarElement& el = asm_.elements[static_cast<std::size_t>(bx)];
    CappedElem c;
    c.index = bx;
    c.T = el.T();
    const TaperedBar* tb = model.tapered_of(b.id);
    c.kloc = tb ? tb->ke : el.k_local();
    c.B = natural_map(el.L());
    c.kn = natural_stiffness(c.kloc, el.L());
    require((c.kloc - c.B.transpose() * c.kn * c.B).norm() <= 1e-8 * c.kloc.norm(),
            "time_integrate_capped: the member block of bar " + std::to_string(b.id) +
                " is not a pure natural stiffness (soil or eccentricity in the member?)");
    c.cap << cb_.cap[0], cb_.cap[3], cb_.cap[4], cb_.cap[4], cb_.cap[5], cb_.cap[5];
    const int ni = model.node_index(b.ni), nj = model.node_index(b.nj);
    for (int k = 0; k < 6; ++k) {
      c.dof[static_cast<std::size_t>(k)] = asm_.dofs.free_of(ni, k);
      c.dof[static_cast<std::size_t>(6 + k)] = asm_.dofs.free_of(nj, k);
    }
    ce.push_back(c);
    out.bar_index.push_back(bx);
  }

  auto local_u = [&](const CappedElem& c, const VecX& u) {
    Vec12 un = Vec12::Zero();
    for (int k = 0; k < 12; ++k) {
      const int fi = c.dof[static_cast<std::size_t>(k)];
      if (fi >= 0) un(k) = u(fi);
    }
    return Vec12(c.T * un);
  };
  auto internal = [&](const VecX& u, const std::vector<Vec6>& ep_old, std::vector<Vec6>& ep_new) {
    VecX f = K * u;
    ep_new.resize(ce.size());
    for (std::size_t i = 0; i < ce.size(); ++i) {
      const CappedElem& c = ce[i];
      const Vec6 e = c.B * local_u(c, u);
      Vec6 q;
      clamp_natural(c.kn, e, ep_old[i], c.cap, q, ep_new[i]);
      const Vec12 corr = c.T.transpose() * (c.B.transpose() * (q - c.kn * e));
      for (int k = 0; k < 12; ++k) {
        const int fi = c.dof[static_cast<std::size_t>(k)];
        if (fi >= 0) f(fi) += corr(k);
      }
    }
    return f;
  };
  auto store = [&](const std::vector<Vec6>& ep) {
    out.plastic.push_back(ep);
    std::vector<Vec12> f0(ce.size());
    for (std::size_t i = 0; i < ce.size(); ++i) {
      const CappedElem& c = ce[i];
      const Mat6 G = c.B * c.B.transpose();
      const Vec12 dp = c.B.transpose() * G.inverse() * ep[i];
      f0[i] = c.kloc * dp;
    }
    out.f0.push_back(std::move(f0));
  };

  const double g = scheme.gamma, b = scheme.beta, ah = scheme.hht_alpha, op = 1 + ah;
  const SpMat Aeff = (M + (op * g * dt) * C + (op * b * dt * dt) * K).eval();
  FactorCache fac;
  fac.factorize(Aeff);

  VecX u = VecX::Zero(n), v = VecX::Zero(n);
  std::vector<Vec6> ep(ce.size(), Vec6::Zero()), ep_try;
  auto force_n = [&](int s) {
    const VecX f = force(s);
    require(f.size() == n, "time_integrate_capped: force vector size mismatch");
    return f;
  };
  VecX F0 = force_n(0);
  VecX fint = internal(u, ep, ep_try);
  VecX a;
  try {
    a = initial_acceleration(M, K, VecX(F0 - C * v - fint), scheme.massless_a0_zero);
  } catch (const Error&) {
    a = fac.solve(VecX(F0 - C * v - fint));
  }
  auto push = [&]() {
    out.th.u.push_back(u);
    out.th.v.push_back(v);
    out.th.a.push_back(a);
    out.th.energy.push_back(0.5 * v.dot(M * v) + 0.5 * u.dot(K * u));
  };
  out.th.dt = dt;
  push();
  store(ep);

  VecX Fn = F0;
  for (int s = 1; s <= n_steps; ++s) {
    const VecX F1 = force_n(s);
    const VecX ut = u + dt * v + dt * dt * (0.5 - b) * a;
    const VecX vt = v + dt * (1 - g) * a;
    const VecX fixed = op * F1 - ah * Fn + ah * (C * v + fint);
    VecX a1 = a;
    VecX u1, v1, f1;
    bool ok = false;
    double res = 0;
    for (int it = 1; it <= opt.max_iterations; ++it) {
      u1 = ut + b * dt * dt * a1;
      v1 = vt + g * dt * a1;
      f1 = internal(u1, ep, ep_try);
      const VecX R = fixed - M * a1 - op * (C * v1 + f1);
      const double scale = std::max({fixed.lpNorm<Eigen::Infinity>(), (M * a1).lpNorm<Eigen::Infinity>(),
                                     f1.lpNorm<Eigen::Infinity>(), 1e-300});
      res = R.lpNorm<Eigen::Infinity>() / scale;
      out.max_iterations_used = std::max(out.max_iterations_used, it);
      if (res <= opt.tol) {
        ok = true;
        break;
      }
      a1 += fac.solve(R);
    }
    if (!ok) {
      out.converged = false;
      out.worst_residual = std::max(out.worst_residual, res);
    }
    u = u1;
    v = v1;
    a = a1;
    fint = f1;
    ep = ep_try;
    Fn = F1;
    push();
    store(ep);
  }
  return out;
}

CaseLoads capped_state_loads(const Model& model, const Assembled& asm_, const CaseLoads& base,
                             const CappedHistory& h, std::size_t state) {
  require(state < h.f0.size(), "capped_state_loads: state out of range");
  CaseLoads cl = base;
  if (cl.f0.size() < asm_.elements.size()) cl.f0.resize(asm_.elements.size(), Vec12::Zero());
  if (cl.nodal_full.size() != kDofPerNode * asm_.dofs.n_nodes)
    cl.nodal_full = VecX::Zero(kDofPerNode * asm_.dofs.n_nodes);
  for (std::size_t i = 0; i < h.bar_index.size(); ++i) {
    const std::size_t e = static_cast<std::size_t>(h.bar_index[i]);
    const Vec12& f0 = h.f0[state][i];
    if (f0.isZero(0)) continue;
    cl.f0[e] += f0;
    const Bar& b = model.bars[e];
    const Vec12 fn = asm_.elements[e].T().transpose() * f0;
    const int ni = model.node_index(b.ni), nj = model.node_index(b.nj);
    for (int c = 0; c < 6; ++c) {
      cl.nodal_full(asm_.dofs.full(ni, c)) += fn(c);
      cl.nodal_full(asm_.dofs.full(nj, c)) += fn(6 + c);
    }
  }
  return cl;
}

}
