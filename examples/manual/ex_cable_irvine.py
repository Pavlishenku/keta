# Heavy cable of 100 m (40 catenaries, 10 kg/m, EA = 1e9 N), sag close to L/100: modes
# about the equilibrium (tangent of the large-displacement state) against Irvine's theory.
import math
import keta
from keta.units import g, kN

L, N, MU, EA = 100.0, 40, 10.0, 1e9
d0 = L / 100
H0 = MU * g * L * L / (8 * d0)
l0 = L / N * (1 + 8 / 3 * (d0 / L) ** 2 - H0 / EA)        # unstressed length of one element
m = keta.Model()
nd = [m.nodes.add(L * i / N, 0, 0) for i in range(N + 1)]
for i in range(N):
    m.cables.add(nd[i], nd[i + 1], ea=EA, w=MU * g, l0=l0)
m.supports.fix(nd[0])
m.supports.fix(nd[N])
for node in nd[1:N]:
    m.supports.add(node, block="rx ry rz")
G = m.cases.add("self-weight")                            # empty case: the weight of the cables alone

state = m.stability.nonlinear(G, substeps=20, max_iterations=80)
sag = -state.displacement(nd[N // 2]).uz
modes = state.tangent().modal(n_modes=6)
H = MU * g * L * L / (8 * sag)                            # horizontal tension (parabola)
mu = MU * N * l0 / L                                      # mass per metre of span
scale = L / math.sqrt(H / mu)
print(f"sag {sag:.4f} m, H = {H / kN:.2f} kN")
for k in range(1, modes.n_modes + 1):
    shape = modes.mode(k).shape.values()
    dy, dz = max(abs(d.uy) for d in shape), max(abs(d.uz) for d in shape)
    print(f"mode {k}: f = {modes.frequencies[k - 1]:.4f} Hz, w L / sqrt(H/m) = {modes.omegas[k - 1] * scale:.3f}, "
          f"{'out-of-plane' if dy > dz else 'in-plane'}")
lam2 = (mu * g * L / H) ** 2 * L / (H * L * (1 + 8 * (sag / L) ** 2) / EA)
lo, hi = math.pi / 2 + 1e-12, 3 * math.pi / 2 - 1e-12          # tan x = x - (4 / lambda2) x^3
for _ in range(200):
    x = 0.5 * (lo + hi)
    lo, hi = (x, hi) if math.tan(x) - x + 4 / lam2 * x ** 3 < 0 else (lo, x)
print(f"lambda2 = {lam2:.1f}; Irvine: out-of-plane n pi = 3.142, 6.283, 9.425; antisymmetric 2 pi = 6.283; "
      f"symmetric {lo + hi:.3f}")
