# Câble pesant de 100 m (40 chaînettes, 10 kg/m, EA = 1e9 N), flèche voisine de L/100 : modes
# autour de l'équilibre (tangente de l'état en grands déplacements) contre la théorie d'Irvine.
import math
import keta
from keta.units import g, kN

L, N, MU, EA = 100.0, 40, 10.0, 1e9
d0 = L / 100
H0 = MU * g * L * L / (8 * d0)
l0 = L / N * (1 + 8 / 3 * (d0 / L) ** 2 - H0 / EA)        # longueur à vide d'un élément
m = keta.Model()
nd = [m.nodes.add(L * i / N, 0, 0) for i in range(N + 1)]
for i in range(N):
    m.cables.add(nd[i], nd[i + 1], ea=EA, w=MU * g, l0=l0)
m.supports.fix(nd[0])
m.supports.fix(nd[N])
for noeud in nd[1:N]:
    m.supports.add(noeud, block="rx ry rz")
G = m.cases.add("poids propre")                           # cas vide : le poids des câbles seul

etat = m.stability.nonlinear(G, substeps=20, max_iterations=80)
fleche = -etat.displacement(nd[N // 2]).uz
modes = etat.tangent().modal(n_modes=6)
H = MU * g * L * L / (8 * fleche)                         # tension horizontale (parabole)
mu = MU * N * l0 / L                                      # masse par mètre de portée
echelle = L / math.sqrt(H / mu)
print(f"flèche {fleche:.4f} m, H = {H / kN:.2f} kN")
for k in range(1, modes.n_modes + 1):
    forme = modes.mode(k).shape.values()
    dy, dz = max(abs(d.uy) for d in forme), max(abs(d.uz) for d in forme)
    print(f"mode {k} : f = {modes.frequencies[k - 1]:.4f} Hz, w L / sqrt(H/m) = {modes.omegas[k - 1] * echelle:.3f}, "
          f"{'hors plan' if dy > dz else 'dans le plan'}")
lam2 = (mu * g * L / H) ** 2 * L / (H * L * (1 + 8 * (fleche / L) ** 2) / EA)
lo, hi = math.pi / 2 + 1e-12, 3 * math.pi / 2 - 1e-12          # tan x = x - (4 / lambda2) x^3
for _ in range(200):
    x = 0.5 * (lo + hi)
    lo, hi = (x, hi) if math.tan(x) - x + 4 / lam2 * x ** 3 < 0 else (lo, x)
print(f"lambda2 = {lam2:.1f} ; Irvine : hors plan n pi = 3.142, 6.283, 9.425 ; antisymétrique 2 pi = 6.283 ; "
      f"symétrique {lo + hi:.3f}")
