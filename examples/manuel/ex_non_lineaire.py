# Grands déplacements : console élastique (élastica) puis treillis de von Mises en
# claquage, suivi par longueur d'arc, et encadrement de la charge de ruine.
import math
import keta
from keta.kinds import BarKind
from keta.units import kN, mm

# 1) Console de 2 m, charge en bout telle que P L² / (E I) = 1
L, EI = 2.0, 210e9 * 0.05**4 / 12
m = keta.Model()
sec = m.sections.props(A=0.05**2, Iy=0.05**4 / 12, Iz=0.05**4 / 12, J=1e-6)
nd = m.bars.line((0, 0, 0), (L, 0, 0), n=16, section=sec, material=m.materials.steel()).nodes
m.supports.fix(nd[0])
P = m.cases.add("P", kind="variable")
P.point(nd[-1], fz=-EI / L**2)
nl = m.stability.nonlinear(P, substeps=4)
u = nl.displacement(nd[-1])
print(f"élastica : uz/L = {u.uz / L:.5f}, ux/L = {u.ux / L:.5f} ({nl.iterations} itérations)")
print("référence (Bisshopp et Drucker, PL²/EI = 1) : uz/L = -0.30172, ux/L = -0.05643")
lin = m.analyze()[P].displacement(nd[-1]).uz
print(f"calcul linéaire : uz/L = {lin / L:.5f}")

# 2) Treillis de von Mises : demi-portée a = 2 m, hauteur h = 0,2 m, EA = 1e8 N
a, h, EA = 2.0, 0.2, 1e8
m = keta.Model()
g, s, d = m.nodes.add(-a, 0, 0), m.nodes.add(0, 0, h), m.nodes.add(a, 0, 0)
sec = m.sections.props(A=1e-3, Iy=1e-8, Iz=1e-8, J=1e-8)
mat = m.materials.add(E=EA / 1e-3, nu=0.3)
m.bars.chain([g, s, d], section=sec, material=mat, kind=BarKind.TRUSS)
m.supports.pin(g)
m.supports.pin(d)
m.supports.add(s, block="dy")
Q = m.cases.add("Q", kind="variable")
Q.point(s, fz=-1 * kN)                                # charge de référence 1 kN
arc = m.stability.arc_length(Q, arc_length=0.002, max_steps=400, stop_displacement=0.45)
lam = arc.load_factors                                # lam[k - 1] : multiplicateur du point k
k = next(k for k in range(2, len(arc)) if lam[k] < lam[k - 1])   # premier maximum
print(arc)
print(f"point limite : lambda = {lam[k - 1]:.3f} (point {k}), flèche {arc.displacement(k, s).uz / mm:.2f} mm")
L0 = math.hypot(a, h)
def F(w: float) -> float:
    return -2 * EA * (math.hypot(a, h - w) - L0) / L0 * (h - w) / math.hypot(a, h - w)
Pmax = max(F(h * i / 20000) for i in range(20001))
print(f"équilibre exact de la barre bi-articulée : P max = {Pmax / kN:.3f} kN")
print("points où le nombre de pivots négatifs change :", arc.crossings, "; minimum de lambda :",
      round(float(lam.min()), 3))
ruine = m.stability.ruin(Q)
print(f"charge de ruine encadrée : {ruine.lower:.3f} <= lambda <= {ruine.upper:.3f} ({ruine.oracle})")
