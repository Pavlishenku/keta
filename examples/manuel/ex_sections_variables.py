# Barre à section variable : console de 8 m à hauteur linéairement variable (1,0 -> 0,5 m),
# puis inertie à inverse parabolique ; comparaison à l'intégrale de M m / EI(x).
from collections.abc import Callable
from typing import TypedDict
import keta

E, L, P, b = 30e9, 8.0, 100e3, 0.3
Carac = TypedDict("Carac", {"A": float, "Iy": float, "Iz": float, "J": float})    # arguments de m.sections.props

def console(loi: str, orig: Carac, ext: Carac, mid: Carac | None = None, n: int = 1) -> float:
    m = keta.Model()
    c = m.materials.add(E=E, nu=0.2, rho=0.0)
    s = m.sections.props(A=0.3, Iy=0.025, Iz=0.002, J=0.005)       # section « moyenne » de la barre
    ligne = m.bars.line((0, 0, 0), (L, 0, 0), n, section=s, material=c)
    m.supports.fix(ligne.nodes[0])
    m.bars.taper(ligne.bars[0], law=loi, origin=m.sections.props(**orig), end=m.sections.props(**ext),
                 mid=None if mid is None else m.sections.props(**mid))
    Q = m.cases.add("P", kind="variable")
    Q.point(ligne.nodes[-1], fz=-P)
    return m.analyze()[Q].displacement(ligne.nodes[-1]).uz

def rect(h: float) -> Carac:                    # caractéristiques d'un rectangle b x h (sans cisaillement)
    return dict(A=b * h, Iy=b * h**3 / 12, Iz=h * b**3 / 12, J=0.1 * b**3 * h)

def simpson(f: Callable[[float], float], a: float, c: float, n: int = 2000) -> float:
    pas = (c - a) / n
    return pas / 3 * sum((1 if i in (0, n) else 4 if i % 2 else 2) * f(a + i * pas) for i in range(n + 1))

w = console("lin_z", rect(1.0), rect(0.5))
def h(x: float) -> float:
    return 1.0 + (0.5 - 1.0) * x / L
wref = simpson(lambda x: P * (L - x) ** 2 / (E * b * h(x) ** 3 / 12), 0, L)
print(f"hauteur linéaire : uz = {w * 1e3:.5f} mm ; intégrale de M m / EI = {-wref * 1e3:.5f} mm")

I0, Im, I1 = 0.025, 0.012, 0.004
w = console("para", dict(A=0.3, Iy=I0, Iz=0.002, J=0.005), dict(A=0.2, Iy=I1, Iz=0.002, J=0.005),
            dict(A=0.25, Iy=Im, Iz=0.002, J=0.005))
def inv(t: float) -> float:
    return (1 / I0) * 2 * (t - 0.5) * (t - 1) - (1 / Im) * 4 * t * (t - 1) + (1 / I1) * 2 * t * (t - 0.5)
wref = simpson(lambda x: P * (L - x) ** 2 * inv(x / L) / E, 0, L)
print(f"inverse parabolique : uz = {w * 1e3:.5f} mm ; intégrale = {-wref * 1e3:.5f} mm")

# la même console découpée en 8 barres prismatiques de hauteur moyenne
m = keta.Model()
c = m.materials.add(E=E, nu=0.2, rho=0.0)
nd = [m.nodes.add(i * 1.0, 0, 0) for i in range(9)]
for i in range(8):
    hm = h(i + 0.5)
    m.bars.add(nd[i], nd[i + 1], section=m.sections.props(A=b * hm, Iy=b * hm**3 / 12, Iz=hm * b**3 / 12, J=0.01),
               material=c)
m.supports.fix(nd[0])
Q = m.cases.add("P", kind="variable")
Q.point(nd[-1], fz=-P)
print(f"8 barres prismatiques : uz = {m.analyze()[Q].displacement(nd[-1]).uz * 1e3:.5f} mm")
