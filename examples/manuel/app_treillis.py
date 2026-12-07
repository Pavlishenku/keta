# Treillis plan isostatique de quatre barres articulées : efforts normaux et déplacements.
import math
import keta
from keta.kinds import BarKind, CaseKind
from keta.units import kN, mm

E, F = 1.962e11, 9.81e3                    # module d'Young, force verticale descendante en D
P = {"A": (0.0, 0.0), "B": (1.0, 0.0), "C": (0.5, 0.5), "D": (2.0, 1.0)}
BARRES = {"AC": 2e-4, "BC": 2e-4, "CD": 1e-4, "BD": 1e-4}       # aires [m2]

m = keta.Model()
acier = m.materials.add(E=E, nu=0.3)
nd = {k: m.nodes.add(x, 0, z) for k, (x, z) in P.items()}
barre = {}
for nom, aire in BARRES.items():
    sec = m.sections.props(A=aire, Iy=1e-12, Iz=1e-12, J=1e-12)
    barre[nom] = m.bars.add(nd[nom[0]], nd[nom[1]], section=sec, material=acier, kind=BarKind.TRUSS)
for k in "AB":
    m.supports.pin(nd[k])
for k in "CD":
    m.supports.add(nd[k], block="dy")                            # treillis plan XZ
charge = m.cases.add("force en D", kind=CaseKind.VARIABLE)
charge.point(nd["D"], fz=-F)
cas = m.analyze()[charge]

# Forme fermée : équilibre des nœuds D puis C ; compatibilité des allongements e = N L / (E A)
r2, r10 = math.sqrt(2), math.sqrt(10)
N = {"AC": r2 * F, "BC": -F / r2, "CD": r10 / 2 * F, "BD": -3 / r2 * F}
def unitaire(nom: str) -> tuple[float, float, float]:
    (x1, z1), (x2, z2) = P[nom[0]], P[nom[1]]
    L = math.hypot(x2 - x1, z2 - z1)
    return (x2 - x1) / L, (z2 - z1) / L, L
def deplacement(b1: str, e1: float, b2: str, e2: float) -> tuple[float, float]:  # n1 . u = e1 et n2 . u = e2
    (a1, c1, _), (a2, c2, _) = unitaire(b1), unitaire(b2)
    det = a1 * c2 - a2 * c1
    return (e1 * c2 - e2 * c1) / det, (a1 * e2 - a2 * e1) / det
e = {k: N[k] * unitaire(k)[2] / (E * BARRES[k]) for k in BARRES}
uC = deplacement("AC", e["AC"], "BC", e["BC"])
nx, nz, _ = unitaire("CD")
uD = deplacement("BD", e["BD"], "CD", e["CD"] + nx * uC[0] + nz * uC[1])

for k in BARRES:
    v = cas.forces(barre[k]).at(xi=0).N
    print(f"N {k} : keta {v / kN:9.4f} kN   forme fermée {N[k] / kN:9.4f} kN   "
          f"écart {round(100 * (v - N[k]) / N[k], 4) + 0:.4f} %")
    assert abs(v - N[k]) < 1e-9 * abs(N[k])
for k, u in (("C", uC), ("D", uD)):
    d = cas.displacement(nd[k])                                   # keta.results.Displacement
    for nom, v, ref in ((f"u{k}", d.ux, u[0]), (f"w{k}", d.uz, u[1])):
        print(f"{nom} : keta {v / mm:9.6f} mm   forme fermée {ref / mm:9.6f} mm   "
              f"écart {round(100 * (v - ref) / ref, 4) + 0:.4f} %")
        assert abs(v - ref) < 1e-9 * abs(ref)
