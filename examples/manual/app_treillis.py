# Statically determinate plane truss of four pin-jointed bars: axial forces and displacements.
import math
import keta
from keta.kinds import BarKind, CaseKind
from keta.units import kN, mm

E, F = 1.962e11, 9.81e3                    # Young's modulus, downward vertical force at D
P = {"A": (0.0, 0.0), "B": (1.0, 0.0), "C": (0.5, 0.5), "D": (2.0, 1.0)}
BARS = {"AC": 2e-4, "BC": 2e-4, "CD": 1e-4, "BD": 1e-4}         # areas [m2]

m = keta.Model()
steel = m.materials.add(E=E, nu=0.3)
nd = {k: m.nodes.add(x, 0, z) for k, (x, z) in P.items()}
bar = {}
for name, area in BARS.items():
    sec = m.sections.props(A=area, Iy=1e-12, Iz=1e-12, J=1e-12)
    bar[name] = m.bars.add(nd[name[0]], nd[name[1]], section=sec, material=steel, kind=BarKind.TRUSS)
for k in "AB":
    m.supports.pin(nd[k])
for k in "CD":
    m.supports.add(nd[k], block="dy")                            # plane truss in XZ
load = m.cases.add("force at D", kind=CaseKind.VARIABLE)
load.point(nd["D"], fz=-F)
case = m.analyze()[load]

# Closed form: equilibrium of nodes D then C; compatibility of the elongations e = N L / (E A)
r2, r10 = math.sqrt(2), math.sqrt(10)
N = {"AC": r2 * F, "BC": -F / r2, "CD": r10 / 2 * F, "BD": -3 / r2 * F}
def unit_vector(name: str) -> tuple[float, float, float]:
    (x1, z1), (x2, z2) = P[name[0]], P[name[1]]
    L = math.hypot(x2 - x1, z2 - z1)
    return (x2 - x1) / L, (z2 - z1) / L, L
def displacement(b1: str, e1: float, b2: str, e2: float) -> tuple[float, float]:  # n1 . u = e1 and n2 . u = e2
    (a1, c1, _), (a2, c2, _) = unit_vector(b1), unit_vector(b2)
    det = a1 * c2 - a2 * c1
    return (e1 * c2 - e2 * c1) / det, (a1 * e2 - a2 * e1) / det
e = {k: N[k] * unit_vector(k)[2] / (E * BARS[k]) for k in BARS}
uC = displacement("AC", e["AC"], "BC", e["BC"])
nx, nz, _ = unit_vector("CD")
uD = displacement("BD", e["BD"], "CD", e["CD"] + nx * uC[0] + nz * uC[1])

for k in BARS:
    v = case.forces(bar[k]).at(xi=0).N
    print(f"N {k}: keta {v / kN:9.4f} kN   closed form {N[k] / kN:9.4f} kN   "
          f"diff. {round(100 * (v - N[k]) / N[k], 4) + 0:.4f} %")
    assert abs(v - N[k]) < 1e-9 * abs(N[k])
for k, u in (("C", uC), ("D", uD)):
    d = case.displacement(nd[k])                                  # keta.results.Displacement
    for name, v, ref in ((f"u{k}", d.ux, u[0]), (f"w{k}", d.uz, u[1])):
        print(f"{name}: keta {v / mm:9.6f} mm   closed form {ref / mm:9.6f} mm   "
              f"diff. {round(100 * (v - ref) / ref, 4) + 0:.4f} %")
        assert abs(v - ref) < 1e-9 * abs(ref)
