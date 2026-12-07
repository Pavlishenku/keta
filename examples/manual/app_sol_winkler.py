# 30 m ground beam on an elastic soil, loaded at its end by a force F and a moment M.
import math
import keta
from keta.kinds import CaseKind
from keta.units import GPa, kN, kNm, mm

E, b, h, ks = 30 * GPa, 0.5, 0.6, 40e6    # concrete, section b x h, subgrade modulus [N/m3]
F, M, L = 200 * kN, 100 * kNm, 30.0       # downward force, moment pushing the end down, length
EI, k = E * b * h**3 / 12, ks * b         # k: soil stiffness per metre of beam [N/m2]
beta: float = (k / (4 * EI)) ** 0.25
print(f"beta = {beta:.5f} 1/m, beta L = {beta * L:.2f}")

m = keta.Model()
concrete = m.materials.add(E=E, nu=0.2)
sec = m.sections.props(A=b * h, Iy=b * h**3 / 12, Iz=h * b**3 / 12, J=0.01)
xs = (0.0, 1.0, 2.0, 4.0, 8.0, L)
beam = m.bars.chain([m.nodes.add(x, 0, 0) for x in xs], section=sec, material=concrete)
nd, bars = beam.nodes, beam.bars
for br in bars:
    m.bars.foundation(br, kfz=k)          # Winkler bed, exact whatever the subdivision
for n in nd[:-1]:
    m.supports.add(n, block="dy rx rz")   # plane beam in XZ
m.supports.add(nd[-1], block="dx dy rx rz")
load = m.cases.add("force and moment", kind=CaseKind.VARIABLE)
load.point(nd[0], fz=-F, my=-M)
case = m.analyze()[load]

# Semi-infinite beam (w positive downwards): w = exp(-beta x) (C1 cos beta x + C2 sin beta x)
C1, C2 = 2 * beta * (F + beta * M) / k, -2 * beta**2 * M / k
def w(x: float) -> float:
    return math.exp(-beta * x) * (C1 * math.cos(beta * x) + C2 * math.sin(beta * x))
def moment(x: float) -> float:            # moment, positive when the top fibre is in tension
    bx = beta * x
    return 2 * beta**2 * EI * math.exp(-bx) * (C1 * math.sin(bx) - C2 * math.cos(bx))

print("   x         w keta      w exact          My keta        My exact")
for i, x in enumerate(xs[:-1]):
    wk, Mk = -case.displacement(nd[i]).uz, case.forces(bars[i]).at(xi=0).My
    print(f"{x:4.1f} m  {wk / mm:8.4f} mm  {w(x) / mm:8.4f} mm  "
          f"{Mk / kNm:9.3f} kN.m  {moment(x) / kNm:9.3f} kN.m")
    assert abs(wk - w(x)) < 1e-6 * C1 and abs(Mk - moment(x)) < 1e-6 * M
ry, ry_ref = case.displacement(nd[0]).ry, -2 * beta**2 * (F + 2 * beta * M) / k
print(f"rotation of the end: keta {ry * 1e3:.5f} mrad, exact {ry_ref * 1e3:.5f} mrad, "
      f"diff. {round(100 * (ry - ry_ref) / ry_ref, 4) + 0:.4f} %")
assert abs(ry - ry_ref) < 1e-6 * abs(ry_ref)
