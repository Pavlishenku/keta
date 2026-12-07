# Form finding: simply supported beam of 20 m (20 kN/m) held at midspan by a stay at 45°;
# unstressed length of the stay that cancels the midspan deflection (vertical force 5 q L / 8), then the same
# by the length defect of a prop.
import math
import keta
from keta.params import Target
from keta.units import kN_m

m = keta.Model()
mat = m.materials.add(E=2e11, nu=0.3, rho=0.0)
deck = m.sections.props(A=0.01, Iy=0.04, Iz=0.04, J=0.01)               # EA = 2e9 N
beam = m.bars.line((0, 0, 0), (20, 0, 0), n=20, section=deck, material=mat)
n = beam.nodes
q = m.cases.add("q", kind="permanent")
q.udl(beam.bars, wz=-20 * kN_m)
m.supports.add(n[0], block="dx dy dz rx")
m.supports.add(n[20], block="dy dz rx")
pylon = m.nodes.add(0, 0, 10)
m.supports.fix(pylon)
stay = m.cables.add(pylon, n[10], ea=1e8, w=0.0, h=1e5)                 # unstressed length: the unknown

r = m.cables.tune(q, unknowns=[stay], targets=[Target(n[10], "dz", 0.0)], tol=1e-10)
F = 5 * 2e4 * 20 / 8
H = F / (1 + F / 2e9)
print(f"L0 of the stay {r.x[0]:.6f} m in {r.iterations} iterations; midspan deflection "
      f"{r.displacement[n[10]].uz * 1e3:.2e} mm")
print(f"by hand: vertical force 5qL/8 = {F / 1e3:.1f} kN, tension {math.hypot(H, F) / 1e3:.2f} kN")
