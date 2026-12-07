# Section orientation (roll angle): the same IPE 300 cantilever bent
# about its strong axis (roll = 0), then about its weak axis (roll = pi/2).
import math
import keta

def z(x: float) -> float:     # removes the displayed negative zero
    return 0.0 if abs(x) < 1e-6 else x

for roll in (0.0, math.pi / 2):
    m = keta.Model()
    a, b = m.nodes.add(0, 0, 0), m.nodes.add(3, 0, 0)
    bar = m.bars.add(a, b, section=m.sections.catalog("IPE300"), material=m.materials.steel(), roll=roll)
    m.supports.fix(a)
    P = m.cases.add("P", kind="variable")
    P.point(b, fz=-5e3)
    state = m.analyze()[P]
    uz = state.displacement(b).uz
    root = state.forces(bar).at(xi=0.0)
    print(f"roll = {roll:.4f} rad: uz = {uz * 1e3:8.3f} mm, My(0) = {z(root.My) / 1e3:7.3f} kN.m, "
          f"Mz(0) = {z(root.Mz) / 1e3:7.3f} kN.m")

# Local axes of a vertical bar (read through the forces under a horizontal load)
m = keta.Model()
a, b = m.nodes.add(0, 0, 0), m.nodes.add(0, 0, 4)
column = m.bars.add(a, b, section=m.sections.rect(0.3, 0.5), material=m.materials.concrete())
m.supports.fix(a)
H = m.cases.add("H", kind="variable")
H.point(b, fx=10e3)          # horizontal force at the column head
base = m.analyze()[H].forces(column).at(xi=0.0)
print(f"column, base: Vy = {z(base.Vy) / 1e3:.3f} kN, Vz = {base.Vz / 1e3:.3f} kN, My = {base.My / 1e3:.3f} kN.m, "
      f"Mz = {z(base.Mz) / 1e3:.3f} kN.m")
