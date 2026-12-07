# Area loads: load distribution zone on a panel of beams, polygonal
# pressure and hydrostatic pressure on shells.
import keta
from keta.kinds import AreaLoadMode, Node
from keta.units import kN_m2

def slab(m: keta.Model, nx: int, ny: int, step: float, t: float, plane: str) -> list[list[Node]]:
    """A grid of shells (nx x ny square cells of side step), horizontal or vertical (plane "xz")."""
    concrete = m.materials.add(E=30e9, nu=0.2)
    g = [[m.nodes.add(step * i, 0.0, step * j) if plane == "xz" else m.nodes.add(step * i, step * j, 0.0)
          for i in range(nx + 1)] for j in range(ny + 1)]
    for j in range(ny):
        for i in range(nx):
            m.shells.add(g[j][i], g[j][i + 1], g[j + 1][i + 1], t=t, material=concrete, slab=1)
            m.shells.add(g[j][i], g[j + 1][i + 1], g[j + 1][i], t=t, material=concrete, slab=1)
    return g

# 1) Floor of 6 m x 4 m bordered by four beams: 5 kN/m2 distributed to the beams
for mode in (AreaLoadMode.TWO_WAY, AreaLoadMode.ONE_WAY):
    m = keta.Model()
    c = [m.nodes.add(x, y, 0) for x, y in ((0, 0), (6, 0), (6, 4), (0, 4))]
    beams = m.bars.chain([*c, c[0]], section=m.sections.catalog("IPE300"), material=m.materials.steel()).bars
    for nd in c:
        m.supports.pin(nd)
    Q = m.cases.add("floor", kind="variable")
    nb = Q.area([(0, 0, 0), (6, 0, 0), (6, 4, 0), (0, 4, 0)], qz=-5 * kN_m2, mode=mode, span=(0, 1, 0))
    case_ = m.analyze()[Q]
    M = [abs(case_.forces(p).at(xi=0.5).My) / 1e3 for p in beams]
    print(f"{mode.value:8}: {nb} bar loads, total = {case_.sum_reactions().fz / 1e3:.2f} kN, "
          f"midspan M of the beams = {', '.join(f'{x:.2f}' for x in M)} kN.m")

# 2) Vertical wall of 3 m x 2.5 m (shells), clamped at the base, retaining 2.5 m of water
m = keta.Model()
g = slab(m, 6, 5, 0.5, 0.25, "xz")
for nd in g[0]:
    m.supports.fix(nd)
W = m.cases.add("water", kind="variable")
W.hydrostatic(gamma=9810.0, surface_point=(0.0, 0.0, 2.5), slab=1)
Fy = m.analyze()[W].sum_reactions().fy
print(f"hydrostatic thrust: |Fy| = {abs(Fy) / 1e3:.3f} kN (gamma h² b / 2 = {9810 * 2.5**2 * 3 / 2 / 1e3:.3f} kN)")

# 3) Pressure on a polygon with an opening, applied in plan on a horizontal slab
m = keta.Model()
g = slab(m, 6, 4, 1.0, 0.2, "xy")
for nd in g[0] + g[-1]:
    m.supports.pin(nd)
outline = [(0.5, 0.5, 0), (5.5, 0.5, 0), (5.5, 3.5, 0), (0.5, 3.5, 0)]
opening = [(2.0, 1.5, 0), (3.0, 1.5, 0), (3.0, 2.5, 0), (2.0, 2.5, 0)]
Q = m.cases.add("pressure", kind="variable")
Q.polygon_pressure(outline, qz=-4 * kN_m2, holes=[opening])
Fz = m.analyze()[Q].sum_reactions().fz
print(f"polygonal pressure: Fz = {Fz / 1e3:.3f} kN (4 kN/m2 x (15 - 1) m2 = 56.000 kN)")
