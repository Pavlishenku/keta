# Charges surfaciques : zone de répartition sur un panneau de poutres, pression
# polygonale et pression hydrostatique sur des coques.
import keta
from keta.kinds import AreaLoadMode, Node
from keta.units import kN_m2

def dalle(m: keta.Model, nx: int, ny: int, pas: float, t: float, plan: str) -> list[list[Node]]:
    """Une grille de coques (nx x ny mailles carrées de côté pas), horizontale ou verticale (plan "xz")."""
    beton = m.materials.add(E=30e9, nu=0.2)
    g = [[m.nodes.add(pas * i, 0.0, pas * j) if plan == "xz" else m.nodes.add(pas * i, pas * j, 0.0)
          for i in range(nx + 1)] for j in range(ny + 1)]
    for j in range(ny):
        for i in range(nx):
            m.shells.add(g[j][i], g[j][i + 1], g[j + 1][i + 1], t=t, material=beton, slab=1)
            m.shells.add(g[j][i], g[j + 1][i + 1], g[j + 1][i], t=t, material=beton, slab=1)
    return g

# 1) Plancher de 6 m x 4 m bordé de quatre poutres : 5 kN/m2 répartis sur les poutres
for mode in (AreaLoadMode.TWO_WAY, AreaLoadMode.ONE_WAY):
    m = keta.Model()
    c = [m.nodes.add(x, y, 0) for x, y in ((0, 0), (6, 0), (6, 4), (0, 4))]
    poutres = m.bars.chain([*c, c[0]], section=m.sections.catalog("IPE300"), material=m.materials.steel()).bars
    for nd in c:
        m.supports.pin(nd)
    Q = m.cases.add("plancher", kind="variable")
    nb = Q.area([(0, 0, 0), (6, 0, 0), (6, 4, 0), (0, 4, 0)], qz=-5 * kN_m2, mode=mode, span=(0, 1, 0))
    cas = m.analyze()[Q]
    M = [abs(cas.forces(p).at(xi=0.5).My) / 1e3 for p in poutres]
    print(f"{mode.value:8}: {nb} charges de barre, total = {cas.sum_reactions().fz / 1e3:.2f} kN, "
          f"M à mi-portée des poutres = {', '.join(f'{x:.2f}' for x in M)} kN.m")

# 2) Voile vertical de 3 m x 2,5 m (coques), encastré en pied, retenant 2,5 m d'eau
m = keta.Model()
g = dalle(m, 6, 5, 0.5, 0.25, "xz")
for nd in g[0]:
    m.supports.fix(nd)
E = m.cases.add("eau", kind="variable")
E.hydrostatic(gamma=9810.0, surface_point=(0.0, 0.0, 2.5), slab=1)
Fy = m.analyze()[E].sum_reactions().fy
print(f"poussée hydrostatique : |Fy| = {abs(Fy) / 1e3:.3f} kN (gamma h² b / 2 = {9810 * 2.5**2 * 3 / 2 / 1e3:.3f} kN)")

# 3) Pression sur un polygone avec trémie, appliquée en plan sur une dalle horizontale
m = keta.Model()
g = dalle(m, 6, 4, 1.0, 0.2, "xy")
for nd in g[0] + g[-1]:
    m.supports.pin(nd)
contour = [(0.5, 0.5, 0), (5.5, 0.5, 0), (5.5, 3.5, 0), (0.5, 3.5, 0)]
tremie = [(2.0, 1.5, 0), (3.0, 1.5, 0), (3.0, 2.5, 0), (2.0, 2.5, 0)]
Q = m.cases.add("pression", kind="variable")
Q.polygon_pressure(contour, qz=-4 * kN_m2, holes=[tremie])
Fz = m.analyze()[Q].sum_reactions().fz
print(f"pression polygonale : Fz = {Fz / 1e3:.3f} kN (4 kN/m2 x (15 - 1) m2 = 56.000 kN)")
