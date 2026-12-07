# Pin-jointed Sierpinski truss: load at the apex and self-weight, levels 1 to 5.
import math
import keta
from keta.kinds import Bar, BarKind, Case, CaseKind, Node
from keta.units import g

L, A, P = 24.0, 4e-3, 100e3                 # side [m], bar area [m2], apex load [N]
Point = tuple[float, float]

def edges(n: int, a: Point = (0.0, 0.0), b: Point = (1.0, 0.0),
          c: Point = (0.5, math.sqrt(3) / 2)) -> list[tuple[Point, Point]]:
    """Sides of the smallest triangles of the Sierpinski triangle of level n (side 1)."""
    if n == 0:
        return [(a, b), (b, c), (c, a)]
    def mid(p: Point, q: Point) -> Point:
        return (p[0] + q[0]) / 2, (p[1] + q[1]) / 2
    ab, bc, ca = mid(a, b), mid(b, c), mid(c, a)
    return edges(n - 1, a, ab, ca) + edges(n - 1, ab, b, bc) + edges(n - 1, ca, bc, c)

def truss(n: int) -> tuple[keta.Model, dict[tuple[int, int], Node], list[Bar], Node, Node, Node, Case, Case]:
    m = keta.Model()
    steel = m.materials.steel()
    sec = m.sections.props(A=A, Iy=1e-8, Iz=1e-8, J=1e-8)
    nd: dict[tuple[int, int], Node] = {}
    def node(p: Point) -> Node:
        key = (round(p[0] * 2**(n + 1)), round(p[1] / (math.sqrt(3) / 2) * 2**n))   # grid indices
        if key not in nd:
            nd[key] = m.nodes.add(p[0] * L, 0, p[1] * L)
        return nd[key]
    bars = [m.bars.add(node(p), node(q), section=sec, material=steel, kind=BarKind.TRUSS) for p, q in edges(n)]
    left, right, apex = nd[(0, 0)], nd[(2**(n + 1), 0)], nd[(2**n, 2**n)]
    for k in nd.values():                                         # plane truss XZ
        blocked = {left: "dx dy dz", right: "dy dz"}.get(k, "dy")
        m.supports.add(k, block=blocked)
    load = m.cases.add("apex load", kind=CaseKind.VARIABLE)
    load.point(apex, fz=-P)
    sw = m.cases.add("self-weight", kind=CaseKind.PERMANENT)
    sw.self_weight()
    return m, nd, bars, left, right, apex, load, sw

EA = 210e9 * A
deflection = 3 * P * L / (4 * EA)           # virtual work: (2/3 + 1/12) P L / EA
print(f"apex deflection under P, closed form 3PL/4EA = {deflection * 1e3:.4f} mm")
print("level   nodes    bars  active under P   w [mm]  weight [kN]   reactions [kN]")
for n in range(1, 6):
    m, nd, bars, left, right, apex, load, sw = truss(n)
    assert len(bars) + 3 == 2 * len(nd)                          # statically determinate: b + 3 = 2 nodes
    r = m.analyze()
    w = -r[load].displacement(apex).uz
    active = sum(abs(r[load].forces(b).at(xi=0).N) > 1e-9 * P for b in bars)
    length = 3 * L * 1.5**n                                       # 3^(n+1) bars of length L / 2^n
    weight = 7850 * g * A * length
    reac = r[sw].reactions
    rl, rr = reac[left].fz, reac[right].fz
    print(f"{n:5d} {len(nd):7d} {len(bars):7d} {active:15d} {w * 1e3:8.4f} {weight / 1e3:12.3f}"
          f"   {rl / 1e3:6.3f} + {rr / 1e3:6.3f}")
    assert active == 3 * 2**n                                     # only the boundary bars work
    assert abs(w - deflection) < 1e-9 * deflection
    assert abs(rl - weight / 2) < 1e-9 * weight and abs(rr - weight / 2) < 1e-9 * weight
