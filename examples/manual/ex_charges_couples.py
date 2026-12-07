# Moments on bars, partial loads and absolute abscissae.
import keta
from keta.kinds import Frame

L = 10.0
m = keta.Model()
a, b = m.nodes.add(0, 0, 0), m.nodes.add(L, 0, 0)
p = m.bars.add(a, b, section=m.sections.catalog("IPE400"), material=m.materials.steel())
m.supports.add(a, block="dx dy dz rx rz")
m.supports.add(b, block="dy dz rz")
cases = [m.cases.add(f"case {k}", kind="variable") for k in (1, 2, 3, 4)]
cases[0].bar_point(p, at=0.5, my=50e3, frame=Frame.LOCAL)        # 50 kN.m moment at midspan
cases[1].udl(p, my=3e3, frame=Frame.LOCAL)                       # distributed moment of 3 kN.m/m
cases[2].udl(p, wz=-10e3, x1_m=0.0, x2_m=4.0)                    # 10 kN/m over the first 4 metres
cases[3].bar_point(p, at_m=2.5, fz=-20e3)                        # 20 kN at 2.5 m from the start
r = m.analyze()
for c, expected in zip(cases, (50e3 / L, 3e3, 10e3 * 4 * (L - 2) / L, 20e3 * (L - 2.5) / L)):
    ra = r[c].reactions[a].fz
    print(f"case {c.id}: reaction at A = {ra / 1e3:8.3f} kN (by hand, absolute value: {expected / 1e3:6.3f})")
