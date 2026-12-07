# Loads on bars: point, partial distributed (trapezoid) and named load cases.
import keta
from keta.units import kN, kN_m, kNm

L = 8.0
m = keta.Model()
a, b = m.nodes.add(0, 0, 0), m.nodes.add(L, 0, 0)
beam = m.bars.add(a, b, section=m.sections.catalog("HEB300"), material=m.materials.steel())
m.supports.add(a, block="dx dy dz rx")
m.supports.add(b, block="dy dz")

C1 = m.cases.add("point", kind="variable")
C1.bar_point(beam, at=0.25, fz=-40 * kN)                                   # 40 kN at quarter span
C2 = m.cases.add("triangle", kind="variable")
C2.linear(beam, w1=(0, 0, 0), w2=(0, 0, -30 * kN_m), x1=0.5, x2=1.0)       # triangle
C3 = m.cases.add("uniform", kind="variable")
C3.udl(beam, wz=-5 * kN_m)
C4 = m.cases.add("moment", kind="variable")
C4.point(b, my=20 * kNm)                                                   # moment on a support

r = m.analyze(stations=17)
s1 = r["point"]
print("cases:", [s.case.id for s in r.cases], "-", s1, f"{len(s1.nodes)} nodes, {len(s1.bars)} bar(s)")
for case_ in r.cases:
    Ra, Rb = (f.fz for f in case_.reactions.values())
    Mmax = max(case_.forces(beam), key=lambda s: abs(s.My))
    print(f"{case_.case.id} RA = {Ra / 1e3:7.3f} kN  RB = {Rb / 1e3:7.3f} kN  "
          f"|M|max = {abs(Mmax.My) / 1e3:7.3f} kN.m at x/L = {Mmax.xi:.4f}")
# Checks: RA(1) = 3P/4; triangle from 0.5L to L: R = 30 x 4 / 2 = 60 kN at 2/3 of [4, 8] m
assert abs(r[C1].reactions[a].fz - 30e3) < 1e-6
assert abs(r[C2].reactions[b].fz - 60e3 * (4 + 8 / 3) / 8) < 1e-6
