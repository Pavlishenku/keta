"""A portal frame with load cases and combinations.

    cmake --build build --target keta_python  # PYTHONPATH=build/python
    python examples/python/portal_frame.py
"""

from __future__ import annotations

import keta
from keta.kinds import CaseKind, Combination
from keta.units import g, kN, kN_m, kNm, kg_m3, mm

SPAN, HEIGHT = 6.0, 3.5

m = keta.Model()
a = m.nodes.add(0, 0, 0)
b = m.nodes.add(0, 0, HEIGHT)
c = m.nodes.add(SPAN, 0, HEIGHT)
d = m.nodes.add(SPAN, 0, 0)

steel = m.materials.steel()
heb = m.sections.catalog("HEB200")
ipe = m.sections.catalog("IPE300")

col1 = m.bars.add(a, b, section=heb, material=steel)
beam = m.bars.add(b, c, section=ipe, material=steel)
col2 = m.bars.add(d, c, section=heb, material=steel)

m.supports.add(a, block="dx dy dz rx")
m.supports.add(d, block="dx dy dz rx")

dead = m.cases.add("Dead", kind=CaseKind.PERMANENT)
dead.self_weight()
live = m.cases.add("Live", kind=CaseKind.VARIABLE)
live.udl(beam, wz=-12 * kN_m)
wind = m.cases.add("Wind", kind=CaseKind.VARIABLE)
wind.point(b, fx=8 * kN)

uls = m.combinations.add("ULS gravity", {dead: 1.35, live: 1.5})
uls_w = m.combinations.add("ULS wind lead", {dead: 1.35, live: 1.05, wind: 1.5})

r = m.analyze()

RHO, LIVE, WIND = 7850 * kg_m3, 12 * kN_m * SPAN, 8 * kN
weight = RHO * g * (2 * HEIGHT * heb.A + SPAN * ipe.A)
expected: dict[Combination, tuple[float, float]] = {
    uls: (0.0, 1.35 * weight + 1.5 * LIVE),
    uls_w: (-1.5 * WIND, 1.35 * weight + 1.05 * LIVE),
}
for combo, (fx, fz) in expected.items():
    total = r[combo].sum_reactions()
    assert abs(total.fz - fz) < 1e-9 * fz, f"vertical equilibrium: {total.fz} vs {fz}"
    assert abs(total.fx - fx) < 1e-9 * fz, f"horizontal equilibrium: {total.fx} vs {fx}"

for combo in (uls, uls_w):
    res = r[combo]
    print(f"\n=== {combo.name} ===")
    print(f"max displacement: {res.max_displacement() / mm:.2f} mm")
    print(f"sum reactions   : {tuple(round(v / kN, 2) for v in res.sum_reactions())} kN")
    for name, bar in (("column 1", col1), ("beam", beam), ("column 2", col2)):
        peak = float(abs(res.forces(bar).My).max())
        print(f"  |My|max {name:9s}: {peak / kNm:8.2f} kN.m")
