"""A parametric Warren truss footbridge -- scripting as the second interface.

The whole geometry is generated from three parameters; change them and rerun.

    cmake --build build --target keta_python  # PYTHONPATH=build/python
    python examples/python/truss_bridge.py
"""

from __future__ import annotations

import keta
from keta.kinds import Bar, BarKind, CaseKind
from keta.units import kN, mm

N_BAYS = 8
BAY = 2.5
RISE = 2.2
LOAD = -15 * kN

m = keta.Model()
steel = m.materials.steel()
chord = m.sections.tube(d=0.20, t=0.010)
diag = m.sections.tube(d=0.14, t=0.008)

bottom = [m.nodes.add(i * BAY, 0, 0) for i in range(N_BAYS + 1)]
top = [m.nodes.add((i + 0.5) * BAY, 0, RISE) for i in range(N_BAYS)]

TRUSS = BarKind.TRUSS
bottom_chord = m.bars.chain(bottom, section=chord, material=steel, kind=TRUSS)
top_chord = m.bars.chain(top, section=chord, material=steel, kind=TRUSS)
diagonals: list[Bar] = []
for i in range(N_BAYS):
    diagonals.append(m.bars.add(bottom[i], top[i], section=diag, material=steel, kind=TRUSS))
    diagonals.append(m.bars.add(top[i], bottom[i + 1], section=diag, material=steel, kind=TRUSS))
bars: list[Bar] = [*bottom_chord.bars, *top_chord.bars, *diagonals]

m.supports.pin(bottom[0])
m.supports.add(bottom[-1], block="dy dz")
for n in bottom[1:-1] + top:
    m.supports.add(n, block="dy")

dead = m.cases.add("Dead", kind=CaseKind.PERMANENT)
dead.self_weight()
crowd = m.cases.add("Crowd", kind=CaseKind.VARIABLE)
for t in top:
    crowd.point(t, fz=LOAD)
uls = m.combinations.add("ULS", {dead: 1.35, crowd: 1.5})

r = m.analyze()
res = r[uls]

print(f"Warren truss: {N_BAYS} bays x {BAY} m = {N_BAYS * BAY} m span")
print(f"midspan deflection: {res.max_displacement() / mm:.1f} mm "
      f"(span/{N_BAYS * BAY / res.max_displacement():.0f})")

peak_n, peak_bar = max(((float(abs(res.forces(bar).N).max()), bar) for bar in bars), key=lambda t: t[0])
print(f"|N|max = {peak_n / kN:.1f} kN (bar {peak_bar.id})")
print(f"Sum Rz = {res.sum_reactions().fz / kN:.1f} kN")

crowd_state = r[crowd]
MID = N_BAYS // 2 - 1
pole_x = (MID + 0.5) * BAY
reaction = N_BAYS * abs(LOAD) / 2
moment = reaction * pole_x - sum(abs(LOAD) * (pole_x - (i + 0.5) * BAY) for i in range(MID))
n_chord = crowd_state.forces(bottom_chord.bars[MID]).at(xi=0.0).N
assert abs(n_chord - moment / RISE) < 1e-9 * moment / RISE, f"chord force {n_chord} vs {moment / RISE}"
assert abs(crowd_state.sum_reactions().fz - N_BAYS * abs(LOAD)) < 1e-9 * N_BAYS * abs(LOAD)
