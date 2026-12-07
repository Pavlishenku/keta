"""keta example: a cable-stayed cantilever with an exact elastic-catenary stay.

A vertical steel mast and a horizontal deck cantilever share a clamped base. A
prestressed stay cable is slung from the mast top down to the deck tip, and a
downward point load hangs at the tip. The stay is an exact elastic-catenary
element: it sags under its own weight and stiffens as the tip pulls on it, so the
structure is geometrically nonlinear and is solved with the coupled cable
statics. Its unstrained length is derived from a prescribed horizontal tension H
(the prestress / form-finding route), resolved once at the undeformed geometry.

The script compares the deck-tip deflection WITH the stay against the cable-less
linear cantilever, and prints the stay's horizontal tension H, its maximum
tension T_max and its mid-span sag.

Run after building the extension:
    cmake --build build --target keta_python   (then PYTHONPATH=build/python)
    python examples/python/cable_stayed_mast.py
"""

from __future__ import annotations

import math

import keta
from keta.kinds import CaseKind
from keta.results import CableStatic
from keta.units import N_m, kN, mm

MAST_H = 6.0
DECK_L = 8.0
B = 0.15
P_TIP = -10 * kN
EA = 1.5e8
W_CABLE = 800 * N_m
H_STAY = 6 * kN

m = keta.Model()
steel = m.materials.steel()
sq = m.sections.rect(B, B)

base = m.nodes.add(0.0, 0.0, 0.0)
top = m.nodes.add(0.0, 0.0, MAST_H)
tip = m.nodes.add(DECK_L, 0.0, 0.0)
m.bars.add(base, top, section=sq, material=steel)
m.bars.add(base, tip, section=sq, material=steel)
m.supports.fix(base)
load = m.cases.add("tip load", kind=CaseKind.VARIABLE)
load.point(tip, fz=P_TIP)

problems = m.validate()
assert not problems, problems

tip_lin = m.analyze()[load].displacement(tip).uz

stay = m.cables.add(top, tip, ea=EA, w=W_CABLE, h=H_STAY)

res: CableStatic = m.cables.static(load)
print(f"coupled cable statics: {len(res.cables)} cable(s), {res.iterations} iteration(s)")
tip_cab = res.displacement(tip).uz

cable = res.cable(stay)
shape = res.cable_shape(stay)

z_a, z_b = float(shape[0][2]), float(shape[-1][2])
n = len(shape) - 1
sag = max(
    (z_a + (z_b - z_a) * (i / n)) - float(p[2])
    for i, p in enumerate(shape)
)

chord = math.hypot(DECK_L, MAST_H)
print(f"\nstay unstrained length L0 : {cable.L0:8.3f} m   (undeformed chord approx {chord:.3f} m)")
print(f"prescribed H (undeformed) : {H_STAY / kN:8.2f} kN   (sets L0 at the reference geometry)")
print(f"converged H (deformed)    : {cable.H / kN:8.2f} kN   (higher: the sagging tip re-tensions the stay)")
print(f"end tensions V1 / V2      : {cable.V1 / kN:8.2f} / {cable.V2 / kN:.2f} kN")
print(f"maximum tension T_max     : {cable.T_max / kN:8.2f} kN")
print(f"mid-span sag              : {sag / mm:8.1f} mm")
print(f"\ndeck-tip deflection (no stay) : {tip_lin / mm:8.2f} mm")
print(f"deck-tip deflection (stayed)  : {tip_cab / mm:8.2f} mm   ({res.iterations} iterations)")
reduction = (abs(tip_lin) - abs(tip_cab)) / abs(tip_lin)
print(f"stay reduces the tip sag by   : {reduction * 100:8.1f} %")

assert cable.T_max >= cable.H > 0.0, f"tension state invalid: H={cable.H}, T_max={cable.T_max}"
assert abs(cable.L0 - chord) < 0.1 * chord, f"L0 should track the undeformed chord: {cable.L0} vs {chord}"
assert abs(tip_cab) < abs(tip_lin), "the stay must reduce the tip deflection"
assert sag > 1e-3, f"the stay should sag under self-weight: {sag} m"
print("\nOK: the prestressed elastic-catenary stay sags under self-weight and lifts the deck tip.")
