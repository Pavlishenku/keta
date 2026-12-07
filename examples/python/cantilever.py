"""keta quickstart: a steel cantilever with a tip load.

Run after building the extension:
    cmake --build build --target keta_python  # PYTHONPATH=build/python
    python examples/python/cantilever.py
"""

from __future__ import annotations

import keta
from keta.kinds import CaseKind
from keta.units import GPa, kN, kNm, mm

L = 4.0
P = -10 * kN

m = keta.Model()
steel = m.materials.steel()
ipe = m.sections.catalog("IPE300")

root = m.nodes.add(0, 0, 0)
tip = m.nodes.add(L, 0, 0)
beam = m.bars.add(root, tip, section=ipe, material=steel)

m.supports.fix(root)
load = m.cases.add("tip load", kind=CaseKind.VARIABLE)
load.point(tip, fz=P)

problems = m.validate()
assert not problems, problems

r = m.analyze()
state = r[load]

u = state.displacement(tip)
print(f"tip deflection : {u.uz / mm:8.3f} mm")
print(f"tip rotation   : {u.ry:8.6f} rad")

E, Iy = 210 * GPa, ipe.Iy
print(f"EB closed form : {P * L**3 / (3 * E * Iy) / mm:8.3f} mm")

theta = abs(P) * L**2 / (2 * E * Iy)
assert abs(abs(u.ry) - theta) < 1e-9 * theta, f"tip rotation {u.ry} vs {theta}"
eb = abs(P) * L**3 / (3 * E * Iy)
assert eb < abs(u.uz) < 1.05 * eb, f"tip deflection {u.uz} vs Euler-Bernoulli {eb}"

print("\nsupport reactions:")
for node, reaction in state.reactions.items():
    print(f"  node {node.id}: Fz = {reaction.fz / kN:.2f} kN, My = {reaction.my / kNm:.2f} kN.m")
    assert abs(reaction.fz + P) < 1e-9 * abs(P) and abs(abs(reaction.my) - abs(P) * L) < 1e-9 * abs(P) * L

print("\nbending moment along the beam:")
for station in state.forces(beam):
    bar_txt = "#" * int(abs(station.My) / abs(P * L) * 40)
    print(f"  x/L = {station.xi:4.2f}  My = {station.My / kNm:9.2f} kN.m  {bar_txt}")
