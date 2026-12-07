"""keta example: linear (eigenvalue) buckling of a pinned-pinned steel column.

A slender 4 m column under a unit axial compression. Linear buckling returns
the critical load factors λ that scale the reference (unit) load case to the
buckling loads, so here λ₁ is the Euler critical force itself and must match
the closed form π²·E·I_min / L² (buckling about the weak principal axis).

Run after building the extension:
    cmake --build build --target keta_python   (then PYTHONPATH=build/python)
    python examples/python/buckling_column.py
"""

from __future__ import annotations

import math

import keta
from keta.kinds import CaseKind, Node
from keta.units import GPa, N

L = 4.0
N_ELEMS = 10
B, H = 0.06, 0.12
P_REF = 1.0 * N

m = keta.Model()
steel = m.materials.steel()
rect = m.sections.rect(B, H)

column = m.bars.line((0.0, 0.0, 0.0), (L, 0.0, 0.0), n=N_ELEMS, section=rect, material=steel)
base: Node = column.nodes[0]
top: Node = column.nodes[-1]

m.supports.add(base, block="dx dy dz rx")
m.supports.add(top, block="dy dz")

compression = m.cases.add("unit compression", kind=CaseKind.VARIABLE)
compression.point(top, fx=-P_REF)

problems = m.validate()
assert not problems, problems

buck = m.stability.buckling(compression, n_modes=4)
print(buck)

lam1 = float(buck.factors[0])

E = 210 * GPa
i_min = min(B * H**3 / 12.0, H * B**3 / 12.0)
euler = math.pi**2 * E * i_min / L**2

rel_err = abs(lam1 - euler) / euler
print(f"\nlambda_1 (FEM)   : {lam1:12.1f} N")
print(f"Euler pi^2EI/L^2 : {euler:12.1f} N")
print(f"relative error   : {rel_err * 100:9.4f} %")
assert rel_err < 0.01, f"buckling factor off by {rel_err * 100:.3f}%"

mid = column.nodes.at(x=L / 2)
crest = buck.mode(1).displacement(mid)
print("\nmode 1 midspan displacement (unit-crest):")
print(f"  dy = {crest.uy:+.4f}   dz = {crest.uz:+.4f}")

print("\nall critical load factors:")
for i, lam in enumerate(buck.factors, start=1):
    print(f"  mode {i}: lambda = {lam:12.1f} N")
