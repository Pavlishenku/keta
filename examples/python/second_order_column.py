"""keta example: second-order (P-Delta) sway amplification of a cantilever column.

A slender steel column, fixed at the base, carries a heavy axial compression at
its free top together with a small lateral push. The axial force adds a negative
geometric stiffness that softens the column, amplifying the first-order sway by
the classic beam-column factor 1/(1 - P/P_cr). This script compares the linear
and the second-order tip drift and checks the amplification against that closed
form (and against the engine's own linear buckling load).

Run after building the extension:
    cmake --build build --target keta_python   (then PYTHONPATH=build/python)
    python examples/python/second_order_column.py
"""

from __future__ import annotations

import math

import keta
from keta.kinds import CaseKind, Node
from keta.units import GPa, kN, mm

H = 5.0
N_ELEMS = 10
B = 0.1
P = 100 * kN
Q = 3 * kN

m = keta.Model()
steel = m.materials.steel()
sq = m.sections.rect(B, B)

column = m.bars.line((0.0, 0.0, 0.0), (0.0, 0.0, H), n=N_ELEMS, section=sq, material=steel)
m.supports.fix(column.nodes[0])
top: Node = column.nodes[-1]

load = m.cases.add("compression and push", kind=CaseKind.VARIABLE)
load.point(top, fz=-P, fx=Q)

problems = m.validate()
assert not problems, problems

drift_lin = abs(m.analyze()[load].displacement(top).ux)

so = m.stability.second_order(load)
drift_so = abs(so.displacement(top).ux)
print(f"second-order state of {load.name!r}: {so.iterations} iteration(s), {len(so.nodes)} nodes, "
      f"{len(so.bars)} bars")

amp_fem = drift_so / drift_lin

E = 210 * GPa
I = B**4 / 12.0  # noqa: E741
Pcr = math.pi**2 * E * I / (4.0 * H**2)
ratio = P / Pcr
amp_theory = 1.0 / (1.0 - ratio)

lam1 = float(m.stability.buckling(load, n_modes=1).factors[0])
Pcr_fem = lam1 * P

print(f"\naxial P             : {P / kN:8.1f} kN")
print(f"Euler P_cr (form)   : {Pcr / kN:8.1f} kN   (P/P_cr = {ratio:.3f})")
print(f"P_cr (FEM buckling) : {Pcr_fem / kN:8.1f} kN   (lambda_1 = {lam1:.4f})")
print(f"\ntip drift linear    : {drift_lin / mm:8.2f} mm")
print(f"tip drift 2nd-order : {drift_so / mm:8.2f} mm   ({so.iterations} iterations)")
print(f"\namplification (FEM) : {amp_fem:.4f}")
print(f"1/(1 - P/P_cr)      : {amp_theory:.4f}")
rel = abs(amp_fem - amp_theory) / amp_theory
print(f"relative difference : {rel * 100:.2f} %")

assert rel < 0.05, f"amplification off by {rel * 100:.2f}%"
print("\nOK: second-order sway matches 1/(1 - P/P_cr) within a few percent.")
