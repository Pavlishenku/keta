"""keta example: modal (free-vibration) analysis of a simply-supported steel beam.

A slender 6 m steel beam, pinned at one end and on a roller at the other, is a
textbook simply-supported bending problem. Its natural frequencies are

    f_n = (n*pi)^2 / (2*pi*L^2) * sqrt(E*I / (rho*A)),   n = 1, 2, 3, ...

The fundamental bends about the weak principal axis (the smaller second moment
of area), so f_1 uses I_min. This script runs the modal solver, prints the first
three frequencies and checks f_1 against the closed form (< 1% relative error).

Modal analysis needs mass: a material must carry a density. The steel()
material already sets rho = 7850 kg/m^3, so no extra setup is required.

Run after building the extension:
    cmake --build build --target keta_python   (then PYTHONPATH=build/python)
    python examples/python/modal_beam.py
"""

from __future__ import annotations

import math

import keta
from keta.units import GPa, kg_m3

L = 6.0
N_ELEMS = 12
B, H = 0.05, 0.15

m = keta.Model()
steel = m.materials.steel()
rect = m.sections.rect(B, H)

beam = m.bars.line((0.0, 0.0, 0.0), (L, 0.0, 0.0), n=N_ELEMS, section=rect, material=steel)

m.supports.add(beam.nodes.at(x=0.0), block="dx dy dz rx")
m.supports.add(beam.nodes.at(x=L), block="dy dz")

problems = m.validate()
assert not problems, problems

modal = m.dynamics.modal(n_modes=6)
print(modal)

print("\nfirst three natural frequencies:")
for i, (f, period) in enumerate(zip(modal.frequencies[:3], modal.periods[:3]), start=1):
    print(f"  mode {i}: f = {f:8.3f} Hz   (T = {period:6.4f} s)")

E, RHO = 210 * GPa, 7850 * kg_m3
area = B * H
i_y = B * H**3 / 12.0
i_z = H * B**3 / 12.0
i_min = min(i_y, i_z)
f1_closed = (math.pi**2) / (2.0 * math.pi * L**2) * math.sqrt(E * i_min / (RHO * area))

f1_fem = float(modal.frequencies[0])
rel_err = abs(f1_fem - f1_closed) / f1_closed
print(f"\nf_1 (FEM)        : {f1_fem:9.4f} Hz")
print(f"f_1 (closed form): {f1_closed:9.4f} Hz")
print(f"relative error   : {rel_err * 100:9.4f} %")
assert rel_err < 0.01, f"fundamental frequency off by {rel_err * 100:.3f}%"

mid = beam.nodes.at(x=L / 2)
shape = modal.mode(1).displacement(mid)
print("\nmode 1 midspan displacement (unit-crest):")
print(f"  dy = {shape.uy:+.4f}   dz = {shape.uz:+.4f}   (dy is the +1 crest, weak-axis bending)")
assert abs(shape.uy) > 0.99, "the fundamental crest should sit at midspan in global Y"
