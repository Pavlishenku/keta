"""keta example: response-spectrum (spectral) seismic analysis of a shear building.

A two-storey shear building is the textbook two-DOF earthquake problem. Each
storey is idealized as a spring of stiffness k = E*A/L acting along the ground-
motion direction (+X here), with the floor masses lumped at the two levels. In
keta this is a clean axial chain: a massless bar per storey (the storey
spring) with a lumped point mass at each floor, every DOF but the axial one held.
The stiffness / mass matrices are then

    K = [[k1 + k2, -k2], [-k2, k2]]        M = diag(m1, m2)

For a unit ground acceleration in X, mode i (M-normalized, phi_i^T M phi_i = 1)
has participation Gamma_i = phi_i^T M r (r = [1, 1]), spectral displacement
Sd_i = Sa(T_i) / w_i^2, and a signed peak floor field u_i = Gamma_i * Sd_i * phi_i.
The floors do not peak together, so the modal peaks are combined by SRSS,
u = sqrt(sum_i u_i^2) per floor -- never added.

The script runs the response-spectrum solver against a flat design spectrum and
checks:

  * the SRSS roof displacement matches a fully independent 2x2 hand solution;
  * the effective modal masses Gamma_i^2 sum to the total directional mass
    m1 + m2 (the completeness relation, with every mode retained).

Run after building the extension:
    cmake --build build --target keta_python   (then PYTHONPATH=build/python)
    python examples/python/response_spectrum_building.py
"""

from __future__ import annotations

import math

import keta
from keta.kinds import SpectrumRule
from keta.params import Damping
from keta.units import GPa, kg, kN, mm

E = 210 * GPa
L = 3.0
K_STOREY = 20e6
MASS = 10_000 * kg
SA = 2.0
ZETA = 0.05

area = K_STOREY * L / E

m = keta.Model()
mat = m.materials.add(E=E, nu=0.3)
sec = m.sections.props(A=area, Iy=1e-5, Iz=1e-5, J=1e-5)

base = m.nodes.add(0.0, 0.0, 0.0)
floor1 = m.nodes.add(L, 0.0, 0.0)
floor2 = m.nodes.add(2.0 * L, 0.0, 0.0)
m.bars.chain([base, floor1, floor2], section=sec, material=mat)

m.supports.fix(base)
for floor in (floor1, floor2):
    m.supports.roller(floor, free="dx")
    m.masses.add(floor, MASS)

problems = m.validate()
assert not problems, problems

spec = m.dynamics.response_spectrum(
    [(0.01, SA), (10.0, SA)],
    direction="dx",
    damping=Damping(zeta=ZETA),
    rule=SpectrumRule.SRSS,
)
print(f"response spectrum along {spec.direction}: {spec.n_modes} mode(s), "
      f"base shear = {spec.base_shear:.1f} N")

eff = spec.effective_mass
total = spec.total_mass
print("\nmode   f (Hz)   participation   eff. mass (kg)   ratio")
for i, (f, gamma, e) in enumerate(zip(spec.frequencies, spec.participation, eff), start=1):
    print(f"  {i}   {f:7.3f}   {gamma:12.4f}   {e:12.1f}   {e / total:6.3f}")
print(f"                                sum = {sum(eff):9.1f}   (total = {total:.1f})")
assert abs(sum(eff) - total) / total < 1e-9, "effective masses must sum to the total"
assert abs(total - 2.0 * MASS) / (2.0 * MASS) < 1e-12, "total directional mass = m1 + m2"

roof_fem = spec.displacement(floor2).ux
floor1_fem = spec.displacement(floor1).ux

def hand_solution() -> tuple[float, float]:
    """Independent SRSS roof/floor displacement of the 2-DOF chain."""
    k1 = k2 = K_STOREY
    a, b, d = (k1 + k2) / MASS, -k2 / MASS, k2 / MASS
    tr, det = a + d, a * d - b * b
    root = math.sqrt(tr * tr - 4.0 * det)
    lams = [(tr - root) / 2.0, (tr + root) / 2.0]
    u = [0.0, 0.0]
    for lam in lams:
        w = math.sqrt(lam)
        x, y = 1.0, (lam - a) / b
        norm = math.sqrt(MASS * (x * x + y * y))
        x, y = x / norm, y / norm
        gamma = MASS * (x + y)
        sd = SA / (w * w)
        u[0] += (gamma * sd * x) ** 2
        u[1] += (gamma * sd * y) ** 2
    return math.sqrt(u[0]), math.sqrt(u[1])

floor1_hand, roof_hand = hand_solution()
print(f"\nSRSS floor-1 drift : {floor1_fem / mm:8.4f} mm   (hand {floor1_hand / mm:.4f} mm)")
print(f"SRSS roof drift    : {roof_fem / mm:8.4f} mm   (hand {roof_hand / mm:.4f} mm)")
print(f"base shear (SRSS)  : {spec.base_shear / kN:8.4f} kN")
rel = abs(roof_fem - roof_hand) / roof_hand
print(f"roof relative error: {rel * 100:.3e} %")
assert rel < 1e-9, f"SRSS roof displacement off by {rel:.2e}"
assert abs(floor1_fem - floor1_hand) / floor1_hand < 1e-9

print("\nOK: SRSS roof displacement matches the hand-derived 2-DOF spectrum, and")
print("    the effective modal masses sum to the total storey mass.")
