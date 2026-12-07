"""keta example: harmonic (steady-state) forced vibration of an SDOF oscillator.

A single-degree-of-freedom oscillator is the textbook check for a frequency
response. Here it is built the honest way: a massless axial bar along +X, clamped
at one end, free only in dx at the other, with a lumped tip mass. The axial
stiffness is k = E*A/L and the only inertia is the tip mass m, so

    natural angular frequency   w_n = sqrt(k / m)
    exact FRF magnitude         |u(w)| = F / sqrt((k - m*w^2)^2 + (c*w)^2)

with the viscous coefficient c = 2*zeta*sqrt(k*m). This script drives the bar
with a harmonic tip force F over a frequency sweep and checks the response
against that closed form, three ways:

  * the whole sweep matches |u(w)| to machine precision;
  * the low-frequency limit is the static response F/k, in phase with the load;
  * at resonance the amplitude is F/(2*zeta*k) -- the static response amplified
    by the resonance factor 1/(2*zeta) -- and the phase lags by exactly 90 deg.

The damping is a keta.params.Damping: one modal ratio (zeta=) here; per_mode=
(one ratio per mode) and rayleigh=(alpha, beta) are the other forms. The load
pattern is the load case itself.

Run after building the extension:
    cmake --build build --target keta_python   (then PYTHONPATH=build/python)
    python examples/python/harmonic_sdof.py
"""

from __future__ import annotations

import math

import keta
from keta.kinds import CaseKind
from keta.params import Damping
from keta.units import GPa, N, deg, kg, mm

E = 210 * GPa
A = 0.01
L = 2.0
MASS = 500 * kg
F = 1000 * N
ZETA = 0.03
UM = 1e-3 * mm

stiffness = E * A / L
w_n = math.sqrt(stiffness / MASS)
f_n = w_n / (2.0 * math.pi)

m = keta.Model()
mat = m.materials.add(E=E, nu=0.3)
sec = m.sections.props(A=A, Iy=8e-5, Iz=8e-5, J=1e-6)

n1 = m.nodes.add(0.0, 0.0, 0.0)
n2 = m.nodes.add(L, 0.0, 0.0)
m.bars.add(n1, n2, section=sec, material=mat)

m.supports.fix(n1)
m.supports.roller(n2, free="dx")
m.masses.add(n2, MASS)

force = m.cases.add("harmonic tip force", kind=CaseKind.VARIABLE)
force.point(n2, fx=F)

problems = m.validate()
assert not problems, problems

freqs = [f_n * i / 20.0 for i in range(0, 41)]
h = m.dynamics.harmonic(force, frequencies=freqs, damping=Damping(zeta=ZETA))
print(f"harmonic sweep: {len(h.frequencies)} frequencies in [{freqs[0]:.3f}, {freqs[-1]:.3f}] Hz, "
      f"{h.n_modes} mode(s)")

amplitude = h.amplitude(n2, "dx")
phase = h.phase(n2, "dx")

def frf_exact(w: float) -> float:
    """Exact SDOF FRF magnitude |u(w)|."""
    c = 2.0 * ZETA * math.sqrt(stiffness * MASS)
    return F / math.sqrt((stiffness - MASS * w * w) ** 2 + (c * w) ** 2)

worst = 0.0
for f, got in zip(freqs, amplitude):
    want = frf_exact(2.0 * math.pi * f)
    worst = max(worst, abs(float(got) - want) / want)
print(f"\nsweep vs exact SDOF FRF : worst relative error = {worst:.2e}")
assert worst < 1e-9, f"FRF off by {worst:.2e}"

static = F / stiffness
amp0, phase0 = float(amplitude[0]), float(phase[0])
print(f"\nstatic amplitude (w=0)  : {amp0 / UM:9.4f} um   (F/k = {static / UM:.4f} um)")
print(f"static phase            : {phase0 / deg:9.4f} deg  (expect 0)")
assert abs(amp0 - static) / static < 1e-9
assert abs(phase0) < 1e-6

peak_f, peak_amp = h.peak(n2, "dx")
resonant = F / (2.0 * ZETA * stiffness)
amplification = peak_amp / static
phase_res = float(phase[20])
print(f"\npeak at                 : {peak_f:9.4f} Hz  (f_n = {f_n:.4f} Hz)")
print(f"peak amplitude          : {peak_amp / UM:9.4f} um   (F/(2*zeta*k) = {resonant / UM:.4f} um)")
print(f"resonance amplification : {amplification:9.4f}      (1/(2*zeta) = {1.0 / (2.0 * ZETA):.4f})")
print(f"phase at resonance      : {phase_res / deg:9.4f} deg  (expect -90)")
assert abs(peak_f - f_n) / f_n < 1e-9, "peak should sit on the natural frequency"
assert abs(peak_amp - resonant) / resonant < 1e-3, "peak amplitude off"
assert abs(amplification - 1.0 / (2.0 * ZETA)) / (1.0 / (2.0 * ZETA)) < 1e-3
assert abs(phase_res - (-math.pi / 2.0)) < 1e-6, "resonant phase should lag 90 deg"

print("\nOK: SDOF harmonic response matches the exact FRF, the static limit and")
print("    the 1/(2*zeta) resonance amplification.")
