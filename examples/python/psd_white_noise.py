"""keta example: random (PSD) response of an SDOF oscillator to white-noise forcing.

The same massless-bar-plus-tip-mass SDOF as harmonic_sdof.py, but now the tip
force is a random process F(t) = alpha(t) * P whose scalar multiplier alpha has a
flat (white) power spectral density S0. For any linear output the response PSD is

    S_u(f) = |H(f)|^2 * S0

where H(f) is exactly the harmonic frequency response to a unit alpha (the load
pattern P). This script drives the random solver and checks three things:

  * the PSD identity S_u = |H|^2 * S0 holds frequency by frequency, against the
    harmonic run it wraps (retrieved cheaply with psd.harmonic());
  * the resonant peak PSD equals the closed form S0 / (2*zeta*k)^2, the square of
    the harmonic resonance amplitude;
  * the RMS response sqrt(integral S_u df) is finite and positive (a truncated
    grid under-integrates the infinite band, so this is a sanity bound).

The input PSD is psd= a constant (a white level) or a table [(f, S), ...]
(interpolated + clamped). As with harmonic(), the load pattern is the load case
itself and the damping a keta.params.Damping.

Run after building the extension:
    cmake --build build --target keta_python   (then PYTHONPATH=build/python)
    python examples/python/psd_white_noise.py
"""

from __future__ import annotations

import math

import keta
from keta.kinds import CaseKind
from keta.params import Damping
from keta.units import GPa, N, kg, mm

E = 210 * GPa
A = 0.01
L = 2.0
MASS = 500 * kg
ZETA = 0.02
S0 = 2.0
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
pattern = m.cases.add("unit pattern P", kind=CaseKind.VARIABLE)
pattern.point(n2, fx=1.0 * N)

problems = m.validate()
assert not problems, problems

freqs = [f_n * (0.5 + i / 1000.0) for i in range(0, 1001)]
p = m.dynamics.psd(pattern, frequencies=freqs, damping=Damping(zeta=ZETA), psd=S0)
print(f"random response: {len(p.frequencies)} frequencies in [{freqs[0]:.3f}, {freqs[-1]:.3f}] Hz, "
      f"{p.n_modes} mode(s)")

h = p.harmonic()
s_u = p.displacement_psd(n2, "dx")
amp = h.amplitude(n2, "dx")
worst = max(abs(float(s) - float(a) * float(a) * S0) for s, a in zip(s_u, amp))
print(f"\nPSD identity S_u = |H|^2 * S0 : worst abs error = {worst:.2e}")
assert worst < 1e-24, f"PSD identity broken by {worst:.2e}"

peak_f, peak_psd = p.peak_displacement_psd(n2, "dx")
want_peak = S0 / (2.0 * ZETA * stiffness) ** 2
print(f"\npeak PSD at          : {peak_f:9.4f} Hz  (f_n = {f_n:.4f} Hz)")
print(f"peak S_u             : {peak_psd:.6e} m^2/Hz")
print(f"S0 / (2*zeta*k)^2    : {want_peak:.6e} m^2/Hz")
rel = abs(peak_psd - want_peak) / want_peak
print(f"relative error       : {rel * 100:.3f} %")
assert rel < 2e-3, f"peak PSD off by {rel * 100:.3f}%"

rms = p.displacement_rms(n2, "dx")
print(f"\nRMS displacement     : {rms / UM:.4f} um   (sqrt(integral S_u df) over the grid)")
assert math.isfinite(rms) and rms > 0.0, "RMS must be finite and positive"
assert rms < math.sqrt(peak_psd * (freqs[-1] - freqs[0])), "RMS bound violated"

print("\nOK: white-noise PSD response matches |H|^2 * S0, the closed-form resonant")
print("    peak S0/(2*zeta*k)^2, and a finite positive RMS.")
