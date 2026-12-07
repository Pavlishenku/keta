# Réponse harmonique et aléatoire : poutre de 20 m excitée à mi-portée par une force
# sinusoïdale d'amplitude 10 kN ; puis densité spectrale de puissance (bruit blanc).
import math
import keta
from keta.params import Damping
from keta.units import GPa, MPa, kN, kg_m3, mm

m = keta.Model()
sec = m.sections.props(A=1.5, Iy=0.5, Iz=2.0, J=0.3)
mat = m.materials.add(E=35 * GPa, nu=0.2, rho=2500 * kg_m3)
poutre = m.bars.line((0, 0, 0), (20.0, 0, 0), n=20, section=sec, material=mat)
nd, barres = poutre.nodes, poutre.bars
for i, x in enumerate(nd):
    m.supports.add(x, block="dx dy rx rz" + (" dz" if i in (0, 20) else ""))
F = m.cases.add("F", kind="variable")                    # motif de la force
F.point(nd[10], fz=-10 * kN)

f1 = m.dynamics.modal(n_modes=1).frequencies[0]
w_stat = m.analyze()[F].displacement(nd[10]).uz
freqs = [f1 * (0.5 + 0.01 * i) for i in range(101)]
h = m.dynamics.harmonic(F, frequencies=freqs, damping=Damping(zeta=0.02), n_modes=6)
fp, ap = h.peak(nd[10], "dz")
print(f"f1 = {f1:.4f} Hz ; flèche statique {abs(w_stat) / mm:.4f} mm")
print(f"pic : f = {fp:.4f} Hz, amplitude {ap / mm:.4f} mm, amplification {ap / abs(w_stat):.3f} "
      f"(1 / 2 zeta = {1 / 0.04:.1f} pour un oscillateur simple)")
i = freqs.index(fp)
print(f"phase à la résonance : {math.degrees(h.phase(nd[10], 'dz')[i]):.2f} degrés")
sigma = h.stress_amplitude(barres[10], at=0.0, y=0.0, z=-0.6)[i]
print(f"contrainte en fibre inférieure à mi-portée : {sigma / MPa:.3f} MPa")

# Excitation aléatoire F(t) = alpha(t) x motif, densité spectrale de alpha = 1 /Hz (bruit blanc 0 à 50 Hz)
fr = [0.1 * k for k in range(1, 501)]
p = m.dynamics.psd(F, frequencies=fr, damping=Damping(zeta=0.02), n_modes=6, psd=[(0.0, 1.0), (50.0, 1.0)])
fpk, spk = p.peak_displacement_psd(nd[10], "dz")
print(f"DSP de la flèche : pic {spk / mm**2:.4f} mm2/Hz à {fpk:.2f} Hz ; "
      f"écart type {p.displacement_rms(nd[10], 'dz') / mm:.4f} mm")
print(f"écart type de la contrainte inférieure à mi-portée : "
      f"{p.stress_rms(barres[10], at=0.0, y=0.0, z=-0.6) / MPa:.4f} MPa")
