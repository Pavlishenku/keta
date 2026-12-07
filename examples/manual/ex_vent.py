# Wind: EN 1991-1-4 profile, mean wind, turbulent response (spectral and time-domain),
# equivalent static load and flutter of a 60 m deck.
import math
import keta
from keta.params import AeroTable, WindSpec
from keta.units import GPa, kg_m3, mm, t

p = keta.wind.Profile(vb=26.0, z0=0.05)
for z in (10.0, 30.0, 60.0):
    print(f"z = {z:4.0f} m: vm = {p.vm(z):6.3f} m/s, Iv = {p.iv(z):.4f}, qp = {p.qp(z):7.1f} Pa")
print(f"critical vortex-shedding speed (n = 1.2 Hz, d = 2.5 m, St = 0.18): "
      f"{keta.wind.vortex_critical_speed(1.2, 2.5):.3f} m/s")
print(f"Scruton number (m = 12 t/m, zeta = 0.5 %): "
      f"{keta.wind.scruton_number(12 * t, 0.005, rho=1.225, width=2.5):.2f}")
c = keta.wind.theodorsen(0.1)
print(f"Theodorsen function C(0.1) = {c.real:.4f} {c.imag:+.4f} i")

# Deck 12 m wide, 60 m span, 30 m high, axis along Y, wind along X
m = keta.Model()
concrete = m.materials.add(E=35 * GPa, nu=0.2, rho=2400 * kg_m3)
nd = m.bars.line((0, 0, 30), (0, 60, 30), n=12, section=m.sections.props(A=6.0, Iy=2.0, Iz=60.0, J=5.0),
                 material=concrete).nodes
m.supports.add(nd[0], block="dx dy dz ry")
m.supports.add(nd[-1], block="dx dz ry")
mid = nd[6]
spec = WindSpec(vb=28.0, B=12.0, zeta=0.01,
                aero=AeroTable(alpha=(-0.5, 0.5), cd=(0.6, 0.6), cl=(-1.5, 1.7), cm=(-0.1, 0.12)))
W = m.cases.add("mean wind", kind="variable")
m.wind.mean_case(spec, W)
print(f"mean wind: vertical deflection at midspan {m.analyze()[W].displacement(mid).uz / mm:.3f} mm")
rep = m.wind.buffeting(spec, [(mid, "dz")], n_modes=3)[0]
print(f"turbulence (spectral): sigma = {rep.sigma / mm:.3f} mm (quasi-static {rep.sigma_b / mm:.3f}, "
      f"resonant {rep.sigma_r / mm:.3f}), peak factor g = {rep.g:.3f}")
LRC = m.cases.add("LRC", kind="variable")
sigma, g = m.wind.lrc_peak_case(spec, (mid, "dz"), LRC, n_modes=3)
print(f"equivalent static load (case LRC): deflection {m.analyze()[LRC].displacement(mid).uz / mm:.3f} mm "
      f"= g sigma = {g * sigma / mm:.3f} mm")
tb = m.wind.temporal_buffeting(spec, [(mid, "dz")], n_modes=3, n_max=12.0, n_freq=2048, seed=1)
print(f"turbulence (time domain, seed 1): step {tb.dt:.4f} s, sigma = {tb[0].sigma / mm:.3f} mm")
# Flutter: deck flexible in torsion (J = 0.06 m4), 120 m, 24 bars
m = keta.Model()
concrete = m.materials.add(E=35 * GPa, nu=0.2, rho=2500 * kg_m3)
nd = m.bars.line((0, 0, 30), (0, 120, 30), n=24, section=m.sections.props(A=6.0, Iy=1.2, Iz=60.0, J=0.06),
                 material=concrete).nodes
m.supports.add(nd[0], block="dx dy dz ry")
m.supports.add(nd[-1], block="dx dz ry")
print("natural frequencies [Hz]:", m.dynamics.modal(n_modes=4).frequencies.round(4).tolist())
ok, U, w = m.wind.flutter(half_chord=6.0, a=-0.1, n_modes=2, u_min=5, u_max=400, n_sweep=120)
print(f"flutter (Theodorsen flat plate): {'found' if ok else 'absent'}, "
      f"U = {U:.3f} m/s, f = {w / (2 * math.pi):.4f} Hz")
