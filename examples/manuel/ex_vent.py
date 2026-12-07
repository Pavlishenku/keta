# Vent : profil EN 1991-1-4, vent moyen, réponse turbulente (spectrale et temporelle),
# charge statique équivalente et flottement d'un tablier de 60 m.
import math
import keta
from keta.params import AeroTable, WindSpec
from keta.units import GPa, kg_m3, mm, t

p = keta.wind.Profile(vb=26.0, z0=0.05)
for z in (10.0, 30.0, 60.0):
    print(f"z = {z:4.0f} m : vm = {p.vm(z):6.3f} m/s, Iv = {p.iv(z):.4f}, qp = {p.qp(z):7.1f} Pa")
print(f"vitesse critique de détachement (n = 1,2 Hz, d = 2,5 m, St = 0,18) : "
      f"{keta.wind.vortex_critical_speed(1.2, 2.5):.3f} m/s")
print(f"nombre de Scruton (m = 12 t/m, zeta = 0,5 %) : "
      f"{keta.wind.scruton_number(12 * t, 0.005, rho=1.225, width=2.5):.2f}")
c = keta.wind.theodorsen(0.1)
print(f"fonction de Theodorsen C(0,1) = {c.real:.4f} {c.imag:+.4f} i")

# Tablier de 12 m de large, 60 m de portée, à 30 m de hauteur, axe selon Y, vent selon X
m = keta.Model()
beton = m.materials.add(E=35 * GPa, nu=0.2, rho=2400 * kg_m3)
nd = m.bars.line((0, 0, 30), (0, 60, 30), n=12, section=m.sections.props(A=6.0, Iy=2.0, Iz=60.0, J=5.0),
                 material=beton).nodes
m.supports.add(nd[0], block="dx dy dz ry")
m.supports.add(nd[-1], block="dx dz ry")
mi = nd[6]
spec = WindSpec(vb=28.0, B=12.0, zeta=0.01,
                aero=AeroTable(alpha=(-0.5, 0.5), cd=(0.6, 0.6), cl=(-1.5, 1.7), cm=(-0.1, 0.12)))
W = m.cases.add("vent moyen", kind="variable")
m.wind.mean_case(spec, W)
print(f"vent moyen : flèche verticale à mi-portée {m.analyze()[W].displacement(mi).uz / mm:.3f} mm")
rep = m.wind.buffeting(spec, [(mi, "dz")], n_modes=3)[0]
print(f"turbulence (spectral) : sigma = {rep.sigma / mm:.3f} mm (quasi statique {rep.sigma_b / mm:.3f}, "
      f"résonant {rep.sigma_r / mm:.3f}), facteur de pointe g = {rep.g:.3f}")
LRC = m.cases.add("LRC", kind="variable")
sigma, g = m.wind.lrc_peak_case(spec, (mi, "dz"), LRC, n_modes=3)
print(f"charge statique équivalente (cas LRC) : flèche {m.analyze()[LRC].displacement(mi).uz / mm:.3f} mm "
      f"= g sigma = {g * sigma / mm:.3f} mm")
tb = m.wind.temporal_buffeting(spec, [(mi, "dz")], n_modes=3, n_max=12.0, n_freq=2048, seed=1)
print(f"turbulence (temporel, graine 1) : pas {tb.dt:.4f} s, sigma = {tb[0].sigma / mm:.3f} mm")
# Flottement : tablier souple en torsion (J = 0,06 m4), 120 m, 24 barres
m = keta.Model()
beton = m.materials.add(E=35 * GPa, nu=0.2, rho=2500 * kg_m3)
nd = m.bars.line((0, 0, 30), (0, 120, 30), n=24, section=m.sections.props(A=6.0, Iy=1.2, Iz=60.0, J=0.06),
                 material=beton).nodes
m.supports.add(nd[0], block="dx dy dz ry")
m.supports.add(nd[-1], block="dx dz ry")
print("fréquences propres [Hz] :", m.dynamics.modal(n_modes=4).frequencies.round(4).tolist())
ok, U, w = m.wind.flutter(half_chord=6.0, a=-0.1, n_modes=2, u_min=5, u_max=400, n_sweep=120)
print(f"flottement (plaque plane de Theodorsen) : {'trouvé' if ok else 'absent'}, "
      f"U = {U:.3f} m/s, f = {w / (2 * math.pi):.4f} Hz")
