# Outils de section : ferraillage d'une section BA en flexion composée, armatures
# de coque, moments de Wood-Armer, poutre mixte et lois uniaxiales.
import dataclasses
import keta
from keta.params import MixedSteelLaw
from keta.rc import Bar
from keta.units import GPa, MPa, kN, kNm

# 1) Section 30 x 50 cm, deux lits d'armatures à +/- 20 cm, N = -1785 kN, My = 382 kN.m
rect = [[(-0.15, -0.25), (0.15, -0.25), (0.15, 0.25), (-0.15, 0.25)]]
lits = [Bar(0.0, 0.20, 0.5), Bar(0.0, -0.20, 0.5)]   # (y, z, poids) : As_i = omega x poids
d = keta.rc.design_section(rect, lits, fck=30 * MPa, fcd=0.85 * 30 * MPa / 1.5, N=-1785 * kN, My=382 * kNm,
                           ftd=500 * MPa / 1.15)
print(f"section BA : faisable = {d.feasible}, As totale = {d.As * 1e4:.2f} cm2, "
      f"déformations du plan (e0, ky, kz) = {tuple(round(x, 6) + 0.0 for x in d.plane)}")

# 2) Armatures d'un élément de coque (méthode sandwich), d = 0,16 m, bras de levier 0,15 m
a = keta.rc.shell_reinforcement(mx=40e3, my=10e3, mxy=12e3, d=0.16, z=0.15)
print("coque [cm2/m] :", {k: round(v * 1e4, 3) for k, v in dataclasses.asdict(a).items() if k.startswith("as")})

# 3) Moments de Wood-Armer (armatures orthogonales)
w = keta.rc.wood_armer(-22.85e3, 24.64e3, 204.53e3)  # mx, my, mxy
print("Wood-Armer [kN.m/m] :", {k: round(v / 1e3, 2) for k, v in dataclasses.asdict(w).items()})

# 4) Poutre mixte IPE 600 + dalle 1,8 m x 0,16 m, moment résistant plastique en travée
acier = keta.ec4.SteelProfile(h=0.6, b=0.22, tw=0.012, tf=0.019, r=0.024, A=156.0e-4, Wpl=3512e-6, I=92080e-8,
                              fy=355 * MPa)
dalle = keta.ec4.Slab(hs=0.16, fck=30 * MPa)
s = keta.ec4.sagging(acier, dalle, beff=1.8)
print(f"EC4 : Mpl = {s.Mpl / kNm:.1f} kN.m, MRd = {s.MRd / kNm:.1f} kN.m, "
      f"connexion minimale eta = {keta.ec4.eta_min(355 * MPa, 15.0):.3f}")

# 5) Loi uniaxiale acier à écrouissage mixte sous un chargement alterné
loi = MixedSteelLaw(E=200 * GPa, fy=355 * MPa, H=2 * GPa, iso=0.5)
chemin = keta.rc.uniaxial_path(loi, [0.001, 0.003, 0.0, -0.003, 0.0])
print("acier cyclique (eps, sigma MPa) :", [(e, round(sg / MPa, 2)) for e, sg in chemin])
