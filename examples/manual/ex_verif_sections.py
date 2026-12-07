# Section tools: reinforcement of an RC section under combined bending and axial force,
# shell reinforcement, Wood-Armer moments, composite beam and uniaxial laws.
import dataclasses
import keta
from keta.params import MixedSteelLaw
from keta.rc import Bar
from keta.units import GPa, MPa, kN, kNm

# 1) Section 30 x 50 cm, two layers of reinforcement at +/- 20 cm, N = -1785 kN, My = 382 kN.m
rect = [[(-0.15, -0.25), (0.15, -0.25), (0.15, 0.25), (-0.15, 0.25)]]
layers = [Bar(0.0, 0.20, 0.5), Bar(0.0, -0.20, 0.5)]  # (y, z, weight): As_i = omega x weight
d = keta.rc.design_section(rect, layers, fck=30 * MPa, fcd=0.85 * 30 * MPa / 1.5, N=-1785 * kN, My=382 * kNm,
                           ftd=500 * MPa / 1.15)
print(f"RC section: feasible = {d.feasible}, total As = {d.As * 1e4:.2f} cm2, "
      f"strains of the plane (e0, ky, kz) = {tuple(round(x, 6) + 0.0 for x in d.plane)}")

# 2) Reinforcement of a shell element (sandwich method), d = 0.16 m, lever arm 0.15 m
a = keta.rc.shell_reinforcement(mx=40e3, my=10e3, mxy=12e3, d=0.16, z=0.15)
print("shell [cm2/m]:", {k: round(v * 1e4, 3) for k, v in dataclasses.asdict(a).items() if k.startswith("as")})

# 3) Wood-Armer moments (orthogonal reinforcement)
w = keta.rc.wood_armer(-22.85e3, 24.64e3, 204.53e3)  # mx, my, mxy
print("Wood-Armer [kN.m/m]:", {k: round(v / 1e3, 2) for k, v in dataclasses.asdict(w).items()})

# 4) Composite beam IPE 600 + slab 1.8 m x 0.16 m, plastic resisting moment in sagging
steel = keta.ec4.SteelProfile(h=0.6, b=0.22, tw=0.012, tf=0.019, r=0.024, A=156.0e-4, Wpl=3512e-6, I=92080e-8,
                              fy=355 * MPa)
slab = keta.ec4.Slab(hs=0.16, fck=30 * MPa)
s = keta.ec4.sagging(steel, slab, beff=1.8)
print(f"EC4: Mpl = {s.Mpl / kNm:.1f} kN.m, MRd = {s.MRd / kNm:.1f} kN.m, "
      f"minimum degree of connection eta = {keta.ec4.eta_min(355 * MPa, 15.0):.3f}")

# 5) Uniaxial steel law with mixed hardening under alternating loading
law = MixedSteelLaw(E=200 * GPa, fy=355 * MPa, H=2 * GPa, iso=0.5)
path = keta.rc.uniaxial_path(law, [0.001, 0.003, 0.0, -0.003, 0.0])
print("cyclic steel (eps, sigma MPa):", [(e, round(sg / MPa, 2)) for e, sg in path])
