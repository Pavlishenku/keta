# Section rectangulaire en béton armé 0,30 x 0,60 m, 4 HA20 (d = 0,55 m), C30/37 :
# états I et II, moment de fissuration, ouverture des fissures, courbure, flèche,
# moment résistant, diagramme d'interaction, effort tranchant et poinçonnement.
import math
import keta
from keta.units import MPa, kN, kN_m, kNm

As = 4 * math.pi * 0.020**2 / 4
s = keta.rc.Section(b=0.30, h=0.60, d=0.55, As=As, fck=30 * MPa)
M = 250 * kNm                                        # moment de service (positif en travée)
for phi in (0.0, 2.0):
    u = s.uncracked(0.0, M, phi=phi)                 # keta.rc.StateI
    c = s.cracked(0.0, M, phi=phi)                   # keta.rc.StateII
    print(f"phi = {phi} : Mcr = {s.cracking_moment(phi=phi) / kNm:7.2f} kN.m ; état I x = {u.x:.4f} m, "
          f"I = {u.I * 1e4:.3f} dm4 ; état II x = {c.x:.4f} m, sigma_c = {c.sigma_c_top / MPa:6.2f} MPa, "
          f"sigma_s = {c.sigma_s / MPa:6.1f} MPa")
w = s.crack_width(0.0, M, cover=0.04, bar_dia=0.020)
print(f"ouverture des fissures : wk = {w.wk * 1e3:.3f} mm (sr,max = {w.s_r_max * 1e3:.1f} mm, "
      f"hc,ef = {w.hc_ef * 1e3:.1f} mm)")
k = s.curvature(0.0, M)
print(f"courbure : kappa_I = {k.kappa_I * 1e3:.4f}, kappa_II = {k.kappa_II * 1e3:.4f}, "
      f"zeta = {k.zeta:.4f}, kappa = {k.kappa * 1e3:.4f} 1/km")
L, q = 8.0, 30 * kN_m
f = s.deflection_ss(L, lambda x: q * x * (L - x) / 2, phi=2.0)
print(f"flèche à long terme d'une travée de {L} m sous {q / kN_m:.0f} kN/m : {f * 1e3:.2f} mm (L/{L / f:.0f})")
r = s.mrd()                                          # keta.rc.BendingResistance
print(f"MRd = {r.M_Rd / kNm:.2f} kN.m, x = {r.x * 1e3:.1f} mm, aciers plastifiés : {r.steel_yields}")
courbe = s.interaction(n=9)
print("interaction (N kN, MRd kN.m) :", [(round(n / kN), round(mm / kNm, 1)) for n, mm in courbe])

VRd = keta.ec2.vrd_c(bw=0.30, d=0.55, Asl=As, fck=30 * MPa)
print(f"VRd,c = {VRd / kN:.2f} kN ; armatures d'effort tranchant pour 300 kN (cot = 2) : "
      f"{keta.ec2.asw_s(VEd=300 * kN, z=0.9 * 0.55, fywd=500 * MPa / 1.15, cot_theta=2.0) * 1e4:.3f} cm2/m ; "
      f"minimum {keta.ec2.asw_min_s(fck=30 * MPa, fyk=500 * MPa, bw=0.30) * 1e4:.3f} cm2/m")
nu = keta.ec2.nu(30 * MPa)
print(f"VRd,max (cot = 2) = {keta.ec2.vrd_max(bw=0.30, z=0.9 * 0.55, nu1=nu, fcd=20 * MPa, cot_theta=2.0) / kN:.1f} kN")
p = keta.ec2.punching(VEd=600 * kN, a=0.4, b=0.4, d=0.25, rho_ly=0.01, rho_lz=0.01, fck=30 * MPa, beta=1.15)
print(f"poinçonnement : u1 = {p.u1:.3f} m, vEd = {p.vEd / MPa:.3f} MPa, vRd,c = {p.vRd_c / MPa:.3f} MPa")
