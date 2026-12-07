# Poutre rectangulaire 0,40 x 0,80 m en C40/50, un câble de 1500 mm² (Y1860S7) à 0,30 m sous
# le centre de gravité, tendu à 1000 MPa : moment résistant avec câble adhérent puis non
# adhérent (comparés au bloc parabole-rectangle à la main), diagramme N-M, action isostatique
# et relation moment-courbure jusqu'au point ultime.
import dataclasses
import math
import keta
from keta.params import FiberSection, ParabolaRectangleLaw
from keta.rc import FiberTendon, PolygonSection, Tendon
from keta.units import MPa, kN, kNm

b, h, fck = 0.40, 0.80, 40 * MPa
fcd = 0.85 * fck / 1.5
rings = [[(-b / 2, -h / 2), (b / 2, -h / 2), (b / 2, h / 2), (-b / 2, h / 2)]]
Ap, zp, sigma_pm = 1500e-6, -0.30, 1000 * MPa
eps_p0 = keta.prestress.tendon_initial_strain(sigma_pm)   # 1000 MPa / Ep (le béton n'est pas encore comprimé)
cable = Tendon(y=0.0, z=zp, Ap=Ap, eps_p0=eps_p0)
section = PolygonSection(rings, tendons=[cable])

r = keta.rc.resistance(section, fck=fck, fcd=fcd, theta=math.pi)    # flexion positive : My < 0
print(f"adhérent : MRd = {r.M_R / kNm:.1f} kN.m, sigma_p = {r.tendon_stress[0] / MPa:.1f} MPa, "
      f"pivot {'ABC'[min(int(r.tau), 2)]}")
# à la main : le câble atteint la branche inclinée ; bloc 17/21 b x fcd à 99/238 x du bord comprimé
P = Ap * r.tendon_stress[0]
x = P / (17 / 21 * b * fcd)
print(f"  bloc à la main : x = {x:.4f} m, MRd = {P * (h / 2 - zp - 99 / 238 * x) / kNm:.1f} kN.m")

nad = dataclasses.replace(cable, bonded=False)         # surtension forfaitaire de 100 MPa (dsigma_uls)
r = keta.rc.resistance(PolygonSection(rings, tendons=[nad]), fck=fck, fcd=fcd, theta=math.pi)
P = Ap * (sigma_pm + 100 * MPa)
x = P / (17 / 21 * b * fcd)
print(f"non adhérent : MRd = {r.M_R / kNm:.1f} kN.m (à la main {P * (h / 2 - zp - 99 / 238 * x) / kNm:.1f})")

d = keta.rc.interaction_diagram(section, fck=fck, fcd=fcd, alpha=math.pi / 2, n_points=7)
print("diagramme (N kN, My kN.m) :", [(round(n / kN), round(my / kNm)) for n, my, mz in d])

o = keta.prestress.decomposition([cable], total=(-1.5e6, 0.30e6, 0.0))
print(f"action isostatique (N, My) = ({o.isostatic[0] / kN:.0f} kN, {o.isostatic[1] / kNm:.0f} kN.m), "
      f"part hyperstatique My = {o.hyperstatic[1] / kNm:.0f} kN.m")

fibres = FiberSection(b, h, 1, 200, ParabolaRectangleLaw(fcd=fcd))        # b x h maillé 1 x 200
cables = [FiberTendon(y=0.0, z=zp, A=Ap, eps_p0=eps_p0)]
ultime = keta.rc.fiber_ultimate_point(fibres, tendons=cables, alpha=math.pi)   # fibre inférieure tendue
print(f"point ultime : kappa_u = {-ultime.kappa_y * 1e3:.2f} 1/km, M = {-ultime.My / kNm:.1f} kN.m")
mk = keta.rc.fiber_m_kappa(fibres, [ultime.kappa_y * i / 5 for i in range(6)], tendons=cables)
print("M-kappa (1/km, kN.m) :", [(round(-k * 1e3, 1), round(-m / kNm)) for k, m, e0 in mk])
