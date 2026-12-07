# Rectangular beam 0.40 x 0.80 m in C40/50, one tendon of 1500 mm² (Y1860S7) 0.30 m below
# the centroid, stressed to 1000 MPa: resisting moment with a bonded, then an unbonded
# tendon (compared with the parabola-rectangle block by hand), N-M diagram, isostatic action
# and moment-curvature relation up to the ultimate point.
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
eps_p0 = keta.prestress.tendon_initial_strain(sigma_pm)   # 1000 MPa / Ep (the concrete is not yet compressed)
tendon = Tendon(y=0.0, z=zp, Ap=Ap, eps_p0=eps_p0)
section = PolygonSection(rings, tendons=[tendon])

r = keta.rc.resistance(section, fck=fck, fcd=fcd, theta=math.pi)    # positive bending: My < 0
print(f"bonded: MRd = {r.M_R / kNm:.1f} kN.m, sigma_p = {r.tendon_stress[0] / MPa:.1f} MPa, "
      f"pivot {'ABC'[min(int(r.tau), 2)]}")
# by hand: the tendon reaches the inclined branch; block 17/21 b x fcd at 99/238 x from the compressed edge
P = Ap * r.tendon_stress[0]
x = P / (17 / 21 * b * fcd)
print(f"  block by hand: x = {x:.4f} m, MRd = {P * (h / 2 - zp - 99 / 238 * x) / kNm:.1f} kN.m")

unbonded = dataclasses.replace(tendon, bonded=False)   # lump-sum stress increase of 100 MPa (dsigma_uls)
r = keta.rc.resistance(PolygonSection(rings, tendons=[unbonded]), fck=fck, fcd=fcd, theta=math.pi)
P = Ap * (sigma_pm + 100 * MPa)
x = P / (17 / 21 * b * fcd)
print(f"unbonded: MRd = {r.M_R / kNm:.1f} kN.m (by hand {P * (h / 2 - zp - 99 / 238 * x) / kNm:.1f})")

d = keta.rc.interaction_diagram(section, fck=fck, fcd=fcd, alpha=math.pi / 2, n_points=7)
print("diagram (N kN, My kN.m):", [(round(n / kN), round(my / kNm)) for n, my, mz in d])

o = keta.prestress.decomposition([tendon], total=(-1.5e6, 0.30e6, 0.0))
print(f"isostatic action (N, My) = ({o.isostatic[0] / kN:.0f} kN, {o.isostatic[1] / kNm:.0f} kN.m), "
      f"hyperstatic part My = {o.hyperstatic[1] / kNm:.0f} kN.m")

fibres = FiberSection(b, h, 1, 200, ParabolaRectangleLaw(fcd=fcd))        # b x h meshed 1 x 200
tendons = [FiberTendon(y=0.0, z=zp, A=Ap, eps_p0=eps_p0)]
ultimate = keta.rc.fiber_ultimate_point(fibres, tendons=tendons, alpha=math.pi)   # bottom fibre in tension
print(f"ultimate point: kappa_u = {-ultimate.kappa_y * 1e3:.2f} 1/km, M = {-ultimate.My / kNm:.1f} kN.m")
mk = keta.rc.fiber_m_kappa(fibres, [ultimate.kappa_y * i / 5 for i in range(6)], tendons=tendons)
print("M-kappa (1/km, kN.m):", [(round(-k * 1e3, 1), round(-m / kNm)) for k, m, e0 in mk])
