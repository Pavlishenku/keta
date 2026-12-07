# Road live loads on an influence line: LM1 load model per lane,
# A(l), Bc and Mc120 systems and Courbon's transverse distribution.
import keta
from keta.params import Response

# Simply supported span of 30 m: midspan moment (exact triangular line, sampled)
L = 30.0
m = keta.Model()
span = m.bars.line((0, 0, 0), (L, 0, 0), n=12, section=m.sections.props(A=5.0, Iy=3.0, Iz=30.0, J=4.0),
                   material=m.materials.concrete())
n, b = span.nodes, span.bars
m.supports.add(n[0], block="dx dy dz rx")
m.supports.add(n[-1], block="dy dz")
line = m.influence.line(b, Response(b[5], "My", at=1.0), per_bar=21)
print(f"maximum ordinate |eta| = {abs(line.point_extreme()[1]):.4f} m (L/4 = {L / 4:.4f} m)")

# EN 1991-2, LM1: lanes of 3 m on a carriageway of 9 m
nl, width, rest = keta.road.lane_division(9.0)
print(f"carriageway of 9 m: {nl} lanes of {width} m, remaining area {rest} m")
for lane in (1, 2, 3):
    res = keta.road.lm1_lane_extreme(line, lane, lane_width=width)
    print(f"lane {lane}: tandem {keta.road.lm1_tandem(lane).axles[0][1] / 1e3:.0f} kN/axle, "
          f"UDL {keta.road.lm1_udl(lane, width) / 1e3:.1f} kN/m -> M = {min(res.max, res.min) / 1e3:9.1f} kN.m")

# Fascicule 61 Titre II: A(l) on the most unfavourable loaded length, Bc, Mc120
density = lambda Lc: keta.road.fasc61_a_lane_load(Lc, 1, 3.5) * 2   # 2 lanes, first-class bridge [N/m]
A = line.intensity_udl_extreme(density, sign=-1)
print(f"A(l): loaded length {A.length:.2f} m, A(30) = {keta.road.fasc61_a_of_l(30.0):.1f} N/m2 "
      f"-> M = {A.value / 1e3:.1f} kN.m")
G, S = 30 * 150e3, 2 * 60 * 9.80665e3                                # self-weight and maximum Bc load
delta = keta.road.fasc61_delta(L, permanent_load=G, max_axle_load=S)
bc = line.convoy_extreme(keta.road.fasc61_bc(), steps=3000)
print(f"Bc (one line of trucks): M = {bc.min / 1e3:.1f} kN.m, head of the convoy at s = {bc.at_min:.2f} m; "
      f"dynamic amplification delta = {delta:.4f}")
mc = line.convoy_extreme(keta.road.fasc61_mc120(), steps=3000)
print(f"Mc120: M = {mc.min / 1e3:.1f} kN.m")

# Courbon's transverse distribution: 4 girders, unit load at y = 3 m
K = keta.road.courbon_coefficients([-4.5, -1.5, 1.5, 4.5], y=3.0)
print("Courbon coefficients:", [round(k, 4) for k in K])
