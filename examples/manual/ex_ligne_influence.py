# Influence lines: continuous bridge with three spans 25 + 30 + 25 m, moment over a pier
# and moment at the middle of the central span; extremes under point, distributed and vehicle loads.
import keta
from keta.params import Response

spans = [25.0, 30.0, 25.0]
m = keta.Model()
xs = [0.0]
for L in spans:
    xs += [xs[-1] + L * i / 10 for i in range(1, 11)]
n = [m.nodes.add(x, 0, 0) for x in xs]
b = m.bars.chain(n, section=m.sections.props(A=6.0, Iy=4.0, Iz=40.0, J=5.0), material=m.materials.concrete()).bars
m.supports.add(n[0], block="dx dy dz rx")
for i in (10, 20, 30):
    m.supports.add(n[i], block="dy dz")

# My at the end of bar 10 (over pier 1) and at the middle of the central span (end of bar 15)
line_pier = m.influence.line(b, Response(b[9], "My", at=1.0))
line_mid = m.influence.line(b, Response(b[14], "My", at=1.0))
print(f"line: {len(line_pier.s)} abscissae from {line_pier.s[0]:.1f} to {line_pier.s[-1]:.1f} m")
for name, line in (("M over pier", line_pier), ("M midspan", line_mid)):
    mx, mn = line.point_extreme()
    print(f"{name:12}: unit load -> max {mx:7.3f}, min {mn:7.3f} m; "
          f"areas + {line.integral_positive:8.3f} / - {line.integral_negative:8.3f} m2")
    print(f"{'':12}  positive zones: " + ", ".join(f"[{a:.2f}; {c:.2f}]" for a, c, _ in line.zones(1)))
    print(f"{'':12}  ordinate at s = 40 m: {line.at(40.0):.4f} m")

# Moment at the middle of the central span: vehicles and distributed loads (characteristic values, N.m)
q = 9e3 * 3.0                                    # 9 kN/m2 on a lane of 3 m
cases = [("LM1 tandem lane 1", line_mid.convoy_extreme(keta.road.lm1_tandem(1), steps=2000)),
         ("distributed 27 kN/m", line_mid.udl_extreme(q)),
         ("LM71", line_mid.convoy_extreme(keta.rail.lm71(), steps=2000))]
for name, e in cases:
    print(f"{name:19}: max = {e.max / 1e3:9.1f} kN.m, min = {e.min / 1e3:9.1f} kN.m")
