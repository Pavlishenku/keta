# Fatigue: history of the midspan moment of a continuous beam 2 x 20 m under the passage
# of the FLM3 vehicle, rainflow counting and Miner damage (curve of slope m = 3).
import keta
from keta.params import Response

m = keta.Model()
beam = m.bars.line((0, 0, 0), (40, 0, 0), n=20, section=m.sections.props(A=0.5, Iy=0.08, Iz=0.5, J=0.05),
                   material=m.materials.steel())
n, b = beam.nodes, beam.bars
m.supports.add(n[0], block="dx dy dz rx")
m.supports.add(n[10], block="dy dz")
m.supports.add(n[20], block="dy dz")
line = m.influence.line(b, Response(b[4], "My", at=1.0))       # My at x = 10 m

flm3 = keta.road.flm3_vehicle()
print("FLM3:", [(d, round(p / 1e3)) for d, p in flm3.axles], "(offset m, kN)")
r, M = line.convoy_history(flm3)
print(f"history: {len(M)} positions, M from {min(M) / 1e3:.1f} to {max(M) / 1e3:.1f} kN.m")
tp = keta.dynamics.turning_points(M)
print("turning points [kN.m]:", [round(x / 1e3, 1) for x in tp])
cycles = keta.dynamics.rainflow(M)
for c in cycles:
    print(f"   cycle: range {c.range / 1e3:8.2f} kN.m, mean {c.mean / 1e3:8.2f} kN.m, count {c.count}")

W = 0.08 / 0.5                                   # section modulus I / v [m3]
dsc, NC = 71e6, 2e6                              # detail category 71 MPa at 2e6 cycles
D = sum(c.count * ((c.range / W) / dsc) ** 3 / NC for c in cycles)
print(f"damage of one passage: {D:.3e}; allowable passages: {1 / D:.3e}")
