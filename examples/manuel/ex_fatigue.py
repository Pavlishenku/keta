# Fatigue : histoire du moment à mi-travée d'une poutre continue 2 x 20 m au passage
# du véhicule FLM3, comptage rainflow et dommage de Miner (courbe à pente m = 3).
import keta
from keta.params import Response

m = keta.Model()
poutre = m.bars.line((0, 0, 0), (40, 0, 0), n=20, section=m.sections.props(A=0.5, Iy=0.08, Iz=0.5, J=0.05),
                     material=m.materials.steel())
n, b = poutre.nodes, poutre.bars
m.supports.add(n[0], block="dx dy dz rx")
m.supports.add(n[10], block="dy dz")
m.supports.add(n[20], block="dy dz")
lig = m.influence.line(b, Response(b[4], "My", at=1.0))        # My à x = 10 m

flm3 = keta.road.flm3_vehicle()
print("FLM3 :", [(d, round(p / 1e3)) for d, p in flm3.axles], "(décalage m, kN)")
r, M = lig.convoy_history(flm3)
print(f"histoire : {len(M)} positions, M de {min(M) / 1e3:.1f} à {max(M) / 1e3:.1f} kN.m")
tp = keta.dynamics.turning_points(M)
print("points de rebroussement [kN.m] :", [round(x / 1e3, 1) for x in tp])
cycles = keta.dynamics.rainflow(M)
for c in cycles:
    print(f"   cycle : étendue {c.range / 1e3:8.2f} kN.m, moyenne {c.mean / 1e3:8.2f} kN.m, nombre {c.count}")

W = 0.08 / 0.5                                   # module de flexion I / v [m3]
dsc, NC = 71e6, 2e6                              # catégorie de détail 71 MPa à 2e6 cycles
D = sum(c.count * ((c.range / W) / dsc) ** 3 / NC for c in cycles)
print(f"dommage d'un passage : {D:.3e} ; passages admissibles : {1 / D:.3e}")
