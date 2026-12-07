# COMPLETE EXAMPLE 1 - Closed reinforced concrete box frame on elastic soil (hydraulic structure
# or underpass), plane analysis in XZ, slice of 1 m.
#   span between axes 6.0 m, height between axes 4.0 m, thicknesses 0.50 m;
#   subgrade reaction modulus of the soil 30 MN/m3; fill of 1.0 m on the top slab.
import keta
from keta.kinds import CaseKind
from keta.units import GPa, g, kN, kN_m2, kN_m3, mm

B, H, e, k_soil = 6.0, 4.0, 0.50, 30e6
gb, gs, K0 = 25 * kN_m3, 20 * kN_m3, 0.5         # unit weights of concrete / fill, earth pressure coefficient
nb = 12                                          # bars per slab, 8 per side wall

m = keta.Model()
concrete = m.materials.add(E=32 * GPa, nu=0.2, rho=gb / g)
sec = m.sections.rect(1.0, e)
base = m.bars.line((0.0, 0.0, 0.0), (B, 0.0, 0.0), nb, section=sec, material=concrete)
roof = m.bars.line((0.0, 0.0, H), (B, 0.0, H), nb, section=sec, material=concrete)
wl = m.bars.line(base.nodes[0], roof.nodes[0], 8, section=sec, material=concrete)     # left wall
wr = m.bars.line(base.nodes[-1], roof.nodes[-1], 8, section=sec, material=concrete)   # right wall
bot = base.nodes
for b in base.bars:
    m.bars.foundation(b, kfz=k_soil * 1.0)                                 # soil under the base slab
for x in dict.fromkeys(bot + roof.nodes + wl.nodes + wr.nodes):
    blocked = "dy rx rz" + (" dx" if x == bot[nb // 2] else "")            # plane analysis XZ,
    m.supports.add(x, block=blocked)                                       # horizontal restraint at mid-base

# Self-weight; fill on the top slab; earth pressure (at rest);
# live load of 10 kN/m2 on the top slab and the corresponding earth pressure
sw = m.cases.add("self-weight", kind=CaseKind.PERMANENT)
sw.self_weight()
fill = m.cases.add("fill", kind=CaseKind.PERMANENT)
fill.udl(roof.bars, wz=-gs * 1.0)
earth = m.cases.add("earth pressure", kind=CaseKind.PERMANENT)
live = m.cases.add("live load", kind=CaseKind.VARIABLE)
for i in range(8):
    z1, z2 = H * i / 8, H * (i + 1) / 8
    p1, p2 = K0 * gs * (1.0 + H - z1), K0 * gs * (1.0 + H - z2)            # pressure at depth
    earth.linear(wl.bars[i], w1=(p1, 0, 0), w2=(p2, 0, 0))
    earth.linear(wr.bars[i], w1=(-p1, 0, 0), w2=(-p2, 0, 0))
live.udl(wl.bars, wx=K0 * 10 * kN_m2)
live.udl(wr.bars, wx=-K0 * 10 * kN_m2)
live.udl(roof.bars, wz=-10 * kN_m2)
uls = m.combinations.add("ULS", {sw: 1.35, fill: 1.35, earth: 1.35, live: 1.5})
sls = m.combinations.add("characteristic SLS", {sw: 1.0, fill: 1.0, earth: 1.0, live: 1.0})

r = m.analyze(stations=5)
print(m)
print("problems:", m.validate())
print(f"{'':22} {'M top corner':>13} {'M mid-top':>11} {'M bot corner':>13} {'M mid-base':>12} {'N wall':>11}")
def k(v: float) -> float:                             # kN or kN.m, without negative zero
    return round(v / kN, 2) + 0.0
for name, res in [(s.name, s) for s in r.cases] + [("ULS", r[uls]), ("SLS", r[sls])]:
    Ms = res.forces(roof.bars[0]).at(xi=0).My
    Mt = res.forces(roof.bars[nb // 2]).at(xi=0).My
    Mi = res.forces(base.bars[0]).at(xi=0).My
    Mr = res.forces(base.bars[nb // 2]).at(xi=0).My
    N = res.forces(wl.bars[0]).at(xi=0).N
    print(f"{name:22} {k(Ms):13.2f} {k(Mt):11.2f} {k(Mi):13.2f} {k(Mr):12.2f} {k(N):11.2f}")

# Soil pressure under the base slab at SLS: p = k w (computed from the displacements)
res = r[sls]
p = [-k_soil * res.displacement(x).uz / 1e3 for x in bot]
print("soil pressure under the base slab, SLS [kPa]:", " ".join(f"{v:.1f}" for v in p[::2]))
print(f"mean settlement {sum(res.displacement(x).uz for x in bot) / len(bot) / mm:.3f} mm; "
      f"resultant of the pressures {sum((p[i] + p[i + 1]) / 2 * B / nb for i in range(nb)):.2f} kN "
      f"(weight + loads: {(gb * e * (2 * B + 2 * H) + gs * B + 10 * kN_m2 * B) / kN:.2f} kN)")
