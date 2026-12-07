# COMPLETE EXAMPLE 2 - Cable-stayed bridge with a central pylon (spatial structure):
#   box girder deck of 2 x 60 m supported on the abutments and on the pylon; pylon of 50 m
#   (20 m below the deck); 2 x 4 stays in a fan arrangement in the axial plane;
#   tuning of the stays under permanent loads, mode shapes and live load.
import keta
from keta.kinds import BarKind, CaseKind
from keta.params import Target
from keta.units import GPa, MN, kN, kN_m, kN_m2, mm

m = keta.Model()
concrete, steel = m.materials.add(E=36 * GPa, nu=0.2, rho=2500.0), m.materials.steel()
box = m.sections.props(A=6.0, Iy=4.0, Iz=60.0, J=8.0, name="box")
shaft = m.sections.props(A=8.0, Iy=10.0, Iz=10.0, J=15.0, name="pylon")
stay_sec = m.sections.props(A=6.0e-3, Iy=1e-9, Iz=1e-9, J=1e-9, name="stay")

deck_line = m.bars.line((-60.0, 0.0, 0.0), (60.0, 0.0, 0.0), 20, section=box, material=concrete)
deck = {n.x: n for n in deck_line.nodes}                            # deck nodes by abscissa
pylon = m.bars.chain([m.nodes.add(0.0, 0.0, z) for z in (-20.0, -10.0, 0.0, 10.0, 20.0, 30.0)],
                     section=shaft, material=concrete)
foot, head = pylon.nodes[0], pylon.nodes[-1]
anchors = [-48.0, -36.0, -24.0, -12.0, 12.0, 24.0, 36.0, 48.0]
stays = [m.bars.add(head, deck[x], section=stay_sec, material=steel, kind=BarKind.TRUSS) for x in anchors]

m.supports.fix(foot)                                                # clamped at the pylon base
m.supports.add(deck[-60.0], block="dy dz rx")                       # abutments: sliding supports
m.supports.add(deck[60.0], block="dy dz rx")
m.links.rigid(pylon.nodes[2], [deck[0.0]], block="dx dy dz rx")     # support on the pylon

G = m.cases.add("permanent", kind=CaseKind.PERMANENT)
G.self_weight()
G.udl(deck_line.bars, wz=-60 * kN_m)                                # superimposed dead loads
unit_cases = [m.cases.unit_prestress(h, name=f"stay {i}", P=1.0) for i, h in enumerate(stays, start=1)]

# Tuning: zero deflection under permanent loads at the eight anchorage points
targets = [Target(deck[x], "dz", 0.0) for x in anchors]
t = m.cables.tune_linear([G], unknowns=unit_cases, targets=targets)
print("tuning tensions (unit cases) [MN]:", [round(v / MN, 4) for v in t.x.tolist()])
tuned = m.combinations.add("tuned permanent", {G: 1.0, **{c: v for c, v in zip(unit_cases, t.x.tolist())}})

# Live load: 3 lanes (LM1 distributed 9 + 2 x 2.5 kN/m2 x 3 m) on the right span
Q = m.cases.add("live load right span", kind=CaseKind.VARIABLE)
Q.udl(deck_line.bars[10:], wz=-(9 * kN_m2 + 2 * 2.5 * kN_m2) * 3.0)
r = m.analyze(stations=5)
perm = r[tuned]
fmax = max(abs(perm.displacement(deck[x]).uz) for x in anchors)
assert fmax < 1e-9
print("tuned permanent: zero deflections at the anchorages (|uz| < 1e-9 m)")
print("forces in the stays [kN]:", [round(perm.forces(h).at(xi=0).N / kN, 1) for h in stays])
print(f"pylon: N at the base {perm.forces(pylon.bars[0]).at(xi=0).N / kN:.1f} kN, "
      f"head displacement dx = {round(perm.displacement(head).ux / mm, 3) + 0.0:.3f} mm")
q = r[Q]
print(f"live load: maximum deflection {min(q.displacement(n).uz for n in deck_line.nodes) / mm:.2f} mm, "
      f"dx of the pylon head {q.displacement(head).ux / mm:.2f} mm, "
      f"max tension variation {max(abs(q.forces(h).at(xi=0).N) for h in stays) / kN:.1f} kN")

mo = m.dynamics.modal(n_modes=5)
ratios = mo.mass_ratio()                                            # (n_modes, 6): dx dy dz rx ry rz
for k, (f, fr) in enumerate(zip(mo.frequencies, ratios), start=1):  # modes numbered from 1
    print(f"mode {k}: {f:6.3f} Hz, effective masses X {fr[0] * 100:5.1f} %  Y {fr[1] * 100:5.1f} %  "
          f"Z {fr[2] * 100:5.1f} %")
