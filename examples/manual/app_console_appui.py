# Beam fixed at A, simply supported at B, cantilevering from B to C, force P at the tip C.
import keta
from keta.kinds import CaseKind
from keta.units import GPa, kN, kNm, mm

E, A, I = 205 * GPa, 81.9e-4, 22964.9e-8  # 400 mm H-section, steel
L, P = 4.0, 10 * kN                       # length AB = BC, downward force at C

m = keta.Model()
steel = m.materials.add(E=E, nu=0.3)
sec = m.sections.props(A=A, Iy=I, Iz=I, J=I)
a, b, c = m.nodes.add(0, 0, 0), m.nodes.add(L, 0, 0), m.nodes.add(2 * L, 0, 0)
beam = m.bars.chain([a, b, c], section=sec, material=steel)     # one bar per span
ab, bc = beam.bars
m.supports.fix(a)
m.supports.add(b, block="dz dy rx rz")         # simple support; dy, rx, rz: plane problem in XZ
m.supports.add(c, block="dy rx rz")
load = m.cases.add("force at C", kind=CaseKind.VARIABLE)
load.point(c, fz=-P)
case = m.analyze()[load]

R = case.reactions                               # {node: keta.results.Forces}
values = [  # (quantity, keta, closed form)
    ("My at A [kN.m]", case.forces(ab).at(xi=0).My / kNm, -P * L / 2 / kNm),
    ("My at B [kN.m]", case.forces(bc).at(xi=0).My / kNm, P * L / kNm),
    ("Vz in AB [kN]", case.forces(ab).at(xi=0).Vz / kN, 1.5 * P / kN),
    ("reaction A [kN]", R[a].fz / kN, -1.5 * P / kN),
    ("reaction B [kN]", R[b].fz / kN, 2.5 * P / kN),
    ("deflection C [mm]", case.displacement(c).uz / mm, -7 * P * L**3 / (12 * E * I) / mm),
]
for name, v, ref in values:
    diff = 100 * (v - ref) / ref
    print(f"{name + ':':18s} keta {v:9.4f}   closed form {ref:9.4f}   diff. {round(diff, 4) + 0:.4f} %")
    assert abs(diff) < 1e-7
