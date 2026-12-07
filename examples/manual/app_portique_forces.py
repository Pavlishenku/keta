# Portal frame statically indeterminate to the second degree: post pinned at its foot (1), short
# post fixed (2). Comparison with the force method (unknowns: reactions X1, horizontal, and X2,
# vertical, at 1).
import keta
from keta.kinds import CaseKind
from keta.units import GPa, kN

E, I, q, F = 30 * GPa, 1e-3, 1 * kN, 3 * kN   # q horizontal on post 1-3 [N/m], F at mid-span of the girder
m = keta.Model()
concrete = m.materials.add(E=E, nu=0.2)
double = m.sections.props(A=1e3, Iy=2 * I, Iz=2 * I, J=I)   # very large area:
single = m.sections.props(A=1e3, Iy=I, Iz=I, J=I)           # axially rigid bars
n1, n3, c, n4, n2 = (m.nodes.add(x, 0, z) for x, z in ((0, 0), (0, 6), (3, 6), (6, 6), (6, 3)))
p13 = m.bars.add(n1, n3, section=double, material=concrete)
g3c, gc4 = m.bars.add(n3, c, section=double, material=concrete), m.bars.add(c, n4, section=double, material=concrete)
p42 = m.bars.add(n4, n2, section=single, material=concrete)
m.supports.add(n1, block="dx dy dz rx rz")       # pin (plane frame in XZ: dy, rx, rz blocked)
m.supports.fix(n2)
for n in (n3, c, n4):
    m.supports.add(n, block="dy rx rz")          # plane frame in XZ
Q = m.cases.add("loads", kind=CaseKind.VARIABLE)
Q.udl(p13, wx=q)
Q.point(c, fz=-F)
case = m.analyze(stations=601)[Q]                # 601 stations: 1 cm spacing

# Force method, coefficients multiplied by EI (kN, m): d11 X1 + d12 X2 + D1 = 0, etc.
d11, d22, d12, D1, D2 = 207.0, 144.0, -135.0, 702.0, -519.75
det = d11 * d22 - d12**2
X1, X2 = (-D1 * d22 + d12 * D2) / det, (-d11 * D2 + d12 * D1) / det       # kN
# M = X1 M1 + X2 M2 + M0 at points 3, C, 4 and 2; maximum of post 1-3 at z = -X1
ref = {"X1 [kN]": X1, "X2 [kN]": X2, "M3 [kN.m]": 6 * X1 + 18, "MC [kN.m]": 6 * X1 - 3 * X2 + 18,
       "M4 [kN.m]": 6 * X1 - 6 * X2 + 27, "M2 [kN.m]": 3 * X1 - 6 * X2 + 9,
       "Mmax [kN.m]": X1**2 / 2}

R1 = case.reactions[n1]                          # keta.results.Forces (fx, fy, fz, mx, my, mz)
f13 = case.forces(p13)
Mp = abs(f13.My)                                 # numpy column along the post
val = {"X1 [kN]": R1.fx, "X2 [kN]": R1.fz, "M3 [kN.m]": f13.at(xi=1).My,
       "MC [kN.m]": case.forces(g3c).at(xi=1).My, "M4 [kN.m]": case.forces(gc4).at(xi=1).My,
       "M2 [kN.m]": case.forces(p42).at(xi=1).My, "Mmax [kN.m]": Mp.max()}
for name, ref_v in ref.items():
    v = val[name] / kN                           # kN or kN.m
    if name.startswith("M"):                     # moments compared in absolute value
        v, ref_v = abs(v), abs(ref_v)
    diff = 100 * (v - ref_v) / ref_v
    print(f"{name:12s} keta {v:8.4f}  force method {ref_v:8.4f}  diff. {round(diff, 4) + 0:.4f} %")
    assert abs(diff) < 1e-3
z = f13.x[Mp.argmax()]
print(f"maximum moment of post 1-3 at z = {z:.2f} m (closed form: z = -X1 = {-X1:.4f} m)")
