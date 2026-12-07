# L-shaped frame fixed at A, on a sliding support at C: outer faces at 0 °C,
# inner faces at +10 °C.
import keta
from keta.kinds import CaseKind
from keta.units import GPa, kPa

a, b, h = 4.0, 0.3, 0.4                   # length of the post and of the girder, section b x h
E, alpha, t_out, t_in = 30 * GPa, 1e-5, 0.0, 10.0
I = b * h**3 / 12

m = keta.Model()
concrete = m.materials.add(E=E, nu=0.2, alpha=alpha)
sec = m.sections.props(A=1e3, Iy=I, Iz=I, J=I)          # axially rigid, as in the hand calculation
A, B, C = m.nodes.add(0, 0, 0), m.nodes.add(0, 0, a), m.nodes.add(a, 0, a)
post, girder = m.bars.add(A, B, section=sec, material=concrete), m.bars.add(B, C, section=sec, material=concrete)
m.supports.fix(A)
m.supports.add(B, block="dy rx rz")                     # plane frame in XZ
m.supports.add(C, block="dy dz rx rz")                  # sliding support (dz), plane frame in XZ
# local z: -X for the post, +Z for the girder; the inner face is on the z < 0 side of both bars
T = m.cases.add("thermal gradient", kind=CaseKind.VARIABLE)
T.thermal([post, girder], dt=(t_out + t_in) / 2, gz=-(t_in - t_out) / h)
case = m.analyze()[T]

X1 = -case.reactions[C].fz                            # reaction at C, positive downwards
MB = case.forces(girder).at(xi=0).My                  # My > 0: top (cold) fibre in tension
sigma = MB * (h / 2) / I
X1_ref = 15 * alpha * E * I / (4 * a**2) * (3 * a / h + 1)
for name, v, ref in (("reaction X1 at C [N]", X1, X1_ref),
                     ("moment at B [N.m]", MB, a * X1_ref),
                     ("stress in cold fibre at B [kPa]", sigma / kPa, a * X1_ref * h / 2e3 / I)):
    diff = 100 * (v - ref) / ref
    print(f"{name:32s} keta {v:10.4f}  closed form {ref:10.4f}  diff. {round(diff, 4) + 0:.4f} %")
    assert abs(diff) < 1e-3
