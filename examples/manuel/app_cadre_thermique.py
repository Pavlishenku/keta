# Cadre en L encastré en A, sur appui glissant en C : faces extérieures à 0 °C,
# faces intérieures à +10 °C.
import keta
from keta.kinds import CaseKind
from keta.units import GPa, kPa

a, b, h = 4.0, 0.3, 0.4                   # longueur du montant et de la traverse, section b x h
E, alpha, t_ext, t_int = 30 * GPa, 1e-5, 0.0, 10.0
I = b * h**3 / 12

m = keta.Model()
beton = m.materials.add(E=E, nu=0.2, alpha=alpha)
sec = m.sections.props(A=1e3, Iy=I, Iz=I, J=I)          # axialement rigide, comme le calcul manuel
A, B, C = m.nodes.add(0, 0, 0), m.nodes.add(0, 0, a), m.nodes.add(a, 0, a)
montant, traverse = m.bars.add(A, B, section=sec, material=beton), m.bars.add(B, C, section=sec, material=beton)
m.supports.fix(A)
m.supports.add(B, block="dy rx rz")                     # cadre plan XZ
m.supports.add(C, block="dy dz rx rz")                  # appui glissant (dz), cadre plan XZ
# z local : -X pour le montant, +Z pour la traverse ; face intérieure du côté z < 0 des deux barres
T = m.cases.add("gradient thermique", kind=CaseKind.VARIABLE)
T.thermal([montant, traverse], dt=(t_ext + t_int) / 2, gz=-(t_int - t_ext) / h)
cas = m.analyze()[T]

X1 = -cas.reactions[C].fz                             # réaction en C, comptée vers le bas
MB = cas.forces(traverse).at(xi=0).My                 # My > 0 : fibre supérieure (froide) tendue
sigma = MB * (h / 2) / I
X1_ref = 15 * alpha * E * I / (4 * a**2) * (3 * a / h + 1)
for nom, v, ref in (("réaction X1 en C [N]", X1, X1_ref),
                    ("moment en B [N.m]", MB, a * X1_ref),
                    ("contrainte fibre froide en B [kPa]", sigma / kPa, a * X1_ref * h / 2e3 / I)):
    ecart = 100 * (v - ref) / ref
    print(f"{nom:35s} keta {v:10.4f}  forme fermée {ref:10.4f}  écart {round(ecart, 4) + 0:.4f} %")
    assert abs(ecart) < 1e-3
