# Poutre encastrée en A, appuyée en B, en console de B à C, force P à l'extrémité C.
import keta
from keta.kinds import CaseKind
from keta.units import GPa, kN, kNm, mm

E, A, I = 205 * GPa, 81.9e-4, 22964.9e-8  # profilé en H de 400 mm, acier
L, P = 4.0, 10 * kN                       # longueur AB = BC, force descendante en C

m = keta.Model()
acier = m.materials.add(E=E, nu=0.3)
sec = m.sections.props(A=A, Iy=I, Iz=I, J=I)
a, b, c = m.nodes.add(0, 0, 0), m.nodes.add(L, 0, 0), m.nodes.add(2 * L, 0, 0)
poutre = m.bars.chain([a, b, c], section=sec, material=acier)   # une barre par travée
ab, bc = poutre.bars
m.supports.fix(a)
m.supports.add(b, block="dz dy rx rz")         # appui simple ; dy, rx, rz : problème plan XZ
m.supports.add(c, block="dy rx rz")
charge = m.cases.add("force en C", kind=CaseKind.VARIABLE)
charge.point(c, fz=-P)
cas = m.analyze()[charge]

R = cas.reactions                                # {nœud : keta.results.Forces}
valeurs = [  # (grandeur, keta, forme fermée)
    ("My en A  [kN.m]", cas.forces(ab).at(xi=0).My / kNm, -P * L / 2 / kNm),
    ("My en B  [kN.m]", cas.forces(bc).at(xi=0).My / kNm, P * L / kNm),
    ("Vz sur AB  [kN]", cas.forces(ab).at(xi=0).Vz / kN, 1.5 * P / kN),
    ("réaction A [kN]", R[a].fz / kN, -1.5 * P / kN),
    ("réaction B [kN]", R[b].fz / kN, 2.5 * P / kN),
    ("flèche C   [mm]", cas.displacement(c).uz / mm, -7 * P * L**3 / (12 * E * I) / mm),
]
for nom, v, ref in valeurs:
    ecart = 100 * (v - ref) / ref
    print(f"{nom} : keta {v:9.4f}   forme fermée {ref:9.4f}   écart {round(ecart, 4) + 0:.4f} %")
    assert abs(ecart) < 1e-7
