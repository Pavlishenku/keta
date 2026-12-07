# Portique deux fois hyperstatique : montant articulé en pied (1), montant court encastré (2).
# Comparaison avec la méthode des forces (inconnues : réactions X1 horizontale, X2 verticale en 1).
import keta
from keta.kinds import CaseKind
from keta.units import GPa, kN

E, I, q, F = 30 * GPa, 1e-3, 1 * kN, 3 * kN   # q horizontale sur le montant 1-3 [N/m], F au milieu de la traverse
m = keta.Model()
beton = m.materials.add(E=E, nu=0.2)
double = m.sections.props(A=1e3, Iy=2 * I, Iz=2 * I, J=I)   # aire très grande :
simple = m.sections.props(A=1e3, Iy=I, Iz=I, J=I)           # barres axialement rigides
n1, n3, c, n4, n2 = (m.nodes.add(x, 0, z) for x, z in ((0, 0), (0, 6), (3, 6), (6, 6), (6, 3)))
p13 = m.bars.add(n1, n3, section=double, material=beton)
t3c, tc4 = m.bars.add(n3, c, section=double, material=beton), m.bars.add(c, n4, section=double, material=beton)
p42 = m.bars.add(n4, n2, section=simple, material=beton)
m.supports.add(n1, block="dx dy dz rx rz")       # articulation (portique plan XZ : dy, rx, rz bloqués)
m.supports.fix(n2)
for n in (n3, c, n4):
    m.supports.add(n, block="dy rx rz")          # portique plan XZ
Q = m.cases.add("charges", kind=CaseKind.VARIABLE)
Q.udl(p13, wx=q)
Q.point(c, fz=-F)
cas = m.analyze(stations=601)[Q]                 # 601 sections d'étude : pas de 1 cm

# Méthode des forces, coefficients multipliés par EI (kN, m) : d11 X1 + d12 X2 + D1 = 0, etc.
d11, d22, d12, D1, D2 = 207.0, 144.0, -135.0, 702.0, -519.75
det = d11 * d22 - d12**2
X1, X2 = (-D1 * d22 + d12 * D2) / det, (-d11 * D2 + d12 * D1) / det       # kN
# M = X1 M1 + X2 M2 + M0 aux points 3, C, 4 et 2 ; maximum du montant 1-3 en z = -X1
ref = {"X1 [kN]": X1, "X2 [kN]": X2, "M3 [kN.m]": 6 * X1 + 18, "MC [kN.m]": 6 * X1 - 3 * X2 + 18,
       "M4 [kN.m]": 6 * X1 - 6 * X2 + 27, "M2 [kN.m]": 3 * X1 - 6 * X2 + 9,
       "Mmax [kN.m]": X1**2 / 2}

R1 = cas.reactions[n1]                           # keta.results.Forces (fx, fy, fz, mx, my, mz)
f13 = cas.forces(p13)
Mp = abs(f13.My)                                 # colonne numpy le long du montant
val = {"X1 [kN]": R1.fx, "X2 [kN]": R1.fz, "M3 [kN.m]": f13.at(xi=1).My,
       "MC [kN.m]": cas.forces(t3c).at(xi=1).My, "M4 [kN.m]": cas.forces(tc4).at(xi=1).My,
       "M2 [kN.m]": cas.forces(p42).at(xi=1).My, "Mmax [kN.m]": Mp.max()}
for nom, ref_v in ref.items():
    v = val[nom] / kN                            # kN ou kN.m
    if nom.startswith("M"):                      # moments comparés en valeur absolue
        v, ref_v = abs(v), abs(ref_v)
    ecart = 100 * (v - ref_v) / ref_v
    print(f"{nom:12s} keta {v:8.4f}  méthode des forces {ref_v:8.4f}  "
          f"écart {round(ecart, 4) + 0:.4f} %")
    assert abs(ecart) < 1e-3
z = f13.x[Mp.argmax()]
print(f"moment maximal du montant 1-3 en z = {z:.2f} m (forme fermée : z = -X1 = {-X1:.4f} m)")
