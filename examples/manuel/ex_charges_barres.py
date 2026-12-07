# Charges sur barres : concentrée, répartie partielle (trapèze) et cas de charge nommés.
import keta
from keta.units import kN, kN_m, kNm

L = 8.0
m = keta.Model()
a, b = m.nodes.add(0, 0, 0), m.nodes.add(L, 0, 0)
poutre = m.bars.add(a, b, section=m.sections.catalog("HEB300"), material=m.materials.steel())
m.supports.add(a, block="dx dy dz rx")
m.supports.add(b, block="dy dz")

C1 = m.cases.add("concentrée", kind="variable")
C1.bar_point(poutre, at=0.25, fz=-40 * kN)                                 # 40 kN au quart
C2 = m.cases.add("triangle", kind="variable")
C2.linear(poutre, w1=(0, 0, 0), w2=(0, 0, -30 * kN_m), x1=0.5, x2=1.0)     # triangle
C3 = m.cases.add("uniforme", kind="variable")
C3.udl(poutre, wz=-5 * kN_m)
C4 = m.cases.add("couple", kind="variable")
C4.point(b, my=20 * kNm)                                                   # couple sur appui

r = m.analyze(stations=17)
s1 = r["concentrée"]
print("cas :", [s.case.id for s in r.cases], "-", s1, f"{len(s1.nodes)} nœuds, {len(s1.bars)} barre(s)")
for cas in r.cases:
    Ra, Rb = (f.fz for f in cas.reactions.values())
    Mmax = max(cas.forces(poutre), key=lambda s: abs(s.My))
    print(f"{cas.case.id} RA = {Ra / 1e3:7.3f} kN  RB = {Rb / 1e3:7.3f} kN  "
          f"|M|max = {abs(Mmax.My) / 1e3:7.3f} kN.m à x/L = {Mmax.xi:.4f}")
# Contrôles : RA(1) = 3P/4 ; triangle de 0,5L à L : R = 30 x 4 / 2 = 60 kN à 2/3 de [4, 8] m
assert abs(r[C1].reactions[a].fz - 30e3) < 1e-6
assert abs(r[C2].reactions[b].fz - 60e3 * (4 + 8 / 3) / 8) < 1e-6
