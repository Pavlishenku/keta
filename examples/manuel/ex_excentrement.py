# Excentrements : tablier mixte schématique, poutre décalée de 0,6 m sous la ligne des noeuds.
import keta

def z(x: float) -> float:     # supprime le zéro négatif d'affichage
    return 0.0 if abs(x) < 1e-6 else x

L = 10.0
for e in (0.0, -0.6):
    m = keta.Model()
    a, b = m.nodes.add(0, 0, 0), m.nodes.add(L, 0, 0)
    poutre = m.bars.add(a, b, section=m.sections.catalog("HEB500"), material=m.materials.steel())
    m.bars.eccentricity(poutre, origin=(0.0, 0.0, e), end=(0.0, 0.0, e))   # même décalage aux deux bouts
    m.supports.add(a, block="dx dy dz rx")
    m.supports.add(b, block="dy dz")
    H = m.cases.add("H", kind="variable")
    H.point(b, fx=-200e3)                     # poussée horizontale sur l'appui mobile
    cas = m.analyze()[H]
    milieu = cas.forces(poutre).at(xi=0.5)
    print(f"e = {e:5.2f} m : N = {milieu.N / 1e3:8.2f} kN, My(milieu) = {z(milieu.My) / 1e3:8.2f} kN.m, "
          f"ux(B) = {cas.displacement(b).ux * 1e3:7.4f} mm, ry(B) = {z(cas.displacement(b).ry) * 1e3:7.4f} mrad")
