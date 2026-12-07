# Orientation de la section (angle de roulis) : une même console IPE 300 fléchie
# autour de son axe fort (roll = 0) puis de son axe faible (roll = pi/2).
import math
import keta

def z(x: float) -> float:     # supprime le zéro négatif d'affichage
    return 0.0 if abs(x) < 1e-6 else x

for roll in (0.0, math.pi / 2):
    m = keta.Model()
    a, b = m.nodes.add(0, 0, 0), m.nodes.add(3, 0, 0)
    barre = m.bars.add(a, b, section=m.sections.catalog("IPE300"), material=m.materials.steel(), roll=roll)
    m.supports.fix(a)
    P = m.cases.add("P", kind="variable")
    P.point(b, fz=-5e3)
    cas = m.analyze()[P]
    uz = cas.displacement(b).uz
    pied = cas.forces(barre).at(xi=0.0)
    print(f"roll = {roll:.4f} rad : uz = {uz * 1e3:8.3f} mm, My(0) = {z(pied.My) / 1e3:7.3f} kN.m, "
          f"Mz(0) = {z(pied.Mz) / 1e3:7.3f} kN.m")

# Repère local d'une barre verticale (lecture par les efforts d'une charge horizontale)
m = keta.Model()
a, b = m.nodes.add(0, 0, 0), m.nodes.add(0, 0, 4)
poteau = m.bars.add(a, b, section=m.sections.rect(0.3, 0.5), material=m.materials.concrete())
m.supports.fix(a)
H = m.cases.add("H", kind="variable")
H.point(b, fx=10e3)          # force horizontale en tête de poteau
pied = m.analyze()[H].forces(poteau).at(xi=0.0)
print(f"poteau, pied : Vy = {z(pied.Vy) / 1e3:.3f} kN, Vz = {pied.Vz / 1e3:.3f} kN, My = {pied.My / 1e3:.3f} kN.m, "
      f"Mz = {z(pied.Mz) / 1e3:.3f} kN.m")
