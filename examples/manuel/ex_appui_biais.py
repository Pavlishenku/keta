# Appui biais : rouleau incliné de 30° dans le plan XZ à l'extrémité d'une poutre.
import math
import keta

m = keta.Model()
a, c = m.nodes.add(0, 0, 0), m.nodes.add(6, 0, 0)
m.bars.add(a, c, section=m.sections.catalog("IPE400"), material=m.materials.steel())
m.supports.add(a, block="dx dy dz rx")
t = math.radians(30)
axes = [(math.cos(t), 0.0, math.sin(t)),        # x local : direction libre du rouleau
        (0.0, 1.0, 0.0),                          # y local
        (-math.sin(t), 0.0, math.cos(t))]         # z local : normale au plan de roulement
m.supports.skew(c, axes, block="dy dz")           # bloque y et z locaux
P = m.cases.add("P", kind="variable")
P.point(c, fz=-50e3)

cas = m.analyze()[P]
noeud, (loc, glob) = next(iter(cas.skew_reactions().items()))
print(f"noeud {noeud.id} : réaction locale  Rz' = {loc.fz / 1e3:.3f} kN")
print(f"           réaction globale Rx = {glob.fx / 1e3:.3f} kN, Rz = {glob.fz / 1e3:.3f} kN")
print(f"réaction de l'appui fixe : Rx = {cas.reactions[a].fx / 1e3:.3f} kN")
assert abs(loc.fz - 50e3 / math.cos(t)) < 1e-6 * 50e3
