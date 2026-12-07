# Réglage de haubans : deux haubans soutenant une poutre-console de 20 m ; on cherche
# les tensions à vide qui ramènent à zéro la flèche des deux points d'attache.
import keta
from keta.params import Target
from keta.units import kN_m

m = keta.Model()
acier = m.materials.steel()
pied, tete = m.nodes.add(0, 0, 0), m.nodes.add(0, 0, 12)
p = [m.nodes.add(5.0 * i, 0, 0) for i in range(1, 5)]          # x = 5, 10, 15, 20 m
tablier = m.sections.props(A=0.05, Iy=0.02, Iz=0.2, J=0.01)
pylone = m.sections.props(A=0.2, Iy=0.5, Iz=0.5, J=0.3)
console = m.bars.chain([pied, *p], section=tablier, material=acier)
m.bars.add(pied, tete, section=pylone, material=acier)
hauban = m.sections.props(A=4e-3, Iy=1e-9, Iz=1e-9, J=1e-9)
h1 = m.bars.add(tete, p[1], section=hauban, material=acier, kind="truss")   # attache à 10 m
h2 = m.bars.add(tete, p[3], section=hauban, material=acier, kind="truss")   # attache à 20 m
m.supports.fix(pied)
G = m.cases.add("permanent", kind="permanent")
G.udl(console.bars, wz=-80 * kN_m)                             # poids du tablier
c1 = m.cases.unit_prestress(h1, name="T1", P=1.0)              # cas unitaires de tension
c2 = m.cases.unit_prestress(h2, name="T2", P=1.0)

cibles = [Target(p[1], "dz", 0.0), Target(p[3], "dz", 0.0)]
t = m.cables.tune_linear([G], unknowns=[c1, c2], targets=cibles)
print("tensions de réglage [kN] :", [round(x / 1e3, 3) for x in t.x.tolist()])
print("flèches obtenues [mm]    :", [round(x * 1e3, 9) + 0.0 for x in t.achieved.tolist()])
r = m.analyze()
print("flèches sans réglage [mm]:", [round(r[G].displacement(n).uz * 1e3, 3) for n in (p[1], p[3])])

# vérification : combinaison du cas permanent et des cas unitaires pondérés
regle = m.combinations.add("réglé", {G: 1.0, c1: t.x[0], c2: t.x[1]})
res = m.analyze()[regle]
print(f"combinaison : uz(10 m) = {res.displacement(p[1]).uz * 1e3:.6f} mm, "
      f"N hauban 1 = {res.forces(h1).N[0] / 1e3:.3f} kN, N hauban 2 = {res.forces(h2).N[0] / 1e3:.3f} kN")
