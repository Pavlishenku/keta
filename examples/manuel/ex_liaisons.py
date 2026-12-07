# Liaisons entre noeuds : bras rigide, ressort entre deux noeuds et relation linéaire.
import keta

E = 210e9
# 1) Bras rigide : une force horizontale appliquée 0,5 m au-dessus de l'extrémité d'une console
m = keta.Model()
a, c = m.nodes.add(0, 0, 0), m.nodes.add(3, 0, 0)
m.bars.add(a, c, section=m.sections.props(A=1e-2, Iy=1e-4, Iz=1e-4, J=1e-4), material=m.materials.add(E=E, nu=0.3))
m.supports.fix(a)
s = m.nodes.add(3, 0, 0.5)
m.links.rigid(c, [s])                     # s suit le mouvement de corps rigide de c
H = m.cases.add("H", kind="variable")
H.point(s, fx=10e3)
uz = m.analyze()[H].displacement(c).uz
print(f"bras rigide : uz(c) = {uz * 1e3:.4f} mm (forme fermée {-(0.5 * 10e3) * 9 / (2 * E * 1e-4) * 1e3:.4f} mm)")

# 2) Ressort vertical entre l'extrémité d'une console et un noeud fixe
m = keta.Model()
a, c, g = m.nodes.add(0, 0, 0), m.nodes.add(3, 0, 0), m.nodes.add(3, 0, 0)
m.bars.add(a, c, section=m.sections.props(A=1e-2, Iy=1e-4, Iz=1e-4, J=1e-4), material=m.materials.add(E=E, nu=0.3))
m.supports.fix(a)
m.supports.fix(g)
lien = m.links.add(g, c, kz=2e6)          # noeuds confondus : repère global
P = m.cases.add("P", kind="variable")
P.point(c, fz=-10e3)
cas = m.analyze()[P]
kb = 3 * E * 1e-4 / 27
print(f"ressort : uz(c) = {cas.displacement(c).uz * 1e3:.4f} mm (forme fermée {-10e3 / (kb + 2e6) * 1e3:.4f} mm)")
print(f"          effort dans la liaison Fz = {cas.link_force(lien).fz / 1e3:.4f} kN")

# 3) Relation linéaire : deux consoles parallèles contraintes à la même flèche
m = keta.Model()
sec, mat = m.sections.props(A=1e-2, Iy=1e-4, Iz=1e-4, J=1e-4), m.materials.add(E=E, nu=0.3)
a1, c1 = m.nodes.add(0, 0, 0), m.nodes.add(3, 0, 0)
a2, c2 = m.nodes.add(0, 2, 0), m.nodes.add(3, 2, 0)
m.bars.add(a1, c1, section=sec, material=mat)
m.bars.add(a2, c2, section=sec, material=mat)
m.supports.fix(a1)
m.supports.fix(a2)
m.links.constraint([(c1, "dz", 1.0), (c2, "dz", -1.0)])      # uz(c1) - uz(c2) = 0
P = m.cases.add("P", kind="variable")
P.point(c1, fz=-10e3)
cas = m.analyze()[P]
print(f"relation : uz(c1) = {cas.displacement(c1).uz * 1e3:.4f} mm, uz(c2) = {cas.displacement(c2).uz * 1e3:.4f} mm")
print(f"           multiplicateur de la relation = {cas.constraint_forces()[0] / 1e3:.4f} kN")
