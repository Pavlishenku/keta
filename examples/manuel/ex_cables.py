# Câbles en chaînette élastique : câble isolé (comparaison à la forme fermée d'Irvine),
# puis mât haubané résolu en statique couplée câbles + ossature et en grands déplacements.
import math
import keta

# 1) Câble de 100 m de portée horizontale, poids 50 N/m, tension horizontale imposée 20 kN
m = keta.Model()
a, b = m.nodes.add(0, 0, 0), m.nodes.add(100, 0, 0)
m.supports.fix(a)
m.supports.fix(b)
c = m.cables.add(a, b, ea=2.0e8, w=50.0, h=20e3)
cs = m.cables.static()                          # sans cas de charge : le câble sous son poids
etat = cs.cable(c)
fl = cs.cable_shape(c)[:, 2].min()
print(f"H = {etat.H / 1e3:.4f} kN, V1 = {etat.V1 / 1e3:.4f} kN, Tmax = {etat.T_max / 1e3:.4f} kN, L0 = {etat.L0:.4f} m")
print(f"flèche (21 points) {fl:.4f} m ; chaînette inextensible H/w (cosh(wL/2H) - 1) = "
      f"{-etat.H / 50 * (math.cosh(50 * 100 / (2 * etat.H)) - 1):.4f} m")

# 2) Mât de 6 m encastré, console de 8 m, hauban tendu (H = 20 kN) de la tête du mât au bout de console
m = keta.Model()
pied, tete, bout = m.nodes.add(0, 0, 0), m.nodes.add(0, 0, 6), m.nodes.add(8, 0, 0)
acier, heb = m.materials.steel(), m.sections.catalog("HEB200")
mat = m.bars.add(pied, tete, section=heb, material=acier)
console = m.bars.add(pied, bout, section=heb, material=acier)
m.supports.fix(pied)
h = m.cables.add(tete, bout, ea=2.0e8, w=50.0, h=2.0e4)
P = m.cases.add("P", kind="variable")
P.point(bout, fz=-5000.0)
cs = m.cables.static(P, substeps=2)
etat = cs.cable(h)
print(f"{cs!r} : {len(cs.cables)} câble(s), H_1 = {etat.H:.1f} N, T_max_1 = {etat.T_max:.1f} N, "
      f"{cs.iterations} itération(s)")
print(f"statique câbles : H = {etat.H / 1e3:.3f} kN, Tmax = {etat.T_max / 1e3:.3f} kN, L0 = {etat.L0:.5f} m, "
      f"flèche du bout {cs.displacement(bout).uz * 1e3:.3f} mm")
print(f"moment en pied de console : {cs.forces(console).at(xi=0.0).My / 1e3:.3f} kN.m")
nl = m.stability.nonlinear(P, substeps=2)
t = nl.cable_tension(h)
print(f"grands déplacements : tensions d'extrémité {t.t1 / 1e3:.3f} / {t.t2 / 1e3:.3f} kN, "
      f"flèche du bout {nl.displacement(bout).uz * 1e3:.3f} mm")
