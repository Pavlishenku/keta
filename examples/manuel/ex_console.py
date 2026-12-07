# Premier calcul : console en acier IPE 300 de 4 m chargée en bout.
import keta
from keta.units import kN, kNm, mm

m = keta.Model()
a = m.nodes.add(0.0, 0.0, 0.0)           # encastrement
b = m.nodes.add(4.0, 0.0, 0.0)           # extrémité libre
acier = m.materials.steel()              # E = 210 GPa, nu = 0,3
ipe = m.sections.catalog("IPE300")
poutre = m.bars.add(a, b, section=ipe, material=acier)
m.supports.fix(a)
P = m.cases.add("P", kind="variable")    # un cas se crée avec sa nature
P.point(b, fz=-10 * kN)                  # 10 kN vers le bas

r = m.analyze()
cas = r[P]                               # ou r["P"]
d = cas.displacement(b)
print(f"flèche en bout     uz = {d.uz / mm:.4f} mm")
print(f"rotation en bout   ry = {d.ry * 1e3:.4f} mrad")
noeud, R = next(iter(cas.reactions.items()))
print(f"réaction au noeud {noeud.id} : Fz = {R.fz / kN:.3f} kN, My = {R.my / kNm:.3f} kN.m")

# Contrôle : flexion + effort tranchant (poutre de Timoshenko), avec les
# caractéristiques effectivement retenues pour la section (lues sur l'entité)
E, G = 210e9, 210e9 / (2 * 1.3)
w = -10e3 * 4.0**3 / (3 * E * ipe.Iy) - 10e3 * 4.0 / (G * ipe.Avz)
print(f"forme fermée       uz = {w / mm:.4f} mm")
assert abs(d.uz - w) < 1e-9 * abs(w)
