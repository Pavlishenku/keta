# Combinaisons de l'EN 1990 générées dans le modèle, enveloppes et valeurs concomitantes.
import keta
from keta.params import Variable

L = 10.0
m = keta.Model()
a, b = m.nodes.add(0, 0, 0), m.nodes.add(L, 0, 0)
p = m.bars.add(a, b, section=m.sections.catalog("HEB300"), material=m.materials.steel())
m.supports.add(a, block="dx dy dz rx rz")
m.supports.add(b, block="dy dz rz")
G = m.cases.add("G", kind="permanent")
G.udl(p, wz=-10e3)
T = m.cases.add("trafic", kind="variable")
T.udl(p, wz=-5e3)
W = m.cases.add("vent", kind="variable")
W.udl(p, wz=2e3)
variables = [Variable(T, family="traffic"), Variable(W, family="wind")]
elu = m.combinations.generate(permanent=[G], variable=variables, state="uls")
qp = m.combinations.generate(permanent=[G], variable=variables, state="quasi_permanent")
r = m.analyze()
for c in elu + qp:
    print(f"combinaison {c.id} ({c.name}) : réaction en A = {r[c].reactions[a].fz / 1e3:8.2f} kN")
bas, haut = r.envelope(elu)
print(f"enveloppe ELU de My à mi-portée : [{bas.forces(p).at(xi=0.5).My / 1e3:.2f} ; "
      f"{haut.forces(p).at(xi=0.5).My / 1e3:.2f}] kN.m")
cc = r.concomitant(a, comp="fz", states=elu)
print(f"réaction maximale {cc.max / 1e3:.2f} kN ({cc.source_max.name}), "
      f"My concomitant = {cc.state_max.forces(p).at(xi=0.5).My / 1e3:.2f} kN.m")
