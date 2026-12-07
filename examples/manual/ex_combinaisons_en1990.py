# EN 1990 combinations generated in the model, envelopes and concomitant values.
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
T = m.cases.add("traffic", kind="variable")
T.udl(p, wz=-5e3)
W = m.cases.add("wind", kind="variable")
W.udl(p, wz=2e3)
variables = [Variable(T, family="traffic"), Variable(W, family="wind")]
uls = m.combinations.generate(permanent=[G], variable=variables, state="uls")
qp = m.combinations.generate(permanent=[G], variable=variables, state="quasi_permanent")
r = m.analyze()
for c in uls + qp:
    print(f"combination {c.id} ({c.name}): reaction at A = {r[c].reactions[a].fz / 1e3:8.2f} kN")
low, high = r.envelope(uls)
print(f"ULS envelope of My at midspan: [{low.forces(p).at(xi=0.5).My / 1e3:.2f}; "
      f"{high.forces(p).at(xi=0.5).My / 1e3:.2f}] kN.m")
cc = r.concomitant(a, comp="fz", states=uls)
print(f"maximum reaction {cc.max / 1e3:.2f} kN ({cc.source_max.name}), "
      f"concomitant My = {cc.state_max.forces(p).at(xi=0.5).My / 1e3:.2f} kN.m")
