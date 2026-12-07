# Stay tuning: two stays supporting a cantilever beam of 20 m; the stay
# tensions that bring the deflection of the two attachment points back to zero are sought.
import keta
from keta.params import Target
from keta.units import kN_m

m = keta.Model()
steel = m.materials.steel()
foot, head = m.nodes.add(0, 0, 0), m.nodes.add(0, 0, 12)
p = [m.nodes.add(5.0 * i, 0, 0) for i in range(1, 5)]          # x = 5, 10, 15, 20 m
deck = m.sections.props(A=0.05, Iy=0.02, Iz=0.2, J=0.01)
pylon = m.sections.props(A=0.2, Iy=0.5, Iz=0.5, J=0.3)
cantilever = m.bars.chain([foot, *p], section=deck, material=steel)
m.bars.add(foot, head, section=pylon, material=steel)
stay = m.sections.props(A=4e-3, Iy=1e-9, Iz=1e-9, J=1e-9)
h1 = m.bars.add(head, p[1], section=stay, material=steel, kind="truss")     # attachment at 10 m
h2 = m.bars.add(head, p[3], section=stay, material=steel, kind="truss")     # attachment at 20 m
m.supports.fix(foot)
G = m.cases.add("permanent", kind="permanent")
G.udl(cantilever.bars, wz=-80 * kN_m)                          # deck weight
c1 = m.cases.unit_prestress(h1, name="T1", P=1.0)              # unit tension cases
c2 = m.cases.unit_prestress(h2, name="T2", P=1.0)

targets = [Target(p[1], "dz", 0.0), Target(p[3], "dz", 0.0)]
t = m.cables.tune_linear([G], unknowns=[c1, c2], targets=targets)
print("tuning tensions [kN]:           ", [round(x / 1e3, 3) for x in t.x.tolist()])
print("deflections obtained [mm]:      ", [round(x * 1e3, 9) + 0.0 for x in t.achieved.tolist()])
r = m.analyze()
print("deflections without tuning [mm]:", [round(r[G].displacement(n).uz * 1e3, 3) for n in (p[1], p[3])])

# check: combination of the permanent case and the weighted unit cases
tuned = m.combinations.add("tuned", {G: 1.0, c1: t.x[0], c2: t.x[1]})
res = m.analyze()[tuned]
print(f"combination: uz(10 m) = {res.displacement(p[1]).uz * 1e3:.6f} mm, "
      f"N stay 1 = {res.forces(h1).N[0] / 1e3:.3f} kN, N stay 2 = {res.forces(h2).N[0] / 1e3:.3f} kN")
