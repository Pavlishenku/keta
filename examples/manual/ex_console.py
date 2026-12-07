# First analysis: 4 m IPE 300 steel cantilever loaded at its tip.
import keta
from keta.units import kN, kNm, mm

m = keta.Model()
a = m.nodes.add(0.0, 0.0, 0.0)           # fixed support
b = m.nodes.add(4.0, 0.0, 0.0)           # free end
steel = m.materials.steel()              # E = 210 GPa, nu = 0.3
ipe = m.sections.catalog("IPE300")
beam = m.bars.add(a, b, section=ipe, material=steel)
m.supports.fix(a)
P = m.cases.add("P", kind="variable")    # a case is created with its nature
P.point(b, fz=-10 * kN)                  # 10 kN downwards

r = m.analyze()
state = r[P]                             # or r["P"]
d = state.displacement(b)
print(f"tip deflection     uz = {d.uz / mm:.4f} mm")
print(f"tip rotation       ry = {d.ry * 1e3:.4f} mrad")
node, R = next(iter(state.reactions.items()))
print(f"reaction at node {node.id}: Fz = {R.fz / kN:.3f} kN, My = {R.my / kNm:.3f} kN.m")

# Check: bending + shear (Timoshenko beam), with the properties
# actually used for the section (read on the entity)
E, G = 210e9, 210e9 / (2 * 1.3)
w = -10e3 * 4.0**3 / (3 * E * ipe.Iy) - 10e3 * 4.0 / (G * ipe.Avz)
print(f"closed form        uz = {w / mm:.4f} mm")
assert abs(d.uz - w) < 1e-9 * abs(w)
