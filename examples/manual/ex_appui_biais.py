# Skew support: roller inclined at 30° in the XZ plane at the end of a beam.
import math
import keta

m = keta.Model()
a, c = m.nodes.add(0, 0, 0), m.nodes.add(6, 0, 0)
m.bars.add(a, c, section=m.sections.catalog("IPE400"), material=m.materials.steel())
m.supports.add(a, block="dx dy dz rx")
t = math.radians(30)
axes = [(math.cos(t), 0.0, math.sin(t)),        # local x: free direction of the roller
        (0.0, 1.0, 0.0),                          # local y
        (-math.sin(t), 0.0, math.cos(t))]         # local z: normal to the rolling plane
m.supports.skew(c, axes, block="dy dz")           # restrains local y and z
P = m.cases.add("P", kind="variable")
P.point(c, fz=-50e3)

state = m.analyze()[P]
node, (loc, glob) = next(iter(state.skew_reactions().items()))
print(f"node {node.id}: local reaction  Rz' = {loc.fz / 1e3:.3f} kN")
print(f"        global reaction Rx = {glob.fx / 1e3:.3f} kN, Rz = {glob.fz / 1e3:.3f} kN")
print(f"reaction of the fixed support: Rx = {state.reactions[a].fx / 1e3:.3f} kN")
assert abs(loc.fz - 50e3 / math.cos(t)) < 1e-6 * 50e3
