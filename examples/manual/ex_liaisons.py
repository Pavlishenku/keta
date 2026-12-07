# Links between nodes: rigid arm, spring between two nodes and linear constraint.
import keta

E = 210e9
# 1) Rigid arm: a horizontal force applied 0.5 m above the end of a cantilever
m = keta.Model()
a, c = m.nodes.add(0, 0, 0), m.nodes.add(3, 0, 0)
m.bars.add(a, c, section=m.sections.props(A=1e-2, Iy=1e-4, Iz=1e-4, J=1e-4), material=m.materials.add(E=E, nu=0.3))
m.supports.fix(a)
s = m.nodes.add(3, 0, 0.5)
m.links.rigid(c, [s])                     # s follows the rigid-body motion of c
H = m.cases.add("H", kind="variable")
H.point(s, fx=10e3)
uz = m.analyze()[H].displacement(c).uz
print(f"rigid arm: uz(c) = {uz * 1e3:.4f} mm (closed form {-(0.5 * 10e3) * 9 / (2 * E * 1e-4) * 1e3:.4f} mm)")

# 2) Vertical spring between the end of a cantilever and a fixed node
m = keta.Model()
a, c, g = m.nodes.add(0, 0, 0), m.nodes.add(3, 0, 0), m.nodes.add(3, 0, 0)
m.bars.add(a, c, section=m.sections.props(A=1e-2, Iy=1e-4, Iz=1e-4, J=1e-4), material=m.materials.add(E=E, nu=0.3))
m.supports.fix(a)
m.supports.fix(g)
link = m.links.add(g, c, kz=2e6)          # coincident nodes: global axes
P = m.cases.add("P", kind="variable")
P.point(c, fz=-10e3)
state = m.analyze()[P]
kb = 3 * E * 1e-4 / 27
print(f"spring: uz(c) = {state.displacement(c).uz * 1e3:.4f} mm (closed form {-10e3 / (kb + 2e6) * 1e3:.4f} mm)")
print(f"        force in the link Fz = {state.link_force(link).fz / 1e3:.4f} kN")

# 3) Linear constraint: two parallel cantilevers constrained to the same deflection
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
state = m.analyze()[P]
print(f"constraint: uz(c1) = {state.displacement(c1).uz * 1e3:.4f} mm, uz(c2) = {state.displacement(c2).uz * 1e3:.4f} mm")
print(f"            multiplier of the constraint = {state.constraint_forces()[0] / 1e3:.4f} kN")
