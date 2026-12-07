# Nonlinear links: tension-only hanger, support with a gap,
# and equilibrium path of a softening link under displacement control.
import keta
from keta.kinds import Link, Node
from keta.units import GPa, kN, mm

E, I, L = 210 * GPa, 1e-4, 3.0
kb = 3 * E * I / L**3                                  # stiffness of the cantilever at its tip

def cantilever(z_anchor: float) -> tuple[keta.Model, Node, Link]:
    """Cantilever of 3 m clamped at a; fixed node g at the height z_anchor above the tip c."""
    m = keta.Model()
    a, c, g = m.nodes.add(0, 0, 0), m.nodes.add(L, 0, 0), m.nodes.add(L, 0, z_anchor)
    m.bars.add(a, c, section=m.sections.props(A=1e-2, Iy=I, Iz=I, J=1e-4), material=m.materials.add(E=E, nu=0.3))
    m.supports.fix(a)
    m.supports.fix(g)
    return m, c, m.links.add(g, c)

for P in (-10 * kN, 10 * kN):
    m, c, link = cantilever(1.0)                       # link x: from g to c (downwards)
    m.links.law(link, "dx", "tension", k=5e6)
    C = m.cases.add("P", kind="variable")
    C.point(c, fz=P)
    r = m.material_nonlinear.link_laws(C)
    print(f"P = {P / kN:+.0f} kN: uz = {r.displacement(c).uz / mm:8.4f} mm, hanger force = "
          f"{r.link_force(link).fx / kN:7.3f} kN ({r.iterations} iterations)")
print(f"expected: {-10e3 / (kb + 5e6) / mm:.4f} mm (hanger active), {10e3 / kb / mm:.4f} mm (slack)")

# Support with a 2 mm gap (stiffness 1e8 N/m beyond it) under the cantilever
m, c, link = cantilever(0.0)
m.links.law(link, "dz", "gap", k=1e8, param=0.002)
C = m.cases.add("P", kind="variable")
C.point(c, fz=-20 * kN)
r = m.material_nonlinear.link_laws(C)
print(f"gap of 2 mm: uz = {r.displacement(c).uz / mm:.4f} mm, reaction of the stop {r.link_force(link).fz / kN:.3f} kN")

# Softening spring (peak of 100 N at 10 mm, plateau at 40 N) under displacement control
m = keta.Model()
ground, n1 = m.nodes.add(0, 0, 0), m.nodes.add(0, 0, 0)
m.supports.fix(ground)
m.supports.roller(n1, free="dx")
link = m.links.add(ground, n1)
m.links.law(link, "dx", "points", points=[(0, 0), (0.01, 100.0), (0.03, 40.0), (0.1, 40.0)])
C = m.cases.add("F", kind="variable")
C.point(n1, fx=1.0)
path = m.material_nonlinear.link_laws_path(C, node=n1, dof="dx", targets=[0.05], steps=10)
for u, lam in zip(path.control[::2], path.load_factor[::2]):
    print(f"   u = {u / mm:6.2f} mm: lambda = {lam:7.3f}")
