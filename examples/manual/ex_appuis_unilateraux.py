# Unilateral supports, lift-off and elastic support with a full matrix:
# two-span beam of 5 m spans, only the first span loaded.
import math
import keta
from keta.kinds import Case, Node

Ls, q, EI = 5.0, 10e3, 210e9 * 1e-4

def make_beam() -> tuple[keta.Model, list[Node], Case]:
    m = keta.Model()
    st = m.materials.add(E=210e9, nu=0.3, rho=0.0)
    s = m.sections.props(A=0.01, Iy=1e-4, Iz=1e-4, J=1e-4)
    n = [m.nodes.add(Ls * i / 4, 0, 0) for i in range(9)]
    b = m.bars.chain(n, section=s, material=st).bars
    m.supports.add(n[0], block="dx dy dz rx")
    m.supports.add(n[4], block="dy dz")
    m.supports.add(n[8], block="dy dz")
    Q = m.cases.add("Q", kind="variable")
    Q.udl(b[:4], wz=-q)
    return m, n, Q

for option in (None, "uplift", "decol"):
    m, n, Q = make_beam()
    if option == "uplift":
        m.supports.configure(n[8], uplift={"dz": +1})   # vertical reaction >= 0 only
    elif option == "decol":
        m.supports.configure(n[8], decol=("z", +1))     # the whole support is released if it lifts off
    state = m.analyze()[Q]
    R = state.reactions
    Rb = R[n[8]].fz if n[8] in R else 0.0
    print(f"{str(option):6}: reactions A = {R[n[0]].fz / 1e3:7.3f}, B = {R[n[4]].fz / 1e3:7.3f}, "
          f"C = {round(Rb / 1e3, 3) + 0.0:7.3f} kN; uz(C) = {state.displacement(n[8]).uz * 1e3:7.3f} mm")
print(f"expected free uplift: theta_B L = q L^3 / (24 EI) x L = {q * Ls**4 / (24 * EI) * 1e3:.3f} mm")

# Elastic support defined by its matrix (6 diagonal terms), rotated by 90° about Z:
# the "x" spring of the support acts along global Y
m = keta.Model()
st = m.materials.add(E=210e9, nu=0.3, rho=0.0)
a, b = m.nodes.add(0, 0, 0), m.nodes.add(2, 0, 0)
m.bars.add(a, b, section=m.sections.props(A=0.01, Iy=1e-4, Iz=1e-4, J=1e-4), material=st, kind="truss")
m.supports.fix(a)
m.supports.add(b, block="dz rx ry rz")
m.supports.configure(b, stiffness=[5e6, 0, 0, 0, 0, 0], rot=math.pi / 2)
F = m.cases.add("F", kind="variable")
F.point(b, fx=2e3, fy=1e3)
d = m.analyze()[F].displacement(b)
print(f"rotated support: uy = {d.uy * 1e3:.4f} mm (1 kN / 5 MN/m = 0.2000 mm), ux = {d.ux * 1e6:.4f} µm (elongation of the bar)")
