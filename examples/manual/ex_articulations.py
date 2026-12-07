# End hinges: two-span beam of 6 m spans, continuous, then made
# statically determinate by a hinge (ry) at the start of the second span.
import keta

L, q = 6.0, -10e3

def z(x: float) -> float:     # removes the displayed negative zero
    return 0.0 if abs(x) < 1e-6 else x

def two_span(hinge: bool) -> tuple[float, float]:
    m = keta.Model()
    line = m.bars.line((0, 0, 0), (2 * L, 0, 0), 2, section=m.sections.catalog("IPE330"),
                       material=m.materials.steel())
    n, b = line.nodes, line.bars
    m.supports.add(n[0], block="dx dy dz rx")
    m.supports.add(n[1], block="dy dz")
    m.supports.add(n[2], block="dy dz")
    Q = m.cases.add("Q", kind="variable")
    Q.udl(b, wz=q)
    if hinge:
        m.bars.release(b[1], origin="ry")   # rotation ry released at the start of bar 2
    state = m.analyze()[Q]
    return state.forces(b[0]).at(xi=1.0).My, state.reactions[n[1]].fz

for hinge in (False, True):
    My, R = two_span(hinge)
    print(f"hinge = {hinge!s:5}: My over central support = {z(My) / 1e3:7.3f} kN.m, reaction = {R / 1e3:7.3f} kN")
print(f"Euler-Bernoulli: -q L²/8 = {-q * L * L / 8 / 1e3:.3f} kN.m; reactions 10 q L/8 = {-10 * q * L / 8 / 1e3:.3f} kN and 2 q L/2 = {-q * L / 1e3:.3f} kN")
