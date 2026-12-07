# Offsets specific to each end, translation and torsion releases.
import keta

def z(x: float) -> float:
    return 0.0 if abs(x) < 1e-9 else x

# 1) 6 m cantilever whose axis is raised by 0.4 m at both ends: H in the line of the nodes
L, e, H = 6.0, 0.4, 100e3
m = keta.Model()
a, b = m.nodes.add(0, 0, 0), m.nodes.add(L, 0, 0)
sec = m.sections.props(A=0.3, Iy=0.01, Iz=0.05, J=0.01)
mat = m.materials.add(E=30e9, nu=0.2)
beam = m.bars.add(a, b, section=sec, material=mat)
m.bars.eccentricity(beam, origin=(0, 0, e), end=(0, 0, e))
m.supports.fix(a)
F = m.cases.add("H", kind="variable")
F.point(b, fx=H)
state = m.analyze()[F]
ux = state.displacement(b).ux
print(f"ux(B) = {ux * 1e3:.4f} mm  (H L/EA + H e2 L/EI = {(H * L / (30e9 * 0.3) + H * e * e * L / (30e9 * 0.01)) * 1e3:.4f} mm)")
print(f"My in the bar = {state.forces(beam).at(xi=0.5).My / 1e3:.2f} kN.m  (H e = {H * e / 1e3:.2f})")

# 2) same cantilever, only the end is raised: the bar is inclined
m.bars.eccentricity(beam, end=(0, 0, e))
state = m.analyze()[F]
print(f"clamping moment = {z(state.reactions[a].my):.2f} N.m, "
      f"moment at the bar end = {state.forces(beam).at(xi=1.0).My / 1e3:.2f} kN.m")

# 3) two aligned bars clamped at both ends; the first one released in dx and rx at its end
m = keta.Model()
s, concrete = m.sections.rect(b=0.3, h=0.5), m.materials.concrete()
line = m.bars.line((0, 0, 0), (10, 0, 0), 2, section=s, material=concrete)
n, b1 = line.nodes, line.bars[0]
m.supports.fix(n[0]); m.supports.fix(n[2])
m.bars.release(b1, end="dx rx")
F = m.cases.add("F", kind="variable")
F.point(n[1], fx=10e3, mx=2e3)
for nd, r in m.analyze()[F].reactions.items():
    print(f"node {nd.id}: Fx = {z(r.fx) / 1e3:7.2f} kN, Mx = {z(r.mx) / 1e3:6.2f} kN.m")
