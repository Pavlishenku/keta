# Rigid and elastic supports: continuous beam of 2 x 8 m, elastic central support.
import keta

L, q, ks = 8.0, -30e3, 20e6          # span [m], load [N/m], stiffness [N/m]
m = keta.Model()
n = [m.nodes.add(L * i, 0.0, 0.0) for i in range(3)]
sec = m.sections.props(A=0.05, Iy=2.0e-3, Iz=1.0e-3, J=1.0e-3)   # rigid in shear
mat = m.materials.add(E=30e9, nu=0.2)
b = [m.bars.add(n[i], n[i + 1], section=sec, material=mat) for i in range(2)]

m.supports.add(n[0], block="dx dy dz rx")                 # pinned support (rotations ry, rz free)
m.supports.add(n[1], block="dy", springs={"dz": ks})      # elastic vertical support
m.supports.add(n[2], block="dy dz")                       # sliding support
Q = m.cases.add("q", kind="variable")
Q.udl(b, wz=q)                                            # both bars

state = m.analyze()[Q]
for nd, R in state.reactions.items():
    print(f"node {nd.id}: Fz = {R.fz / 1e3:9.3f} kN")
w1 = state.displacement(n[1]).uz
print(f"settlement of the elastic support: {w1 * 1e3:.3f} mm")

# Check (closed form): R1 = (5 q (2L)^4 / 384 EI) / (1/ks + (2L)^3 / 48 EI)
EI, Lt = 30e9 * 2.0e-3, 2 * L
R1 = (5 * -q * Lt**4 / (384 * EI)) / (1 / ks + Lt**3 / (48 * EI))
print(f"expected reaction: {R1 / 1e3:.3f} kN")
assert abs(state.reactions[n[1]].fz - R1) < 1e-8 * R1
assert abs(w1 + R1 / ks) < 1e-12
