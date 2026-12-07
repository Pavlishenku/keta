# Staged construction without creep: beam of 2 x 6 m cast on a central prop, then the prop is removed;
# activations, addition and removal of a support, accumulation of the states.
import keta
from keta.params import Phase, PhaseSupport
from keta.units import kN_m

L, q = 6.0, -25 * kN_m
m = keta.Model()
mat = m.materials.add(E=30e9, nu=0.2, rho=0.0)       # no time-dependent law: elastic staging
sec = m.sections.props(A=0.3, Iy=6.4e-3, Iz=2e-3, J=2e-3)
beam = m.bars.line((0, 0, 0), (2 * L, 0, 0), n=4, section=sec, material=mat)
n, b = beam.nodes, beam.bars
m.supports.add(n[0], block="dx dy dz rx")
m.supports.add(n[4], block="dy dz")
G = m.cases.add("fresh concrete", kind="permanent")
G.udl(b, wz=q)                                       # weight of the fresh concrete

r = m.construction.phased([
    Phase(0, name="propping", activate=tuple(b), add_supports=(PhaseSupport(n[2], block="dy dz"),)),
    Phase(1, name="casting", cases=(G,)),
    Phase(28, name="prop removal", remove_supports=(n[2],)),
])
for p in r:
    M = p.forces(b[1]).at(xi=1.0).My                 # section at mid-length
    R = p.reactions[n[0]].fz                         # end support
    dM = p.increment_forces(b[1]).at(xi=1.0).My
    print(f"{p.name:13}: M(mid) = {M / 1e3:8.2f} kN.m (increment {dM / 1e3:8.2f}), "
          f"end reaction = {R / 1e3:7.2f} kN, deflection = {p.displacement(n[2]).uz * 1e3:7.3f} mm")
print(f"on the prop (2 spans of 6 m): M = -q L²/8 = {-q * L * L / 8 / 1e3:.2f} kN.m, R = 3 q L/8 = {-3 * q * L / 8 / 1e3:.2f} kN")
print(f"after prop removal (12 m):   M = q (2L)²/8 = {q * (2 * L)**2 / 8 / 1e3:.2f} kN.m, R = q L = {-q * L / 1e3:.2f} kN")
