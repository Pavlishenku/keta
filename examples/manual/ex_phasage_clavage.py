# Staged construction: two precast spans of 20 m placed as simply supported, then made continuous
# by a closure over the central support; creep redistribution of the support moment.
import math
import keta
from keta.params import CourbonCreepLaw, Creep, Hinge, Phase

L, q, E = 20.0, -50e3, 35e9
m = keta.Model()
concrete = m.materials.add(E=E, nu=0.2, rho=0.0)
m.materials.creep_law(concrete, CourbonCreepLaw(E=E))   # non-ageing creep, phi(inf) = 2
sec = m.sections.props(A=0.8, Iy=0.25, Iz=0.1, J=0.1)       # rigid in shear
beam = m.bars.line((0, 0, 0), (2 * L, 0, 0), n=8, section=sec, material=concrete)
n, b = beam.nodes, beam.bars
m.supports.add(n[0], block="dx dy dz rx")
m.supports.add(n[4], block="dy dz")
m.supports.add(n[8], block="dy dz")
G = m.cases.add("permanent", kind="permanent")
G.udl(b, wz=q)                                     # self-weight + superimposed dead loads

hinge = Hinge(b[3], end=2, dofs="ry")              # at the end of bar 4: over the central support
phases = [
    Phase(20, name="placing", place_hinges=(hinge,)),
    Phase(28, name="loading", cases=(G,)),
    Phase(60, name="closure", close_hinges=(hinge,)),
    Phase(393, name="1 year"),
    Phase(28 + 30 * 365, name="30 years"),
]
r = m.construction.phased(phases, creep=Creep(along_bar=True, substeps_per_decade=32))
print("stages:", r.names)
for p in r:
    Ma = p.forces(b[3]).at(xi=1.0).My + 0.0      # moment at the end of the bar over the support
    print(f"{p.name:11} t = {p.time:6.0f} days: M(support) = {abs(Ma) / 1e3:8.2f} kN.m, "
          f"midspan deflection = {p.displacement(n[2]).uz * 1e3:8.3f} mm")
r0 = m.construction.phased(phases)               # default options: creep at mid-bar
print(f"default options, 30 years: M(support) = {r0[5].forces(b[3]).at(xi=1.0).My / 1e3:.2f} kN.m")

# Check: non-ageing law, exact limit M = Mc (phi(inf) - phi(t1 - t0)) / (1 + phi(inf))
def phi(d: float) -> float:
    return 2 * (1 - math.exp(-0.006 * d))
Mc = -q * L * L / 8                              # moment of the beam cast continuous
M30 = Mc * (phi(30 * 365) - phi(60 - 28)) / (1 + phi(30 * 365))
print(f"beam cast continuous: Mc = {Mc / 1e3:.2f} kN.m; limit by creep: {M30 / 1e3:.2f} kN.m")
