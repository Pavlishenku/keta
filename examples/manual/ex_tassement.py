# Imposed support displacement: continuous beam on three supports, settlement of 10 mm of the central support.
import keta
from keta.units import mm

L, EI, d = 6.0, 30e9 * 4.0e-3, -10 * mm
m = keta.Model()
sec = m.sections.props(A=0.2, Iy=4.0e-3, Iz=1e-3, J=1e-3)
beam = m.bars.line((0, 0, 0), (2 * L, 0, 0), n=2, section=sec, material=m.materials.add(E=30e9, nu=0.2))
n, b = beam.nodes, beam.bars
m.supports.add(n[0], block="dx dy dz rx")
m.supports.add(n[1], block="dy dz")
m.supports.add(n[2], block="dy dz")
S = m.cases.add("settlement", kind="settlement")
S.support_displacement(n[1], dz=d)
case_ = m.analyze()[S]
M = case_.forces(b[0]).at(xi=1.0).My
R = case_.reactions[n[1]].fz
print(f"imposed displacement: {case_.displacement(n[1]).uz * 1e3:.3f} mm")
print(f"moment over the central support: {M / 1e3:.3f} kN.m (-3 EI |d| / L² = {-3 * EI * -d / L**2 / 1e3:.3f} kN.m, bottom fibre in tension)")
print(f"reaction of the central support: {R / 1e3:.3f} kN (-6 EI |d| / L³ = {-6 * EI * -d / L**3 / 1e3:.3f} kN)")
