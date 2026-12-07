# Déplacement imposé d'appui : poutre continue à trois appuis, tassement de 10 mm de l'appui central.
import keta
from keta.units import mm

L, EI, d = 6.0, 30e9 * 4.0e-3, -10 * mm
m = keta.Model()
sec = m.sections.props(A=0.2, Iy=4.0e-3, Iz=1e-3, J=1e-3)
poutre = m.bars.line((0, 0, 0), (2 * L, 0, 0), n=2, section=sec, material=m.materials.add(E=30e9, nu=0.2))
n, b = poutre.nodes, poutre.bars
m.supports.add(n[0], block="dx dy dz rx")
m.supports.add(n[1], block="dy dz")
m.supports.add(n[2], block="dy dz")
T = m.cases.add("tassement", kind="settlement")
T.support_displacement(n[1], dz=d)
cas = m.analyze()[T]
M = cas.forces(b[0]).at(xi=1.0).My
R = cas.reactions[n[1]].fz
print(f"déplacement imposé : {cas.displacement(n[1]).uz * 1e3:.3f} mm")
print(f"moment sur appui central : {M / 1e3:.3f} kN.m (-3 EI |d| / L² = {-3 * EI * -d / L**2 / 1e3:.3f} kN.m, fibre inférieure tendue)")
print(f"réaction de l'appui central : {R / 1e3:.3f} kN (-6 EI |d| / L³ = {-6 * EI * -d / L**3 / 1e3:.3f} kN)")
