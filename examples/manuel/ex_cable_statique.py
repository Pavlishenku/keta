# Câble de précontrainte dans un cas de charge statique : tracé parabolique exact, poutre isostatique.
import keta
from keta.params import Friction, Tendon, TendonSegment

L, P, f = 20.0, 2e6, 0.5
m = keta.Model()
poutre = m.bars.line((0, 0, 0), (L, 0, 0), n=8, section=m.sections.rect(0.6, 1.2), material=m.materials.concrete())
nd, b = poutre.nodes, poutre.bars
m.supports.add(nd[0], block="dx dy dz rx rz")
m.supports.add(nd[-1], block="dy dz rz")
# e(s) = -4 f s (L - s) / L2 : un seul segment cubique (c0, c1, c2, c3)
cable = m.tendons.add(b, Tendon(P0=P, segments=(TendonSegment(0.0, L, cz=(0.0, -4 * f / L, 4 * f / L**2)),),
                                friction=Friction(mu=0.0, k=0.0, slip=0.0)))
Pr = m.cases.add("précontrainte", kind="permanent")
print("charges équivalentes ajoutées :", Pr.tendon(cable))
c = m.analyze()[Pr]
mi = c.forces(b[3]).at(xi=1.0)
print(f"mi-portée : N = {mi.N / 1e3:.1f} kN, My = {mi.My / 1e3:.1f} kN.m (P f = {P * f / 1e3:.1f})")
print(f"réaction verticale en A = {abs(c.reactions[nd[0]].fz):.3f} N (isostatique : 0)")
