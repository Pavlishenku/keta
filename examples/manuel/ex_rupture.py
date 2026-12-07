# Rupture accidentelle : poutre continue de 2 x 10 m (béton, 0,4 x 0,8 m) portée en son milieu par
# un étai ; l'étai est coupé à t = 0 depuis l'équilibre sous 20 kN/m. Flèche à mi-portée.
import keta
from keta.kinds import BarKind
from keta.params import CaseHistory
from keta.units import GPa, kN_m, kg_m3, mm

m = keta.Model()
mat = m.materials.add(E=35 * GPa, nu=0.2, rho=2500 * kg_m3)
poutre = m.bars.line((0, 0, 0), (20.0, 0, 0), n=20, section=m.sections.rect(0.4, 0.8), material=mat)
nd = poutre.nodes
sol = m.nodes.add(10.0, 0, -5.0)
etai = m.bars.add(sol, nd[10], section=m.sections.rect(0.3, 0.3), material=mat, kind=BarKind.TRUSS)
m.supports.add(nd[0], block="dx dy dz rx")
m.supports.add(nd[20], block="dy dz rx")
m.supports.fix(sol)
Q = m.cases.add("Q", kind="variable")
Q.udl(poutre.bars, wz=-20 * kN_m)

T1 = 1 / m.dynamics.modal(n_modes=1).frequencies[0]       # période de la poutre intacte
h = m.dynamics.rupture_history(dt=T1 / 200, steps=1600, rupture_step=0, bars=[etai],
                               loads=[CaseHistory(Q, (0.0, 1e9), (1.0, 1.0))], observe=[(nd[10], "dz")])
w0, w1 = h.extra["static_intact"][(nd[10], "dz")], h.extra["static_severed"][(nd[10], "dz")]
pic = h.displacement(nd[10], "dz").min()
print(f"flèche statique avec étai {w0 / mm:.3f} mm, sans étai {w1 / mm:.3f} mm")
print(f"flèche maximale après rupture {pic / mm:.3f} mm : facteur dynamique {(pic - w0) / (w1 - w0):.3f}")
