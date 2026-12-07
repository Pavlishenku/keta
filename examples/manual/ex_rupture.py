# Accidental rupture: continuous beam of 2 x 10 m (concrete, 0.4 x 0.8 m) supported at its middle by
# a prop; the prop is cut at t = 0 from the equilibrium under 20 kN/m. Midspan deflection.
import keta
from keta.kinds import BarKind
from keta.params import CaseHistory
from keta.units import GPa, kN_m, kg_m3, mm

m = keta.Model()
mat = m.materials.add(E=35 * GPa, nu=0.2, rho=2500 * kg_m3)
beam = m.bars.line((0, 0, 0), (20.0, 0, 0), n=20, section=m.sections.rect(0.4, 0.8), material=mat)
nd = beam.nodes
ground = m.nodes.add(10.0, 0, -5.0)
prop = m.bars.add(ground, nd[10], section=m.sections.rect(0.3, 0.3), material=mat, kind=BarKind.TRUSS)
m.supports.add(nd[0], block="dx dy dz rx")
m.supports.add(nd[20], block="dy dz rx")
m.supports.fix(ground)
Q = m.cases.add("Q", kind="variable")
Q.udl(beam.bars, wz=-20 * kN_m)

T1 = 1 / m.dynamics.modal(n_modes=1).frequencies[0]       # period of the intact beam
h = m.dynamics.rupture_history(dt=T1 / 200, steps=1600, rupture_step=0, bars=[prop],
                               loads=[CaseHistory(Q, (0.0, 1e9), (1.0, 1.0))], observe=[(nd[10], "dz")])
w0, w1 = h.extra["static_intact"][(nd[10], "dz")], h.extra["static_severed"][(nd[10], "dz")]
peak = h.displacement(nd[10], "dz").min()
print(f"static deflection with the prop {w0 / mm:.3f} mm, without the prop {w1 / mm:.3f} mm")
print(f"maximum deflection after rupture {peak / mm:.3f} mm: dynamic factor {(peak - w0) / (w1 - w0):.3f}")
