# Saved tangent state: pinned-pinned column of 10 m (EI = 210e9 x 8e-6) compressed to 30 % of the
# Euler load. Modes about the loaded state, then buckling of an additional load.
import math
import keta
from keta.units import GPa, kN, kg_m3

L, E, I, A, RHO = 10.0, 210 * GPa, 8e-6, 4e-3, 7850 * kg_m3
PE = math.pi ** 2 * E * I / L ** 2                      # Euler load
m = keta.Model()
mat = m.materials.add(E=E, nu=0.3, rho=RHO)
sec = m.sections.props(A=A, Iy=I, Iz=50 * I, J=1e-5)
column = m.bars.line((0, 0, 0), (L, 0, 0), n=20, section=sec, material=mat)
nd = column.nodes
m.supports.add(nd[0], block="dx dy dz rx")
m.supports.add(nd[20], block="dy dz")
P0 = m.cases.add("P0")
P0.point(nd[20], fx=-0.3 * PE)                          # state: compression 0.3 PE

t = m.stability.tangent(P0)                             # tangent K + Kg(N) of the state
print(f"N in bar 1: {t.axial(column.bars[0]) / kN:.2f} kN (PE = {PE / kN:.2f} kN)")
w0 = m.dynamics.modal(n_modes=1).omegas[0]
w = t.modal(n_modes=1).omegas[0]
print(f"omega1 unloaded {w0:.4f} rad/s, under the state {w:.4f} rad/s, ratio of the squares {w * w / w0 ** 2:.4f} "
      f"(1 - P/PE = 0.7000)")
P1 = m.cases.add("P1", kind="variable")
P1.point(nd[20], fx=-1 * kN)                            # additional load of 1 kN
b = t.buckling(P1)
print(f"multiplier of the additional load: {b.factors[0]:.2f} ((PE - P0)/P1 = {0.7 * PE / kN:.2f})")
