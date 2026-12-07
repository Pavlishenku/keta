# Linear time-history analysis: force step on a cantilever with a tip mass,
# direct integration then modal superposition; combination of directions.
import math
import keta
from keta.kinds import DirectionalRule
from keta.params import CaseHistory
from keta.units import GPa, kN, mm

E, I, L, M, F = 210 * GPa, 2e-4, 3.0, 2000.0, 10 * kN
m = keta.Model()
a, b = m.nodes.add(0, 0, 0), m.nodes.add(L, 0, 0)
m.bars.add(a, b, section=m.sections.props(A=0.01, Iy=I, Iz=10 * I, J=I), material=m.materials.add(E=E, nu=0.3))
m.supports.fix(a)
m.masses.add(b, M)
P = m.cases.add("F", kind="variable")
P.point(b, fz=F)
k = 3 * E * I / L**3
T = 2 * math.pi * math.sqrt(M / k)
dt, n = T / 200, 400                                     # two periods
step = [CaseHistory(P, (0.0, 10 * T), (1.0, 1.0))]      # the case multiplied by 1 from t = 0
direct = m.dynamics.time_history(dt=dt, steps=n, loads=step, observe=[(b, "dz")])
modal = m.dynamics.time_history(dt=dt, steps=n, loads=step, modal=m.dynamics.modal(n_modes=1),
                                observe=[(b, "dz")])
for name, h in (("direct", direct), ("modal", modal)):
    print(f"{name}: peak = {h.displacement(b, 'dz').max() / mm:.4f} mm  (2F/k = {2 * F / k / mm:.4f} mm)")

# (the tenfold lateral inertia makes vertical bending the first mode)
# combination of two seismic directions (peak values per component)
x = [(1.0, 0.2, 0.0, 0.0, 0.0, 0.0)]
y = [(0.3, 0.8, 0.0, 0.0, 0.0, 0.0)]
for rule, name in ((DirectionalRule.SRSS, "SRSS"), (DirectionalRule.THIRTY_PERCENT, "30 %")):
    print(f"{name}:", [round(v, 4) for v in keta.dynamics.combine_directional([x, y], rule=rule)[0][:2]])
