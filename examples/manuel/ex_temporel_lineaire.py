# Analyse temporelle linéaire : échelon de force sur une console à masse de tête,
# intégration directe puis superposition modale ; combinaison de directions.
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
dt, n = T / 200, 400                                     # deux périodes
echelon = [CaseHistory(P, (0.0, 10 * T), (1.0, 1.0))]   # le cas multiplié par 1 dès t = 0
direct = m.dynamics.time_history(dt=dt, steps=n, loads=echelon, observe=[(b, "dz")])
modal = m.dynamics.time_history(dt=dt, steps=n, loads=echelon, modal=m.dynamics.modal(n_modes=1),
                                observe=[(b, "dz")])
for nom, h in (("directe", direct), ("modale ", modal)):
    print(f"{nom} : pic = {h.displacement(b, 'dz').max() / mm:.4f} mm  (2F/k = {2 * F / k / mm:.4f} mm)")

# (l'inertie latérale décuplée fait du premier mode la flexion verticale)
# combinaison de deux directions sismiques (valeurs de pointe par composante)
x = [(1.0, 0.2, 0.0, 0.0, 0.0, 0.0)]
y = [(0.3, 0.8, 0.0, 0.0, 0.0, 0.0)]
for regle, nom in ((DirectionalRule.SRSS, "SRSS"), (DirectionalRule.THIRTY_PERCENT, "30 %")):
    print(f"{nom} :", [round(v, 4) for v in keta.dynamics.combine_directional([x, y], rule=regle)[0][:2]])
