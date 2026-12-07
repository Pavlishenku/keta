# Passerelle sous l'action des piétons (guide Sétra/AFGC 2006, exemple A.5.1.1.1) : poutre
# mixte bi-appuyée de 38,85 m, EI = 210e9 x 0,0292, 1456 kg/m, 2,50 m de large, xi = 0,6 %,
# classe III (foule peu dense). Accélération à la résonance du premier mode vertical.
import math
import keta
from keta.kinds import Direction, FootbridgeClass
from keta.params import Damping
from keta.units import GPa

L, LARGEUR, XI = 38.85, 2.5, 0.006
mu = 1456.0 + keta.footbridge.pedestrian_mass(0.5) * LARGEUR   # tablier + piétons de la classe III
m = keta.Model()
mat = m.materials.add(E=210 * GPa, nu=0.3, rho=mu / 100.0)
sec = m.sections.props(A=100.0, Iy=0.0292, Iz=50.0, J=50.0)    # A fictive : inertie de rotation négligeable
nd = m.bars.line((0, 0, 0), (L, 0, 0), n=20, section=sec, material=mat).nodes
m.supports.add(nd[0], block="dx dy dz rx")
m.supports.add(nd[20], block="dy dz rx")

modes = m.dynamics.modal(n_modes=4)
f1 = modes.frequencies[0]
plage = keta.footbridge.frequency_range(f1, direction=Direction.VERTICAL)
print(f"f1 = {f1:.3f} Hz, plage de fréquence {plage}, "
      f"cas de charge {keta.footbridge.load_cases(FootbridgeClass.III, plage)}")
s = keta.footbridge.surface_load(FootbridgeClass.III, 1, direction=Direction.VERTICAL, f=f1, xi=XI,
                                 area=L * LARGEUR)
print(f"N = {s.pedestrians:.1f} piétons, n_eq = {s.equivalent:.2f}, psi = {s.psi:.2f}, "
      f"charge {s.amplitude:.2f} N/m2")
q = s.amplitude * LARGEUR                                      # charge linéique (N/m)
P = m.cases.add("piétons", kind="variable")
m.dynamics.pedestrian_load(modes, 1, q=q, case=P)              # signe de la déformée du mode 1
h = m.dynamics.harmonic(P, frequencies=[f1], damping=Damping(zeta=XI))
acc = (2 * math.pi * f1) ** 2 * h.amplitude(nd[10], "dz")[0]
print(f"accélération à mi-portée : {acc:.3f} m/s2 (forme fermée {4 / math.pi * q / mu / (2 * XI):.3f}), "
      f"plage de confort {keta.footbridge.comfort_range(acc)}")
