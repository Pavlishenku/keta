# État tangent sauvegardé : poteau bi-articulé de 10 m (EI = 210e9 x 8e-6) comprimé à 30 % de la
# charge d'Euler. Modes autour de l'état chargé, puis flambement d'une charge additionnelle.
import math
import keta
from keta.units import GPa, kN, kg_m3

L, E, I, A, RHO = 10.0, 210 * GPa, 8e-6, 4e-3, 7850 * kg_m3
PE = math.pi ** 2 * E * I / L ** 2                      # charge d'Euler
m = keta.Model()
mat = m.materials.add(E=E, nu=0.3, rho=RHO)
sec = m.sections.props(A=A, Iy=I, Iz=50 * I, J=1e-5)
poteau = m.bars.line((0, 0, 0), (L, 0, 0), n=20, section=sec, material=mat)
nd = poteau.nodes
m.supports.add(nd[0], block="dx dy dz rx")
m.supports.add(nd[20], block="dy dz")
P0 = m.cases.add("P0")
P0.point(nd[20], fx=-0.3 * PE)                          # état : compression 0,3 PE

t = m.stability.tangent(P0)                             # tangente K + Kg(N) de l'état
print(f"N dans la barre 1 : {t.axial(poteau.bars[0]) / kN:.2f} kN (PE = {PE / kN:.2f} kN)")
w0 = m.dynamics.modal(n_modes=1).omegas[0]
w = t.modal(n_modes=1).omegas[0]
print(f"omega1 à vide {w0:.4f} rad/s, sous l'état {w:.4f} rad/s, rapport des carrés {w * w / w0 ** 2:.4f} "
      f"(1 - P/PE = 0.7000)")
P1 = m.cases.add("P1", kind="variable")
P1.point(nd[20], fx=-1 * kN)                            # charge additionnelle de 1 kN
b = t.buckling(P1)
print(f"multiplicateur de la charge additionnelle : {b.factors[0]:.2f} ((PE - P0)/P1 = {0.7 * PE / kN:.2f})")
