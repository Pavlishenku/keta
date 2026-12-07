# Recherche de forme : poutre bi-appuyée de 20 m (20 kN/m) tenue à mi-portée par un hauban à 45° ;
# longueur à vide du hauban qui annule la flèche à mi-portée (effort vertical 5 q L / 8), puis la même
# chose par le défaut de longueur d'un étai.
import math
import keta
from keta.params import Target
from keta.units import kN_m

m = keta.Model()
mat = m.materials.add(E=2e11, nu=0.3, rho=0.0)
tablier = m.sections.props(A=0.01, Iy=0.04, Iz=0.04, J=0.01)            # EA = 2e9 N
poutre = m.bars.line((0, 0, 0), (20, 0, 0), n=20, section=tablier, material=mat)
n = poutre.nodes
q = m.cases.add("q", kind="permanent")
q.udl(poutre.bars, wz=-20 * kN_m)
m.supports.add(n[0], block="dx dy dz rx")
m.supports.add(n[20], block="dy dz rx")
pylone = m.nodes.add(0, 0, 10)
m.supports.fix(pylone)
hauban = m.cables.add(pylone, n[10], ea=1e8, w=0.0, h=1e5)              # longueur à vide : l'inconnue

r = m.cables.tune(q, unknowns=[hauban], targets=[Target(n[10], "dz", 0.0)], tol=1e-10)
F = 5 * 2e4 * 20 / 8
H = F / (1 + F / 2e9)
print(f"L0 du hauban {r.x[0]:.6f} m en {r.iterations} itérations ; flèche à mi-portée "
      f"{r.displacement[n[10]].uz * 1e3:.2e} mm")
print(f"à la main : effort vertical 5qL/8 = {F / 1e3:.1f} kN, tension {math.hypot(H, F) / 1e3:.2f} kN")
