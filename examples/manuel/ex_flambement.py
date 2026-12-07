# Flambement et second ordre : poteau bi-articulé de 6 m (HEB 200), flambement autour de l'axe faible.
# roll = pi/2 oriente l'axe faible pour que le flambement se produise selon X (voir la remarque
# sur le repère local des barres quasi verticales).
import math
import keta
from keta.units import GPa, kN, kNm, mm

L, n, P = 6.0, 12, 100 * kN
m = keta.Model()
sec, acier = m.sections.catalog("HEB200"), m.materials.steel("S355")
nd = [m.nodes.add(0, 0, L * i / n) for i in range(n + 1)]
b = [m.bars.add(nd[i], nd[i + 1], section=sec, material=acier, roll=math.pi / 2) for i in range(n)]
m.supports.add(nd[0], block="dx dy dz rz")
m.supports.add(nd[-1], block="dx dy")
C = m.cases.add("P")
C.point(nd[-1], fz=-P)

fl = m.stability.buckling(C, n_modes=3)
print(fl)
Iz = keta.sections.catalog("HEB200").Iz
Pcr = math.pi**2 * 210 * GPa * Iz / L**2
print(f"facteurs critiques : {fl.factors.round(4).tolist()}")
print(f"Euler (axe faible) : Pcr / P = {Pcr / P:.4f}")
print(f"mode 1 : composantes du noeud à mi-hauteur = "
      f"{[round(v, 4) + 0.0 for v in fl.mode(1).displacement(nd[n // 2])]}")

# Imperfection initiale en forme de mode 1, flèche L/300, puis calcul au second ordre
mi = m.stability.imperfect(buckling=fl, mode=1, scale=L / 300)   # modèle dérivé : C y désigne le même cas
so = mi.stability.second_order(C, max_iterations=50)
u = max(abs(so.displacement(x).ux) for x in nd)
print(f"second ordre : {so.iterations} itérations, déplacement additionnel max {u / mm:.3f} mm")
amp = 1 / (1 - P / Pcr)
print(f"amplification théorique e0 / (Pcr/P - 1) = {L / 300 / (Pcr / P - 1) / mm:.3f} mm "
      f"(facteur 1 / (1 - P/Pcr) = {amp:.4f})")
Mz = max(abs(so.forces(bi).Mz).max() for bi in b)
print(f"moment maximal au second ordre : {Mz / kNm:.3f} kN.m (P e0 amp = {P * L / 300 * amp / kNm:.3f} kN.m)")
