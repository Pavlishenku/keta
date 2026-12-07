# Buckling and second order: pinned-pinned column of 6 m (HEB 200), buckling about the weak axis.
# roll = pi/2 orients the weak axis so that buckling occurs along X (see the note
# on the local axes of nearly vertical bars).
import math
import keta
from keta.units import GPa, kN, kNm, mm

L, n, P = 6.0, 12, 100 * kN
m = keta.Model()
sec, steel = m.sections.catalog("HEB200"), m.materials.steel("S355")
nd = [m.nodes.add(0, 0, L * i / n) for i in range(n + 1)]
b = [m.bars.add(nd[i], nd[i + 1], section=sec, material=steel, roll=math.pi / 2) for i in range(n)]
m.supports.add(nd[0], block="dx dy dz rz")
m.supports.add(nd[-1], block="dx dy")
C = m.cases.add("P")
C.point(nd[-1], fz=-P)

bk = m.stability.buckling(C, n_modes=3)
print(bk)
Iz = keta.sections.catalog("HEB200").Iz
Pcr = math.pi**2 * 210 * GPa * Iz / L**2
print(f"critical factors: {bk.factors.round(4).tolist()}")
print(f"Euler (weak axis): Pcr / P = {Pcr / P:.4f}")
print(f"mode 1: components of the mid-height node = "
      f"{[round(v, 4) + 0.0 for v in bk.mode(1).displacement(nd[n // 2])]}")

# Initial imperfection in the shape of mode 1, amplitude L/300, then second-order analysis
mi = m.stability.imperfect(buckling=bk, mode=1, scale=L / 300)   # derived model: C denotes the same case there
so = mi.stability.second_order(C, max_iterations=50)
u = max(abs(so.displacement(x).ux) for x in nd)
print(f"second order: {so.iterations} iterations, max additional displacement {u / mm:.3f} mm")
amp = 1 / (1 - P / Pcr)
print(f"theoretical amplification e0 / (Pcr/P - 1) = {L / 300 / (Pcr / P - 1) / mm:.3f} mm "
      f"(factor 1 / (1 - P/Pcr) = {amp:.4f})")
Mz = max(abs(so.forces(bi).Mz).max() for bi in b)
print(f"maximum second-order moment: {Mz / kNm:.3f} kN.m (P e0 amp = {P * L / 300 * amp / kNm:.3f} kN.m)")
