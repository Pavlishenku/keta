# Elastica: mast fixed at its foot, free at its top, compressed beyond its critical load.
import math
import keta
from keta.kinds import CaseKind
from keta.units import GPa

E, a, L, n = 210 * GPa, 0.02, 2.5, 80          # steel, square section a x a, height, number of bars
EI = E * a**4 / 12
Fcr = math.pi**2 * EI / (4 * L**2)

def integrals(p: float) -> tuple[float, float]:
    """Complete elliptic integrals K(p) and E(p) (arithmetic-geometric mean)."""
    x, y, s, power = 1.0, math.sqrt(1 - p * p), p * p / 2, 1.0
    while x - y > 1e-15:
        c = (x - y) / 2
        x, y = (x + y) / 2, math.sqrt(x * y)
        s += power * c * c
        power *= 2
    K = math.pi / (2 * x)
    return K, K * (1 - s)

m = keta.Model()
sec = m.sections.props(A=a * a, Iy=a**4 / 12, Iz=a**4 / 12, J=0.141 * a**4)
steel = m.materials.add(E=E, nu=0.3)
mast = m.bars.line((0, 0, 0), (0, 0, L), n, section=sec, material=steel)
nd = mast.nodes
m.supports.fix(nd[0])
for x in nd[1:]:
    m.supports.add(x, block="dy rx rz")                      # bending in the XZ plane
shape = {x: (1 - math.cos(math.pi * i / (2 * n)), 0, 0, 0, 0, 0) for i, x in enumerate(nd)}   # mode 1
unit = m.cases.add("unit load", kind=CaseKind.VARIABLE)      # for the buckling analysis
unit.point(nd[-1], fz=-1.0)
Fk = m.stability.buckling(unit, n_modes=1).factors[0]
print(f"critical load: keta {Fk:.2f} N, pi2 EI / 4 L2 = {Fcr:.2f} N")
print("angle  F / Fcr   angle keta    dX keta   dX exact    dZ keta   dZ exact")
diffs = []
for alpha in (30, 60, 90, 120):                              # target angle of the top [degrees]
    p = math.sin(math.radians(alpha) / 2)
    K, Ep = integrals(p)
    k = K / L                                                # k L = K(p), with k = sqrt(F / EI)
    F = EI * k * k
    mi = m.stability.imperfect(shape=shape, scale=L * 1e-5)  # derived model; trigger: L / 100 000 at the top
    compression = mi.cases.add("compression", kind=CaseKind.VARIABLE)
    compression.point(nd[-1], fz=-F)                         # the nodes of m stay valid in mi
    ux, _, uz, _, ry, _ = mi.stability.nonlinear(compression, substeps=50, max_iterations=200).displacement(nd[-1])
    dX, dZ = 2 * p / k, 2 * Ep / k - 2 * L
    print(f"{alpha:4d} °  {F / Fcr:7.4f}  {math.degrees(ry):8.3f} °  {ux:8.4f} m  {dX:8.4f} m  "
          f"{uz:8.4f} m  {dZ:8.4f} m")
    diffs += [abs(math.degrees(ry) / alpha - 1), abs(ux / dX - 1), abs(uz / dZ - 1)]
print(f"maximum relative difference: {100 * max(diffs):.3f} %")
assert max(diffs) < 1e-3
