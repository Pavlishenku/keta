# Élastica : mât encastré en pied, libre en tête, comprimé au-delà de sa charge critique.
import math
import keta
from keta.kinds import CaseKind
from keta.units import GPa

E, a, L, n = 210 * GPa, 0.02, 2.5, 80          # acier, section carrée a x a, hauteur, nombre de barres
EI = E * a**4 / 12
Fcr = math.pi**2 * EI / (4 * L**2)

def integrales(p: float) -> tuple[float, float]:
    """Intégrales elliptiques complètes K(p) et E(p) (moyenne arithmético-géométrique)."""
    x, y, s, puissance = 1.0, math.sqrt(1 - p * p), p * p / 2, 1.0
    while x - y > 1e-15:
        c = (x - y) / 2
        x, y = (x + y) / 2, math.sqrt(x * y)
        s += puissance * c * c
        puissance *= 2
    K = math.pi / (2 * x)
    return K, K * (1 - s)

m = keta.Model()
sec = m.sections.props(A=a * a, Iy=a**4 / 12, Iz=a**4 / 12, J=0.141 * a**4)
acier = m.materials.add(E=E, nu=0.3)
mat = m.bars.line((0, 0, 0), (0, 0, L), n, section=sec, material=acier)
nd = mat.nodes
m.supports.fix(nd[0])
for x in nd[1:]:
    m.supports.add(x, block="dy rx rz")                      # flexion dans le plan XZ
forme = {x: (1 - math.cos(math.pi * i / (2 * n)), 0, 0, 0, 0, 0) for i, x in enumerate(nd)}   # mode 1
unite = m.cases.add("charge unité", kind=CaseKind.VARIABLE)  # pour le flambement
unite.point(nd[-1], fz=-1.0)
Fk = m.stability.buckling(unite, n_modes=1).factors[0]
print(f"charge critique : keta {Fk:.2f} N, pi2 EI / 4 L2 = {Fcr:.2f} N")
print("angle  F / Fcr   angle keta    dX keta   dX exact    dZ keta   dZ exact")
ecarts = []
for alpha in (30, 60, 90, 120):                              # angle visé de la tête [degrés]
    p = math.sin(math.radians(alpha) / 2)
    K, Ep = integrales(p)
    k = K / L                                                # k L = K(p), avec k = sqrt(F / EI)
    F = EI * k * k
    mi = m.stability.imperfect(shape=forme, scale=L * 1e-5)  # modèle dérivé ; amorce : L / 100 000 en tête
    compression = mi.cases.add("compression", kind=CaseKind.VARIABLE)
    compression.point(nd[-1], fz=-F)                         # les nœuds de m restent valables dans mi
    ux, _, uz, _, ry, _ = mi.stability.nonlinear(compression, substeps=50, max_iterations=200).displacement(nd[-1])
    dX, dZ = 2 * p / k, 2 * Ep / k - 2 * L
    print(f"{alpha:4d} °  {F / Fcr:7.4f}  {math.degrees(ry):8.3f} °  {ux:8.4f} m  {dX:8.4f} m  "
          f"{uz:8.4f} m  {dZ:8.4f} m")
    ecarts += [abs(math.degrees(ry) / alpha - 1), abs(ux / dX - 1), abs(uz / dZ - 1)]
print(f"écart relatif maximal : {100 * max(ecarts):.3f} %")
assert max(ecarts) < 1e-3
