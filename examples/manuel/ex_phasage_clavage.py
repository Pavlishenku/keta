# Phasage : deux travées préfabriquées de 20 m posées isostatiques, puis clavées
# sur l'appui central ; redistribution par fluage du moment sur appui.
import math
import keta
from keta.params import CourbonCreepLaw, Creep, Hinge, Phase

L, q, E = 20.0, -50e3, 35e9
m = keta.Model()
beton = m.materials.add(E=E, nu=0.2, rho=0.0)
m.materials.creep_law(beton, CourbonCreepLaw(E=E))   # fluage non vieillissant, phi(inf) = 2
sec = m.sections.props(A=0.8, Iy=0.25, Iz=0.1, J=0.1)       # rigide à l'effort tranchant
poutre = m.bars.line((0, 0, 0), (2 * L, 0, 0), n=8, section=sec, material=beton)
n, b = poutre.nodes, poutre.bars
m.supports.add(n[0], block="dx dy dz rx")
m.supports.add(n[4], block="dy dz")
m.supports.add(n[8], block="dy dz")
G = m.cases.add("permanent", kind="permanent")
G.udl(b, wz=q)                                     # poids propre + superstructures

rotule = Hinge(b[3], end=2, dofs="ry")             # au bout de la barre 4 : sur l'appui central
phases = [
    Phase(20, name="pose", place_hinges=(rotule,)),
    Phase(28, name="chargement", cases=(G,)),
    Phase(60, name="clavage", close_hinges=(rotule,)),
    Phase(393, name="1 an"),
    Phase(28 + 30 * 365, name="30 ans"),
]
r = m.construction.phased(phases, creep=Creep(along_bar=True, substeps_per_decade=32))
print("phases :", r.names)
for p in r:
    Ma = p.forces(b[3]).at(xi=1.0).My + 0.0      # moment à l'extrémité de la barre sur appui
    print(f"{p.name:11} t = {p.time:6.0f} j : M(appui) = {abs(Ma) / 1e3:8.2f} kN.m, "
          f"flèche à mi-travée = {p.displacement(n[2]).uz * 1e3:8.3f} mm")
r0 = m.construction.phased(phases)               # options par défaut : fluage à mi-barre
print(f"options par défaut, 30 ans : M(appui) = {r0[5].forces(b[3]).at(xi=1.0).My / 1e3:.2f} kN.m")

# Contrôle : loi non vieillissante, limite exacte M = Mc (phi(inf) - phi(t1 - t0)) / (1 + phi(inf))
def phi(d: float) -> float:
    return 2 * (1 - math.exp(-0.006 * d))
Mc = -q * L * L / 8                              # moment de la poutre coulée continue
M30 = Mc * (phi(30 * 365) - phi(60 - 28)) / (1 + phi(30 * 365))
print(f"poutre coulée continue : Mc = {Mc / 1e3:.2f} kN.m ; limite par fluage : {M30 / 1e3:.2f} kN.m")
