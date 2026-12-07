# Phasage sans fluage : poutre de 2 x 6 m coulée sur un étai central, puis décintrée ;
# activations, ajout et retrait d'appui, cumul des états.
import keta
from keta.params import Phase, PhaseSupport
from keta.units import kN_m

L, q = 6.0, -25 * kN_m
m = keta.Model()
mat = m.materials.add(E=30e9, nu=0.2, rho=0.0)       # pas de loi différée : phasage élastique
sec = m.sections.props(A=0.3, Iy=6.4e-3, Iz=2e-3, J=2e-3)
poutre = m.bars.line((0, 0, 0), (2 * L, 0, 0), n=4, section=sec, material=mat)
n, b = poutre.nodes, poutre.bars
m.supports.add(n[0], block="dx dy dz rx")
m.supports.add(n[4], block="dy dz")
G = m.cases.add("béton frais", kind="permanent")
G.udl(b, wz=q)                                       # poids du béton frais

r = m.construction.phased([
    Phase(0, name="étaiement", activate=tuple(b), add_supports=(PhaseSupport(n[2], block="dy dz"),)),
    Phase(1, name="coulage", cases=(G,)),
    Phase(28, name="décintrement", remove_supports=(n[2],)),
])
for p in r:
    M = p.forces(b[1]).at(xi=1.0).My                 # section à mi-longueur
    R = p.reactions[n[0]].fz                         # appui d'extrémité
    dM = p.increment_forces(b[1]).at(xi=1.0).My
    print(f"{p.name:13} : M(milieu) = {M / 1e3:8.2f} kN.m (incrément {dM / 1e3:8.2f}), "
          f"réaction en rive = {R / 1e3:7.2f} kN, flèche = {p.displacement(n[2]).uz * 1e3:7.3f} mm")
print(f"sur étai (2 travées de 6 m) : M = -q L²/8 = {-q * L * L / 8 / 1e3:.2f} kN.m, R = 3 q L/8 = {-3 * q * L / 8 / 1e3:.2f} kN")
print(f"après décintrement (12 m)   : M = q (2L)²/8 = {q * (2 * L)**2 / 8 / 1e3:.2f} kN.m, R = q L = {-q * L / 1e3:.2f} kN")
