# Analyse spectrale : portique de 3 niveaux à planchers rigides, spectre de calcul
# horizontal de type EN 1998-1 (construit en Python), combinaisons SRSS et CQC.
import keta
from keta.kinds import SpectrumRule
from keta.params import Damping
from keta.units import GPa, kN, mm, t

def spectre_ec8(ag: float, S: float = 1.2, TB: float = 0.15, TC: float = 0.5, TD: float = 2.0, q: float = 1.5,
                beta: float = 0.2) -> list[tuple[float, float]]:
    """Spectre de calcul (m/s2) tabulé entre 0 et 4 s."""
    pts = []
    for i in range(401):
        T = 0.01 * i
        if T <= TB:
            sa = ag * S * (2 / 3 + T / TB * (2.5 / q - 2 / 3))
        elif T <= TC:
            sa = ag * S * 2.5 / q
        elif T <= TD:
            sa = max(ag * S * 2.5 / q * TC / T, beta * ag)
        else:
            sa = max(ag * S * 2.5 / q * TC * TD / T**2, beta * ag)
        pts.append((T, sa))
    return pts

m = keta.Model()
beton = m.materials.add(E=30 * GPa, nu=0.2)                    # sans masse : elle est portée par les planchers
pot = m.sections.rect(0.4, 0.4)
pts = [[m.nodes.add(x, 0, 3.0 * k) for x in (0.0, 6.0)] for k in range(4)]
for k in range(3):
    for j in range(2):
        m.bars.add(pts[k][j], pts[k + 1][j], section=pot, material=beton)
for j in range(2):
    m.supports.fix(pts[0][j])
for k in range(1, 4):
    m.links.rigid(pts[k][0], [pts[k][1]], block="dx")          # plancher
    for j in range(2):
        m.supports.add(pts[k][j], block="dy rx ry rz")         # portique plan XZ, poutres infiniment raides
        m.masses.add(pts[k][j], 30 * t)

mo = m.dynamics.modal(n_modes=3)
print("périodes [s] :", mo.periods.round(4).tolist())
sp = spectre_ec8(ag=2.0)
for regle in (SpectrumRule.SRSS, SpectrumRule.CQC):
    r = m.dynamics.response_spectrum(sp, direction="dx", damping=Damping(zeta=0.05), rule=regle, n_modes=3)
    print(f"{regle.name:4} : effort tranchant à la base {r.base_shear / kN:8.2f} kN, "
          f"déplacement en tête {r.displacement(pts[3][0]).ux / mm:7.3f} mm")
print("efforts tranchants modaux [kN] :", (r.modal_base_shear / kN).round(2).tolist())
print("masses effectives [t] :", (r.effective_mass / t).round(3).tolist(), "/", round(r.total_mass / t, 3))
