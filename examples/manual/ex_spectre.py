# Response spectrum analysis: 3-storey frame with rigid floors, horizontal design
# spectrum of the EN 1998-1 type (built in Python), SRSS and CQC combinations.
import keta
from keta.kinds import SpectrumRule
from keta.params import Damping
from keta.units import GPa, kN, mm, t

def ec8_spectrum(ag: float, S: float = 1.2, TB: float = 0.15, TC: float = 0.5, TD: float = 2.0, q: float = 1.5,
                 beta: float = 0.2) -> list[tuple[float, float]]:
    """Design spectrum (m/s2) tabulated between 0 and 4 s."""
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
concrete = m.materials.add(E=30 * GPa, nu=0.2)                 # massless: the mass is carried by the floors
col = m.sections.rect(0.4, 0.4)
pts = [[m.nodes.add(x, 0, 3.0 * k) for x in (0.0, 6.0)] for k in range(4)]
for k in range(3):
    for j in range(2):
        m.bars.add(pts[k][j], pts[k + 1][j], section=col, material=concrete)
for j in range(2):
    m.supports.fix(pts[0][j])
for k in range(1, 4):
    m.links.rigid(pts[k][0], [pts[k][1]], block="dx")          # floor
    for j in range(2):
        m.supports.add(pts[k][j], block="dy rx ry rz")         # plane frame XZ, infinitely stiff beams
        m.masses.add(pts[k][j], 30 * t)

mo = m.dynamics.modal(n_modes=3)
print("periods [s]:", mo.periods.round(4).tolist())
sp = ec8_spectrum(ag=2.0)
for rule in (SpectrumRule.SRSS, SpectrumRule.CQC):
    r = m.dynamics.response_spectrum(sp, direction="dx", damping=Damping(zeta=0.05), rule=rule, n_modes=3)
    print(f"{rule.name:4}: base shear {r.base_shear / kN:8.2f} kN, "
          f"top displacement {r.displacement(pts[3][0]).ux / mm:7.3f} mm")
print("modal base shears [kN]:", (r.modal_base_shear / kN).round(2).tolist())
print("effective masses [t]:", (r.effective_mass / t).round(3).tolist(), "/", round(r.total_mass / t, 3))
