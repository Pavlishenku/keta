# EN 1998-1 spectrum and modes up to a cut-off frequency.
import math
import keta
from keta.kinds import SpectrumRule
from keta.params import Damping
from keta.units import kN, t

ag, S, TB, TC, TD = 2.0, 1.2, 0.15, 0.5, 2.0
spectrum = keta.ec8.spectrum(ag, S=S, TB=TB, TC=TC, TD=TD)                # elastic, 5 %
design = keta.ec8.spectrum(ag, S=S, TB=TB, TC=TC, TD=TD, q=1.5)           # design
eta = math.sqrt(10 / (5 + 100 * 0.05))
print(f"elastic plateau = {dict(spectrum)[0.3]:.3f} m/s2 (ag S eta 2.5 = {ag * S * eta * 2.5:.3f})")
print(f"design plateau  = {dict(design)[0.3]:.3f} m/s2 (ag S 2.5/q = {ag * S * 2.5 / 1.5:.3f})")

# pier of 12 m clamped at its base, deck mass at its top
m = keta.Model()
pier = m.bars.line((0, 0, 0), (0, 0, 12.0), n=6, section=m.sections.rect(2.0, 2.0),
                   material=m.materials.concrete("C30/37"))
m.supports.fix(pier.nodes[0])
m.masses.add(pier.nodes[-1], 400 * t)
mo = m.dynamics.modal(f_max=15.0)
print(f"{mo.n_modes} modes below 15 Hz:", mo.frequencies.round(3).tolist())
sp = m.dynamics.response_spectrum(spectrum, direction="dx", damping=Damping(zeta=0.05), rule=SpectrumRule.CQC,
                                  n_modes=mo.n_modes)
print(f"base shear (X) = {sp.base_shear / kN:.1f} kN")
