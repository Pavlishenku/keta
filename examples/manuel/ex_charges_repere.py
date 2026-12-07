# Charges réparties sur une barre inclinée : repère global, local et projeté.
import math
import keta
from keta.kinds import Frame
from keta.units import kN_m

alpha = math.radians(30)
L = 10.0
for repere in (Frame.GLOBAL, Frame.LOCAL, Frame.PROJECTED):
    m = keta.Model()
    a = m.nodes.add(0, 0, 0)
    b = m.nodes.add(L * math.cos(alpha), 0, L * math.sin(alpha))
    barre = m.bars.add(a, b, section=m.sections.rect(0.3, 0.6), material=m.materials.concrete())
    m.supports.add(a, block="dx dy dz rx")
    m.supports.add(b, block="dy dz")
    Q = m.cases.add("q", kind="variable")
    Q.udl(barre, wz=-10 * kN_m, frame=repere)          # 10 kN/m selon -Z (ou -z local)
    Fx, Fy, Fz = m.analyze()[Q].sum_reactions()
    print(f"{repere.value:9} : résultante des réactions Fx = {round(Fx / 1e3, 3) + 0.0:7.3f} kN, Fz = {Fz / 1e3:7.3f} kN")
print(f"attendu : global 10 L = {10 * L:.3f} kN ; projeté 10 L cos(alpha) = {10 * L * math.cos(alpha):.3f} kN ; "
      f"local : 10 L normal à la barre")
