# Distributed loads on an inclined bar: global, local and projected axes.
import math
import keta
from keta.kinds import Frame
from keta.units import kN_m

alpha = math.radians(30)
L = 10.0
for frame in (Frame.GLOBAL, Frame.LOCAL, Frame.PROJECTED):
    m = keta.Model()
    a = m.nodes.add(0, 0, 0)
    b = m.nodes.add(L * math.cos(alpha), 0, L * math.sin(alpha))
    bar = m.bars.add(a, b, section=m.sections.rect(0.3, 0.6), material=m.materials.concrete())
    m.supports.add(a, block="dx dy dz rx")
    m.supports.add(b, block="dy dz")
    Q = m.cases.add("q", kind="variable")
    Q.udl(bar, wz=-10 * kN_m, frame=frame)            # 10 kN/m along -Z (or local -z)
    Fx, Fy, Fz = m.analyze()[Q].sum_reactions()
    print(f"{frame.value:9}: resultant of the reactions Fx = {round(Fx / 1e3, 3) + 0.0:7.3f} kN, Fz = {Fz / 1e3:7.3f} kN")
print(f"expected: global 10 L = {10 * L:.3f} kN; projected 10 L cos(alpha) = {10 * L * math.cos(alpha):.3f} kN; "
      f"local: 10 L normal to the bar")
