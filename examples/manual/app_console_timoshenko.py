# Timber cantilevers of 1, 2 and 5 m loaded at the tip: share of the shear deformation.
import keta
from keta.kinds import CaseKind
from keta.units import GPa, kN, mm

E, G = 11.76 * GPa, 0.784 * GPa          # timber: E / G = 15
b, h, kappa, P = 0.20, 0.50, 1.2, 50 * kN   # section, shear factor, tip load
A, I = b * h, b * h**3 / 12

def deflection(L: float, shear: bool) -> float:
    m = keta.Model()
    timber = m.materials.add(E=E, nu=0.3, G=G)            # G given: no nu yields E / G = 15
    av = A / kappa if shear else None                     # None: rigid in shear
    sec = m.sections.props(A=A, Iy=I, Iz=I, J=I, Avy=av, Avz=av)
    a, c = m.nodes.add(0, 0, 0), m.nodes.add(L, 0, 0)
    m.bars.add(a, c, section=sec, material=timber)
    m.supports.fix(a)
    load = m.cases.add("tip load", kind=CaseKind.VARIABLE)
    load.point(c, fz=-P)
    return -m.analyze()[load].displacement(c).uz

print("   L     bending    Timoshenko   closed form    diff.   shear part")
for L in (1.0, 2.0, 5.0):
    d0, d = deflection(L, False), deflection(L, True)
    df, dv = P * L**3 / (3 * E * I), kappa * P * L / (G * A)
    diff = 100 * (d - (df + dv)) / (df + dv)                     # in %
    print(f"{L:4.1f} m  {d0 / mm:7.4f} mm  {d / mm:7.4f} mm  {(df + dv) / mm:9.4f} mm  "
          f"{round(diff, 4) + 0:6.4f} %  {100 * dv / (df + dv):6.2f} %")
    assert abs(d0 - df) < 1e-9 * df and abs(diff) < 1e-7
