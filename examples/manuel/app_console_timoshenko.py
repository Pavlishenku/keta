# Consoles en bois de 1, 2 et 5 m chargées en bout : part de la déformation d'effort tranchant.
import keta
from keta.kinds import CaseKind
from keta.units import GPa, kN, mm

E, G = 11.76 * GPa, 0.784 * GPa          # bois : E / G = 15
b, h, kappa, P = 0.20, 0.50, 1.2, 50 * kN   # section, facteur de cisaillement, charge en bout
A, I = b * h, b * h**3 / 12

def fleche(L: float, cisaillement: bool) -> float:
    m = keta.Model()
    bois = m.materials.add(E=E, nu=0.3, G=G)              # G donné : aucun nu ne donne E / G = 15
    av = A / kappa if cisaillement else None              # None : rigide à l'effort tranchant
    sec = m.sections.props(A=A, Iy=I, Iz=I, J=I, Avy=av, Avz=av)
    a, c = m.nodes.add(0, 0, 0), m.nodes.add(L, 0, 0)
    m.bars.add(a, c, section=sec, material=bois)
    m.supports.fix(a)
    charge = m.cases.add("charge en bout", kind=CaseKind.VARIABLE)
    charge.point(c, fz=-P)
    return -m.analyze()[charge].displacement(c).uz

print("   L     flexion    Timoshenko   forme fermée   écart   part de V")
for L in (1.0, 2.0, 5.0):
    d0, d = fleche(L, False), fleche(L, True)
    df, dv = P * L**3 / (3 * E * I), kappa * P * L / (G * A)
    ecart = 100 * (d - (df + dv)) / (df + dv)                    # en %
    print(f"{L:4.1f} m  {d0 / mm:7.4f} mm  {d / mm:7.4f} mm  {(df + dv) / mm:9.4f} mm  "
          f"{round(ecart, 4) + 0:6.4f} %  {100 * dv / (df + dv):6.2f} %")
    assert abs(d0 - df) < 1e-9 * df and abs(ecart) < 1e-7
