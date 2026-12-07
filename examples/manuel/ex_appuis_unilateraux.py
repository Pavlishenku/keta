# Appuis unilatéraux, décollement et appui élastique à matrice pleine :
# poutre à deux travées de 5 m dont seule la première est chargée.
import math
import keta
from keta.kinds import Case, Node

Ls, q, EI = 5.0, 10e3, 210e9 * 1e-4

def poutre() -> tuple[keta.Model, list[Node], Case]:
    m = keta.Model()
    st = m.materials.add(E=210e9, nu=0.3, rho=0.0)
    s = m.sections.props(A=0.01, Iy=1e-4, Iz=1e-4, J=1e-4)
    n = [m.nodes.add(Ls * i / 4, 0, 0) for i in range(9)]
    b = m.bars.chain(n, section=s, material=st).bars
    m.supports.add(n[0], block="dx dy dz rx")
    m.supports.add(n[4], block="dy dz")
    m.supports.add(n[8], block="dy dz")
    Q = m.cases.add("Q", kind="variable")
    Q.udl(b[:4], wz=-q)
    return m, n, Q

for option in (None, "uplift", "decol"):
    m, n, Q = poutre()
    if option == "uplift":
        m.supports.configure(n[8], uplift={"dz": +1})   # réaction verticale >= 0 seulement
    elif option == "decol":
        m.supports.configure(n[8], decol=("z", +1))     # tout l'appui est libéré s'il se soulève
    cas = m.analyze()[Q]
    R = cas.reactions
    Rb = R[n[8]].fz if n[8] in R else 0.0
    print(f"{str(option):6} : réactions A = {R[n[0]].fz / 1e3:7.3f}, B = {R[n[4]].fz / 1e3:7.3f}, "
          f"C = {round(Rb / 1e3, 3) + 0.0:7.3f} kN ; uz(C) = {cas.displacement(n[8]).uz * 1e3:7.3f} mm")
print(f"soulèvement libre attendu : theta_B L = q L^3 / (24 EI) x L = {q * Ls**4 / (24 * EI) * 1e3:.3f} mm")

# Appui élastique défini par sa matrice (6 termes diagonaux), tourné de 90° autour de Z :
# le ressort « x » de l'appui agit selon Y global
m = keta.Model()
st = m.materials.add(E=210e9, nu=0.3, rho=0.0)
a, b = m.nodes.add(0, 0, 0), m.nodes.add(2, 0, 0)
m.bars.add(a, b, section=m.sections.props(A=0.01, Iy=1e-4, Iz=1e-4, J=1e-4), material=st, kind="truss")
m.supports.fix(a)
m.supports.add(b, block="dz rx ry rz")
m.supports.configure(b, stiffness=[5e6, 0, 0, 0, 0, 0], rot=math.pi / 2)
F = m.cases.add("F", kind="variable")
F.point(b, fx=2e3, fy=1e3)
d = m.analyze()[F].displacement(b)
print(f"appui tourné : uy = {d.uy * 1e3:.4f} mm (1 kN / 5 MN/m = 0.2000 mm), ux = {d.ux * 1e6:.4f} µm (allongement de la barre)")
