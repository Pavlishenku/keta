# Actions thermiques : variation uniforme sur une barre bi-encastrée, gradient sur une console.
import keta
from keta.kinds import Bar, Node

E, alpha, A, h = 210e9, 1.2e-5, 0.02, 0.5

def barre_de_10_m() -> tuple[keta.Model, Node, Node, Bar]:
    m = keta.Model()
    acier = m.materials.add(E=E, nu=0.3, alpha=alpha)
    sec = m.sections.props(A=A, Iy=8e-4, Iz=2e-4, J=1e-4)
    a, b = m.nodes.add(0, 0, 0), m.nodes.add(10, 0, 0)
    return m, a, b, m.bars.add(a, b, section=sec, material=acier)

m, a, b, barre = barre_de_10_m()
m.supports.fix(a)
m.supports.fix(b)
T = m.cases.add("+30 K", kind="variable")
T.thermal(barre, dt=30.0)                                   # +30 K uniforme
N = m.analyze()[T].forces(barre).at(xi=0.5).N
print(f"bi-encastrée, +30 K : N = {N / 1e3:.3f} kN (forme fermée -E A alpha dT = {-E * A * alpha * 30 / 1e3:.3f} kN)")

m, a, b, barre = barre_de_10_m()
m.supports.fix(a)
T = m.cases.add("gradient", kind="variable")
T.thermal(barre, dt=0.0, gz=20.0 / h)                       # 20 K d'écart entre fibres z = -h/2 et +h/2
ux, uy, uz, rx, ry, rz = m.analyze()[T].displacement(b)
k = alpha * 20.0 / h                                        # courbure libre
print(f"console, gradient 40 K/m : uz = {uz * 1e3:.3f} mm, ry = {ry * 1e3:.4f} mrad")
print(f"formes fermées : |uz| = k L²/2 = {k * 100 / 2 * 1e3:.3f} mm, |ry| = k L = {k * 10 * 1e3:.4f} mrad")
