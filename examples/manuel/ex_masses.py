# Masses nodales et masses linéiques ajoutées aux barres.
import math
import keta

E, I, L, M = 210e9, 1e-4, 4.0, 500.0
m = keta.Model()
a, b = m.nodes.add(0, 0, 0), m.nodes.add(L, 0, 0)
sec = m.sections.props(A=0.01, Iy=I, Iz=I, J=I)
m.bars.add(a, b, section=sec, material=m.materials.add(E=E, nu=0.3))   # matériau sans masse volumique
m.supports.fix(a)
m.masses.matrix(b, diag=[M, M, M, 0, 0, 0])
f = m.dynamics.modal(n_modes=1).frequencies[0]
print(f"masse en bout : f = {f:.4f} Hz (sqrt(3EI/L3/M)/2pi = {math.sqrt(3 * E * I / L**3 / M) / (2 * math.pi):.4f})")

# poutre de 20 m sur deux appuis, matériau sans masse, masse linéique de 3 t/m ajoutée
L, Ib, mu = 20.0, 0.5, 3000.0
m = keta.Model()
sec = m.sections.props(A=1.5, Iy=Ib, Iz=2.0, J=0.3)
mat = m.materials.add(E=30e9, nu=0.2)
ligne = m.bars.line((0, 0, 0), (L, 0, 0), 40, section=sec, material=mat)
nd = ligne.nodes
m.supports.add(nd[0], block="dx dy dz rx rz")
m.supports.add(nd[-1], block="dy dz rz")
for x in nd[1:-1]:
    m.supports.add(x, block="dy rx rz")
for br in ligne.bars:
    m.masses.bar(br, kind="uniform", m1=mu)
f1 = m.dynamics.modal(n_modes=1).frequencies[0]
print(f"masse linéique : f1 = {f1:.4f} Hz (pi/2L2 sqrt(EI/mu) = {math.pi / (2 * L * L) * math.sqrt(30e9 * Ib / mu):.4f})")
