# Activation globale : la même structure calculée avec et sans son appui intermédiaire.
import keta

L, q = 6.0, 10e3
m = keta.Model()
n = [m.nodes.add(L * i, 0, 0) for i in range(3)]
s, acier = m.sections.catalog("IPE450"), m.materials.steel()
b = [m.bars.add(n[i], n[i + 1], section=s, material=acier) for i in range(2)]
m.supports.add(n[0], block="dx dy dz rx rz")
m.supports.add(n[1], block="dz")
m.supports.add(n[2], block="dy dz rz")
Q = m.cases.add("q", kind="variable")
Q.udl(b, wz=-q)
R = m.analyze()[Q].reactions
print(f"poutre continue : appui central {R[n[1]].fz / 1e3:.2f} kN (5qL/4 = {1.25 * q * L / 1e3:.2f})")
m.set_active(supports=[n[0], n[2]])
R = m.analyze()[Q].reactions
print(f"appui central désactivé : appui de rive {R[n[0]].fz / 1e3:.2f} kN (qL = {q * L / 1e3:.2f})")
m.set_active()                                             # retour à la structure complète
print("réactivé :", round(m.analyze()[Q].reactions[n[1]].fz / 1e3, 2), "kN")
