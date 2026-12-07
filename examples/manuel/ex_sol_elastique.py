# Poutre sur sol élastique (Winkler) : longrine de 40 m sous une charge centrée de 500 kN,
# comparée à la poutre infinie d'Hetényi : la solution est exacte quel que soit le maillage.
import keta

L, P, k = 40.0, 500e3, 40e6               # longueur [m], charge [N], module x largeur [N/m par m]
EI = 30e9 * 1.0 * 0.8**3 / 12
lam = (k / (4 * EI)) ** 0.25
print(f"longueur caractéristique 1/lambda = {1 / lam:.3f} m")
print(f"poutre infinie : w0 = {-P * lam / (2 * k) * 1e3:.4f} mm, M0 = {P / (4 * lam) / 1e3:.3f} kN.m")

for n in (2, 8, 40):
    m = keta.Model()
    sec = m.sections.props(A=0.8, Iy=1.0 * 0.8**3 / 12, Iz=0.8 * 1.0**3 / 12, J=0.1)  # rigide au cisaillement
    mat = m.materials.add(E=30e9, nu=0.2)
    ligne = m.bars.line((0, 0, 0), (L, 0, 0), n, section=sec, material=mat)
    for b in ligne.bars:
        m.bars.foundation(b, kfz=k)       # lit élastique vertical (z local = Z)
    milieu = ligne.nodes[n // 2]
    m.supports.add(milieu, block="dx dy rx rz")   # mouvements hors plan bloqués
    Q = m.cases.add("P", kind="variable")
    Q.point(milieu, fz=-P)
    cas = m.analyze()[Q]
    w0 = cas.displacement(milieu).uz
    M0 = cas.forces(ligne.bars[n // 2]).at(xi=0.0).My
    assert abs(cas.sum_reactions().fz) < 1e-3       # toute la charge passe dans le sol
    print(f"{n:4d} barres : w0 = {w0 * 1e3:.4f} mm, M0 = {-M0 / 1e3:.3f} kN.m")
