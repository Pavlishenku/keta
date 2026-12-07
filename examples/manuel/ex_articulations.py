# Articulations d'extrémité : poutre à deux travées de 6 m, continue puis
# rendue isostatique par une rotule (ry) à l'origine de la seconde travée.
import keta

L, q = 6.0, -10e3

def z(x: float) -> float:     # supprime le zéro négatif d'affichage
    return 0.0 if abs(x) < 1e-6 else x

def poutre(rotule: bool) -> tuple[float, float]:
    m = keta.Model()
    ligne = m.bars.line((0, 0, 0), (2 * L, 0, 0), 2, section=m.sections.catalog("IPE330"),
                        material=m.materials.steel())
    n, b = ligne.nodes, ligne.bars
    m.supports.add(n[0], block="dx dy dz rx")
    m.supports.add(n[1], block="dy dz")
    m.supports.add(n[2], block="dy dz")
    Q = m.cases.add("Q", kind="variable")
    Q.udl(b, wz=q)
    if rotule:
        m.bars.release(b[1], origin="ry")   # rotation ry libérée à l'origine de la barre 2
    cas = m.analyze()[Q]
    return cas.forces(b[0]).at(xi=1.0).My, cas.reactions[n[1]].fz

for rotule in (False, True):
    My, R = poutre(rotule)
    print(f"rotule = {rotule!s:5} : My sur appui central = {z(My) / 1e3:7.3f} kN.m, réaction = {R / 1e3:7.3f} kN")
print(f"Euler-Bernoulli : -q L²/8 = {-q * L * L / 8 / 1e3:.3f} kN.m ; réactions 10 q L/8 = {-10 * q * L / 8 / 1e3:.3f} kN et 2 q L/2 = {-q * L / 1e3:.3f} kN")
