# Treillis articulé de Sierpiński : charge au sommet et poids propre, niveaux 1 à 5.
import math
import keta
from keta.kinds import Bar, BarKind, Case, CaseKind, Node
from keta.units import g

L, A, P = 24.0, 4e-3, 100e3                 # côté [m], aire des barres [m2], charge au sommet [N]
Point = tuple[float, float]

def aretes(n: int, a: Point = (0.0, 0.0), b: Point = (1.0, 0.0),
           c: Point = (0.5, math.sqrt(3) / 2)) -> list[tuple[Point, Point]]:
    """Côtés des plus petits triangles du triangle de Sierpiński de niveau n (côté 1)."""
    if n == 0:
        return [(a, b), (b, c), (c, a)]
    def mi(p: Point, q: Point) -> Point:
        return (p[0] + q[0]) / 2, (p[1] + q[1]) / 2
    ab, bc, ca = mi(a, b), mi(b, c), mi(c, a)
    return aretes(n - 1, a, ab, ca) + aretes(n - 1, ab, b, bc) + aretes(n - 1, ca, bc, c)

def treillis(n: int) -> tuple[keta.Model, dict[tuple[int, int], Node], list[Bar], Node, Node, Node, Case, Case]:
    m = keta.Model()
    acier = m.materials.steel()
    sec = m.sections.props(A=A, Iy=1e-8, Iz=1e-8, J=1e-8)
    nd: dict[tuple[int, int], Node] = {}
    def noeud(p: Point) -> Node:
        cle = (round(p[0] * 2**(n + 1)), round(p[1] / (math.sqrt(3) / 2) * 2**n))   # indices de grille
        if cle not in nd:
            nd[cle] = m.nodes.add(p[0] * L, 0, p[1] * L)
        return nd[cle]
    barres = [m.bars.add(noeud(p), noeud(q), section=sec, material=acier, kind=BarKind.TRUSS)
              for p, q in aretes(n)]
    gauche, droite, sommet = nd[(0, 0)], nd[(2**(n + 1), 0)], nd[(2**n, 2**n)]
    for k in nd.values():                                         # treillis plan XZ
        bloque = {gauche: "dx dy dz", droite: "dy dz"}.get(k, "dy")
        m.supports.add(k, block=bloque)
    charge = m.cases.add("charge au sommet", kind=CaseKind.VARIABLE)
    charge.point(sommet, fz=-P)
    pp = m.cases.add("poids propre", kind=CaseKind.PERMANENT)
    pp.self_weight()
    return m, nd, barres, gauche, droite, sommet, charge, pp

EA = 210e9 * A
fleche = 3 * P * L / (4 * EA)               # travaux virtuels : (2/3 + 1/12) P L / EA
print(f"flèche au sommet sous P, forme fermée 3PL/4EA = {fleche * 1e3:.4f} mm")
print("niveau  noeuds  barres  actives sous P   w [mm]   poids [kN]   réactions [kN]")
for n in range(1, 6):
    m, nd, barres, gauche, droite, sommet, charge, pp = treillis(n)
    assert len(barres) + 3 == 2 * len(nd)                        # isostatique : b + 3 = 2 noeuds
    r = m.analyze()
    w = -r[charge].displacement(sommet).uz
    actives = sum(abs(r[charge].forces(b).at(xi=0).N) > 1e-9 * P for b in barres)
    longueur = 3 * L * 1.5**n                                     # 3^(n+1) barres de longueur L / 2^n
    poids = 7850 * g * A * longueur
    reac = r[pp].reactions
    rg, rd = reac[gauche].fz, reac[droite].fz
    print(f"{n:6d} {len(nd):7d} {len(barres):7d} {actives:15d} {w * 1e3:8.4f} {poids / 1e3:12.3f}"
          f"   {rg / 1e3:6.3f} + {rd / 1e3:6.3f}")
    assert actives == 3 * 2**n                                    # seules les barres du contour travaillent
    assert abs(w - fleche) < 1e-9 * fleche
    assert abs(rg - poids / 2) < 1e-9 * poids and abs(rd - poids / 2) < 1e-9 * poids
