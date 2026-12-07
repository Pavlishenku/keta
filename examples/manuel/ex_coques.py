# Coques : dalle carrée de 6 m, simplement appuyée sur ses quatre bords, sous 10 kN/m2.
import keta

a, t, q, E, nu = 6.0, 0.20, 10e3, 30e9, 0.2
D = E * t**3 / (12 * (1 - nu**2))
print(f"solution de Navier (0,00406 q a^4 / D) : {-0.00406 * q * a**4 / D * 1e3:.4f} mm")

def dalle(n: int) -> tuple[float, float]:          # n x n mailles, 2 triangles par maille
    m = keta.Model()
    beton = m.materials.add(E=E, nu=nu)
    g = [[m.nodes.add(a * i / n, a * j / n, 0.0) for i in range(n + 1)] for j in range(n + 1)]
    for j in range(n):
        for i in range(n):
            n1, n2, n3, n4 = g[j][i], g[j][i + 1], g[j + 1][i + 1], g[j + 1][i]
            m.shells.add(n1, n2, n3, t=t, material=beton, slab=1)
            m.shells.add(n1, n3, n4, t=t, material=beton, slab=1)
    for j in range(n + 1):
        for i in range(n + 1):
            if i in (0, n) or j in (0, n):
                bloque = "dz"                                   # appui simple sur le contour
                if (i, j) == (0, 0):
                    bloque += " dx dy rz"                       # blocage des mouvements de corps rigide
                elif (i, j) == (n, 0):
                    bloque += " dy"
                m.supports.add(g[j][i], block=bloque)
    Q = m.cases.add("q", kind="variable")
    Q.surface_pressure(1, qz=-q)                                # pression verticale (repère global)

    cas = m.analyze()[Q]
    return cas.displacement(g[n // 2][n // 2]).uz, cas.sum_reactions().fz

for n in (6, 12, 24):
    w, R = dalle(n)
    print(f"{n:3d} x {n:<3d} mailles : flèche au centre = {w * 1e3:.4f} mm, réaction totale = {R / 1e3:.3f} kN")
