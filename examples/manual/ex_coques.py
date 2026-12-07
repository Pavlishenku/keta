# Shells: square slab of 6 m, simply supported on its four edges, under 10 kN/m2.
import keta

a, t, q, E, nu = 6.0, 0.20, 10e3, 30e9, 0.2
D = E * t**3 / (12 * (1 - nu**2))
print(f"Navier solution (0.00406 q a^4 / D): {-0.00406 * q * a**4 / D * 1e3:.4f} mm")

def slab(n: int) -> tuple[float, float]:           # n x n cells, 2 triangles per cell
    m = keta.Model()
    concrete = m.materials.add(E=E, nu=nu)
    g = [[m.nodes.add(a * i / n, a * j / n, 0.0) for i in range(n + 1)] for j in range(n + 1)]
    for j in range(n):
        for i in range(n):
            n1, n2, n3, n4 = g[j][i], g[j][i + 1], g[j + 1][i + 1], g[j + 1][i]
            m.shells.add(n1, n2, n3, t=t, material=concrete, slab=1)
            m.shells.add(n1, n3, n4, t=t, material=concrete, slab=1)
    for j in range(n + 1):
        for i in range(n + 1):
            if i in (0, n) or j in (0, n):
                block = "dz"                                    # simple support along the boundary
                if (i, j) == (0, 0):
                    block += " dx dy rz"                        # restraint of the rigid-body motions
                elif (i, j) == (n, 0):
                    block += " dy"
                m.supports.add(g[j][i], block=block)
    Q = m.cases.add("q", kind="variable")
    Q.surface_pressure(1, qz=-q)                                # vertical pressure (global axes)

    state = m.analyze()[Q]
    return state.displacement(g[n // 2][n // 2]).uz, state.sum_reactions().fz

for n in (6, 12, 24):
    w, R = slab(n)
    print(f"{n:3d} x {n:<3d} cells: centre deflection = {w * 1e3:.4f} mm, total reaction = {R / 1e3:.3f} kN")
