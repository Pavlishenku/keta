# Simplified bridge box girder given by its outline: top slab of 12 m x 0.25 m, webs of
# 0.40 m, bottom slab of 0.30 m. The mid-line and the thicknesses are derived from the outline
# by nodes and branches, then the section is analysed as thin-walled.
import keta

contour = [
    (-6.0, 0.0), (6.0, 0.0), (6.0, -0.25), (3.0, -0.25),       # 1 to 4: top surface and right cantilever slab
    (3.0, -3.0), (-3.0, -3.0), (-3.0, -0.25), (-6.0, -0.25),   # 5 to 8: webs, soffit, left cantilever slab
    (-2.6, -0.25), (2.6, -0.25), (2.6, -2.70), (-2.6, -2.70),  # 9 to 12: cell void
    (-3.0, 0.0), (-2.6, 0.0), (2.6, 0.0), (3.0, 0.0),          # 13 to 16: top surface above the webs
]
nodes = [               # outline points gathered at each node (numbered from 1)
    [1, 8],             # 1: left edge
    [13, 14, 7, 9],     # 2: junction of the top slab and the left web
    [15, 16, 10, 4],    # 3: junction of the top slab and the right web
    [2, 3],             # 4: right edge
    [6, 12],            # 5: bottom left corner
    [5, 11],            # 6: bottom right corner
]
branches = [(1, 2), (2, 3), (3, 4), (2, 5), (5, 6), (6, 3)]

g = keta.sections.thinwall_from_nodes(contour, nodes, branches)
print("mid-line nodes:", [(round(y, 3), round(z, 3)) for y, z in g.nodes])
print("thicknesses:", [round(ta, 3) for _, _, ta, _ in g.walls])
p = keta.sections.thinwall(g.nodes, g.walls)
print(f"A = {p.A:.3f} m² (outline: {12 * 0.25 + 2 * 0.40 * 2.45 + 6 * 0.30:.3f} m², the junctions are "
      f"counted twice), zc = {p.zc:.3f} m")
print(f"Iy = {p.Iy:.2f} m4, J = {p.J:.2f} m4, {p.cells} cell")
# by hand: Bredt on the mid-line cell 5.6 x 2.725 m
Am, contour_ds_t = 5.6 * 2.725, 5.6 / 0.25 + 5.6 / 0.30 + 2 * 2.725 / 0.40
print(f"Bredt by hand: closed J = {4 * Am ** 2 / contour_ds_t:.2f} m4 (computed {p.J_closed:.2f})")
