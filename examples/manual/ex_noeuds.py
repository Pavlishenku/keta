# Generation of nodes and bars by Python loops.
import math
import keta

m = keta.Model()
# 1) A line of 11 nodes every 2 m along X (numbers 1 to 11)
line_x = [m.nodes.add(2.0 * i, 0.0, 0.0) for i in range(11)]
# 2) A circular arc of radius 15 m, 9 nodes, in the XZ plane
R, angle = 15.0, math.radians(80)
arc = []
for i in range(9):
    t = -angle / 2 + angle * i / 8
    arc.append(m.nodes.add(10.0 + R * math.sin(t), 8.0, R * math.cos(t) - R * math.cos(angle / 2)))
# 3) A grid of 4 x 3 nodes (numbered row by row: x varies fastest)
grid = m.nodes.grid([0.0, 3.0, 6.0, 9.0], [20.0, 22.5, 25.0])
rows = [grid[4 * j:4 * j + 4] for j in range(3)]

steel, sec = m.materials.steel(), m.sections.catalog("HEA200")
bars_x = [m.bars.add(line_x[i], line_x[i + 1], section=sec, material=steel) for i in range(10)]
bars_arc = m.bars.chain(arc, section=sec, material=steel).bars    # one bar per pair of neighbouring nodes
print("first and last node of the line:", line_x[0], line_x[-1])
print("nodes of the arc:", [n.id for n in arc])
print("row 2 of the grid:", [n.id for n in rows[1]])
print("bars of the arc:", [b.id for b in bars_arc])
print(m)
