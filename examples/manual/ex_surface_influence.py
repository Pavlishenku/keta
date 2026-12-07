# Influence surfaces: grillage of 24 m x 9 m (5 main girders, cross-beams),
# deflection and reaction; full LM1, load groups, special vehicle and wheel set.
import keta
from keta.params import Response

nx, ny, Lx, Ly = 13, 7, 24.0, 9.0
m = keta.Model()
concrete = m.materials.concrete()
g = [[m.nodes.add(Lx * i / (nx - 1), Ly * j / (ny - 1), 0.0) for i in range(nx)] for j in range(ny)]
girder = m.sections.props(A=0.9, Iy=0.35, Iz=0.05, J=0.02)      # longitudinal girders
xbeam = m.sections.props(A=0.3, Iy=0.02, Iz=0.01, J=0.005)      # cross-beams / slab
for j in range(ny):
    m.bars.chain(g[j], section=girder if j % 3 == 0 else xbeam, material=concrete)
for i in range(nx):
    m.bars.chain([g[j][i] for j in range(ny)], section=xbeam, material=concrete)
for j in range(ny):
    m.supports.add(g[j][0], block="dx dy dz" if j == 0 else "dz")
    m.supports.add(g[j][-1], block="dz")
nodes = [nd for row in g for nd in row]                        # successive rows (order x then y)
centre = g[ny // 2][nx // 2]

deflection = Response(centre, "dz")
srf = m.influence.surface(nodes, nx=nx, ny=ny, response=deflection)
print(f"grid {len(srf.x)} x {len(srf.y)}; ordinate at the centre {srf.at(12.0, 4.5) * 1e9:.4f} mm/MN")
print(f"deflection under 1 kN/m2: everywhere {srf.integral * 1e6:.4f} mm, unfavourable zones "
      f"{srf.integral_negative * 1e6:.4f} mm, rectangle [8;16]x[3;6] {srf.integral_box(8, 16, 3, 6) * 1e6:.4f} mm")
mx, mn = srf.point_extreme()
print(f"unit point load: min {mn * 1e9:.4f} mm/MN")
u = srf.udl_extreme(5e3)
print(f"distributed load of 5 kN/m2 on the unfavourable zones: {u['min'] * 1e3:.4f} mm")
lm = m.influence.lm1_surface(nodes, nx=nx, ny=ny, response=deflection, y0=0.0, y1=9.0, minimise=True)
print(f"LM1: extreme deflection {lm.value * 1e3:.3f} mm; lanes:")
for lane in lm.lanes:
    print(f"   lane {lane.rank}: edge y = {lane.y_start:.2f} m, tandem at x = {lane.ts_x:.2f} m")
gr1a = srf.load_group("gr1a", y0=0.0, y1=9.0, minimise=True)
gr4 = srf.load_group("gr4", y0=0.0, y1=9.0, minimise=True)
print(f"group gr1a: {gr1a['value'] * 1e3:.3f} mm; group gr4 (crowd): {gr4['value'] * 1e3:.3f} mm")
wheels = keta.road.annex_a_vehicle("1800/200", [(-1.0, 0.5), (1.0, 0.5)])  # 2 lines of wheels at +/- 1 m
v = srf.vehicle_extreme(wheels, y0=0.0, y1=9.0, minimise=True)
print(f"special vehicle 1800/200 ({len(wheels)} wheels): {v['value'] * 1e3:.3f} mm at x = {v['x']:.2f}, y = {v['y']:.2f}")
lm2 = keta.road.lm2_wheels()
print(f"LM2 ({lm2}): {srf.wheel_set_extreme(lm2, steps_x=48, steps_y=36)['min'] * 1e3:.3f} mm")

# Support reaction on an arbitrary cloud of nodes (triangulation of the positions in plan)
cloud = m.influence.surface_cloud(nodes, Response(g[0][0], "fz"))
print(f"surface on a cloud: corner reaction for 100 kN at (2, 1) m = "
      f"{cloud.wheels_value([(0, 0, 100e3)], rx=2.0, ry=1.0) / 1e3:.3f} kN")
