# Surfaces d'influence : grillage de 24 m x 9 m (5 poutres principales, entretoises),
# flèche et réaction ; LM1 complet, groupes de charges, véhicule spécial et convoi de roues.
import keta
from keta.params import Response

nx, ny, Lx, Ly = 13, 7, 24.0, 9.0
m = keta.Model()
beton = m.materials.concrete()
g = [[m.nodes.add(Lx * i / (nx - 1), Ly * j / (ny - 1), 0.0) for i in range(nx)] for j in range(ny)]
pp = m.sections.props(A=0.9, Iy=0.35, Iz=0.05, J=0.02)          # poutres longitudinales
en = m.sections.props(A=0.3, Iy=0.02, Iz=0.01, J=0.005)         # entretoises / hourdis
for j in range(ny):
    m.bars.chain(g[j], section=pp if j % 3 == 0 else en, material=beton)
for i in range(nx):
    m.bars.chain([g[j][i] for j in range(ny)], section=en, material=beton)
for j in range(ny):
    m.supports.add(g[j][0], block="dx dy dz" if j == 0 else "dz")
    m.supports.add(g[j][-1], block="dz")
noeuds = [nd for ligne in g for nd in ligne]                   # rangées successives (ordre x puis y)
centre = g[ny // 2][nx // 2]

fleche = Response(centre, "dz")
srf = m.influence.surface(noeuds, nx=nx, ny=ny, response=fleche)
print(f"grille {len(srf.x)} x {len(srf.y)} ; ordonnée au centre {srf.at(12.0, 4.5) * 1e9:.4f} mm/MN")
print(f"flèche sous 1 kN/m2 : partout {srf.integral * 1e6:.4f} mm, zones défavorables "
      f"{srf.integral_negative * 1e6:.4f} mm, rectangle [8;16]x[3;6] {srf.integral_box(8, 16, 3, 6) * 1e6:.4f} mm")
mx, mn = srf.point_extreme()
print(f"charge ponctuelle unité : min {mn * 1e9:.4f} mm/MN")
u = srf.udl_extreme(5e3)
print(f"charge répartie 5 kN/m2 sur les zones défavorables : {u['min'] * 1e3:.4f} mm")
lm = m.influence.lm1_surface(noeuds, nx=nx, ny=ny, response=fleche, y0=0.0, y1=9.0, minimise=True)
print(f"LM1 : flèche extrême {lm.value * 1e3:.3f} mm ; voies :")
for voie in lm.lanes:
    print(f"   rang {voie.rank} : bord y = {voie.y_start:.2f} m, tandem en x = {voie.ts_x:.2f} m")
gr1a = srf.load_group("gr1a", y0=0.0, y1=9.0, minimise=True)
gr4 = srf.load_group("gr4", y0=0.0, y1=9.0, minimise=True)
print(f"groupe gr1a : {gr1a['value'] * 1e3:.3f} mm ; groupe gr4 (foule) : {gr4['value'] * 1e3:.3f} mm")
roues = keta.road.annex_a_vehicle("1800/200", [(-1.0, 0.5), (1.0, 0.5)])   # 2 files de roues à +/- 1 m
v = srf.vehicle_extreme(roues, y0=0.0, y1=9.0, minimise=True)
print(f"véhicule spécial 1800/200 ({len(roues)} roues) : {v['value'] * 1e3:.3f} mm en x = {v['x']:.2f}, y = {v['y']:.2f}")
lm2 = keta.road.lm2_wheels()
print(f"LM2 ({lm2}) : {srf.wheel_set_extreme(lm2, steps_x=48, steps_y=36)['min'] * 1e3:.3f} mm")

# Réaction d'appui sur un nuage de noeuds quelconque (triangulation des positions en plan)
nuage = m.influence.surface_cloud(noeuds, Response(g[0][0], "fz"))
print(f"surface sur nuage : réaction d'angle pour 100 kN à (2, 1) m = "
      f"{nuage.wheels_value([(0, 0, 100e3)], rx=2.0, ry=1.0) / 1e3:.3f} kN")
