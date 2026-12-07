# Charges d'exploitation routières sur une ligne d'influence : modèle LM1 par voie,
# systèmes A(l), Bc et Mc120 et répartition transversale de Courbon.
import keta
from keta.params import Response

# Travée indépendante de 30 m : moment à mi-portée (ligne triangulaire exacte, échantillonnée)
L = 30.0
m = keta.Model()
travee = m.bars.line((0, 0, 0), (L, 0, 0), n=12, section=m.sections.props(A=5.0, Iy=3.0, Iz=30.0, J=4.0),
                     material=m.materials.concrete())
n, b = travee.nodes, travee.bars
m.supports.add(n[0], block="dx dy dz rx")
m.supports.add(n[-1], block="dy dz")
lig = m.influence.line(b, Response(b[5], "My", at=1.0), per_bar=21)
print(f"ordonnée maximale |eta| = {abs(lig.point_extreme()[1]):.4f} m (L/4 = {L / 4:.4f} m)")

# EN 1991-2, LM1 : voies de 3 m sur une chaussée de 9 m
nv, larg, reste = keta.road.lane_division(9.0)
print(f"chaussée de 9 m : {nv} voies de {larg} m, aire résiduelle {reste} m")
for rang in (1, 2, 3):
    res = keta.road.lm1_lane_extreme(lig, rang, lane_width=larg)
    print(f"voie {rang} : tandem {keta.road.lm1_tandem(rang).axles[0][1] / 1e3:.0f} kN/essieu, "
          f"UDL {keta.road.lm1_udl(rang, larg) / 1e3:.1f} kN/m -> M = {min(res.max, res.min) / 1e3:9.1f} kN.m")

# Fascicule 61 titre II : A(l) sur la longueur chargée la plus défavorable, Bc, Mc120
dens = lambda Lc: keta.road.fasc61_a_lane_load(Lc, 1, 3.5) * 2    # 2 voies, pont de 1re classe [N/m]
A = lig.intensity_udl_extreme(dens, sign=-1)
print(f"A(l) : longueur chargée {A.length:.2f} m, A(30) = {keta.road.fasc61_a_of_l(30.0):.1f} N/m2 "
      f"-> M = {A.value / 1e3:.1f} kN.m")
G, S = 30 * 150e3, 2 * 60 * 9.80665e3                              # poids propre et charge Bc maximale
delta = keta.road.fasc61_delta(L, permanent_load=G, max_axle_load=S)
bc = lig.convoy_extreme(keta.road.fasc61_bc(), steps=3000)
print(f"Bc (une file) : M = {bc.min / 1e3:.1f} kN.m, tête du convoi à s = {bc.at_min:.2f} m ; "
      f"majoration dynamique delta = {delta:.4f}")
mc = lig.convoy_extreme(keta.road.fasc61_mc120(), steps=3000)
print(f"Mc120 : M = {mc.min / 1e3:.1f} kN.m")

# Répartition transversale de Courbon : 4 poutres, charge unité à y = 3 m
K = keta.road.courbon_coefficients([-4.5, -1.5, 1.5, 4.5], y=3.0)
print("coefficients de Courbon :", [round(k, 4) for k in K])
