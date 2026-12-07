# Poutre rectangulaire 0,40 x 0,80 m (Ecm = 35 GPa), un câble adhérent de 1500 mm² à 0,30 m sous
# le centre de gravité, à 1200 MPa sous le poids propre : contraintes du béton aux fibres extrêmes
# et au niveau du câble, à vide puis en service, comparées à N / A + M z / I de la section
# homogénéisée écrit à la main.
import keta
from keta.rc import PolygonSection, Tendon
from keta.units import GPa, MPa, kNm

b, h, Ecm, Ep = 0.40, 0.80, 35 * GPa, 195 * GPa
rings = [[(-b / 2, -h / 2), (b / 2, -h / 2), (b / 2, h / 2), (-b / 2, h / 2)]]
Ac, Ic = b * h, b * h ** 3 / 12
Ap, zp, sigma_pm = 1500e-6, -0.30, 1200 * MPa
M_vide, M_service = 250 * kNm, 700 * kNm              # moments positifs usuels : My = -M (fibre inférieure tendue)

# allongement initial du câble : sa tension sous le poids propre, plus le raccourcissement du béton à son niveau
P = Ap * sigma_pm
sigma_cp = -P / Ac - P * zp * zp / Ic - M_vide * zp / Ic
cable = Tendon(y=0.0, z=zp, Ap=Ap, eps_p0=keta.prestress.tendon_initial_strain(sigma_pm, sigma_cp=sigma_cp, Ecm=Ecm))
section = PolygonSection(rings, tendons=[cable])

# à la main : section homogénéisée (béton + n Ap au câble) sous M et la force de décompression P0 au câble
n = Ep / Ecm
Ah = Ac + n * Ap
zh = n * Ap * zp / Ah
Ih = Ic + Ac * zh ** 2 + n * Ap * (zp - zh) ** 2
P0 = Ap * Ep * cable.eps_p0

points = [(0.0, h / 2), (0.0, -h / 2), (0.0, zp)]     # fibre supérieure, fibre inférieure, niveau du câble
for nom, M in (("à vide", M_vide), ("en service", M_service)):
    etat = keta.rc.uncracked_service_state(section, Ecm=Ecm, sustained=(0.0, -M, 0.0), points=points)
    sup, inf, niveau = (s / MPa for s in etat.point_stress)
    print(f"{nom} : fibre supérieure {sup:.2f} MPa, fibre inférieure {inf:.2f} MPa, béton au câble {niveau:.2f} MPa, "
          f"câble {etat.tendon_stress[0] / MPa:.1f} MPa")
    Mh = -M - P0 * zp + P0 * zh                       # moment au centre de gravité homogénéisé
    main = [-P0 / Ah + Mh * (z - zh) / Ih for _, z in points]
    print("  à la main :", ", ".join(f"{s / MPa:.2f}" for s in main), "MPa")
    assert all(abs(s - m) < 1e-9 * abs(m) for s, m in zip(etat.point_stress, main))
    fmax, fmin = etat.fibre_max, etat.fibre_min       # keta.rc.Fibre (y, z, stress)
    print(f"  fibres extrêmes : {fmax.stress / MPa:.2f} MPa à z = {fmax.z:.2f} m, "
          f"{fmin.stress / MPa:.2f} MPa à z = {fmin.z:.2f} m")
