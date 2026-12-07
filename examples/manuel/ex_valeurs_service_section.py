# Poutre rectangulaire 0,40 x 0,80 m (C35/45), un câble adhérent de 1500 mm² et 4 HA 20 en fibre
# inférieure : contraintes limites de l'EN 1992-1-1 § 7.2 et taux, choix de l'état selon f_ct,eff,
# fissuration et non-fragilité, ouverture de fissure, pertes différées avec et sans les barres.
import math

import keta
from keta.rc import Bar, PolygonSection, Tendon
from keta.units import GPa, MPa, kNm

b, h, Ecm, Ep, Es = 0.40, 0.80, 34 * GPa, 195 * GPa, 200 * GPa
fck, fctm, fyk, fpk = 35 * MPa, 3.2e6, 500 * MPa, 1860 * MPa
rings = [[(-b / 2, -h / 2), (b / 2, -h / 2), (b / 2, h / 2), (-b / 2, h / 2)]]
Ap, zp, As, zs = 1500e-6, -0.30, 314e-6, -0.35
cable = Tendon(y=0.0, z=zp, Ap=Ap, eps_p0=1100e6 / Ep)
barres = [Bar(y, zs, As) for y in (-0.15, -0.05, 0.05, 0.15)]
section = PolygonSection(rings, tendons=[cable], bars=barres, Es=Es)

limites = keta.ec2.stress_limits(fck, fyk, fpk)
print(f"limites : béton {limites.concrete_characteristic / MPa:.1f} et {limites.concrete_quasi_permanent / MPa:.2f} MPa, "
      f"barres {limites.bar / MPa:.0f} MPa, câbles {limites.tendon / MPa:.0f} MPa")

# Moment de fissuration (moment positif usuel : theta = pi) en plus du moment permanent Mg, sans
# lequel la précontrainte seule tendrait la fibre supérieure au-delà de f_ctm ; puis sans précontrainte.
Mg = 300 * kNm
mcr = keta.rc.cracking_moment(section, Ecm=Ecm, fct=fctm, theta=math.pi, sustained=(0.0, -Mg, 0.0))
mrep = keta.rc.cracking_moment(section, Ecm=Ecm, fct=fctm, theta=math.pi, prestress=False)
print(f"M_cr = {(Mg + mcr.moment) / kNm:.1f} kN·m, Mg compris (σ_cp = {mcr.fibre.stress / MPa:.2f} MPa sous P et Mg, "
      f"W = {mcr.modulus * 1e3:.2f} dm³) ; M_rep = {mrep.moment / kNm:.1f} kN·m")
assert abs(mcr.moment - (fctm - mcr.fibre.stress) * mcr.modulus) < 1e-9 * mcr.moment

# Acier minimal de non-fragilité (EN 1992-2, expression 6.101a) avec le bras de levier à l'ELU.
z = keta.rc.ultimate_lever_arm(section, fck=fck, fcd=0.85 * fck / 1.5, theta=math.pi)
print(f"bras de levier des barres à l'ELU {z:.3f} m, "
      f"A_s,min = {keta.ec2.brittle_failure_steel(mrep.moment, z, fyk) * 1e4:.2f} cm²")

for M in (700 * kNm, 1000 * kNm):
    etat = keta.rc.service_state(section, Ecm=Ecm, fct_eff=fctm, sustained=(0.0, -M, 0.0))
    taux = keta.rc.stress_ratios(etat, limites)
    assert etat.flexural_tension is not None          # renseignée par service_state
    print(f"M = {M / kNm:.0f} kN·m : traction en flexion {etat.flexural_tension / MPa:.2f} MPa, "
          f"état {'fissuré' if etat.cracked else 'non fissuré'} ; taux béton {taux.concrete_characteristic:.2f}, "
          f"barres {taux.bar:.2f}, câble {taux.tendon:.2f}")
    if etat.cracked:
        w = keta.rc.crack_width(section, Ecm=Ecm, action=(0.0, -M, 0.0), fct_eff=fctm, cover=0.040, bar_dia=0.020,
                                xi=0.5, tendon_dia=1.6 * math.sqrt(Ap))
        print(f"  x = {w.x:.3f} m, h_c,ef = {w.hc_ef * 1e3:.0f} mm, A_c,eff = {w.Ac_eff * 1e4:.0f} cm², "
              f"ρ_p,eff = {w.rho_p_eff * 100:.2f} %, σ_s = {w.sigma_s / MPa:.0f} MPa, s_r,max = {w.s_r_max * 1e3:.0f} mm, "
              f"w_k = {w.wk * 1e3:.3f} mm")

# Pertes différées sous le moment quasi permanent : les barres brident le fluage et le retrait.
pertes = dict(Ecm=Ecm, phi=2.0, eps_cs=-3.0e-4, relaxation=[40e6], sustained=(0.0, -400 * kNm, 0.0))
seul = keta.prestress.section_losses(PolygonSection(rings, tendons=[cable]), **pertes)
avec = keta.prestress.section_losses(section, **pertes)
s0, sz, _ = avec.concrete_change
print(f"perte du câble : {seul.tendons[0].total / MPa:.1f} MPa sans les barres, "
      f"{avec.tendons[0].total / MPa:.1f} MPa avec ; les barres prennent {avec.bars[0].total / MPa:.1f} MPa de compression, "
      f"le béton perd {(s0 + sz * (-h / 2)) / MPa:.2f} MPa de compression en fibre inférieure")
