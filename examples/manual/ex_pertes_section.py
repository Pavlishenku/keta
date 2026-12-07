# Rectangular beam 0.40 x 0.80 m in C40/50 (Ecm = 35 GPa), two layers of strands pretensioned to
# 1400 MPa on the bed: state at release (elastic shortening), time-dependent losses at
# 90, 365 and 20,000 days, then resisting moment before and after losses.
import dataclasses
import math
import keta
from keta.rc import PolygonSection, Tendon
from keta.units import GPa, MPa, kNm

b, h, fck, Ecm, Ep = 0.40, 0.80, 40 * MPa, 35 * GPa, 195 * GPa
fcd = 0.85 * fck / 1.5
rings = [[(-b / 2, -h / 2), (b / 2, -h / 2), (b / 2, h / 2), (-b / 2, h / 2)]]
bed = 1400 * MPa                                          # stress on the bed: eps_p0 = bed / Ep
layers = [Tendon(y=0.0, z=-0.32, Ap=900e-6, eps_p0=bed / Ep), Tendon(y=0.0, z=-0.25, Ap=600e-6, eps_p0=bed / Ep)]
section = PolygonSection(rings, tendons=layers)

state = keta.rc.uncracked_service_state(section, Ecm=Ecm)
for layer, sp, sc in zip(layers, state.tendon_stress, state.concrete_stress):
    print(f"z = {layer.z:.2f} m: strands {sp / MPa:.1f} MPa (elastic loss {(bed - sp) / MPa:.1f}), "
          f"concrete {sc / MPa:.2f} MPa")
# by hand for a single layer of the total area at the centroid of the strands: sigma = bed / (1 + n Ap (1/Ac + e²/Ic))
Ap, e = 1500e-6, (900 * 0.32 + 600 * 0.25) / 1500
print(f"  equivalent single layer: {bed / (1 + Ep / Ecm * Ap * (1 / (b * h) + e * e / (b * h ** 3 / 12))) / MPa:.1f} MPa")

history = keta.prestress.section_loss_history(section, ages=[90.0, 365.0, 20000.0], fck=fck, rh=70.0, h0=0.267,
                                              t0=28.0, Ecm=Ecm)
for age, losses in history:                               # (age, [keta.prestress.TendonLoss per layer])
    print(f"{age:7.0f} days:", ", ".join(
        f"{p.total / MPa:6.1f} MPa (creep {p.creep / MPa:.1f}, shrinkage {p.shrinkage / MPa:.1f}, "
        f"relaxation {p.relaxation / MPa:.1f})" for p in losses))

final = history[-1][1]
after = PolygonSection(rings, tendons=[dataclasses.replace(layer, eps_p0=p.eps_p0_after)
                                       for layer, p in zip(layers, final)])
for label, s in (("before losses", section), ("after losses", after)):
    r = keta.rc.resistance(s, fck=fck, fcd=fcd, theta=math.pi)
    print(f"MRd {label}: {r.M_R / kNm:.1f} kN.m")
print(f"post-tensioning, 4 tendons stressed one after the other: mean share "
      f"{keta.prestress.sequential_tensioning_factor(4):.3f}")
