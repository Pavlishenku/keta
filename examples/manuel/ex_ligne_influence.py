# Lignes d'influence : pont continu à trois travées 25 + 30 + 25 m, moment sur pile
# et moment à mi-travée centrale ; extrêmes sous charges ponctuelle, répartie et convois.
import keta
from keta.params import Response

portees = [25.0, 30.0, 25.0]
m = keta.Model()
xs = [0.0]
for L in portees:
    xs += [xs[-1] + L * i / 10 for i in range(1, 11)]
n = [m.nodes.add(x, 0, 0) for x in xs]
b = m.bars.chain(n, section=m.sections.props(A=6.0, Iy=4.0, Iz=40.0, J=5.0), material=m.materials.concrete()).bars
m.supports.add(n[0], block="dx dy dz rx")
for i in (10, 20, 30):
    m.supports.add(n[i], block="dy dz")

# My à la fin de la barre 10 (sur la pile 1) et au milieu de la travée centrale (fin de la barre 15)
lig_pile = m.influence.line(b, Response(b[9], "My", at=1.0))
lig_mi = m.influence.line(b, Response(b[14], "My", at=1.0))
print(f"ligne : {len(lig_pile.s)} abscisses de {lig_pile.s[0]:.1f} à {lig_pile.s[-1]:.1f} m")
for nom, lig in (("M sur pile", lig_pile), ("M mi-travée", lig_mi)):
    mx, mn = lig.point_extreme()
    print(f"{nom:12}: charge unité -> max {mx:7.3f}, min {mn:7.3f} m ; "
          f"aires + {lig.integral_positive:8.3f} / - {lig.integral_negative:8.3f} m2")
    print(f"{'':12}  zones positives : " + ", ".join(f"[{a:.2f}; {c:.2f}]" for a, c, _ in lig.zones(1)))
    print(f"{'':12}  ordonnée à s = 40 m : {lig.at(40.0):.4f} m")

# Moment à mi-travée centrale : convois et charges réparties (valeurs caractéristiques, N.m)
q = 9e3 * 3.0                                    # 9 kN/m2 sur une voie de 3 m
cas = [("tandem LM1 voie 1", lig_mi.convoy_extreme(keta.road.lm1_tandem(1), steps=2000)),
       ("répartie 27 kN/m", lig_mi.udl_extreme(q)),
       ("LM71", lig_mi.convoy_extreme(keta.rail.lm71(), steps=2000))]
for nom, e in cas:
    print(f"{nom:18}: max = {e.max / 1e3:9.1f} kN.m, min = {e.min / 1e3:9.1f} kN.m")
