# EXEMPLE COMPLET 1 - Cadre fermé en béton armé sur sol élastique (ouvrage hydraulique
# ou passage inférieur), calcul plan dans XZ, tranche de 1 m.
#   ouverture entre axes 6,0 m, hauteur entre axes 4,0 m, épaisseurs 0,50 m ;
#   module de réaction du sol 30 MN/m3 ; remblai de 1,0 m sur la traverse.
import keta
from keta.kinds import CaseKind
from keta.units import GPa, g, kN, kN_m2, kN_m3, mm

B, H, e, ksol = 6.0, 4.0, 0.50, 30e6
gb, gs, K0 = 25 * kN_m3, 20 * kN_m3, 0.5         # poids volumiques béton / remblai, coefficient de poussée
nb = 12                                          # barres par traverse, 8 par piédroit

m = keta.Model()
beton = m.materials.add(E=32 * GPa, nu=0.2, rho=gb / g)
sec = m.sections.rect(1.0, e)
radier = m.bars.line((0.0, 0.0, 0.0), (B, 0.0, 0.0), nb, section=sec, material=beton)
traverse = m.bars.line((0.0, 0.0, H), (B, 0.0, H), nb, section=sec, material=beton)
pg = m.bars.line(radier.nodes[0], traverse.nodes[0], 8, section=sec, material=beton)    # piédroit gauche
pd = m.bars.line(radier.nodes[-1], traverse.nodes[-1], 8, section=sec, material=beton)  # piédroit droit
inf = radier.nodes
for b in radier.bars:
    m.bars.foundation(b, kfz=ksol * 1.0)                                   # sol sous le radier
for x in dict.fromkeys(inf + traverse.nodes + pg.nodes + pd.nodes):
    bloque = "dy rx rz" + (" dx" if x == inf[nb // 2] else "")             # calcul plan XZ,
    m.supports.add(x, block=bloque)                                        # blocage horizontal au milieu

# Poids propre ; remblai sur la traverse ; poussée des terres (au repos) ;
# charge d'exploitation de 10 kN/m2 sur la traverse et la poussée correspondante
pp = m.cases.add("poids propre", kind=CaseKind.PERMANENT)
pp.self_weight()
remblai = m.cases.add("remblai", kind=CaseKind.PERMANENT)
remblai.udl(traverse.bars, wz=-gs * 1.0)
poussee = m.cases.add("poussée des terres", kind=CaseKind.PERMANENT)
expl = m.cases.add("exploitation", kind=CaseKind.VARIABLE)
for i in range(8):
    z1, z2 = H * i / 8, H * (i + 1) / 8
    p1, p2 = K0 * gs * (1.0 + H - z1), K0 * gs * (1.0 + H - z2)            # pression à la profondeur
    poussee.linear(pg.bars[i], w1=(p1, 0, 0), w2=(p2, 0, 0))
    poussee.linear(pd.bars[i], w1=(-p1, 0, 0), w2=(-p2, 0, 0))
expl.udl(pg.bars, wx=K0 * 10 * kN_m2)
expl.udl(pd.bars, wx=-K0 * 10 * kN_m2)
expl.udl(traverse.bars, wz=-10 * kN_m2)
elu = m.combinations.add("ELU", {pp: 1.35, remblai: 1.35, poussee: 1.35, expl: 1.5})
els = m.combinations.add("ELS caractéristique", {pp: 1.0, remblai: 1.0, poussee: 1.0, expl: 1.0})

r = m.analyze(stations=5)
print(m)
print("problèmes :", m.validate())
print(f"{'':22} {'M angle sup.':>13} {'M mi-trav.':>11} {'M angle inf.':>13} {'M mi-radier':>12} {'N piédroit':>11}")
def k(v: float) -> float:                             # kN ou kN.m, sans zéro négatif
    return round(v / kN, 2) + 0.0
for nom, res in [(s.name, s) for s in r.cases] + [("ELU", r[elu]), ("ELS", r[els])]:
    Ms = res.forces(traverse.bars[0]).at(xi=0).My
    Mt = res.forces(traverse.bars[nb // 2]).at(xi=0).My
    Mi = res.forces(radier.bars[0]).at(xi=0).My
    Mr = res.forces(radier.bars[nb // 2]).at(xi=0).My
    N = res.forces(pg.bars[0]).at(xi=0).N
    print(f"{nom:22} {k(Ms):13.2f} {k(Mt):11.2f} {k(Mi):13.2f} {k(Mr):12.2f} {k(N):11.2f}")

# Pression du sol sous le radier à l'ELS : p = k w (calculée à partir des déplacements)
res = r[els]
p = [-ksol * res.displacement(x).uz / 1e3 for x in inf]
print("pression sous le radier ELS [kPa] :", " ".join(f"{v:.1f}" for v in p[::2]))
print(f"tassement moyen {sum(res.displacement(x).uz for x in inf) / len(inf) / mm:.3f} mm ; "
      f"résultante des pressions {sum((p[i] + p[i + 1]) / 2 * B / nb for i in range(nb)):.2f} kN "
      f"(poids + charges : {(gb * e * (2 * B + 2 * H) + gs * B + 10 * kN_m2 * B) / kN:.2f} kN)")
