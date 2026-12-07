# EXEMPLE COMPLET 2 - Pont à haubans à pylône central (structure spatiale) :
#   tablier caisson de 2 x 60 m appuyé sur les culées et sur le pylône ; pylône de 50 m
#   (20 m sous le tablier) ; 2 x 4 haubans en éventail dans le plan axial ;
#   réglage des haubans sous charges permanentes, modes propres et charge d'exploitation.
import keta
from keta.kinds import BarKind, CaseKind
from keta.params import Target
from keta.units import GPa, MN, kN, kN_m, kN_m2, mm

m = keta.Model()
beton, acier = m.materials.add(E=36 * GPa, nu=0.2, rho=2500.0), m.materials.steel()
caisson = m.sections.props(A=6.0, Iy=4.0, Iz=60.0, J=8.0, name="caisson")
fut = m.sections.props(A=8.0, Iy=10.0, Iz=10.0, J=15.0, name="pylône")
hauban = m.sections.props(A=6.0e-3, Iy=1e-9, Iz=1e-9, J=1e-9, name="hauban")

tablier = m.bars.line((-60.0, 0.0, 0.0), (60.0, 0.0, 0.0), 20, section=caisson, material=beton)
tab = {n.x: n for n in tablier.nodes}                               # nœuds du tablier par abscisse
pylone = m.bars.chain([m.nodes.add(0.0, 0.0, z) for z in (-20.0, -10.0, 0.0, 10.0, 20.0, 30.0)],
                      section=fut, material=beton)
pied, tete = pylone.nodes[0], pylone.nodes[-1]
ancrages = [-48.0, -36.0, -24.0, -12.0, 12.0, 24.0, 36.0, 48.0]
haubans = [m.bars.add(tete, tab[x], section=hauban, material=acier, kind=BarKind.TRUSS) for x in ancrages]

m.supports.fix(pied)                                                # encastrement en pied de pylône
m.supports.add(tab[-60.0], block="dy dz rx")                        # culées : appuis glissants
m.supports.add(tab[60.0], block="dy dz rx")
m.links.rigid(pylone.nodes[2], [tab[0.0]], block="dx dy dz rx")     # appui sur le pylône

G = m.cases.add("permanent", kind=CaseKind.PERMANENT)
G.self_weight()
G.udl(tablier.bars, wz=-60 * kN_m)                                  # superstructures
unitaires = [m.cases.unit_prestress(h, name=f"hauban {i}", P=1.0) for i, h in enumerate(haubans, start=1)]

# Réglage : flèche nulle sous charges permanentes aux huit points d'ancrage
cibles = [Target(tab[x], "dz", 0.0) for x in ancrages]
t = m.cables.tune_linear([G], unknowns=unitaires, targets=cibles)
print("tensions de réglage (cas unitaires) [MN] :", [round(v / MN, 4) for v in t.x.tolist()])
regle = m.combinations.add("permanent réglé", {G: 1.0, **{c: v for c, v in zip(unitaires, t.x.tolist())}})

# Charge d'exploitation : 3 voies (LM1 réparti 9 + 2 x 2,5 kN/m2 x 3 m) sur la travée de droite
Q = m.cases.add("exploitation travée droite", kind=CaseKind.VARIABLE)
Q.udl(tablier.bars[10:], wz=-(9 * kN_m2 + 2 * 2.5 * kN_m2) * 3.0)
r = m.analyze(stations=5)
perm = r[regle]
fmax = max(abs(perm.displacement(tab[x]).uz) for x in ancrages)
assert fmax < 1e-9
print("permanent réglé : flèches aux ancrages nulles (|uz| < 1e-9 m)")
print("efforts dans les haubans [kN] :", [round(perm.forces(h).at(xi=0).N / kN, 1) for h in haubans])
print(f"pylône : N en pied {perm.forces(pylone.bars[0]).at(xi=0).N / kN:.1f} kN, "
      f"déplacement de la tête dx = {round(perm.displacement(tete).ux / mm, 3) + 0.0:.3f} mm")
q = r[Q]
print(f"exploitation : flèche maximale {min(q.displacement(n).uz for n in tablier.nodes) / mm:.2f} mm, "
      f"dx tête de pylône {q.displacement(tete).ux / mm:.2f} mm, "
      f"variation de tension max {max(abs(q.forces(h).at(xi=0).N) for h in haubans) / kN:.1f} kN")

mo = m.dynamics.modal(n_modes=5)
ratios = mo.mass_ratio()                                            # (n_modes, 6) : dx dy dz rx ry rz
for k, (f, fr) in enumerate(zip(mo.frequencies, ratios), start=1):  # modes numérotés à partir de 1
    print(f"mode {k} : {f:6.3f} Hz, masses effectives X {fr[0] * 100:5.1f} %  Y {fr[1] * 100:5.1f} %  "
          f"Z {fr[2] * 100:5.1f} %")
