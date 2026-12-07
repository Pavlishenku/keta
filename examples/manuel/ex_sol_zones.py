# Sol par zones et sol pseudo-plastique : semelle quasi rigide de 10 m chargée de 1 MN
# avec un excentrement, sur un sol sans traction puis sur un sol à pression plafonnée.
import keta
from keta.kinds import BarChain, Node
from keta.params import Soil, SoilPlastic, SoilZone
from keta.results import PseState
from keta.units import MN, kN, mm

P, L, kz = 1 * MN, 10.0, 1e7                   # charge [N], longueur [m], module x largeur [N/m par m]

def semelle(e: float, plastique: SoilPlastic) -> tuple[list[Node], BarChain, PseState]:
    m = keta.Model()
    c = m.materials.add(E=2e11, nu=0.3)
    s = m.sections.props(A=1.0, Iy=1e4, Iz=1e4, J=1e4)                # quasi rigide
    xs = sorted(set([L * i / 10 for i in range(11)] + [L / 2 + e]))
    n = [m.nodes.add(x, 0, 0) for x in xs]
    b = m.bars.chain(n, section=s, material=c).bars
    m.supports.add(n[0], block="dx dy rx rz")
    C = m.cases.add("P", kind="variable")
    C.point(n[xs.index(L / 2 + e)], fz=-P)
    r = m.soil.pse({bi: Soil(zones=(SoilZone(kfz=kz),), plastic=plastique) for bi in b}, sub_per_zone=20)
    return n, b, r[C]

# 1) Sol sans traction (p = k w <= 0 en compression : seul le côté 'neg' subsiste), e = 3 m > L/6
n, b, cas = semelle(3.0, SoilPlastic(side="neg"))
c = 3 * (L / 2 - 3.0)
print(f"sans traction : {cas.iterations} itérations, plastification = {cas.plastic}")
print(f"  tassement à l'about chargé {cas.displacement(n[-1]).uz / mm:.3f} mm "
      f"(contact sur c = {c:.1f} m, pression maximale 2P/c : {-2 * P / c / kz / mm:.3f} mm)")
print(f"  soulèvement de l'about opposé {cas.displacement(n[0]).uz / mm:.3f} mm")
sol = cas.soil(b[-1])
print(f"  dernière barre : résultante du sol {sol['total_global'][2] / kN:.2f} kN ; segments (composantes fx, mx, fy, fz : fz) :")
for s in sol["segments"][::5]:
    print(f"     [{s['x0']:.2f} ; {s['x1']:.2f}] m  état {s['state'][3]:8}  p moyen {s['p_mean'][3] / kN:9.2f} kN/m")

etats = sorted({s["state"][3] for bi in b for s in cas.soil(bi)["segments"]})
print("  états du sol rencontrés le long de la semelle :", etats)

# 2) Sol à pression plafonnée à 160 kN/m, e = 1,5 m
n, b, cas = semelle(1.5, SoilPlastic(ffz=160 * kN))
segs = [s for bi in b for s in cas.soil(bi)["segments"]]
print(f"plafonné : résultante {sum(cas.soil(bi)['total_global'][2] for bi in b) / kN:.2f} kN, "
      f"{sum(1 for s in segs if s['state'][3] == 'capped')} segments au palier sur {len(segs)}")
