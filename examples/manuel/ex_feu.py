# Calcul au feu : courbes d'incendie, propriétés des matériaux chauds, température
# d'un profilé, puis poutre BA de 6 m exposée à l'ISO 834 en sous-face et sur les côtés.
import math
import keta
from keta.kinds import Case, FireCurve, Node
from keta.params import Exposure, FireBar, FireSection, Rebar
from keta.units import GPa, MPa, kN, kN_m, mm

for courbe in (FireCurve.ISO834, FireCurve.EXTERNAL, FireCurve.HYDROCARBON):
    print(f"{courbe.value:12}: " + ", ".join(f"{t} min {keta.fire.gas_temperature(courbe, t):6.1f} °C"
                                             for t in (15, 30, 60, 120)))
print(f"acier à 500 °C : ky = {keta.fire.steel_ky(500):.2f}, kE = {keta.fire.steel_ke(500):.2f} ; "
      f"température critique (mu0 = 0,5) = {keta.fire.steel_critical_temperature(0.5):.1f} °C")
print(f"béton siliceux à 500 °C : kc = {keta.fire.concrete_kc(500):.2f}, eps_c1 = {keta.fire.concrete_eps_c1(500):.4f}, "
      f"dilatation = {keta.fire.concrete_thermal_strain(500):.5f}")
print(f"armature (classe N, formée à froid) à 500 °C : ks = {keta.fire.rebar_ks(500):.3f}, "
      f"kE = {keta.fire.rebar_kE(500):.3f}")
T = keta.fire.steel_temperature_unprotected(FireCurve.ISO834, 200.0, ksh=1.0, duration=30.0, dt=5.0)
print(f"profilé non protégé Am/V = 200 m-1 : {T[-1][1]:.1f} °C après 30 min ({len(T)} pas de 5 s)")

def poutre(q: float) -> tuple[keta.Model, list[Node], list[FireBar], Case]:
    """Poutre 0,20 x 0,30 m sur 6 m, 3 HA16 en haut et en bas ; roll = pi/2 rend
    l'épaisseur de la section de feu (axe local y) verticale, face 'sup' en haut."""
    m = keta.Model()
    beton = m.materials.add(E=30 * GPa, nu=0.2)
    s = m.sections.rect(0.2, 0.3)
    n = [m.nodes.add(1.0 * i, 0, 0) for i in range(7)]
    b = [m.bars.add(n[i], n[i + 1], section=s, material=beton, roll=math.pi / 2) for i in range(6)]
    m.supports.add(n[0], block="dx dy dz rx")
    m.supports.add(n[-1], block="dy dz")
    Q = m.cases.add("q", kind="variable")
    Q.udl(b, wz=-q)
    section = FireSection("rectangle", thickness=0.3, width=0.2, exposures={"inf": 1, "pz": 1, "mz": 1}, mesh=0.02)
    lits = (Rebar(count=3, diameter=0.016, placement="inf", cover=0.04),
            Rebar(count=3, diameter=0.016, placement="sup", cover=0.04))
    feu = [FireBar(bi, section, fck=30 * MPa, rebars=lits) for bi in b]
    return m, n, feu, Q

iso = [Exposure("iso834")]                             # exposition 1 des faces de la section
m, n, feu, Q = poutre(10 * kN_m)
froid = m.analyze()[Q].displacement(n[3]).uz
for duree in (30, 45, 60):
    try:
        r = m.fire.analyze(feu, iso, duration=duree, preload=Q, local=True)
    except keta.ConvergenceError:
        print(f"ISO 834, {duree} min : pas d'équilibre, ruine de la poutre avant {duree} min")
        continue
    s = r.sections()[2]
    print(f"ISO 834, {duree} min : flèche {r.displacement(n[3]).uz / mm:8.2f} mm (à froid {froid / mm:.2f}), "
          f"{r.iterations} itérations, somme des réactions {sum(f.fz for f in r.reactions.values()) / kN:.3f} kN")
    print(f"   section : theta max {s['theta_max']:.0f} °C, moyenne {s['theta_mean']:.0f} °C, "
          f"armatures {s['theta_rebar_max']:.0f} °C")
    print(f"   rigidités chaudes : EA = {s['EA'] / 1e6:.1f} MN, EIy = {s['EIy'] / 1e6:.3f} MN.m2, "
          f"EIz = {s['EIz'] / 1e6:.3f} MN.m2, centre (yc, zc) = ({round(s['yc'] / mm, 1) + 0.0:.1f}, "
          f"{round(s['zc'] / mm, 1) + 0.0:.1f}) mm")

# Ruine : après 1 min de feu la section est à 20 °C ; Mu = 70,8 kN.m, moment moyen des barres
# centrales 13 q / 3 -> q_u = 3 Mu / 13
q_u = 3 * 70.8e3 / 13
for f in (0.97, 1.03):
    m, n, feu, Q = poutre(f * q_u)
    try:
        m.fire.analyze(feu, iso, duration=1, preload=Q, local=True)
        print(f"q = {f:.2f} q_u : équilibre trouvé")
    except keta.ConvergenceError:
        print(f"q = {f:.2f} q_u : pas d'équilibre (ruine)")
