# Précontrainte par câble : poutre isostatique de 30 m en béton (EC2), câble
# parabolique tendu à 28 jours depuis l'origine ; état final à 30 ans.
import keta
from keta.kinds import Jack
from keta.params import Creep, Ec2CreepLaw, Friction, Phase, PrestressSteel, Tendon, Tension
from keta.units import GPa, MPa

L, nb = 30.0, 12
m = keta.Model()
beton = m.materials.add(E=35 * GPa, nu=0.2, rho=2500.0)
m.materials.creep_law(beton, Ec2CreepLaw(fck=40 * MPa, rh=70.0, h_mm=480.0, cement="N"))
b_, h_ = 0.6, 1.6
poutre = m.bars.line((0, 0, 0), (L, 0, 0), n=nb, section=m.sections.rect(b_, h_), material=beton)
n, barres = poutre.nodes, poutre.bars
m.supports.add(n[0], block="dx dy dz rx")
m.supports.add(n[-1], block="dy dz")
G = m.cases.add("poids propre", kind="permanent")
G.self_weight()

# tracé parabolique : e_z = 0 aux ancrages, -0,60 m à mi-portée (sous le centre de gravité)
trace = [(s, 0.0, -0.60 * 4 * s * (L - s) / L**2) for s in [L * i / 40 for i in range(41)]]
Ap, fpk = 3.0e-3, 1860 * MPa
cable = m.tendons.add(barres, Tendon(P0=0.75 * fpk * Ap, profile=tuple(trace), jack=Jack.START,
                                     friction=Friction(mu=0.19, k=0.005, slip=0.006),
                                     steel=PrestressSteel(Ep=195 * GPa, Ap=Ap, fpk=fpk, rho1000=2.5,
                                                          relaxation_class=2),
                                     name="C1"))

r = m.construction.phased([
    Phase(28, name="mise en tension", cases=(G,), tension=(Tension(cable),)),
    Phase(90, name="mise en service"),
    Phase(28 + 30 * 365, name="30 ans"),
], creep=Creep(along_bar=True))

A, I = b_ * h_, b_ * h_**3 / 12
mi = nb // 2
for p in r:                                                         # phases 1, 2, 3
    t = p.tendons()[0]
    st = p.forces(barres[mi]).at(xi=0.0)                            # section à mi-portée
    s_inf = st.N / A + st.My * (-h_ / 2) / I                        # fibre inférieure
    s_sup = st.N / A + st.My * (h_ / 2) / I                         # fibre supérieure
    print(f"{p.name:16} : P = {t.jacked / 1e6:.3f} MN, pertes = {t.loss / 1e6:.3f} MN, "
          f"effectif = {t.effective / 1e6:.3f} MN")
    print(f"{'':16}   flèche = {p.displacement(n[mi]).uz * 1e3:7.2f} mm, "
          f"sigma inf = {s_inf / 1e6:6.2f} MPa, sigma sup = {s_sup / 1e6:6.2f} MPa")

# Contrôle isostatique à la mise en tension : My = -q L²/8 - P(L/2) e_z(L/2), P(L/2) = -N
st = r["mise en tension"].forces(barres[mi]).at(xi=0.0)
q = 2500.0 * 9.80665 * A
print(f"mi-portée : P(L/2) = {-st.N / 1e6:.4f} MN, My = {st.My / 1e3:.2f} kN.m, "
      f"-qL²/8 + 0,60 P = {(-q * L**2 / 8 - st.N * 0.60) / 1e3:.2f} kN.m")
