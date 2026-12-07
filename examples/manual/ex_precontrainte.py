# Prestressing by tendon: simply supported concrete beam of 30 m (EC2), parabolic
# tendon stressed at 28 days from the start end; final state at 30 years.
import keta
from keta.kinds import Jack
from keta.params import Creep, Ec2CreepLaw, Friction, Phase, PrestressSteel, Tendon, Tension
from keta.units import GPa, MPa

L, nb = 30.0, 12
m = keta.Model()
concrete = m.materials.add(E=35 * GPa, nu=0.2, rho=2500.0)
m.materials.creep_law(concrete, Ec2CreepLaw(fck=40 * MPa, rh=70.0, h_mm=480.0, cement="N"))
b_, h_ = 0.6, 1.6
beam = m.bars.line((0, 0, 0), (L, 0, 0), n=nb, section=m.sections.rect(b_, h_), material=concrete)
n, bars = beam.nodes, beam.bars
m.supports.add(n[0], block="dx dy dz rx")
m.supports.add(n[-1], block="dy dz")
G = m.cases.add("self-weight", kind="permanent")
G.self_weight()

# parabolic profile: e_z = 0 at the anchorages, -0.60 m at midspan (below the centroid)
profile = [(s, 0.0, -0.60 * 4 * s * (L - s) / L**2) for s in [L * i / 40 for i in range(41)]]
Ap, fpk = 3.0e-3, 1860 * MPa
tendon = m.tendons.add(bars, Tendon(P0=0.75 * fpk * Ap, profile=tuple(profile), jack=Jack.START,
                                    friction=Friction(mu=0.19, k=0.005, slip=0.006),
                                    steel=PrestressSteel(Ep=195 * GPa, Ap=Ap, fpk=fpk, rho1000=2.5,
                                                         relaxation_class=2),
                                    name="C1"))

r = m.construction.phased([
    Phase(28, name="stressing", cases=(G,), tension=(Tension(tendon),)),
    Phase(90, name="entry in service"),
    Phase(28 + 30 * 365, name="30 years"),
], creep=Creep(along_bar=True))

A, I = b_ * h_, b_ * h_**3 / 12
mid = nb // 2
for p in r:                                                         # phases 1, 2, 3
    t = p.tendons()[0]
    st = p.forces(bars[mid]).at(xi=0.0)                             # midspan section
    s_bot = st.N / A + st.My * (-h_ / 2) / I                        # bottom fibre
    s_top = st.N / A + st.My * (h_ / 2) / I                         # top fibre
    print(f"{p.name:16}: P = {t.jacked / 1e6:.3f} MN, losses = {t.loss / 1e6:.3f} MN, "
          f"effective = {t.effective / 1e6:.3f} MN")
    print(f"{'':16}  deflection = {p.displacement(n[mid]).uz * 1e3:7.2f} mm, "
          f"sigma bot = {s_bot / 1e6:6.2f} MPa, sigma top = {s_top / 1e6:6.2f} MPa")

# Statically determinate check at stressing: My = -q L²/8 - P(L/2) e_z(L/2), P(L/2) = -N
st = r["stressing"].forces(bars[mid]).at(xi=0.0)
q = 2500.0 * 9.80665 * A
print(f"midspan: P(L/2) = {-st.N / 1e6:.4f} MN, My = {st.My / 1e3:.2f} kN.m, "
      f"-qL²/8 + 0.60 P = {(-q * L**2 / 8 - st.N * 0.60) / 1e3:.2f} kN.m")
