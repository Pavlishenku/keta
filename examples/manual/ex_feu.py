# Fire analysis: fire curves, properties of heated materials, temperature
# of a steel profile, then a 6 m RC beam exposed to ISO 834 on its soffit and sides.
import math
import keta
from keta.kinds import Case, FireCurve, Node
from keta.params import Exposure, FireBar, FireSection, Rebar
from keta.units import GPa, MPa, kN, kN_m, mm

for curve in (FireCurve.ISO834, FireCurve.EXTERNAL, FireCurve.HYDROCARBON):
    print(f"{curve.value:12}: " + ", ".join(f"{t} min {keta.fire.gas_temperature(curve, t):6.1f} °C"
                                            for t in (15, 30, 60, 120)))
print(f"steel at 500 °C: ky = {keta.fire.steel_ky(500):.2f}, kE = {keta.fire.steel_ke(500):.2f}; "
      f"critical temperature (mu0 = 0.5) = {keta.fire.steel_critical_temperature(0.5):.1f} °C")
print(f"siliceous concrete at 500 °C: kc = {keta.fire.concrete_kc(500):.2f}, "
      f"eps_c1 = {keta.fire.concrete_eps_c1(500):.4f}, thermal strain = {keta.fire.concrete_thermal_strain(500):.5f}")
print(f"reinforcement (class N, cold-worked) at 500 °C: ks = {keta.fire.rebar_ks(500):.3f}, "
      f"kE = {keta.fire.rebar_kE(500):.3f}")
T = keta.fire.steel_temperature_unprotected(FireCurve.ISO834, 200.0, ksh=1.0, duration=30.0, dt=5.0)
print(f"unprotected profile Am/V = 200 m-1: {T[-1][1]:.1f} °C after 30 min ({len(T)} steps of 5 s)")

def make_beam(q: float) -> tuple[keta.Model, list[Node], list[FireBar], Case]:
    """Beam 0.20 x 0.30 m over 6 m, 3 HA16 at the top and at the bottom; roll = pi/2 makes
    the thickness of the fire section (local y axis) vertical, face 'sup' at the top."""
    m = keta.Model()
    concrete = m.materials.add(E=30 * GPa, nu=0.2)
    s = m.sections.rect(0.2, 0.3)
    n = [m.nodes.add(1.0 * i, 0, 0) for i in range(7)]
    b = [m.bars.add(n[i], n[i + 1], section=s, material=concrete, roll=math.pi / 2) for i in range(6)]
    m.supports.add(n[0], block="dx dy dz rx")
    m.supports.add(n[-1], block="dy dz")
    Q = m.cases.add("q", kind="variable")
    Q.udl(b, wz=-q)
    section = FireSection("rectangle", thickness=0.3, width=0.2, exposures={"inf": 1, "pz": 1, "mz": 1}, mesh=0.02)
    layers = (Rebar(count=3, diameter=0.016, placement="inf", cover=0.04),
              Rebar(count=3, diameter=0.016, placement="sup", cover=0.04))
    fire_bars = [FireBar(bi, section, fck=30 * MPa, rebars=layers) for bi in b]
    return m, n, fire_bars, Q

iso = [Exposure("iso834")]                             # exposure 1 of the faces of the section
m, n, fire_bars, Q = make_beam(10 * kN_m)
cold = m.analyze()[Q].displacement(n[3]).uz
for duration in (30, 45, 60):
    try:
        r = m.fire.analyze(fire_bars, iso, duration=duration, preload=Q, local=True)
    except keta.ConvergenceError:
        print(f"ISO 834, {duration} min: no equilibrium, failure of the beam before {duration} min")
        continue
    s = r.sections()[2]
    print(f"ISO 834, {duration} min: deflection {r.displacement(n[3]).uz / mm:8.2f} mm (cold {cold / mm:.2f}), "
          f"{r.iterations} iterations, sum of the reactions {sum(f.fz for f in r.reactions.values()) / kN:.3f} kN")
    print(f"   section: theta max {s['theta_max']:.0f} °C, mean {s['theta_mean']:.0f} °C, "
          f"reinforcement {s['theta_rebar_max']:.0f} °C")
    print(f"   hot stiffnesses: EA = {s['EA'] / 1e6:.1f} MN, EIy = {s['EIy'] / 1e6:.3f} MN.m2, "
          f"EIz = {s['EIz'] / 1e6:.3f} MN.m2, centre (yc, zc) = ({round(s['yc'] / mm, 1) + 0.0:.1f}, "
          f"{round(s['zc'] / mm, 1) + 0.0:.1f}) mm")

# Failure: after 1 min of fire the section is at 20 °C; Mu = 70.8 kN.m, mean moment of the central
# bars 13 q / 3 -> q_u = 3 Mu / 13
q_u = 3 * 70.8e3 / 13
for f in (0.97, 1.03):
    m, n, fire_bars, Q = make_beam(f * q_u)
    try:
        m.fire.analyze(fire_bars, iso, duration=1, preload=Q, local=True)
        print(f"q = {f:.2f} q_u: equilibrium found")
    except keta.ConvergenceError:
        print(f"q = {f:.2f} q_u: no equilibrium (failure)")
