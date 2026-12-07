# Railway actions: dynamic factors, horizontal forces, speed sweep
# under HSLM-A1 of a 20 m span and track-bridge interaction.
import keta
from keta.rail import TrackDeck, TrainPass

Lphi = 20.0
print(f"dynamic factors: phi2 = {keta.rail.phi2(Lphi):.4f}, phi3 = {keta.rail.phi3(Lphi):.4f}")
print(f"traction {keta.rail.traction(Lphi) / 1e3:.0f} kN, LM71 braking {keta.rail.braking(Lphi) / 1e3:.0f} kN, "
      f"nosing {keta.rail.nosing() / 1e3:.0f} kN")
print(f"centrifugal: f = {keta.rail.centrifugal_factor(160, Lphi):.4f}, "
      f"Qtk = {keta.rail.centrifugal_force(160, 1500, q_vertical=250e3, L_f=Lphi) / 1e3:.3f} kN per axle of 250 kN")
ex = keta.rail.eccentric(250e3)
print(f"load eccentricity: {ex.q1 / 1e3:.2f} / {ex.q2 / 1e3:.2f} kN, e = {ex.eccentricity:.4f} m")

# Simply supported span of 20 m, 20 bars, mass 8000 kg/m3 x 1 m2
m = keta.Model()
span = m.bars.line((0, 0, 0), (20, 0, 0), n=20, section=m.sections.props(A=1.0, Iy=0.04, Iz=0.04, J=0.08),
                   material=m.materials.add(E=2.0e11, nu=0.3, rho=8000.0))
nd, bars = span.nodes, span.bars
for i, x in enumerate(nd):                       # supports at the ends, x-z plane everywhere
    m.supports.add(x, block={0: "dx dy dz rx rz", 20: "dy dz rx rz"}.get(i, "dy rx rz"))
f1 = m.dynamics.modal(n_modes=1).frequencies[0]
print(f"first frequency {f1:.3f} Hz; lower limit n0 = {keta.rail.n0_lower(Lphi):.3f} Hz")
speeds = [40.0 + 5.0 * i for i in range(9)]
sweep = m.dynamics.rail_speed_sweep(bars, "hslm_a1", speeds=speeds, observe=[(nd[10], "dz")], zeta=0.02,
                                    n_modes=4)
for p in sweep.points:
    print(f"  v = {p.speed:5.1f} m/s: min deflection {p.u_min[0] * 1e3:8.3f} mm, "
          f"max acceleration {p.a_max[0]:7.3f} m/s2")
print(f"static {sweep.static_min[0] * 1e3:.3f} mm; dynamic amplification {sweep.dynamic_factor[0]:.4f}; "
      f"critical speed {sweep.critical_speed[0]:.1f} m/s")

# Track-bridge interaction (UIC 774-3): deck of 60 m, fixed bearing on the left
deck = TrackDeck(length=60, A=0.74, I=2.59, e_track=1.21, e_bearing=4.79, k_left=6e8, dT=35)
u = keta.rail.uic774([deck], rail_A=0.01534126, rail_I=6.07756e-5, rail_dT=50,
                     k_unloaded=1e7, r_unloaded=2e4, k_loaded=3e7, r_loaded=6e4,
                     train=TrainPass(front_first=300, front_last=450, positions=2))
print(f"UIC 774-3, thermal state: rail stress {u.thermal.rail_min / 1e6:.2f} MPa, "
      f"force on the fixed bearing {u.thermal.bearing[0] / 1e3:.1f} kN")
print(f"envelope: rail stress {u.envelope.rail_min / 1e6:.2f} MPa, "
      f"force on the fixed bearing {u.envelope.bearing[0] / 1e3:.1f} kN")
