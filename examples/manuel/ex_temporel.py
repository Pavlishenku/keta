# Analyses temporelles : spectre de réponse d'un accélérogramme, oscillateur sur appareil
# d'appui à amortisseur de plomb (non linéaire) et pendule en grands déplacements.
import math
import keta
from keta.params import Device, GroundMotion, LeadRubberBearing
from keta.units import kN, mm, t

# 1) Spectre de réponse (pseudo-accélération) d'un signal sinusoïdal de 2 Hz amorti
dt = 0.005
acc = [3.0 * math.sin(2 * math.pi * 2.0 * k * dt) * math.exp(-0.3 * k * dt) for k in range(2001)]
spectre = keta.dynamics.response_spectrum(acc, dt, periods=[0.1, 0.25, 0.5, 1.0, 2.0], zeta=0.05)
print("Sa [m/s2] :", ", ".join(f"T = {T} s : {sa:.3f}" for T, sa in spectre))

# 2) Masse de 200 t sur un isolateur à noyau de plomb, séisme sinusoïdal 0,8 Hz
m = keta.Model()
sol, masse = m.nodes.add(0, 0, 0), m.nodes.add(0, 0, 0)
m.supports.fix(sol)
m.supports.roller(masse, free="dx")
m.masses.add(masse, 200 * t)
iso = m.links.add(sol, masse)
ag = [3.0 * math.sin(2 * math.pi * 0.8 * 0.01 * k) if 0.01 * k < 5.0 else 0.0 for k in range(801)]
lrb = Device(iso, "dx", LeadRubberBearing(k1=2e7, Qd=2e5, k2=1e6), C=1e5)
h = m.dynamics.nonlinear_time_history([lrb], dt=0.01, steps=800, ground=GroundMotion("dx", ag),
                                      observe=[(masse, "dx")])
u = h.displacement(masse, "dx")
print(f"isolateur : déplacement max {abs(u).max() / mm:.2f} mm, "
      f"effort max {abs(h.extra['device_force'][:, 0]).max() / kN:.2f} kN")
e = h.extra
bilan = e["kinetic"] + e["strain"] + e["rayleigh_work"] + sum(e["device_work"])
print(f"énergie injectée {e['input_work'] / 1e3:.3f} kJ = cinétique + élastique + dissipée {bilan / 1e3:.3f} kJ")

# 3) Pendule rigide de 2 m lâché à l'horizontale : passage de l'autre côté à la demi-période
p = keta.Model()
a, b = p.nodes.add(0, 0, 0), p.nodes.add(2, 0, 0)
p.bars.add(a, b, section=p.sections.props(A=1e-2, Iy=1e-6, Iz=1e-6, J=2e-6),
           material=p.materials.add(E=2e11, nu=0.3))
p.supports.add(a, block="dx dy dz rx rz")
p.supports.add(b, block="dy rx rz")
p.masses.add(b, 100.0)
G = p.cases.add("poids")
G.point(b, fz=-981.0)
hist = p.dynamics.large_displacement_time_history(G, dt=0.001, steps=1700, observe=[(b, "dx")])
umin = hist.displacement(b, "dx").min()
print(f"pendule : déplacement horizontal minimal {umin:.4f} m (attendu -2 L = -4 m)")
