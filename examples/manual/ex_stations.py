# Result stations: subdivision of the bars, reading of the forces, stresses and
# "generalised stress" (linear combination of forces) computed in Python.
import keta

def z(x: float) -> float:                                         # removes the displayed negative zero
    return 0.0 if abs(x) < 1e-6 else x

L, q = 12.0, -40e3
m = keta.Model()
a, b = m.nodes.add(0, 0, 0), m.nodes.add(L, 0, 0)
beam = m.bars.add(a, b, section=m.sections.rect(0.4, 1.0), material=m.materials.concrete())
m.supports.add(a, block="dx dy dz rx")
m.supports.add(b, block="dy dz")
C1 = m.cases.add("C1", kind="variable")
C1.udl(beam, wz=q)
C1.point(b, fx=-500e3)                            # compression of 500 kN

state = m.analyze(stations=7)[C1]                 # 7 result stations per bar (step L/6)
A, I, v = 0.4 * 1.0, 0.4 * 1.0**3 / 12, 0.5
print("  x/L      x [m]      N [kN]    Vz [kN]    My [kN.m]  sig_bot [MPa]  sig_top [MPa]")
for s in state.forces(beam):                      # one Station per result station
    s_bot = s.N / A + s.My * (-v) / I             # sigma = N/A + My z / Iy
    s_top = s.N / A + s.My * (+v) / I
    print(f"{s.xi:6.4f} {s.x:9.3f} {s.N / 1e3:11.2f} {z(s.Vz) / 1e3:10.2f} {z(s.My) / 1e3:12.2f} "
          f"{s_bot / 1e6:14.3f} {s_top / 1e6:14.3f}")
# generalised stress: C = 0.25 N + 0.33 My + 10 (any combination of forces),
# computed at once on the columns (numpy arrays) of the forces
f = state.forces(beam)
C = 0.25 * f.N + 0.33 * f.My + 10.0
print("generalised stress C(x):", " ".join(f"{c / 1e3:.2f}" for c in C), "(x 1000)")
print("end forces (local axes, origin then end):")
e = state.end_forces(beam)
print(" ", " ".join(f"{v / 1e3:.1f}" for v in (*e.origin, *e.end)))
