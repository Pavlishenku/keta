# Imposed result stations, displacements, stresses and soil pressure at the result stations.
import keta

L, q = 10.0, 20e3
m = keta.Model()
a, b = m.nodes.add(0, 0, 0), m.nodes.add(L, 0, 0)
p = m.bars.add(a, b, section=m.sections.rect(b=0.4, h=0.6), material=m.materials.add(E=30e9, nu=0.2))
m.supports.add(a, block="dx dy dz rx rz")
m.supports.add(b, block="dy dz rz")
Q = m.cases.add("q", kind="variable")
Q.udl(p, wz=-q)
r = m.analyze(at_m={p: [0.0, 2.5, 5.0, 7.5, 10.0]})
state = r[Q]
for s, d in zip(state.forces(p), state.deflections(p)):
    print(f"x = {s.x:4.1f} m: My = {s.My / 1e3:7.2f} kN.m (q x (L-x)/2 = {q * s.x * (L - s.x) / 2e3:7.2f}),"
          f" w = {d.uz * 1e3:7.3f} mm")
for pt in state.stresses(p):
    if abs(pt.xi - 0.5) < 1e-9:
        print(f"midspan, point {pt.point:>6}: sigma = {pt.sigma / 1e6:7.3f} MPa")

# beam resting on an elastic soil, without vertical support: w = q/k and p = q
m = keta.Model()
nd = [m.nodes.add(2.0 * i, 0, 0) for i in range(7)]
sec, concrete = m.sections.rect(b=1.0, h=0.5), m.materials.concrete()
br = [m.bars.add(nd[i], nd[i + 1], section=sec, material=concrete) for i in range(6)]
m.supports.add(nd[0], block="dx dy rx rz")
Q = m.cases.add("q", kind="variable")
for x in br:
    m.bars.foundation(x, kfz=5e7)
Q.udl(br, wz=-40e3)
c = m.analyze()[Q]
print(f"settlement = {c.displacement(nd[3]).uz * 1e3:.4f} mm (q/k = {40e3 / 5e7 * 1e3:.4f})")
pz = c.soil_pressure(br[2])[:, 3]                 # columns xi, px, py, pz, mx
print("soil pressure under bar 3 [kN/m]:", [round(abs(float(v)) / 1e3, 2) for v in pz])
