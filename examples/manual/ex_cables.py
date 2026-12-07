# Elastic catenary cables: single cable (compared with Irvine's closed form),
# then a guyed mast solved by coupled cable + frame statics and in large displacements.
import math
import keta

# 1) Cable of 100 m horizontal span, weight 50 N/m, imposed horizontal tension 20 kN
m = keta.Model()
a, b = m.nodes.add(0, 0, 0), m.nodes.add(100, 0, 0)
m.supports.fix(a)
m.supports.fix(b)
c = m.cables.add(a, b, ea=2.0e8, w=50.0, h=20e3)
cs = m.cables.static()                          # without a load case: the cable under its weight
st = cs.cable(c)
sag = cs.cable_shape(c)[:, 2].min()
print(f"H = {st.H / 1e3:.4f} kN, V1 = {st.V1 / 1e3:.4f} kN, Tmax = {st.T_max / 1e3:.4f} kN, L0 = {st.L0:.4f} m")
print(f"sag (21 points) {sag:.4f} m; inextensible catenary H/w (cosh(wL/2H) - 1) = "
      f"{-st.H / 50 * (math.cosh(50 * 100 / (2 * st.H)) - 1):.4f} m")

# 2) Clamped 6 m mast, 8 m cantilever, stay tensioned (H = 20 kN) from the mast head to the cantilever tip
m = keta.Model()
foot, head, tip = m.nodes.add(0, 0, 0), m.nodes.add(0, 0, 6), m.nodes.add(8, 0, 0)
steel, heb = m.materials.steel(), m.sections.catalog("HEB200")
mast = m.bars.add(foot, head, section=heb, material=steel)
cantilever = m.bars.add(foot, tip, section=heb, material=steel)
m.supports.fix(foot)
h = m.cables.add(head, tip, ea=2.0e8, w=50.0, h=2.0e4)
P = m.cases.add("P", kind="variable")
P.point(tip, fz=-5000.0)
cs = m.cables.static(P, substeps=2)
st = cs.cable(h)
print(f"{cs!r}: {len(cs.cables)} cable(s), H_1 = {st.H:.1f} N, T_max_1 = {st.T_max:.1f} N, "
      f"{cs.iterations} iteration(s)")
print(f"cable statics: H = {st.H / 1e3:.3f} kN, Tmax = {st.T_max / 1e3:.3f} kN, L0 = {st.L0:.5f} m, "
      f"tip deflection {cs.displacement(tip).uz * 1e3:.3f} mm")
print(f"moment at the cantilever root: {cs.forces(cantilever).at(xi=0.0).My / 1e3:.3f} kN.m")
nl = m.stability.nonlinear(P, substeps=2)
t = nl.cable_tension(h)
print(f"large displacements: end tensions {t.t1 / 1e3:.3f} / {t.t2 / 1e3:.3f} kN, "
      f"tip deflection {nl.displacement(tip).uz * 1e3:.3f} mm")
