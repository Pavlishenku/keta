# Special staged analyses: construction in large displacements (segment placed on the
# tangent of the deformed cantilever) and fibre column creeping between two stages.
import math
import keta
from keta.params import CreepingLaw, ElasticLaw, FiberSection, FiberStage, KelvinChain, Stage

# 1) Cantilever of 4 m built in two segments of 2 m; a moment at the end of the first segment
m = keta.Model()
cantilever = m.bars.line((0, 0, 0), (4, 0, 0), n=8, section=m.sections.props(A=1e-2, Iy=1e-5, Iz=1e-5, J=2e-5),
                         material=m.materials.add(E=2e11, nu=0.3))
nd, b = cantilever.nodes, cantilever.bars
m.supports.fix(nd[0])
for x in nd[1:]:
    m.supports.add(x, block="dy rx rz")                     # bending in the x-z plane
C = m.cases.add("moment", kind="variable")
C.point(nd[4], my=0.2 * 2e6 / 2.0)                          # end rotation of 0.2 rad
states = m.construction.staged_large_displacements([Stage(activate=tuple(b[:4]), case=C),
                                                     Stage(activate=tuple(b[4:]))])
print(f"stage 1: rotation at x = 2 m: {states[0][nd[4]].ry:.6f} rad, deflection {states[0][nd[4]].uz * 1e3:.3f} mm")
print(f"stage 2: rotation at x = 4 m: {states[1][nd[8]].ry:.6f} rad, deflection {states[1][nd[8]].uz * 1e3:.3f} mm")

# 2) Fibre column of 3 m (section 0.30 x 0.30 m), loaded to 9 MPa, Kelvin creep
#    (a = 2/E, tau = 60 days) for 300 days: eps = s/E + s a (1 - exp(-t / tau))
m = keta.Model()
s = m.sections.props(A=0.09, Iy=0.09**2 / 12, Iz=0.09**2 / 12, J=1e-3)
a_, b_ = m.nodes.add(0, 0, 0), m.nodes.add(0, 0, 3)
column = m.bars.add(a_, b_, section=s, material=m.materials.add(E=3e10, nu=0.2))
m.supports.fix(a_)
m.supports.add(b_, block="dx dy rx ry rz")
N = m.cases.add("compression", kind="permanent")
N.point(b_, fz=-0.09 * 9e6)
law = CreepingLaw(ElasticLaw(E=3e10), creep=KelvinChain(a=[2 / 3e10], tau=[60.0]))
r = m.material_nonlinear.fiber_frame({column: FiberSection(0.3, 0.3, 2, 2, law)},
                                     stages=[FiberStage(activate=(column,), case=N,
                                                        duration=300.0, time_steps=6)])
eps = r.displacement(b_).uz / 3
print(f"fibres: strain at 300 days = {eps * 1e6:.3f} µm/m; "
      f"closed form {-9e6 / 3e10 * (1 + 2 * (1 - math.exp(-300 / 60))) * 1e6:.3f} µm/m")
print("dates of the trace [days]:", [round(float(t), 1) for t in r.time])
