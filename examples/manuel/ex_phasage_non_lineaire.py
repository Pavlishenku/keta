# Phasages particuliers : construction en grands déplacements (segment posé sur la
# tangente de la console déformée) et poteau à fibres fluant entre deux phases.
import math
import keta
from keta.params import CreepingLaw, ElasticLaw, FiberSection, FiberStage, KelvinChain, Stage

# 1) Console de 4 m construite en deux segments de 2 m ; un couple en bout du premier segment
m = keta.Model()
console = m.bars.line((0, 0, 0), (4, 0, 0), n=8, section=m.sections.props(A=1e-2, Iy=1e-5, Iz=1e-5, J=2e-5),
                      material=m.materials.add(E=2e11, nu=0.3))
nd, b = console.nodes, console.bars
m.supports.fix(nd[0])
for x in nd[1:]:
    m.supports.add(x, block="dy rx rz")                     # flexion dans le plan x-z
C = m.cases.add("couple", kind="variable")
C.point(nd[4], my=0.2 * 2e6 / 2.0)                          # rotation d'extrémité 0,2 rad
etats = m.construction.staged_large_displacements([Stage(activate=tuple(b[:4]), case=C),
                                                    Stage(activate=tuple(b[4:]))])
print(f"phase 1 : rotation en x = 2 m : {etats[0][nd[4]].ry:.6f} rad, flèche {etats[0][nd[4]].uz * 1e3:.3f} mm")
print(f"phase 2 : rotation en x = 4 m : {etats[1][nd[8]].ry:.6f} rad, flèche {etats[1][nd[8]].uz * 1e3:.3f} mm")

# 2) Poteau de 3 m en fibres (section 0,30 x 0,30 m), chargé à 9 MPa, fluage de Kelvin
#    (a = 2/E, tau = 60 j) pendant 300 jours : eps = s/E + s a (1 - exp(-t / tau))
m = keta.Model()
s = m.sections.props(A=0.09, Iy=0.09**2 / 12, Iz=0.09**2 / 12, J=1e-3)
a_, b_ = m.nodes.add(0, 0, 0), m.nodes.add(0, 0, 3)
poteau = m.bars.add(a_, b_, section=s, material=m.materials.add(E=3e10, nu=0.2))
m.supports.fix(a_)
m.supports.add(b_, block="dx dy rx ry rz")
N = m.cases.add("compression", kind="permanent")
N.point(b_, fz=-0.09 * 9e6)
loi = CreepingLaw(ElasticLaw(E=3e10), creep=KelvinChain(a=[2 / 3e10], tau=[60.0]))
r = m.material_nonlinear.fiber_frame({poteau: FiberSection(0.3, 0.3, 2, 2, loi)},
                                     stages=[FiberStage(activate=(poteau,), case=N,
                                                        duration=300.0, time_steps=6)])
eps = r.displacement(b_).uz / 3
print(f"fibres : déformation à 300 j = {eps * 1e6:.3f} µm/m ; "
      f"forme fermée {-9e6 / 3e10 * (1 + 2 * (1 - math.exp(-300 / 60))) * 1e6:.3f} µm/m")
print("dates de la trace [j] :", [round(float(t), 1) for t in r.time])
