# Three wires (copper, steel, copper) carrying a rigid beam: force Q at mid-beam and
# uniform temperature rise dT of the three wires.
import keta
from keta.kinds import BarKind, CaseKind
from keta.units import GPa, MPa, kN, mm

Ec, ac, Es, as_ = 110 * GPa, 16.5e-6, 210 * GPa, 12e-6   # copper, steel: moduli [Pa], expansion [1/K]
A, L, e, Q, dT = 50e-6, 0.5, 0.25, 15 * kN, 30.0          # area, length, spacing, force, temperature rise

m = keta.Model()
copper = m.materials.add(E=Ec, nu=0.3, alpha=ac)
steel = m.materials.add(E=Es, nu=0.3, alpha=as_)
wire = m.sections.props(A=A, Iy=1e-12, Iz=1e-12, J=1e-12)
top = [m.nodes.add(x, 0, 0) for x in (-e, 0, e)]
bottom = [m.nodes.add(x, 0, -L) for x in (-e, 0, e)]
wires = [m.bars.add(t, b, section=wire, material=mat, kind=BarKind.TRUSS)
         for t, b, mat in zip(top, bottom, (copper, steel, copper))]
for t, b in zip(top, bottom):
    m.supports.fix(t)
    m.supports.add(b, block="dx dy")
for b in (bottom[0], bottom[2]):                      # rigid beam: same vertical displacement
    m.links.constraint([(b, "dz", 1.0), (bottom[1], "dz", -1.0)])
load = m.cases.add("force and heating", kind=CaseKind.VARIABLE)
load.point(bottom[1], fz=-Q)
load.thermal(wires, dt=dT)
case = m.analyze()[load]

# Closed form: equilibrium sigma_s + 2 sigma_c = Q / A, equal elongations of the three wires
sc = (Q / A - Es * (ac - as_) * dT) / (2 + Es / Ec)
ss = Q / A - 2 * sc
w = -(ss / Es + as_ * dT) * L
for name, v, ref in (("stress, steel  [MPa]", case.forces(wires[1]).at(xi=0).N / A / MPa, ss / MPa),
                     ("stress, copper [MPa]", case.forces(wires[0]).at(xi=0).N / A / MPa, sc / MPa),
                     ("beam displacement [mm]", case.displacement(bottom[1]).uz / mm, w / mm)):
    diff = 100 * (v - ref) / ref
    print(f"{name:24s} keta {v:9.4f}  closed form {ref:9.4f}  diff. {round(diff, 4) + 0:.4f} %")
    assert abs(diff) < 1e-7
