# Offsets: schematic composite deck, beam offset by 0.6 m below the node line.
import keta

def z(x: float) -> float:     # removes the displayed negative zero
    return 0.0 if abs(x) < 1e-6 else x

L = 10.0
for e in (0.0, -0.6):
    m = keta.Model()
    a, b = m.nodes.add(0, 0, 0), m.nodes.add(L, 0, 0)
    beam = m.bars.add(a, b, section=m.sections.catalog("HEB500"), material=m.materials.steel())
    m.bars.eccentricity(beam, origin=(0.0, 0.0, e), end=(0.0, 0.0, e))   # the same offset at both ends
    m.supports.add(a, block="dx dy dz rx")
    m.supports.add(b, block="dy dz")
    H = m.cases.add("H", kind="variable")
    H.point(b, fx=-200e3)                     # horizontal thrust on the movable support
    state = m.analyze()[H]
    mid = state.forces(beam).at(xi=0.5)
    print(f"e = {e:5.2f} m: N = {mid.N / 1e3:8.2f} kN, My(mid) = {z(mid.My) / 1e3:8.2f} kN.m, "
          f"ux(B) = {state.displacement(b).ux * 1e3:7.4f} mm, ry(B) = {z(state.displacement(b).ry) * 1e3:7.4f} mrad")
