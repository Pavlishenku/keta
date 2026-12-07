# Beam on elastic soil (Winkler): ground beam of 40 m under a centred load of 500 kN,
# compared with Hetényi's infinite beam: the solution is exact whatever the mesh.
import keta

L, P, k = 40.0, 500e3, 40e6               # length [m], load [N], modulus x width [N/m per m]
EI = 30e9 * 1.0 * 0.8**3 / 12
lam = (k / (4 * EI)) ** 0.25
print(f"characteristic length 1/lambda = {1 / lam:.3f} m")
print(f"infinite beam: w0 = {-P * lam / (2 * k) * 1e3:.4f} mm, M0 = {P / (4 * lam) / 1e3:.3f} kN.m")

for n in (2, 8, 40):
    m = keta.Model()
    sec = m.sections.props(A=0.8, Iy=1.0 * 0.8**3 / 12, Iz=0.8 * 1.0**3 / 12, J=0.1)  # rigid in shear
    mat = m.materials.add(E=30e9, nu=0.2)
    line = m.bars.line((0, 0, 0), (L, 0, 0), n, section=sec, material=mat)
    for b in line.bars:
        m.bars.foundation(b, kfz=k)       # vertical elastic foundation (local z = Z)
    mid = line.nodes[n // 2]
    m.supports.add(mid, block="dx dy rx rz")      # out-of-plane movements restrained
    Q = m.cases.add("P", kind="variable")
    Q.point(mid, fz=-P)
    state = m.analyze()[Q]
    w0 = state.displacement(mid).uz
    M0 = state.forces(line.bars[n // 2]).at(xi=0.0).My
    assert abs(state.sum_reactions().fz) < 1e-3     # the whole load goes into the soil
    print(f"{n:4d} bars: w0 = {w0 * 1e3:.4f} mm, M0 = {-M0 / 1e3:.3f} kN.m")
