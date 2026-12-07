# Suspension bridge: a deck of 21 spans of 10 m hung from a main cable between two saddles
# 240 m apart. Form finding of the cable under the hanger loads, assembly, then
# hangers at their unstressed length, two-stage correction of the unstressed lengths of the cable (the stiff
# deck carries part of the load).
import keta
from keta.kinds import Case
from keta.params import Suspension

def bridge() -> tuple[keta.Model, Case, Suspension, float]:
    m = keta.Model()
    steel = m.materials.add(E=200e9, nu=0.3, rho=0.0)
    wire = m.materials.add(E=195e9, nu=0.3, rho=7850.0)
    rod = m.materials.add(E=160e9, nu=0.3, rho=0.0)
    s_deck = m.sections.props(A=0.5, Iy=0.8, Iz=5.0, J=1.0)
    s_cable = m.sections.props(A=0.30, Iy=1e-6, Iz=1e-6, J=1e-6)
    s_hanger = m.sections.props(A=0.01, Iy=1e-8, Iz=1e-8, J=1e-8)
    nh, x0, dx, q = 21, 20.0, 10.0, 150e3
    nodes = [m.nodes.add(x0 - dx / 2, 0, 5.0)] + [m.nodes.add(x0 + dx * i, 0, 5.0) for i in range(nh)] \
        + [m.nodes.add(x0 + dx * (nh - 1) + dx / 2, 0, 5.0)]
    deck = m.bars.chain(nodes, section=s_deck, material=steel)
    m.supports.add(nodes[0], block="dx dy rx")               # the deck is hung, not supported
    m.supports.add(nodes[-1], block="dy")
    D = m.cases.add("deck", kind="permanent")
    D.udl(deck.bars, wz=-q)
    data = Suspension(left=(0, 0, 40), right=(240, 0, 40), hanger_x=tuple(x0 + dx * i for i in range(nh)),
                      hanger_load=(q * dx,) * nh, hanger_deck_nodes=tuple(nodes[1:-1]), cable_material=wire,
                      cable_section=s_cable, hanger_material=rod, hanger_section=s_hanger, target_sag=25.0)
    return m, D, data, q * dx * nh

# 1. form finding alone: horizontal tension and unstressed length of the cable
m, D, data, weight = bridge()
shape = keta.sections.form_find_cable(data.left, data.right, hanger_x=data.hanger_x, hanger_load=data.hanger_load,
                                      ea=195e9 * 0.30, w=7850.0 * 0.30 * 9.80665, target_sag=25.0)
print(f"shape: H = {shape.H / 1e6:.2f} MN, sag {shape.sag:.3f} m, unstressed length {shape.total_l0:.3f} m")

# 2. assembly in the model and equilibrium under the deck weight
sm = m.suspension.build(data)
r = m.cables.static(D)
deviation = max(abs(r.displacement(n).uz) for n in sm.cable_nodes[1:-1])
print(f"assembled: {len(sm.cables)} cable segments, {len(sm.hanger_bars)} hangers; "
      f"vertical reaction {r.sum_reactions().fz / 1e6:.3f} MN for {weight / 1e6:.3f} MN of deck; "
      f"cable off its profile by {deviation * 1e3:.2f} mm")

# 3. the same hangers at their unstressed length: their length defect goes into the permanent case
m1, D1, data1, _ = bridge()
sm1 = m1.suspension.build(data1, hanger_fit_case=D1)
r1 = m1.cables.static(D1)
defl = min(r.displacement(n).uz for n in data.hanger_deck_nodes)
defl1 = min(r1.displacement(n).uz for n in data1.hanger_deck_nodes)
print(f"hangers: placed stress-free, the deck goes down by {-defl * 1e3:.1f} mm; at their unstressed length "
      f"(from {min(sm1.hanger_l0):.3f} to {max(sm1.hanger_l0):.3f} m), by {-defl1 * 1e3:.1f} mm")

# 4. two-stage correction: the unstressed lengths bring the cable back onto its profile
m2, D2, data2, _ = bridge()
u = m2.suspension.solve_uelm(data2, D2, tol=1e-10)
r2 = m2.cables.static(D2)
deviation2 = max(abs(r2.displacement(n).uz) for n in u.cable_nodes[1:-1])
print(f"two stages: deviation {u.extra['deviation_stage1'] * 1e3:.2f} mm before correction, {deviation2 * 1e3:.4f} mm after, "
      f"{u.extra['iterations']} iterations; total unstressed length {sum(u.extra['l0']):.3f} m")
assert deviation2 < 1e-7 and abs(r.sum_reactions().fz - weight - 7850.0 * 0.30 * 9.80665 * shape.total_l0) < 1e-6 * weight
