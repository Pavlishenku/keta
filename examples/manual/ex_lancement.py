# Steel deck of 60 m (0.45 m² of steel) launched on a circular alignment of 300 m radius,
# piers every 30 m. Reactions and overhang at a few positions, envelope of the moments.
import keta

R, L, n = 300.0, 60.0, 60
m = keta.Model()
steel = m.materials.add(E=210e9, nu=0.3, rho=7850.0)
section = m.sections.props(A=0.45, Iy=0.60, Iz=2.5, J=0.9)
path = m.construction.path_point                             # (point, tangent) at the arc length s
nodes = [m.nodes.add(*path(L * i / n, kind="circular", radius=R)[0]) for i in range(n + 1)]
deck = m.bars.chain(nodes, section=section, material=steel).bars

piers = [0.0, 30.0, 60.0]
r = m.construction.launch_on_path(deck, piers=piers, advances=[20.0, 45.0, 58.0, 75.0], kind="circular",
                                  radius=R)
for p in r.positions:
    if not p.stable:
        print(f"advance {p.advance:5.1f} m: fewer than two piers under the deck")
        continue
    reactions = ", ".join(f"{v / 1e3:7.1f}" for v in p.reaction)
    print(f"advance {p.advance:5.1f} m: reactions [{reactions}] kN, front overhang "
          f"{p.front_overhang:.1f} m" + (" (uplift)" if any(p.uplift) else ""))
weight = 7850.0 * 0.45 * 9.80665 * L
print(f"deck weight {weight / 1e3:.1f} kN; extreme moments {r.m_min.min() / 1e3:.0f} and "
      f"{r.m_max.max() / 1e3:.0f} kN.m")
