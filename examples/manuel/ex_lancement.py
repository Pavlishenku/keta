# Tablier métallique de 60 m (0,45 m² d'acier) poussé sur un tracé circulaire de 300 m de rayon,
# piles tous les 30 m. Réactions et porte-à-faux à quelques positions, enveloppe des moments.
import keta

R, L, n = 300.0, 60.0, 60
m = keta.Model()
acier = m.materials.add(E=210e9, nu=0.3, rho=7850.0)
section = m.sections.props(A=0.45, Iy=0.60, Iz=2.5, J=0.9)
trace = m.construction.path_point                            # (point, tangente) à l'abscisse curviligne s
noeuds = [m.nodes.add(*trace(L * i / n, kind="circular", radius=R)[0]) for i in range(n + 1)]
tablier = m.bars.chain(noeuds, section=section, material=acier).bars

piles = [0.0, 30.0, 60.0]
r = m.construction.launch_on_path(tablier, piers=piles, advances=[20.0, 45.0, 58.0, 75.0], kind="circular",
                                  radius=R)
for p in r.positions:
    if not p.stable:
        print(f"avance {p.advance:5.1f} m : moins de deux piles sous le tablier")
        continue
    reactions = ", ".join(f"{v / 1e3:7.1f}" for v in p.reaction)
    print(f"avance {p.advance:5.1f} m : réactions [{reactions}] kN, porte-à-faux avant "
          f"{p.front_overhang:.1f} m" + (" (soulèvement)" if any(p.uplift) else ""))
poids = 7850.0 * 0.45 * 9.80665 * L
print(f"poids du tablier {poids / 1e3:.1f} kN ; moments extrêmes {r.m_min.min() / 1e3:.0f} et "
      f"{r.m_max.max() / 1e3:.0f} kN.m")
