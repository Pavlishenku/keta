# Combinaisons et enveloppes : poutre continue 2 x 10 m, charges permanentes et
# charges d'exploitation travée par travée ; combinaisons, enveloppe et extrême EN 1990.
import numpy as np
import keta
from keta.params import Action

m = keta.Model()
sec = m.sections.props(A=0.4, Iy=0.02, Iz=0.01, J=0.01)
ligne = m.bars.line((0, 0, 0), (20, 0, 0), n=20, section=sec, material=m.materials.concrete())
nd, b = ligne.nodes, ligne.bars                           # 21 nœuds, 20 barres de 1 m
m.supports.add(nd[0], block="dx dy dz rx")
m.supports.add(nd[10], block="dy dz")
m.supports.add(nd[20], block="dy dz")
G = m.cases.add("G", kind="permanent")
G.udl(b, wz=-20e3)                                        # 20 kN/m
Q1 = m.cases.add("Q1", kind="variable")
Q1.udl(b[:10], wz=-15e3)                                  # travée 1
Q2 = m.cases.add("Q2", kind="variable")
Q2.udl(b[10:], wz=-15e3)                                  # travée 2
m.combinations.add("ELU deux travées", {G: 1.35, Q1: 1.5, Q2: 1.5})
m.combinations.add("ELU travée 1", {G: 1.35, Q1: 1.5})
r = m.analyze(stations=11)
print(r)
for res in r.combinations:
    print(f"{res.name} : M sur appui = {res.forces(b[9]).My[-1] / 1e3:8.2f} kN.m, "
          f"M en x = 4 m = {res.forces(b[3]).My[-1] / 1e3:8.2f} kN.m")

# Enveloppe programmée : G toujours présent (1,35 ou 1,0), chaque Q présent (1,5) ou absent
env = {}
for bi in b:
    g, q1, q2 = (r[c].forces(bi).My for c in (G, Q1, Q2))   # colonnes numpy
    vals = [gG * g + a * q1 + c * q2 for gG in (1.0, 1.35) for a in (0.0, 1.5) for c in (0.0, 1.5)]
    env[bi] = (np.min(vals, axis=0), np.max(vals, axis=0))
mmin = min(lo.min() for lo, _ in env.values())
mmax = max(hi.max() for _, hi in env.values())
print(f"enveloppe de My : min {mmin / 1e3:.2f} kN.m (travées), max {mmax / 1e3:.2f} kN.m (appui)")

# Extrême exact d'une réponse selon l'EN 1990 (effets des actions unitaires fournis)
e = {c: r[c].forces(b[9]).My[-1] for c in (G, Q1, Q2)}
x = m.combinations.extreme(e, actions=[Action(Q1, psi0=0.7), Action(Q2, psi0=0.7)],
                           state="uls", maximise=True)
print(f"EN 1990, ELU, max du moment sur appui : {x.value / 1e3:.2f} kN.m ; {x.label} ; "
      f"termes {[(c.name, round(f, 4)) for c, f in x.terms.items()]}")
x = m.combinations.extreme(e, actions=[Action(Q1, psi0=0.7), Action(Q2, psi0=0.7)],
                           state="characteristic", maximise=True)
print(f"EN 1990, ELS caractéristique : {x.value / 1e3:.2f} kN.m ; "
      f"termes {[(c.name, round(f, 4)) for c, f in x.terms.items()]}")
