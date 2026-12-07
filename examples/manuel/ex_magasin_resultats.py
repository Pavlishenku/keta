# Portique simple calculé, enregistré, puis relu : les efforts relus sont identiques au bit près.
import os
import tempfile
import numpy as np
import keta

m = keta.Model()
a, b, c = m.nodes.add(0, 0, 0), m.nodes.add(0, 0, 4), m.nodes.add(6, 0, 4)
acier = m.materials.add(E=210e9, nu=0.3, rho=7850.0)
section = m.sections.rect(0.2, 0.4)
poteau = m.bars.add(a, b, section=section, material=acier)
traverse = m.bars.add(b, c, section=section, material=acier)
m.supports.fix(a)
m.supports.add(c, block="dy dz")
G = m.cases.add("G", kind="permanent")
G.udl(traverse, wz=-20e3)
W = m.cases.add("W", kind="variable")
W.point(b, fx=15e3)

r = m.analyze(stations=5)
chemin = os.path.join(tempfile.mkdtemp(), "portique.json")
r.save(chemin, note="portique, variante A")
info = keta.files.results_info(chemin)
print(f"schéma {info.schema_version}, note « {info.note} », {info.cases} cas")

relu = keta.files.read_results(m, chemin)
identique = all(np.array_equal(relu[k].forces(barre).to_numpy(), r[k].forces(barre).to_numpy())
                for k in (G, W) for barre in (poteau, traverse))
print("efforts relus identiques :", identique)
print(f"moment en tête de poteau, cas G : {relu[G].forces(poteau).My[-1] / 1e3:.2f} kN.m")
