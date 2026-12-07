# Simple portal frame analysed, saved, then read back: the forces read back are bit-for-bit identical.
import os
import tempfile
import numpy as np
import keta

m = keta.Model()
a, b, c = m.nodes.add(0, 0, 0), m.nodes.add(0, 0, 4), m.nodes.add(6, 0, 4)
steel = m.materials.add(E=210e9, nu=0.3, rho=7850.0)
section = m.sections.rect(0.2, 0.4)
column = m.bars.add(a, b, section=section, material=steel)
beam = m.bars.add(b, c, section=section, material=steel)
m.supports.fix(a)
m.supports.add(c, block="dy dz")
G = m.cases.add("G", kind="permanent")
G.udl(beam, wz=-20e3)
W = m.cases.add("W", kind="variable")
W.point(b, fx=15e3)

r = m.analyze(stations=5)
path = os.path.join(tempfile.mkdtemp(), "frame.json")
r.save(path, note="portal frame, variant A")
info = keta.files.results_info(path)
print(f"schema {info.schema_version}, note “{info.note}”, {info.cases} cases")

reread = keta.files.read_results(m, path)
identical = all(np.array_equal(reread[k].forces(bar).to_numpy(), r[k].forces(bar).to_numpy())
                for k in (G, W) for bar in (column, beam))
print("forces read back identical:", identical)
print(f"moment at the column head, case G: {reread[G].forces(column).My[-1] / 1e3:.2f} kN.m")
