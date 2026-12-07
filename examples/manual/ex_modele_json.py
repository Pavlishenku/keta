# General commands: description, validation, saving and reading back of a model.
import json
import keta

m = keta.Model()
n = [m.nodes.add(5.0 * i, 0.0, 0.0) for i in range(3)]
s = m.sections.rect(0.30, 0.60)
c = m.materials.concrete()                 # C30/37
b = [m.bars.add(n[i], n[i + 1], section=s, material=c) for i in range(2)]
m.supports.add(n[0], block="dx dy dz rx")
for nd in n[1:]:
    m.supports.add(nd, block="dy dz rx")
S1 = m.cases.add("span 1 loaded", kind="variable")
S1.udl(b[0], wz=-20e3)

print(m)                                   # model summary
print("nodes:", len(m.nodes), " bars:", len(m.bars))
print("problems detected:", m.validate())

text = keta.files.to_json(m)               # full model in JSON
d = json.loads(text)
print("JSON sections:", sorted(k for k in d if d[k]))
m2 = keta.files.from_json(text)            # reading back: same lineage as m
r1 = m.analyze()[S1].displacement(n[1]).ry
r2 = m2.analyze()[S1].displacement(n[1]).ry   # the entities of m are valid in m2
print(f"rotation over support: {r1:.6e} rad (original), {r2:.6e} rad (read back)")
assert r1 == r2

script = keta.files.export_script(m)       # the model as a Python script
print("exported script:", len(script.splitlines()), "lines; start:")
print("\n".join(script.splitlines()[:3]))
print("module version:", keta.__version__)
