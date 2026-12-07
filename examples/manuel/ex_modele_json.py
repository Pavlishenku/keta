# Commandes générales : description, validation, sauvegarde et relecture d'un modèle.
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
T1 = m.cases.add("travée 1 chargée", kind="variable")
T1.udl(b[0], wz=-20e3)

print(m)                                   # résumé du modèle
print("noeuds :", len(m.nodes), " barres :", len(m.bars))
print("problèmes détectés :", m.validate())

texte = keta.files.to_json(m)              # modèle complet en JSON
d = json.loads(texte)
print("rubriques JSON :", sorted(k for k in d if d[k]))
m2 = keta.files.from_json(texte)           # relecture : même lignée que m
r1 = m.analyze()[T1].displacement(n[1]).ry
r2 = m2.analyze()[T1].displacement(n[1]).ry   # les entités de m valent dans m2
print(f"rotation sur appui : {r1:.6e} rad (original), {r2:.6e} rad (relu)")
assert r1 == r2

script = keta.files.export_script(m)       # le modèle sous forme de script Python
print("script exporté :", len(script.splitlines()), "lignes ; début :")
print("\n".join(script.splitlines()[:3]))
print("version du module :", keta.__version__)
