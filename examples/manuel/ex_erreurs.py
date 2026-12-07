# Détection des erreurs : entité absente (NotFoundError), donnée invalide (ModelError),
# entier à la place d'une entité (IdKindError), mécanisme (MechanismError).
import keta

m = keta.Model()
a, b = m.nodes.add(0, 0, 0), m.nodes.add(6, 0, 0)
poutre = m.bars.add(a, b, section=m.sections.rect(0.2, 0.4), material=m.materials.steel())
P = m.cases.add("P", kind="variable")
P.point(b, fz=-1e3)

try:
    m.sections.catalog("IPE999")
except keta.NotFoundError as e:                  # dérive de KeyError
    print("NotFoundError  :", e)

try:
    P.udl(poutre, wz=-1.0, frame="oblique")
except keta.ModelError as e:                     # dérive de ValueError
    print("ModelError     :", e)

try:
    m.supports.fix(1)  # type: ignore[arg-type]  # un entier à la place d'un nœud
except keta.errors.IdKindError as e:             # dérive de TypeError
    print("IdKindError    :", e)

for probleme in m.validate():                    # contrôle sans calcul
    print("validate()     :", probleme.split(" — ")[0])

try:
    m.analyze()                                  # aucun appui : mécanisme
except keta.MechanismError as e:
    print("MechanismError :", str(e).splitlines()[0])
    print("  nœud", e.node.id, "composante", e.dof)

m.supports.fix(a)
r = m.analyze()
try:
    r["Q"]                                       # aucun cas de ce nom
except keta.NotFoundError as e:
    print("NotFoundError  :", e)
