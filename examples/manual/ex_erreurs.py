# Error detection: missing entity (NotFoundError), invalid data (ModelError),
# integer in place of an entity (IdKindError), mechanism (MechanismError).
import keta

m = keta.Model()
a, b = m.nodes.add(0, 0, 0), m.nodes.add(6, 0, 0)
beam = m.bars.add(a, b, section=m.sections.rect(0.2, 0.4), material=m.materials.steel())
P = m.cases.add("P", kind="variable")
P.point(b, fz=-1e3)

try:
    m.sections.catalog("IPE999")
except keta.NotFoundError as e:                  # derives from KeyError
    print("NotFoundError: ", e)

try:
    P.udl(beam, wz=-1.0, frame="oblique")
except keta.ModelError as e:                     # derives from ValueError
    print("ModelError:    ", e)

try:
    m.supports.fix(1)  # type: ignore[arg-type]  # an integer in place of a node
except keta.errors.IdKindError as e:             # derives from TypeError
    print("IdKindError:   ", e)

for problem in m.validate():                     # check without analysis
    print("validate():    ", problem.split(" — ")[0])

try:
    m.analyze()                                  # no support: mechanism
except keta.MechanismError as e:
    print("MechanismError:", str(e).splitlines()[0])
    print("  node", e.node.id, "component", e.dof)

m.supports.fix(a)
r = m.analyze()
try:
    r["Q"]                                       # no case of that name
except keta.NotFoundError as e:
    print("NotFoundError: ", e)
