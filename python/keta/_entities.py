"""The entities of a model: light read-only handles (SPEC_API_PYTHON_2.md § 5.1).

An entity is (model, id): it reads the model's current data through the
constant-time accessors of the extension and carries no mutator; every change
goes through the model or its collections. Two entities are equal, and hash
alike, when they are of the same kind and id in the same lineage of models
(a model and the models derived from it: imperfect, copied, re-read ...).
"""

from __future__ import annotations

import math
from typing import TYPE_CHECKING, Any, ClassVar

from keta._enums import DOFS, BarKind, CaseKind

if TYPE_CHECKING:
    from keta._model import Model

__all__ = ["Entity", "Node", "Bar", "Section", "Material", "Support", "Combination", "Cable", "Link",
           "RigidLink", "Constraint", "SkewSupport", "Shell", "Element", "Tendon", "ShellTendon", "Mass",
           "GroundSpring"]

class Entity:
    """Base of the entities: an id (from 1) in a model.

    Attributes
    ----------
    id : int
        The id keta gave it, from 1.
    """

    __slots__ = ("_m", "id")
    _sort: ClassVar[str] = "entity"

    def __init__(self, model: Model, id: int) -> None:  # noqa: A002
        self._m = model
        self.id = id

    @property
    def model(self) -> Model:
        """The model it was created in."""
        return self._m

    def __eq__(self, other: object) -> bool:
        return (isinstance(other, Entity) and other._sort == self._sort and other.id == self.id
                and other._m._lineage is self._m._lineage)

    def __hash__(self) -> int:
        return hash((id(self._m._lineage), self._sort, self.id))

    def __repr__(self) -> str:
        return f"{type(self).__name__}({self.id})"

    def __reduce__(self) -> Any:
        raise TypeError(f"a {type(self).__name__} is a handle on a live model: it does not pickle "
                        "(keep its id, and read it back with m.<collection>[id])")

class Node(Entity):
    """A node: a point of the structure (x, y, z) [m], global axes."""

    __slots__ = ()
    _sort = "node"

    @property
    def xyz(self) -> tuple[float, float, float]:
        """The coordinates (x, y, z) [m]."""
        x, y, z = self._m._raw._node(self.id)
        return (x, y, z)

    @property
    def x(self) -> float:
        """Coordinate x [m]."""
        return float(self._m._raw._node(self.id)[0])

    @property
    def y(self) -> float:
        """Coordinate y [m]."""
        return float(self._m._raw._node(self.id)[1])

    @property
    def z(self) -> float:
        """Coordinate z [m]."""
        return float(self._m._raw._node(self.id)[2])

    def __repr__(self) -> str:
        x, y, z = self.xyz
        return f"Node({self.id}, x={x!r}, y={y!r}, z={z!r})"

class Section(Entity):
    """A cross-section: its properties in SI, local axes y and z.

    The names are those of ``m.sections.props``: ``A`` [m^2], ``Iy``, ``Iz``
    [m^4] (second moments about local y and z), ``J`` [m^4] (Saint-Venant
    torsion constant), ``Avy``, ``Avz`` [m^2] (shear areas; 0 = rigid in
    shear), ``Iw`` [m^6] (warping constant).
    """

    __slots__ = ()
    _sort = "section"

    def _p(self) -> tuple[Any, ...]:
        return tuple(self._m._raw._section(self.id))

    @property
    def name(self) -> str:
        """Its name (the catalogue designation, or the shape and dimensions)."""
        return str(self._p()[0])

    @property
    def shape(self) -> str:
        """``"rect"``, ``"tube"``, ``"circle"``, ``"i_shape"``, ``"box"``, ``"t_shape"``, ``"polygon"`` or ``"props"``."""
        return str(self._p()[1])

    @property
    def A(self) -> float:  # noqa: N802 - the name of the codes
        """Area [m^2]."""
        return float(self._p()[2])

    @property
    def Iy(self) -> float:  # noqa: N802
        """Second moment about local y [m^4]."""
        return float(self._p()[3])

    @property
    def Iz(self) -> float:  # noqa: N802
        """Second moment about local z [m^4]."""
        return float(self._p()[4])

    @property
    def J(self) -> float:  # noqa: N802
        """Saint-Venant torsion constant [m^4]."""
        return float(self._p()[5])

    @property
    def Avy(self) -> float:  # noqa: N802
        """Shear area along local y [m^2] (0: rigid in shear)."""
        return float(self._p()[6])

    @property
    def Avz(self) -> float:  # noqa: N802
        """Shear area along local z [m^2] (0: rigid in shear)."""
        return float(self._p()[7])

    @property
    def Iw(self) -> float:  # noqa: N802
        """Warping constant [m^6] (0: Saint-Venant torsion only)."""
        return float(self._p()[8])

    def __repr__(self) -> str:
        return f"Section({self.id}, {self.name!r})"

class Material(Entity):
    """A material: ``E``, ``G`` [Pa], ``nu``, ``rho`` [kg/m^3], ``alpha`` [1/K].

    A preset of ``m.materials.steel`` or ``m.materials.concrete`` also carries
    its grade and strengths (``fy``, ``fu`` or ``fck``) [Pa]; None otherwise.
    """

    __slots__ = ()
    _sort = "material"

    def _p(self) -> tuple[Any, ...]:
        return tuple(self._m._raw._material(self.id))

    def _grade(self) -> dict[str, Any]:
        found: dict[str, Any] = self._m._meta["materials"].get(self.id, {})
        return found

    @property
    def name(self) -> str:
        """Its name (the grade of a preset)."""
        return str(self._p()[0])

    @property
    def E(self) -> float:  # noqa: N802
        """Young's modulus [Pa]."""
        return float(self._p()[1])

    @property
    def nu(self) -> float:
        """Poisson's ratio."""
        return float(self._p()[2])

    @property
    def G(self) -> float:  # noqa: N802
        """Shear modulus of the bars [Pa] (E / 2(1 + nu) unless given)."""
        return float(self._p()[3])

    @property
    def rho(self) -> float:
        """Density [kg/m^3] (0: massless)."""
        return float(self._p()[4])

    @property
    def alpha(self) -> float:
        """Coefficient of thermal expansion [1/K] (0: none)."""
        return float(self._p()[5])

    @property
    def damping(self) -> float:
        """Material damping ratio (energy-weighted modal damping)."""
        return float(self._p()[6])

    @property
    def grade(self) -> str | None:
        """The grade of a preset (``"S355"``, ``"C30/37"``), None otherwise."""
        return self._grade().get("grade")

    @property
    def fy(self) -> float | None:
        """Yield strength of a steel preset [Pa] (EN 1993-1-1 Table 3.1, t <= 40 mm)."""
        return self._grade().get("fy")

    @property
    def fu(self) -> float | None:
        """Ultimate strength of a steel preset [Pa] (EN 1993-1-1 Table 3.1, t <= 40 mm)."""
        return self._grade().get("fu")

    @property
    def fck(self) -> float | None:
        """Characteristic cylinder strength of a concrete preset [Pa] (EN 1992-1-1 Table 3.1)."""
        return self._grade().get("fck")

    def __repr__(self) -> str:
        return f"Material({self.id}, {self.name!r})"

class Bar(Entity):
    """A bar between two nodes: a beam, a truss or a cable element."""

    __slots__ = ()
    _sort = "bar"

    def _p(self) -> tuple[Any, ...]:
        return tuple(self._m._raw._bar(self.id))

    @property
    def n1(self) -> Node:
        """Its origin node."""
        return Node(self._m, int(self._p()[0]))

    @property
    def n2(self) -> Node:
        """Its end node."""
        return Node(self._m, int(self._p()[1]))

    @property
    def nodes(self) -> tuple[Node, Node]:
        """(origin, end)."""
        p = self._p()
        return Node(self._m, int(p[0])), Node(self._m, int(p[1]))

    @property
    def section(self) -> Section:
        """Its section."""
        return Section(self._m, int(self._p()[2]))

    @property
    def material(self) -> Material:
        """Its material."""
        return Material(self._m, int(self._p()[3]))

    @property
    def kind(self) -> BarKind:
        """``BarKind.BEAM``, ``BarKind.TRUSS`` or ``BarKind.CABLE``."""
        return BarKind(self._p()[4])

    @property
    def roll(self) -> float:
        """Rotation of the local axes y, z about the bar axis [rad]."""
        return float(self._p()[5])

    @property
    def length(self) -> float:
        """Length between its nodes [m]."""
        p = self._p()
        a, b = self._m._raw._node(p[0]), self._m._raw._node(p[1])
        return math.dist(a, b)

    @property
    def midpoint(self) -> tuple[float, float, float]:
        """The middle of its nodes (x, y, z) [m]."""
        p = self._p()
        a, b = self._m._raw._node(p[0]), self._m._raw._node(p[1])
        return ((a[0] + b[0]) / 2, (a[1] + b[1]) / 2, (a[2] + b[2]) / 2)

    def __repr__(self) -> str:
        p = self._p()
        return f"Bar({self.id}, n1={p[0]}, n2={p[1]})"

class Support(Entity):
    """The support of a node (its id is the node's): blocked DOFs and springs."""

    __slots__ = ()
    _sort = "support"

    def _p(self) -> tuple[Any, ...]:
        p = self._m._raw._support(self.id)
        if p is None:
            from keta.errors import NotFoundError

            raise NotFoundError(f"node {self.id} has no support any more", kind="support", id=self.id)
        return tuple(p)

    @property
    def node(self) -> Node:
        """The supported node."""
        return Node(self._m, self.id)

    @property
    def blocked(self) -> str:
        """The rigidly blocked DOFs, ``"dx dy dz rx ry rz"`` order (``""``: none)."""
        fixed = self._p()[0]
        return " ".join(d for d, f in zip(DOFS, fixed) if f)

    @property
    def springs(self) -> dict[str, float]:
        """The elastic springs by DOF [N/m, N m/rad] (the non-zero ones)."""
        k = self._p()[1]
        return {d: float(v) for d, v in zip(DOFS, k) if v}

    def __repr__(self) -> str:
        return f"Support(node={self.id}, blocked={self.blocked!r})"

class Combination(Entity):
    """A linear combination of load cases: ``terms`` {case: factor}."""

    __slots__ = ()
    _sort = "combination"

    @property
    def name(self) -> str:
        """Its name."""
        return str(self._m._raw._combination(self.id)[0])

    @property
    def terms(self) -> dict[Any, float]:
        """{case: factor}, in the order given."""
        from keta._cases import Case

        return {Case(self._m, int(c)): float(f) for c, f in self._m._raw._combination(self.id)[1]}

    @property
    def set_name(self) -> str | None:
        """The name of the generated set (``m.combinations.generate``) it belongs to, None if added by hand."""
        found: str | None = self._m._meta["combination_sets"].get(self.id)
        return found

    def __repr__(self) -> str:
        return f"Combination({self.id}, {self.name!r})"

class Cable(Entity):
    """An elastic catenary between two nodes (m.cables)."""

    __slots__ = ()
    _sort = "cable"

    @property
    def n1(self) -> Node:
        """Its first node."""
        return Node(self._m, int(self._m._raw._cable(self.id)[0]))

    @property
    def n2(self) -> Node:
        """Its second node."""
        return Node(self._m, int(self._m._raw._cable(self.id)[1]))

    @property
    def ea(self) -> float:
        """Axial rigidity EA [N]."""
        return float(self._m._raw._cable(self.id)[2])

    @property
    def w(self) -> float:
        """Weight per unstrained length [N/m]."""
        return float(self._m._raw._cable(self.id)[3])

class Link(Entity):
    """An elastic link between two nodes (m.links.add)."""

    __slots__ = ()
    _sort = "link"

class RigidLink(Entity):
    """A rigid link tying slave nodes to a master node (m.links.rigid)."""

    __slots__ = ()
    _sort = "rigid_link"

class Constraint(Entity):
    """A linear multi-point constraint sum(c_i u_i) = 0 (m.links.constraint)."""

    __slots__ = ()
    _sort = "constraint"

class SkewSupport(Entity):
    """A support in rotated axes (m.supports.skew)."""

    __slots__ = ()
    _sort = "skew_support"

class GroundSpring(Link):
    """A nonlinear ground spring of a node (m.supports.ground_spring): an elastic link from a new
    fixed node, so it is read and passed as a ``Link`` (same id, equal to ``m.links[id]``)."""

    __slots__ = ()

class Shell(Entity):
    """A flat facet shell on three nodes (m.shells)."""

    __slots__ = ()
    _sort = "shell"

class Element(Entity):
    """A continuum element (m.elements)."""

    __slots__ = ()
    _sort = "element"

class Tendon(Entity):
    """A prestressing tendon along a chain of bars (m.tendons.add)."""

    __slots__ = ()
    _sort = "tendon"

class ShellTendon(Entity):
    """A prestressing tendon in the shells (m.tendons.shell)."""

    __slots__ = ()
    _sort = "shell_tendon"

class Mass(Entity):
    """A point mass lumped on a node (m.masses.add)."""

    __slots__ = ()
    _sort = "mass"

def case_kind(model: Model, cid: int) -> CaseKind:
    """The kind of a load case of the model (PERMANENT unless given)."""
    found: CaseKind = model._meta["case_kinds"].get(cid, CaseKind.PERMANENT)
    return found
