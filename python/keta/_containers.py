"""The collections of a model: creation and access (SPEC_API_PYTHON_2.md § 5.2).

``m.nodes``, ``m.bars``, ``m.sections`` ... create the entities (``add`` and
named constructors) and give them back by id (``m.nodes[12]``), by name for
the cases and combinations (``m.cases["G"]``), by query (``where``, ``near``)
or as a table (``to_frame``, pandas).
"""

from __future__ import annotations

import importlib
import math
from collections.abc import Callable, Iterable, Iterator, Mapping, Sequence
from typing import TYPE_CHECKING, Any, Generic, Literal, TypeVar, overload

from keta import _guard as g
from keta._cases import Case
from keta._entities import (
    Bar,
    Cable,
    Combination,
    Constraint,
    Element,
    Entity,
    GroundSpring,
    Link,
    Mass,
    Material,
    Node,
    RigidLink,
    Section,
    Shell,
    ShellTendon,
    SkewSupport,
    Support,
    Tendon,
)
from keta._enums import (
    DOFS,
    BarKind,
    BarMassKind,
    CaseKind,
    DofName,
    ElementKind,
    Jack,
    State,
    Taper,
    coerce,
)
from keta.errors import _from_extension
from keta.errors import ModelError, NotFoundError, UnknownKeyError

if TYPE_CHECKING:
    from keta._analyses import Tuning
    from keta._model import Model
    from keta.results import CableStatic

E = TypeVar("E", bound=Entity)
Vec3 = tuple[float, float, float]

__all__ = ["Collection", "Nodes", "Bars", "Sections", "Materials", "Supports", "Cases", "Combinations",
           "Cables", "Links", "Shells", "Elements", "Tendons", "Masses", "NodeChain", "BarChain", "Chain"]

def _pd() -> Any:
    try:
        return importlib.import_module("pandas")
    except ImportError:  # pragma: no cover - pandas is optional
        raise ImportError("to_frame needs pandas (pip install pandas)") from None

def _blocks(where: str, text: str) -> list[bool]:
    words = text.lower().split()
    for w in words:
        if w not in DOFS:
            raise ModelError(f"{where}: unknown DOF {w!r} (dx dy dz rx ry rz){g.suggest(w, DOFS)}")
    return [d in words for d in DOFS]

class Collection(Generic[E]):
    """The entities of one kind of a model: ``len``, iteration, ``[id]``, ``where``, ``to_frame``."""

    _entity: type[Entity] = Entity
    _sort = "entity"
    _plural = "entities"

    def __init__(self, model: Model) -> None:
        self._m = model

    def _make(self, i: int) -> E:
        return self._entity(self._m, i)  # type: ignore[return-value]

    @property
    def ids(self) -> list[int]:
        """The ids of the entities, in the model's order."""
        return list(self._m._idset(self._sort))

    def __len__(self) -> int:
        return len(self._m._idset(self._sort))

    def __iter__(self) -> Iterator[E]:
        return (self._make(i) for i in list(self._m._idset(self._sort)))

    def __contains__(self, item: object) -> bool:
        if isinstance(item, self._entity):
            return item._m._lineage is self._m._lineage and item.id in self._m._idset(self._sort)
        return False

    def __getitem__(self, key: int) -> E:
        if isinstance(key, self._entity):
            self._m._ref(key, self._entity, f"m.{self._plural}[...]")
            return self._make(key.id)
        if isinstance(key, bool) or not isinstance(key, int):
            raise TypeError(f"m.{self._plural}[...] takes an id (int), got {key!r}")
        if key not in self._m._idset(self._sort):
            raise NotFoundError(f"no {self._sort} {key}", kind=self._sort, id=key)
        return self._make(key)

    def where(self, predicate: Callable[[E], bool]) -> list[E]:
        """The entities for which a predicate holds, in the model's order.

        Parameters
        ----------
        predicate : callable
            ``predicate(entity) -> bool``.

        Returns
        -------
        list
            The entities of the collection for which ``predicate`` is true.

        Raises
        ------
        Exception
            Whatever ``predicate`` raises.

        Examples
        --------
        >>> import keta
        >>> m = keta.Model()
        >>> _ = m.nodes.grid([0, 1, 2], [0, 1])
        >>> [n.id for n in m.nodes.where(lambda n: n.y > 0.5)]
        [4, 5, 6]
        """
        return [e for e in self if predicate(e)]

    def _rows(self) -> tuple[list[str], list[tuple[Any, ...]]]:
        return [], []

    def to_frame(self) -> Any:
        """A pandas DataFrame of the collection: one row per entity, indexed by id.

        Returns
        -------
        pandas.DataFrame
            The columns of the entity's data (``x y z`` for the nodes, ``n1 n2 section material kind
            roll`` for the bars ...), SI units.

        Raises
        ------
        ImportError
            pandas is not installed.
        """
        pd = _pd()
        cols, rows = self._rows()
        df = pd.DataFrame(rows, columns=["id", *cols]).set_index("id")
        return df

    def __repr__(self) -> str:
        return f"<{len(self)} {self._plural}>"

class NodeChain(tuple[Node, ...]):
    """The nodes of a chain, in order; ``at(x=...)`` finds one by a coordinate."""

    def at(self, *, x: float | None = None, y: float | None = None, z: float | None = None,
           tol: float = 1e-6) -> Node:
        """The node of the chain at the given coordinates, the coordinates not given being free.

        Parameters
        ----------
        x, y, z : float or None
            The coordinates to match [m] (at least one).
        tol : float
            The tolerance on each coordinate [m].

        Returns
        -------
        Node
            The one node of the chain matching.

        Raises
        ------
        ModelError
            No coordinate given, or several nodes match (give more coordinates).
        NotFoundError
            No node of the chain matches.

        Examples
        --------
        >>> import keta
        >>> m = keta.Model()
        >>> line = m.bars.line((0, 0, 0), (10, 0, 0), n=4, section=m.sections.rect(0.3, 0.5),
        ...                    material=m.materials.steel())
        >>> line.nodes.at(x=5.0)
        Node(3, x=5.0, y=0.0, z=0.0)
        """
        want = [(i, float(v)) for i, v in enumerate((x, y, z)) if v is not None]
        if not want:
            raise ModelError("at: give at least one of x=, y=, z=")
        hits = [n for n in self if all(abs(n.xyz[i] - v) <= tol for i, v in want)]
        if len(hits) == 1:
            return hits[0]
        where = ", ".join(f"{'xyz'[i]}={v:g}" for i, v in want)
        if not hits:
            raise NotFoundError(f"no node of the chain at {where} (tol {tol:g} m)", kind="node", id=None)
        raise ModelError(f"{len(hits)} nodes of the chain at {where}: give more coordinates")

    def where(self, predicate: Callable[[Node], bool]) -> list[Node]:
        """The nodes of the chain for which a predicate holds, in chain order.

        Parameters
        ----------
        predicate : callable
            ``predicate(node) -> bool``.

        Returns
        -------
        list of Node
            The matching nodes.

        Raises
        ------
        Exception
            Whatever ``predicate`` raises.
        """
        return [n for n in self if predicate(n)]

class BarChain(tuple[Bar, ...]):
    """The bars of a chain, in order."""

    def where(self, predicate: Callable[[Bar], bool]) -> list[Bar]:
        """The bars of the chain for which a predicate holds, in chain order.

        Parameters
        ----------
        predicate : callable
            ``predicate(bar) -> bool``.

        Returns
        -------
        list of Bar
            The matching bars.

        Raises
        ------
        Exception
            Whatever ``predicate`` raises.
        """
        return [b for b in self if predicate(b)]

    @property
    def length(self) -> float:
        """The total length of the chain [m]."""
        return float(sum(b.length for b in self))

class Chain:
    """A chain of bars and its nodes (``m.bars.line``, ``m.bars.chain``)."""

    __slots__ = ("nodes", "bars")

    def __init__(self, nodes: Sequence[Node], bars: Sequence[Bar]) -> None:
        self.nodes = NodeChain(nodes)
        self.bars = BarChain(bars)

    def __repr__(self) -> str:
        return f"<Chain: {len(self.bars)} bars, {len(self.nodes)} nodes>"

class Nodes(Collection[Node]):
    """The nodes of a model."""

    _entity = Node
    _sort = "node"
    _plural = "nodes"

    def add(self, x: float, y: float, z: float) -> Node:
        """A new node at a point, global axes.

        Parameters
        ----------
        x, y, z : float
            The coordinates [m] (global Z up).

        Returns
        -------
        Node
            The new node (ids from 1, in creation order).

        Raises
        ------
        ModelError
            A coordinate that is not a finite number (a bool, a string, nan).

        Examples
        --------
        >>> import keta
        >>> m = keta.Model()
        >>> m.nodes.add(0, 0, 0), m.nodes.add(4, 0, 3)
        (Node(1, x=0.0, y=0.0, z=0.0), Node(2, x=4.0, y=0.0, z=3.0))
        """
        x, y, z = g.number("nodes.add", "x", x), g.number("nodes.add", "y", y), g.number("nodes.add", "z", z)
        i = self._m._raw.add_node(x, y, z)
        self._m._added("node", i)
        return Node(self._m, i)

    def grid(self, x: Iterable[float], y: Iterable[float] = (0.0,), z: Iterable[float] = (0.0,)) -> list[Node]:
        """A node at every combination of three coordinate lists, x varying fastest.

        Parameters
        ----------
        x : iterable of float
            The x coordinates [m].
        y, z : iterable of float
            The y and z coordinates [m].

        Returns
        -------
        list of Node
            len(x) len(y) len(z) new nodes.

        Raises
        ------
        ModelError
            A coordinate that is not a finite number.

        Examples
        --------
        >>> import keta
        >>> m = keta.Model()
        >>> [n.xyz for n in m.nodes.grid([0, 5], [0, 2])]
        [(0.0, 0.0, 0.0), (5.0, 0.0, 0.0), (0.0, 2.0, 0.0), (5.0, 2.0, 0.0)]
        """
        xs, ys, zs = list(x), list(y), list(z)
        return [self.add(a, b, c) for c in zs for b in ys for a in xs]

    def near(self, x: float, y: float = 0.0, z: float = 0.0, *, tol: float = 1e-6) -> Node:
        """The node nearest to a point, which must lie within a tolerance.

        Parameters
        ----------
        x, y, z : float
            The point [m].
        tol : float
            The largest accepted distance [m].

        Returns
        -------
        Node
            The nearest node.

        Raises
        ------
        NotFoundError
            The model has no node, or the nearest one is farther than ``tol`` (its id and distance
            are named).

        Examples
        --------
        >>> import keta
        >>> m = keta.Model()
        >>> _ = m.nodes.grid([0, 5, 10])
        >>> m.nodes.near(5.0000001, tol=1e-3)
        Node(2, x=5.0, y=0.0, z=0.0)
        """
        p = (float(x), float(y), float(z))
        best, dist = None, math.inf
        raw = self._m._raw
        for i in self._m._idset("node"):
            d = math.dist(p, raw._node(i))
            if d < dist:
                best, dist = i, d
        if best is None:
            raise NotFoundError("the model has no node", kind="node", id=None)
        if dist > tol:
            raise NotFoundError(f"no node within {tol:g} m of ({x:g}, {y:g}, {z:g}): the closest is node {best}, "
                                f"{dist:.6g} m away", kind="node", id=None)
        return Node(self._m, best)

    def _rows(self) -> tuple[list[str], list[tuple[Any, ...]]]:
        raw = self._m._raw
        return ["x", "y", "z"], [(i, *raw._node(i)) for i in self._m._idset("node")]

_STEEL = {"S235": (235, 360), "S275": (275, 430), "S355": (355, 490), "S420": (420, 520), "S460": (460, 540)}
_CONCRETE = {"C12/15": 27, "C16/20": 29, "C20/25": 30, "C25/30": 31, "C30/37": 33, "C35/45": 34, "C40/50": 35,
             "C45/55": 36, "C50/60": 37, "C55/67": 38, "C60/75": 39, "C70/85": 41, "C80/95": 42, "C90/105": 44}

class Materials(Collection[Material]):
    """The materials of a model."""

    _entity = Material
    _sort = "material"
    _plural = "materials"

    def _push(self, E: float, nu: float, rho: float | None, alpha: float | None, name: str | None,  # noqa: N803
              G: float | None = None, damping: float | None = None) -> Material:  # noqa: N803
        i = self._m._call(self._m._raw.add_material, E, nu, rho=rho, alpha_temp=alpha, name=name, g=G,
                          damping=damping)
        self._m._added("material", i)
        return Material(self._m, i)

    def steel(self, grade: str = "S355") -> Material:
        """A structural steel of a grade of EN 1993-1-1.

        Parameters
        ----------
        grade : str
            ``"S235"``, ``"S275"``, ``"S355"``, ``"S420"`` or ``"S460"`` (case ignored).

        Returns
        -------
        Material
            E = 210 GPa, nu = 0.3, rho = 7850 kg/m^3, alpha = 1.2e-5 /K, with ``fy`` and ``fu`` of the
            grade [Pa].

        Raises
        ------
        ModelError
            An unknown grade (the closest one is named).

        Notes
        -----
        fy and fu are those of EN 1993-1-1 Table 3.1 for a thickness t <= 40 mm.

        Examples
        --------
        >>> import keta
        >>> m = keta.Model()
        >>> st = m.materials.steel("S355")
        >>> st.E, st.fy
        (210000000000.0, 355000000.0)
        """
        key = str(grade).upper()
        if key not in _STEEL:
            raise ModelError(f"steel: unknown grade {grade!r} ({', '.join(_STEEL)}){g.suggest(str(grade), _STEEL)}")
        mat = self._push(210e9, 0.3, 7850.0, 1.2e-5, key)
        fy, fu = _STEEL[key]
        self._m._meta["materials"][mat.id] = {"grade": key, "fy": fy * 1e6, "fu": fu * 1e6}
        return mat

    def concrete(self, cls: str = "C30/37") -> Material:
        """A concrete of a strength class of EN 1992-1-1.

        Parameters
        ----------
        cls : str
            The class, ``"C12/15"`` to ``"C90/105"``.

        Returns
        -------
        Material
            E = Ecm of EN 1992-1-1 Table 3.1 (its rounded value), nu = 0.2, rho = 2500 kg/m^3,
            alpha = 1e-5 /K, with ``fck`` of the class [Pa].

        Raises
        ------
        ModelError
            An unknown class (the closest one is named).

        Examples
        --------
        >>> import keta
        >>> m = keta.Model()
        >>> c = m.materials.concrete("C35/45")
        >>> c.E, c.fck
        (34000000000.0, 35000000.0)
        """
        key = str(cls).upper()
        if key not in _CONCRETE:
            raise ModelError(f"concrete: unknown class {cls!r} ({', '.join(_CONCRETE)}){g.suggest(str(cls), _CONCRETE)}")
        mat = self._push(_CONCRETE[key] * 1e9, 0.2, 2500.0, 1.0e-5, key)
        self._m._meta["materials"][mat.id] = {"grade": key, "fck": float(key[1:].split("/")[0]) * 1e6}
        return mat

    def add(self, *, E: float, nu: float, rho: float | None = None, alpha: float | None = None,  # noqa: N803
            G: float | None = None, damping: float | None = None, name: str | None = None) -> Material:  # noqa: N803
        """A material given by its elastic constants.

        Parameters
        ----------
        E : float
            Young's modulus [Pa].
        nu : float
            Poisson's ratio [-].
        rho : float or None
            Density [kg/m^3] (None: massless).
        alpha : float or None
            Thermal expansion coefficient [1/K] (None: no thermal strain).
        G : float or None
            Shear modulus [Pa] (None: E / 2 (1 + nu); give it for an orthotropic timber).
        damping : float or None
            Material damping ratio [-], in [0, 1) (for the strain-energy damping of the modes).
        name : str or None
            A name, read back by ``Material.name``.

        Returns
        -------
        Material
            The new material.

        Raises
        ------
        ModelError
            E or nu not a finite number, or a damping outside [0, 1); at the analysis, E <= 0.

        Warns
        -----
        UnitWarning
            E or G below 1 MPa, rho outside [10, 2.3e4] kg/m^3 (a value in MPa or in t/m^3), with the
            SI value proposed.

        Examples
        --------
        >>> import keta
        >>> m = keta.Model()
        >>> timber = m.materials.add(E=11e9, nu=0.3, G=0.69e9, rho=420, name="GL24h")
        >>> timber.G, timber.name
        (690000000.0, 'GL24h')
        """
        g.check_units("materials.add", {"E": g.MODULUS, "G": g.MODULUS, "rho": g.DENSITY},
                      {"E": E, "G": G, "rho": rho})
        return self._push(g.number("materials.add", "E", E), g.number("materials.add", "nu", nu), rho, alpha, name,
                          G, damping)

    def creep_law(self, material: Material, law: Any, *, shrinkage: Any = None, ts: float = 0.0,
                  nonlinear: bool = False, creep_tension: bool = True) -> None:
        """The creep and shrinkage law of a concrete material, read by the phased analyses.

        Parameters
        ----------
        material : Material
            The concrete material.
        law : keta.params.ConcreteLaw or keta.params.CreepFunctions
            A coded law (``keta.params.Ec2CreepLaw`` ...) or creep and shrinkage functions.
        shrinkage : keta.params.ConcreteLaw or None
            Another coded law giving the shrinkage (default None: that of ``law``).
        ts : float
            Age at the origin of the shrinkage [days] (default 0), >= 0.
        nonlinear : bool
            The non-linear creep of EN 1992-1-1 3.1.4(4) above 0.45 fcm(t0) (default False).
        creep_tension : bool
            False: no creep of a fibre in tension (default True).

        Raises
        ------
        IdKindError
            ``material`` is not a Material of this model's lineage.
        TypeError
            ``law`` is neither a coded ConcreteLaw nor CreepFunctions, or ``shrinkage`` is not a
            coded ConcreteLaw.
        ModelError
            ``ts`` is negative, or ``shrinkage``, ``ts``, ``nonlinear``, ``creep_tension`` are given
            with CreepFunctions.

        Examples
        --------
        >>> import keta
        >>> from keta.params import Ec2CreepLaw
        >>> m = keta.Model()
        >>> c = m.materials.add(E=33e9, nu=0.2, name="C35")
        >>> m.materials.creep_law(c, Ec2CreepLaw(fck=35e6, rh=70.0, h_mm=400.0))
        """
        from keta import params

        mid = self._m._ref(material, Material, "creep_law")
        if isinstance(law, params.ConcreteLaw):
            if shrinkage is not None and not isinstance(shrinkage, params.ConcreteLaw):
                raise TypeError(f"creep_law: shrinkage is a coded keta.params.ConcreteLaw, got {shrinkage!r}")
            if isinstance(ts, bool) or not isinstance(ts, (int, float)) or not ts >= 0:
                raise ModelError(f"creep_law: ts is an age >= 0 [days], got {ts!r}")
            kw: dict[str, Any] = dict(law.parameters)
            if shrinkage is not None:
                kw["shrinkage_law"] = {"code": shrinkage.code, **shrinkage.parameters}
            if ts:
                kw["ts"] = float(ts)
            if nonlinear:
                kw["nonlinear"] = True
            if not creep_tension:
                kw["creep_tension"] = False
            self._m._call(self._m._raw.set_concrete_law, mid, law.code, **kw)
        elif isinstance(law, params.CreepFunctions):
            if shrinkage is not None or ts != 0.0 or nonlinear or not creep_tension:
                raise ModelError("creep_law: shrinkage, ts, nonlinear and creep_tension apply to a coded law, "
                                 "not to CreepFunctions")
            self._m._call(self._m._raw.set_concrete_law_functions, mid, law.phi, law.E_ref, law.shrinkage)
        else:
            raise TypeError("creep_law: a coded keta.params.ConcreteLaw (Ec2CreepLaw ...) or CreepFunctions is "
                            f"expected, got {law!r}")

    def _rows(self) -> tuple[list[str], list[tuple[Any, ...]]]:
        raw = self._m._raw
        return ["name", "E", "nu", "G", "rho", "alpha", "damping"], [
            (i, *raw._material(i)) for i in self._m._idset("material")]

class Sections(Collection[Section]):
    """The sections of a model."""

    _entity = Section
    _sort = "section"
    _plural = "sections"

    def _new(self, i: int) -> Section:
        self._m._added("section", i)
        return Section(self._m, i)

    def catalog(self, designation: str) -> Section:
        """A catalogue profile, with its root fillets.

        Parameters
        ----------
        designation : str
            The profile (``"IPE300"``, ``"HEB600"``, ``"UPN200"`` ...).

        Returns
        -------
        Section
            Its properties A, Iy, Iz, J, shear areas and warping constant, SI units.

        Raises
        ------
        NotFoundError
            An unknown designation.

        Examples
        --------
        >>> import keta
        >>> m = keta.Model()
        >>> ipe = m.sections.catalog("IPE300")
        >>> round(ipe.A * 1e4, 1), round(ipe.Iy * 1e8)
        (53.8, 8356)
        """
        return self._new(self._m._call(self._m._raw.add_section, str(designation)))

    def rect(self, b: float, h: float) -> Section:
        """A solid rectangle.

        Parameters
        ----------
        b : float
            The width along local y [m].
        h : float
            The depth along local z [m].

        Returns
        -------
        Section
            A = b h, Iy = b h^3 / 12, Iz = h b^3 / 12, J of Saint-Venant, shear areas 5 A / 6.

        Raises
        ------
        ModelError
            A dimension that is not a positive finite number.

        Examples
        --------
        >>> import keta
        >>> m = keta.Model()
        >>> s = m.sections.rect(0.3, 0.5)
        >>> round(s.A, 12), round(s.Iy, 12), round(0.3 * 0.5**3 / 12, 12)
        (0.15, 0.003125, 0.003125)
        """
        return self._new(self._m._call(self._m._raw.add_section_rect, b, h))

    def tube(self, d: float, t: float) -> Section:
        """A circular tube.

        Parameters
        ----------
        d : float
            The outer diameter [m].
        t : float
            The wall thickness [m] (t = d / 2: a solid bar).

        Returns
        -------
        Section
            A = pi (d^2 - di^2) / 4, Iy = Iz = pi (d^4 - di^4) / 64, J = 2 Iy (di = d - 2 t).

        Raises
        ------
        ModelError
            A dimension that is not a positive finite number, or t > d / 2.

        Examples
        --------
        >>> import keta, math
        >>> m = keta.Model()
        >>> s = m.sections.tube(0.5, 0.02)
        >>> round(s.Iy, 12), round(math.pi * (0.5**4 - 0.46**4) / 64, 12)
        (0.000870095501, 0.000870095501)
        """
        return self._new(self._m._call(self._m._raw.add_section_tube, d, t))

    def i_shape(self, h: float, b: float, *, tw: float, tf: float) -> Section:
        """A welded doubly symmetric I, without fillets.

        Parameters
        ----------
        h : float
            The overall depth [m].
        b : float
            The flange width [m].
        tw : float
            The web thickness [m].
        tf : float
            The flange thickness [m].

        Returns
        -------
        Section
            The I, strong axis local y.

        Raises
        ------
        ModelError
            A dimension that is not a positive finite number, or overlapping flanges (2 tf >= h).

        Examples
        --------
        >>> import keta
        >>> m = keta.Model()
        >>> s = m.sections.i_shape(1.0, 0.4, tw=0.012, tf=0.03)
        >>> round(s.A, 12), round(2 * 0.4 * 0.03 + 0.94 * 0.012, 12)
        (0.03528, 0.03528)
        """
        return self._new(self._m._call(self._m._raw.add_section_i, h, b, tw, tf))

    def polygon(self, outer: Sequence[tuple[float, float]], *, holes: Sequence[Sequence[tuple[float, float]]] = (),
                name: str | None = None, exact: bool = True, nu: float = 0.2, mesh_size: float = 0.0) -> Section:
        """A polygonal section, with holes.

        Parameters
        ----------
        outer : sequence of (float, float)
            The outer ring (y, z) [m].
        holes : sequence of sequence of (float, float)
            The rings of the voids (y, z) [m].
        name : str or None
            A name, read back by ``Section.name``.
        exact : bool
            True: the torsion constant and the shear areas from the Saint-Venant warping problem solved
            on a mesh; False: thin estimates.
        nu : float
            Poisson's ratio of the warping problem [-].
        mesh_size : float
            The element size of that mesh [m] (0: automatic).

        Returns
        -------
        Section
            Area and second moments by Green's theorem, the axes given being taken as principal.

        Raises
        ------
        ModelError
            A degenerate ring (fewer than three points, zero area), or a value that is not a finite
            number.
        """
        return self._new(self._m._call(self._m._raw.add_section_polygon, [tuple(p) for p in outer],
                                       holes=[[tuple(p) for p in h] for h in holes], name=name, exact=exact, nu=nu,
                                       mesh_size=mesh_size))

    def props(self, *, A: float, Iy: float, Iz: float, J: float, Avy: float | None = None,  # noqa: N803
              Avz: float | None = None, Iw: float = 0.0, beta_x: float = 0.0, name: str | None = None) -> Section:  # noqa: N803
        """A section given by its properties.

        Parameters
        ----------
        A : float
            Area [m^2].
        Iy, Iz : float
            Second moments of area about local y and z [m^4].
        J : float
            Torsion constant [m^4].
        Avy, Avz : float or None
            Shear areas along local y and z [m^2] (None: rigid in shear, Euler-Bernoulli).
        Iw : float
            Warping constant [m^6].
        beta_x : float
            Wagner coefficient [m] (lateral-torsional buckling of a monosymmetric section).
        name : str or None
            A name, read back by ``Section.name``.

        Returns
        -------
        Section
            The section, read back under the same names.

        Raises
        ------
        ModelError
            A property that is not a finite number; at the analysis, a non-positive A.
        TypeError
            An unknown keyword (``Ix`` for ``J``): the closest one is named.

        Examples
        --------
        >>> import keta
        >>> m = keta.Model()
        >>> s = m.sections.props(A=0.05, Iy=2e-3, Iz=1e-3, J=1e-3)
        >>> s.A, s.Iy
        (0.05, 0.002)
        """
        w = "sections.props"
        return self._new(self._m._call(self._m._raw.add_section_props, g.number(w, "A", A), g.number(w, "Iy", Iy),
                                       g.number(w, "Iz", Iz), g.number(w, "J", J), sy=Avy, sz=Avz, name=name,
                                       iw=g.number(w, "Iw", Iw), beta_x=g.number(w, "beta_x", beta_x)))

    def _rows(self) -> tuple[list[str], list[tuple[Any, ...]]]:
        raw = self._m._raw
        return ["name", "shape", "A", "Iy", "Iz", "J", "Avy", "Avz", "Iw"], [
            (i, *raw._section(i)) for i in self._m._idset("section")]

class Bars(Collection[Bar]):
    """The bars of a model."""

    _entity = Bar
    _sort = "bar"
    _plural = "bars"

    def add(self, n1: Node, n2: Node, *, section: Section, material: Material,
            kind: BarKind | str = BarKind.BEAM, roll: float = 0.0) -> Bar:
        """A bar between two nodes: a beam (frame element) or a truss (axial force only).

        Parameters
        ----------
        n1, n2 : Node
            The origin and the end nodes (local x from n1 to n2).
        section : Section
            The section.
        material : Material
            The material.
        kind : BarKind or str
            ``"beam"`` or ``"truss"`` (cables are ``m.cables``).
        roll : float
            The rotation of the local axes y, z about the bar axis [rad] (0: local z in the vertical
            plane through the bar, upward).

        Returns
        -------
        Bar
            The new bar.

        Raises
        ------
        IdKindError
            An argument of the wrong kind (a material as the section, an int for a node).
        ModelError
            A roll on a truss or a cable kind; at the analysis, a zero-length bar (coincident
            nodes).

        Examples
        --------
        >>> import keta
        >>> m = keta.Model()
        >>> a, b = m.nodes.add(0, 0, 0), m.nodes.add(3, 4, 0)
        >>> bar = m.bars.add(a, b, section=m.sections.rect(0.3, 0.5), material=m.materials.steel())
        >>> bar.length
        5.0
        """
        m = self._m
        k = coerce(BarKind, kind, "bars.add kind")
        a, b = m._ref(n1, Node, "bars.add n1"), m._ref(n2, Node, "bars.add n2")
        s, mat = m._ref(section, Section, "bars.add section"), m._ref(material, Material, "bars.add material")
        return Bar(m, self._push(a, b, s, mat, k, roll))

    def _push(self, a: int, b: int, s: int, mat: int, k: BarKind, roll: float) -> int:
        m = self._m
        with m._shear_context():
            if k is BarKind.BEAM:
                i = m._call(m._raw.add_beam, a, b, s, mat, roll)
            elif k is BarKind.TRUSS:
                if roll:
                    raise ModelError("bars.add: a truss has no roll")
                i = m._call(m._raw.add_truss, a, b, s, mat)
            else:
                raise ModelError("bars.add: a cable is created by m.cables.add")
        m._added("bar", i)
        return int(i)

    def line(self, start: Node | Vec3, end: Node | Vec3, n: int, *, section: Section, material: Material,
             kind: BarKind | str = BarKind.BEAM) -> Chain:
        """Equal bars on a straight line, with their nodes.

        Parameters
        ----------
        start, end : Node or tuple of 3 float
            Existing nodes, or points [m] for which new nodes are created.
        n : int
            The number of bars, >= 1.
        section : Section
            The section of every bar.
        material : Material
            The material of every bar.
        kind : BarKind or str
            ``"beam"`` or ``"truss"``.

        Returns
        -------
        Chain
            ``.nodes`` (n + 1, from start to end) and ``.bars`` (n).

        Raises
        ------
        IdKindError
            An argument of the wrong kind.
        ModelError
            n not a positive int, or a point that is not three finite numbers.

        Examples
        --------
        >>> import keta
        >>> m = keta.Model()
        >>> line = m.bars.line((0, 0, 0), (12, 0, 0), n=4, section=m.sections.rect(0.3, 0.5),
        ...                    material=m.materials.steel())
        >>> len(line.bars), line.nodes[1].x, line.bars.length
        (4, 3.0, 12.0)
        """
        m = self._m
        if isinstance(n, bool) or not isinstance(n, int) or n < 1:
            raise ModelError(f"bars.line: n must be a positive int, got {n!r}")
        k = coerce(BarKind, kind, "bars.line kind")
        s, mat = m._ref(section, Section, "bars.line section"), m._ref(material, Material, "bars.line material")
        ends: list[Node | None] = []
        for name, p in (("start", start), ("end", end)):
            if isinstance(p, Node):
                m._ref(p, Node, f"bars.line {name}")
                ends.append(p)
            else:
                ends.append(None)
        first, last = ends
        pa = first.xyz if first is not None else g.triple("bars.line", "start", start)
        pb = last.xyz if last is not None else g.triple("bars.line", "end", end)
        nodes: list[Node] = [first if first is not None else m.nodes.add(*pa)]
        for i in range(1, n):
            nodes.append(m.nodes.add(pa[0] + (pb[0] - pa[0]) * i / n, pa[1] + (pb[1] - pa[1]) * i / n,
                                     pa[2] + (pb[2] - pa[2]) * i / n))
        nodes.append(last if last is not None else m.nodes.add(*pb))
        bars = [Bar(m, self._push(nodes[i].id, nodes[i + 1].id, s, mat, k, 0.0)) for i in range(n)]
        return Chain(nodes, bars)

    def chain(self, nodes: Sequence[Node], *, section: Section, material: Material,
              kind: BarKind | str = BarKind.BEAM) -> Chain:
        """A bar between each pair of consecutive nodes.

        Parameters
        ----------
        nodes : sequence of Node
            At least two nodes; repeat the first one at the end to close a loop.
        section : Section
            The section of every bar.
        material : Material
            The material of every bar.
        kind : BarKind or str
            ``"beam"`` or ``"truss"``.

        Returns
        -------
        Chain
            ``.nodes`` (the nodes given) and ``.bars``.

        Raises
        ------
        IdKindError
            An argument of the wrong kind.
        ModelError
            Fewer than two nodes.

        Examples
        --------
        >>> import keta
        >>> m = keta.Model()
        >>> ns = [m.nodes.add(*p) for p in ((0, 0, 0), (0, 0, 4), (6, 0, 4), (6, 0, 0))]
        >>> portal = m.bars.chain(ns, section=m.sections.rect(0.3, 0.5), material=m.materials.concrete())
        >>> portal.bars.length
        14.0
        """
        m = self._m
        k = coerce(BarKind, kind, "bars.chain kind")
        ids = [m._ref(x, Node, "bars.chain nodes") for x in nodes]
        if len(ids) < 2:
            raise ModelError("bars.chain: give at least two nodes")
        s, mat = m._ref(section, Section, "bars.chain section"), m._ref(material, Material, "bars.chain material")
        bars = [Bar(m, self._push(ids[i], ids[i + 1], s, mat, k, 0.0)) for i in range(len(ids) - 1)]
        return Chain([Node(m, i) for i in ids], bars)

    def release(self, bar: Bar, *, origin: str = "", end: str = "") -> None:
        """Releases of the bar's end DOFs (hinges), local axes.

        Parameters
        ----------
        bar : Bar
            The bar.
        origin : str
            The DOFs released at the origin, among ``"dx dy dz rx ry rz"`` (``"ry rz"``: a hinge).
        end : str
            The DOFs released at the end.

        Raises
        ------
        IdKindError
            ``bar`` is not a Bar of this model's lineage (an int: write ``m.bars[i]``).
        NotFoundError
            ``bar`` is of this model's lineage but absent from this model.
        ModelError
            An unknown DOF name (the closest one is named); at the analysis, a bar with every DOF
            released.

        Examples
        --------
        A beam fixed at both ends, its end hinged (``ry`` released): a propped cantilever, whose
        fixed-end moment under q is q L^2 / 8.

        >>> import keta
        >>> m = keta.Model()
        >>> a, b = m.nodes.add(0, 0, 0), m.nodes.add(6, 0, 0)
        >>> bar = m.bars.add(a, b, section=m.sections.props(A=0.18, Iy=5.4e-3, Iz=1.35e-3, J=1e-3),
        ...                  material=m.materials.concrete())
        >>> _ = m.supports.fix(a), m.supports.fix(b)
        >>> m.bars.release(bar, end="ry")
        >>> q = m.cases.add("q")
        >>> q.udl(bar, wz=-10e3)
        >>> round(m.analyze()[q].forces(bar).at(xi=0.0).My, 6), round(10e3 * 6**2 / 8, 6)
        (45000.0, 45000.0)
        """
        m = self._m
        b = m._ref(bar, Bar, "bars.release")
        _blocks("bars.release origin", origin)
        _blocks("bars.release end", end)
        m._call(m._raw.set_releases, b, origin=origin, end=end)

    def foundation(self, bar: Bar, *, kfx: float = 0.0, kfy: float = 0.0, kfz: float = 0.0, kmx: float = 0.0) -> None:
        """A Winkler foundation along the bar, local axes.

        Parameters
        ----------
        bar : Bar
            The bar resting on the soil.
        kfx, kfy, kfz : float
            Subgrade reactions per unit length along local x, y, z [N/m^2] (the soil modulus times the
            loaded width).
        kmx : float
            Torsional subgrade reaction [N m/m/rad].

        Raises
        ------
        IdKindError
            ``bar`` is not a Bar of this model's lineage (an int: write ``m.bars[i]``).
        NotFoundError
            ``bar`` is of this model's lineage but absent from this model.

        Notes
        -----
        The beam on elastic foundation is solved with its exact (hyperbolic-trigonometric) kernel.
        """
        m = self._m
        m._call(m._raw.set_soil, m._ref(bar, Bar, "bars.foundation"), kfx=kfx, kfy=kfy, kfz=kfz, kmx=kmx)

    def eccentricity(self, bar: Bar, *, origin: Vec3 = (0.0, 0.0, 0.0), end: Vec3 = (0.0, 0.0, 0.0)) -> None:
        """Rigid-arm offsets of the bar's ends: it runs from n1 + origin to n2 + end.

        Parameters
        ----------
        bar : Bar
            The bar.
        origin, end : tuple of 3 float
            The offsets of its origin and end, global axes [m].

        Raises
        ------
        IdKindError
            ``bar`` is not a Bar of this model's lineage (an int: write ``m.bars[i]``).
        NotFoundError
            ``bar`` is of this model's lineage but absent from this model.
        ModelError
            An offset that is not three finite numbers.
        """
        m = self._m
        m._call(m._raw.set_eccentricity, m._ref(bar, Bar, "bars.eccentricity"),
                origin=g.triple("bars.eccentricity", "origin", origin), end=g.triple("bars.eccentricity", "end", end))

    def taper(self, bar: Bar, *, law: Taper | str, origin: Section, end: Section, mid: Section | None = None) -> None:
        """A variable section along the bar, between the sections of its ends (exact tapered kernel).

        Parameters
        ----------
        bar : Bar
            The bar.
        law : Taper or str
            ``"lin_y"`` / ``"lin_z"``: a rectangle whose dimension along local y / z varies linearly;
            ``"para"``: the inverse of each property a parabola through origin, mid and end.
        origin, end : Section
            The sections at the bar's origin and end.
        mid : Section or None
            The section at mid-length (required by ``"para"``).

        Raises
        ------
        IdKindError
            An argument of the wrong kind.
        ModelError
            ``"para"`` without ``mid``.

        Notes
        -----
        Call it once the bar's geometry is final: the kernel integrates along the current length.
        """
        m = self._m
        b = m._ref(bar, Bar, "bars.taper")
        lw = coerce(Taper, law, "bars.taper law").value
        o, e = m._ref(origin, Section, "bars.taper origin"), m._ref(end, Section, "bars.taper end")
        md = None if mid is None else m._ref(mid, Section, "bars.taper mid")
        m._call(m._raw.set_tapered, b, lw, o, e, md)

    def _rows(self) -> tuple[list[str], list[tuple[Any, ...]]]:
        raw = self._m._raw
        return ["n1", "n2", "section", "material", "kind", "roll"], [
            (i, *raw._bar(i)) for i in self._m._idset("bar")]

class Cables(Collection[Cable]):
    """The elastic catenaries of a model."""

    _entity = Cable
    _sort = "cable"
    _plural = "cables"

    def add(self, n1: Node, n2: Node, *, ea: float, w: float = 0.0, l0: float | None = None, h: float | None = None,
            end_tension: float | None = None) -> Cable:
        """An elastic catenary between two nodes.

        Parameters
        ----------
        n1, n2 : Node
            Its end nodes.
        ea : float
            Axial rigidity E A [N].
        w : float
            Self-weight per unstrained metre [N/m].
        l0 : float or None
            Unstrained length [m].
        h : float or None
            Horizontal component of the tension [N].
        end_tension : float or None
            Tension at the upper end [N].

        Returns
        -------
        Cable
            The new cable.

        Raises
        ------
        IdKindError
            A node of the wrong kind.
        ModelError
            Not exactly one of ``l0``, ``h``, ``end_tension``; at the analysis, a negative EA, w or
            end tension.

        Notes
        -----
        The cable is the exact elastic catenary (Irvine); give exactly one of l0, h or end_tension, the
        other two following from the geometry and w.
        """
        m = self._m
        a, b = m._ref(n1, Node, "cables.add n1"), m._ref(n2, Node, "cables.add n2")
        i = m._call(m._raw.add_cable, a, b, ea, w=w, l0=l0, h=h, end_tension=end_tension)
        m._added("cable", i)
        return Cable(m, i)

    def static(self, state: Case | Combination | None = None, *, stations: int = 11,
               substeps: int = 1) -> CableStatic:
        """The coupled statics of the catenary cables and the frame for a case or a combination.

        Parameters
        ----------
        state : Case or Combination or None
            The loading (None: the cables and the frame under no load case).
        stations : int
            The study stations per bar.
        substeps : int
            The load substeps of the Newton iterations.

        Returns
        -------
        CableStatic
            The equilibrium state: displacements, bar forces, cable tensions and shapes.

        Raises
        ------
        IdKindError
            ``state`` of the wrong kind.
        ConvergenceError
            The Newton iterations did not converge (``.residual``, ``.iterations``).

        Notes
        -----
        Nonlinear: the results of two cases do not superpose.
        """
        from keta._analyses import cable_static

        return cable_static(self._m, state, stations, substeps)

    def tune(self, case: Case, *, unknowns: Sequence[Any], targets: Sequence[Any], tol: float = 1e-9,
             max_iterations: int = 50, substeps: int = 1, large_displacements: bool = False) -> Tuning:
        """Form finding: the unstrained lengths of cables and the lacks of fit of bars that bring targets to
        their values, on the exact cable statics.

        Parameters
        ----------
        case : Case
            The loading the targets are read under.
        unknowns : sequence
            Cables, bars, or ``keta.params.Unknown`` (with bounds).
        targets : sequence of keta.params.Target
            The displacements or forces to reach.
        tol : float
            The tolerance on the targets [their units, relative to their scale].
        max_iterations : int
            The iteration cap.
        substeps : int
            The load substeps of each cable statics.
        large_displacements : bool
            True: the frame is solved in large displacements too.

        Returns
        -------
        Tuning
            The values of the unknowns, the targets reached, the iterations.

        Raises
        ------
        IdKindError
            ``case`` of the wrong kind.
        ConvergenceError
            The targets were not reached within ``max_iterations``.
        """
        from keta._analyses import tune_cables

        return tune_cables(self._m, case, unknowns, targets, tol, max_iterations, substeps, large_displacements)

    def tune_linear(self, base: Sequence[Case], *, unknowns: Sequence[Any], targets: Sequence[Any]) -> Tuning:
        """Linear tuning: the factors of unit cases that bring targets to their values.

        Parameters
        ----------
        base : sequence of Case
            The cases of the base state (summed).
        unknowns : sequence
            The unit cases (``m.cases.unit_prestress``), or ``keta.params.Unknown`` with bounds and costs.
        targets : sequence of keta.params.Target
            The displacements or forces to reach (equalities, bounds or best fit).

        Returns
        -------
        Tuning
            The factors x_j of base + sum x_j case_j and the targets reached.

        Raises
        ------
        IdKindError
            A case of the wrong kind.
        ModelError
            Targets and bounds the programme cannot meet.

        Notes
        -----
        An exact convex quadratic programme: the influence of each unit case is linear.
        """
        from keta._analyses import tune_linear

        return tune_linear(self._m, base, unknowns, targets)

class Supports(Collection[Support]):
    """The supports of a model, one per node, accessed by their node: ``m.supports[node]``."""

    _entity = Support
    _sort = "support"
    _plural = "supports"

    def __getitem__(self, key: Any) -> Support:
        if isinstance(key, Support):
            key = key.node
        nid = self._m._ref(key, Node, "m.supports[...]")
        if nid not in self._m._idset("support"):
            raise NotFoundError(f"node {nid} has no support", kind="support", id=nid)
        return Support(self._m, nid)

    def __contains__(self, item: object) -> bool:
        if isinstance(item, Node):
            return item._m._lineage is self._m._lineage and item.id in self._m._idset("support")
        return super().__contains__(item)

    def add(self, node: Node, *, block: str = "", springs: Mapping[DofName, float] | None = None) -> Support:
        """The support of a node: rigidly blocked DOFs and elastic springs.

        Parameters
        ----------
        node : Node
            The supported node (one support per node).
        block : str
            The rigidly blocked DOFs, global axes, among ``"dx dy dz rx ry rz"``.
        springs : mapping of str to float or None
            Elastic springs on free DOFs: ``{"dz": 1e8}`` [N/m on a translation, N m/rad on a rotation].

        Returns
        -------
        Support
            The support (``m.supports[node]`` reads it back).

        Raises
        ------
        IdKindError
            ``node`` is not a Node of this model's lineage (an int: write ``m.nodes[i]``).
        NotFoundError
            ``node`` is of this model's lineage but absent from this model.
        ModelError
            The node has a support already (``m.supports.configure`` completes it), an unknown DOF (the
            closest one is named), a DOF both blocked and sprung, or nothing blocked and no spring.

        Examples
        --------
        >>> import keta
        >>> m = keta.Model()
        >>> m.supports.add(m.nodes.add(0, 0, 0), block="dx dy", springs={"dz": 5e7}).springs
        {'dz': 50000000.0}
        """
        m = self._m
        nid = m._ref(node, Node, "supports.add")
        if nid in m._idset("support"):
            raise ModelError(f"supports.add: node {nid} has a support already (m.supports[node] reads it; "
                             "m.supports.configure completes it)")
        fixed = _blocks("supports.add block", block)
        k: dict[str, float] = {}
        for d, v in (springs or {}).items():
            dd = str(d).lower()
            if dd not in DOFS:
                raise ModelError(f"supports.add springs: unknown DOF {d!r} (dx dy dz rx ry rz){g.suggest(str(d), DOFS)}")
            if fixed[DOFS.index(dd)]:
                raise ModelError(f"supports.add: {dd} is blocked and has a spring: give one or the other")
            k[{"dx": "kx", "dy": "ky", "dz": "kz", "rx": "krx", "ry": "kry", "rz": "krz"}[dd]] = g.number(
                "supports.add", f"springs[{dd!r}]", v)
        if not any(fixed) and not k:
            raise ModelError("supports.add: block nothing and no spring: not a support")
        m._call(m._raw.add_support, nid, *fixed, **k)
        m._added("support", nid)
        return Support(m, nid)

    def fix(self, node: Node) -> Support:
        """A fixed support: every DOF blocked.

        Parameters
        ----------
        node : Node
            The supported node.

        Returns
        -------
        Support
            The support.

        Raises
        ------
        IdKindError
            ``node`` is not a Node of this model's lineage (an int: write ``m.nodes[i]``).
        NotFoundError
            ``node`` is of this model's lineage but absent from this model.
        ModelError
            The node has a support already.

        Examples
        --------
        >>> import keta
        >>> m = keta.Model()
        >>> m.supports.fix(m.nodes.add(0, 0, 0))
        Support(node=1, blocked='dx dy dz rx ry rz')
        """
        return self.add(node, block="dx dy dz rx ry rz")

    def pin(self, node: Node) -> Support:
        """A pinned support: the three translations blocked.

        Parameters
        ----------
        node : Node
            The supported node.

        Returns
        -------
        Support
            The support.

        Raises
        ------
        IdKindError
            ``node`` is not a Node of this model's lineage (an int: write ``m.nodes[i]``).
        NotFoundError
            ``node`` is of this model's lineage but absent from this model.
        ModelError
            The node has a support already.
        """
        return self.add(node, block="dx dy dz")

    def roller(self, node: Node, *, free: str = "dx") -> Support:
        """A support blocking every DOF but the free ones.

        Parameters
        ----------
        node : Node
            The supported node.
        free : str
            The free DOFs (``"dx ry"``: a bearing sliding along X and rotating about Y).

        Returns
        -------
        Support
            The support.

        Raises
        ------
        IdKindError
            ``node`` is not a Node of this model's lineage (an int: write ``m.nodes[i]``).
        NotFoundError
            ``node`` is of this model's lineage but absent from this model.
        ModelError
            The node has a support already, an unknown DOF, or nothing free (a fixed support).

        Examples
        --------
        >>> import keta
        >>> m = keta.Model()
        >>> m.supports.roller(m.nodes.add(0, 0, 0), free="dx ry")
        Support(node=1, blocked='dy dz rx rz')
        """
        free_dofs = _blocks("supports.roller free", free)
        if not any(free_dofs):
            raise ModelError("supports.roller: free nothing is a fixed support (supports.fix)")
        return self.add(node, block=" ".join(d for d, f in zip(DOFS, free_dofs) if not f))

    def skew(self, node: Node, axes: Sequence[Vec3], *, block: str) -> SkewSupport:
        """A support in rotated axes.

        Parameters
        ----------
        node : Node
            The supported node.
        axes : sequence of 3 tuple of 3 float
            The rows local x, y, z of the support frame, global components (orthonormal) [-].
        block : str
            The blocked components in the support frame, among ``"dx dy dz rx ry rz"``.

        Returns
        -------
        SkewSupport
            The support; its reactions in its frame are ``state.skew_reactions()``.

        Raises
        ------
        IdKindError
            ``node`` is not a Node of this model's lineage (an int: write ``m.nodes[i]``).
        NotFoundError
            ``node`` is of this model's lineage but absent from this model.
        ModelError
            Not three rows or an unknown DOF; at the analysis, rows that are not orthonormal.
        """
        m = self._m
        nid = m._ref(node, Node, "supports.skew")
        rows = [list(g.triple("supports.skew", "axes", a)) for a in axes]
        if len(rows) != 3:
            raise ModelError("supports.skew: axes are three rows (local x, y, z)")
        i = m._call(m._raw.add_skew_support, nid, rows, *_blocks("supports.skew block", block))
        m._added("skew_support", i)
        return SkewSupport(m, i)

    def configure(self, node: Node, *, uplift: Mapping[DofName, Literal[-1, 0, 1]] | None = None,
                  decol: tuple[Literal["x", "y", "z"], Literal[-1, 1]] | None = None,
                  stiffness: Sequence[float] | None = None, rot: float = 0.0,
                  cap: Mapping[DofName, float] | None = None) -> None:
        """Complete the support of a node: one-sided DOFs, all-or-nothing uplift, a full stiffness matrix,
        a rotated frame, force caps.

        Parameters
        ----------
        node : Node
            The supported node (the support is created if absent).
        uplift : mapping of DofName to int or None
            One-sided DOFs: ``{"dz": +1}``, the reaction of that blocked component stays >= 0 (+1) or
            <= 0 (-1); 0 removes it.
        decol : (str, int) or None
            All-or-nothing uplift: (axis ``"x"``, ``"y"`` or ``"z"``, sign +1 or -1); when the reaction
            along that global axis changes sign, every component of the support is released.
        stiffness : sequence of float or None
            The 6 x 6 stiffness of the support in its frame: 6 diagonal terms, or the 21 terms of the
            lower triangle row by row (dx dy dz rx ry rz) [N/m, N m/rad].
        rot : float
            The rotation of the support frame about global Z [rad].
        cap : mapping of DofName to float or None
            Force caps of blocked components: ``{"dz": 2e6}`` [N or N m]; beyond it the support carries
            the cap and the node moves.

        Raises
        ------
        IdKindError
            ``node`` is not a Node of this model's lineage (an int: write ``m.nodes[i]``).
        NotFoundError
            ``node`` is of this model's lineage but absent from this model.
        UnknownKeyError
            A DOF name outside dx dy dz rx ry rz (the closest one is named; a force name fz maps to dz).
        ModelError
            An uplift sign outside {-1, 0, +1}, a decol axis or sign out of range, a cap that is negative
            or not a number, or a one-sided or capped component that no support blocks.

        Notes
        -----
        A one-sided, uplifting or capped support makes the analysis nonlinear: each case is solved
        alone by an active-set method, and the results no longer superpose (a combination adds the
        results of its cases; it is not the analysis of the summed loads). The keys are typed
        ``keta.kinds.DofName`` for mypy: annotate a mapping built apart as ``dict[DofName, float]``.

        Examples
        --------
        A beam on two supports, the right one only pushing: under an upward load it lifts off.

        >>> import keta
        >>> m = keta.Model()
        >>> a, b = m.nodes.add(0, 0, 0), m.nodes.add(6, 0, 0)
        >>> bar = m.bars.add(a, b, section=m.sections.rect(0.3, 0.6), material=m.materials.concrete())
        >>> m.supports.fix(a)
        Support(node=1, blocked='dx dy dz rx ry rz')
        >>> m.supports.add(b, block="dz")
        Support(node=2, blocked='dz')
        >>> m.supports.configure(b, uplift={"dz": +1})
        >>> up = m.cases.add("up")
        >>> up.point(b, fz=10e3)
        >>> round(m.analyze()[up].reactions[b].fz, 9)
        0.0
        """
        m = self._m
        nid = m._ref(node, Node, "supports.configure")

        def dofs(name: str, d: Mapping[Any, Any], value: Callable[[str, Any], Any]) -> dict[str, Any]:
            out = {}
            for key, v in d.items():
                if key not in DOFS:
                    force = dict(zip(("fx", "fy", "fz", "mx", "my", "mz"), DOFS)).get(str(key).lower())
                    hint = f": did you mean '{force}'?" if force else g.suggest(str(key), DOFS)
                    raise UnknownKeyError(f"supports.configure {name}: unknown DOF {key!r} (dx dy dz rx ry rz){hint}")
                out[str(key)] = value(f"{name}[{key!r}]", v)
            return out

        def sign(where: str, v: Any) -> int:
            if isinstance(v, bool) or v not in (-1, 0, 1):
                raise ModelError(f"supports.configure: {where} is +1 (reaction >= 0), -1 (reaction <= 0) or 0, "
                                 f"got {v!r}")
            return int(v)

        raw_decol = None
        if decol is not None:
            axis, side = decol
            if axis not in ("x", "y", "z"):
                raise ModelError(f"supports.configure: the decol axis is 'x', 'y' or 'z', got {axis!r}"
                                 f"{g.suggest(str(axis), ('x', 'y', 'z'))}")
            if isinstance(side, bool) or side not in (-1, 1):
                raise ModelError(f"supports.configure: the decol sign is +1 or -1, got {side!r}")
            raw_decol = (str(axis), int(side))
        m._call(m._raw.set_support, nid, uplift=None if uplift is None else dofs("uplift", uplift, sign),
                decol=raw_decol, stiffness=None if stiffness is None else [float(v) for v in stiffness], rot=rot,
                cap=None if cap is None else dofs("cap", cap, lambda w, v: g.number("supports.configure", w, v)))
        m._invalidate()

    def ground_spring(self, node: Node, direction: Vec3, points: Sequence[tuple[float, float]]) -> GroundSpring:
        """A nonlinear spring from a new fixed node to a node, along a direction.

        Parameters
        ----------
        node : Node
            The node held by the spring.
        direction : tuple of 3 float
            The direction of the spring, global axes [-] (any length).
        points : sequence of (float, float)
            The law (d, F): movement d along ``direction`` [m], force F (> 0 tension) [N], piecewise
            linear.

        Returns
        -------
        GroundSpring
            The spring.

        Raises
        ------
        IdKindError
            ``node`` is not a Node of this model's lineage (an int: write ``m.nodes[i]``).
        NotFoundError
            ``node`` is of this model's lineage but absent from this model.
        ModelError
            A null direction.

        Notes
        -----
        Nonlinear: each case is solved alone and the results do not superpose.
        """
        m = self._m
        nid = m._ref(node, Node, "supports.ground_spring")
        i = m._call(m._raw.add_ground_spring, nid, g.triple("supports.ground_spring", "direction", direction),
                    [(float(d), float(f)) for d, f in points])
        m._invalidate()
        return GroundSpring(m, i)

    def earth_pressure(self, wall: Sequence[Node], *, away: Vec3, up: Vec3, layers: Sequence[Any],
                       width: float = 1.0, distribution: str = "consistent") -> list[Link | None]:
        """Trilinear earth-pressure springs on a chain of wall nodes.

        Parameters
        ----------
        wall : sequence of Node
            The nodes of the wall, in order.
        away : tuple of 3 float
            The active direction, away from the soil [-].
        up : tuple of 3 float
            The upward direction along the wall [-].
        layers : sequence of keta.params.EarthLayer
            The soil layers (levels, unit weights, active, at-rest and passive coefficients, subgrade
            modulus kh = kh_A + kh_B (top - y)^kh_kappa).
        width : float
            The width of wall each node row carries [m].
        distribution : str
            ``"consistent"`` or ``"lumped"``: how the pressure is handed to the nodes.

        Returns
        -------
        list of Link or None
            The link of each wall node (None: a node outside the soil).

        Raises
        ------
        IdKindError
            A wall node of the wrong kind.
        TypeError
            A layer that is not a keta.params.EarthLayer.
        ModelError
            A null direction, an unknown ``distribution``, or a layer field the kernel does not
            know.

        Notes
        -----
        At rest at zero displacement, active and passive plateaus; nonlinear (each case alone).
        """
        import dataclasses

        from keta import params

        m = self._m
        raw_layers = []
        for ly in layers:
            if not isinstance(ly, params.EarthLayer):
                raise TypeError(f"earth_pressure: the layers are keta.params.EarthLayer, got {ly!r}")
            raw_layers.append(dataclasses.asdict(ly))
        ids = m._call(m._raw.add_earth_pressure, [m._ref(n, Node, "earth_pressure wall") for n in wall],
                      g.triple("earth_pressure", "away", away), g.triple("earth_pressure", "up", up), raw_layers,
                      width=width, distribution=distribution)
        m._invalidate()
        return [None if int(i) == 0 else Link(m, int(i)) for i in ids]

    def _rows(self) -> tuple[list[str], list[tuple[Any, ...]]]:
        out = []
        for i in self._m._idset("support"):
            s = Support(self._m, i)
            out.append((i, s.blocked, s.springs))
        return ["blocked", "springs"], out

class Links(Collection[Link]):
    """The links between nodes of a model: elastic links, rigid links, constraints."""

    _entity = Link
    _sort = "link"
    _plural = "links"

    def add(self, ni: Node, nj: Node, *, kx: float = 0.0, ky: float = 0.0, kz: float = 0.0, krx: float = 0.0,
            kry: float = 0.0, krz: float = 0.0, s: float = 0.5, roll: float = 0.0) -> Link:
        """An elastic link between two nodes: six springs in the link frame, at a point between them
        reached by rigid arms.

        Parameters
        ----------
        ni, nj : Node
            The linked nodes (they may coincide).
        kx, ky, kz : float
            Translational stiffnesses in the link frame [N/m].
        krx, kry, krz : float
            Rotational stiffnesses [N m/rad].
        s : float
            The position of the springs, ni + s (nj - ni) [-].
        roll : float
            The rotation of the link frame about its x axis [rad].

        Returns
        -------
        Link
            The link.

        Raises
        ------
        IdKindError
            A node of the wrong kind.

        Notes
        -----
        The link frame has x from ni to nj (global axes for coincident nodes).

        Examples
        --------
        Two springs in series: a node held by a 2e7 N/m link to a node held by a 2e7 N/m link to the
        ground moves by F (1/k + 1/k).

        >>> import keta
        >>> m = keta.Model()
        >>> g0, a, b = m.nodes.add(0, 0, 0), m.nodes.add(0, 0, 0), m.nodes.add(0, 0, 0)
        >>> m.supports.fix(g0)
        Support(node=1, blocked='dx dy dz rx ry rz')
        >>> _ = m.supports.add(a, block="dy dz rx ry rz"), m.supports.add(b, block="dy dz rx ry rz")
        >>> _ = m.links.add(g0, a, kx=2e7), m.links.add(a, b, kx=2e7)
        >>> F = m.cases.add("F")
        >>> F.point(b, fx=1e4)
        >>> round(m.analyze()[F].displacement(b).ux, 12)
        0.001
        """
        m = self._m
        a, b = m._ref(ni, Node, "links.add ni"), m._ref(nj, Node, "links.add nj")
        i = m._call(m._raw.add_elastic_link, a, b, kx=kx, ky=ky, kz=kz, krx=krx, kry=kry, krz=krz, s=s, roll=roll)
        m._added("link", i)
        return Link(m, i)

    def rigid(self, master: Node, slaves: Iterable[Node], *, block: str = "dx dy dz rx ry rz") -> RigidLink:
        """A rigid link: components of slave nodes follow the rigid-body motion of a master node.

        Parameters
        ----------
        master : Node
            The master node.
        slaves : iterable of Node
            The slave nodes.
        block : str
            The tied components, among ``"dx dy dz rx ry rz"``.

        Returns
        -------
        RigidLink
            The link.

        Raises
        ------
        IdKindError
            A node of the wrong kind.
        ModelError
            An unknown DOF (the closest one is named).
        """
        m = self._m
        mid = m._ref(master, Node, "links.rigid master")
        sl = [m._ref(x, Node, "links.rigid slaves") for x in slaves]
        i = m._call(m._raw.add_rigid_link, mid, sl, *_blocks("links.rigid block", block))
        m._added("rigid_link", i)
        return RigidLink(m, i)

    def constraint(self, terms: Iterable[tuple[Node, str, float]]) -> Constraint:
        """A linear constraint between DOFs: sum of coef x u(node, dof) = 0.

        Parameters
        ----------
        terms : iterable of (Node, str, float)
            The terms (node, DOF name, coefficient [-]); the first term's DOF is eliminated.

        Returns
        -------
        Constraint
            The constraint; its reactions are ``state.constraint_forces()``.

        Raises
        ------
        IdKindError
            A node of the wrong kind.
        ModelError
            An unknown DOF (the closest one is named).

        Examples
        --------
        Tie the vertical displacement of two nodes: u_z(b) - u_z(a) = 0.

        >>> import keta
        >>> m = keta.Model()
        >>> a, b = m.nodes.add(0, 0, 0), m.nodes.add(1, 0, 0)
        >>> m.links.constraint([(b, "dz", 1.0), (a, "dz", -1.0)])
        Constraint(1)
        """
        m = self._m
        raw_terms = []
        for node, dof, coef in terms:
            d = str(dof).lower()
            if d not in DOFS:
                raise ModelError(f"links.constraint: unknown DOF {dof!r}{g.suggest(str(dof), DOFS)}")
            raw_terms.append((m._ref(node, Node, "links.constraint"), DOFS.index(d), float(coef)))
        i = m._call(m._raw.add_constraint, raw_terms)
        m._added("constraint", i)
        return Constraint(m, i)

    def law(self, link: Link, dof: str, kind: str, *, k: float = 0.0, param: float = 0.0, kp: float = 0.0,
            points: Sequence[tuple[float, float]] | None = None) -> None:
        """A nonlinear law on one component of an elastic link (link frame).

        Parameters
        ----------
        link : Link
            The elastic link (``m.links.add``).
        dof : str
            The component, among ``"dx dy dz rx ry rz"``.
        kind : str
            ``"tension"`` / ``"compression"`` (stiffness k one side only), ``"gap"`` (free within the
            clearance param, then k), ``"bilinear"`` (k up to |F| = param, then kp) or ``"points"``
            (the curve ``points``).
        k : float
            The stiffness [N/m or N m/rad].
        param : float
            The clearance [m or rad] of a gap, or the yield force [N or N m] of a bilinear law.
        kp : float
            The post-yield stiffness of a bilinear law [N/m or N m/rad].
        points : sequence of (float, float) or None
            The curve (d, F) of a ``"points"`` law [m, N or rad, N m].

        Raises
        ------
        IdKindError
            ``link`` is not a Link of this model's lineage.
        ModelError
            An unknown DOF (the closest one is named) or kind.

        Notes
        -----
        Nonlinear: each case is solved alone; ``m.material_nonlinear.link_laws`` follows the history.
        """
        m = self._m
        d = str(dof).lower()
        if d not in DOFS:
            raise ModelError(f"links.law: unknown DOF {dof!r}{g.suggest(str(dof), DOFS)}")
        m._call(m._raw.set_link_law, m._ref(link, Link, "links.law"), DOFS.index(d), kind, k=k, param=param, kp=kp,
                points=None if points is None else [(float(a), float(b)) for a, b in points])

class Shells(Collection[Shell]):
    """The flat facet shells of a model."""

    _entity = Shell
    _sort = "shell"
    _plural = "shells"

    def add(self, n1: Node, n2: Node, n3: Node, *, t: float, material: Material, slab: int = 1,
            offset: float = 0.0, t_corners: Vec3 | None = None, bed: float = 0.0, orthotropy: Any = None,
            laminate: Any = None) -> Shell:
        """A flat facet shell on three nodes (membrane and bending).

        Parameters
        ----------
        n1, n2, n3 : Node
            The corner nodes (counter-clockwise about the normal).
        t : float
            The thickness [m].
        material : Material
            The material.
        slab : int
            The label of its surface, used by the surface loads.
        offset : float
            The offset of the mid-surface along the normal [m].
        t_corners : tuple of 3 float or None
            Thicknesses at the three corners [m] (None: uniform t).
        bed : float
            Winkler subgrade modulus [N/m^3].
        orthotropy : keta.params.Orthotropy or None
            An orthotropic material.
        laminate : keta.params.Laminate or None
            A laminate of plies.

        Returns
        -------
        Shell
            The shell.

        Raises
        ------
        IdKindError
            A node or material of the wrong kind.
        TypeError
            ``orthotropy`` or ``laminate`` of the wrong type.
        ModelError
            A non-positive thickness; at the analysis, collinear or coincident nodes.
        """
        import dataclasses

        from keta import params

        m = self._m
        ns = [m._ref(x, Node, "shells.add") for x in (n1, n2, n3)]
        ortho = None
        if orthotropy is not None:
            if not isinstance(orthotropy, params.Orthotropy):
                raise TypeError(f"shells.add: a keta.params.Orthotropy is expected, got {orthotropy!r}")
            ortho = dataclasses.asdict(orthotropy)
        lam: dict[str, Any] | None = None
        if laminate is not None:
            if not isinstance(laminate, params.Laminate):
                raise TypeError(f"shells.add: a keta.params.Laminate is expected, got {laminate!r}")
            lam_d: dict[str, Any] = {"plies": [dataclasses.asdict(p) for p in laminate.plies]}
            if laminate.z_bottom is not None:
                lam_d["z_bottom"] = laminate.z_bottom
            lam = lam_d
        i = m._call(m._raw.add_shell, *ns, t, m._ref(material, Material, "shells.add material"), slab=slab,
                    offset=offset, t_corners=None if t_corners is None else list(t_corners), bed=bed, ortho=ortho,
                    laminate=lam)
        m._added("shell", i)
        return Shell(m, i)

class Elements(Collection[Element]):
    """The continuum elements of a model."""

    _entity = Element
    _sort = "element"
    _plural = "elements"

    def add(self, kind: ElementKind | str, nodes: Sequence[Node], *, material: Material, t: float = 1.0) -> Element:
        """A continuum element.

        Parameters
        ----------
        kind : ElementKind or str
            ``"plane_stress"``, ``"plane_strain"``, ``"axisymmetric"`` (T3, Q4, T6, Q8 in the XY plane;
            axisymmetric: r = x, axis y) or ``"solid"`` (T4, H8, H20).
        nodes : sequence of Node
            The nodes, in the element's numbering.
        material : Material
            The material.
        t : float
            The thickness of a plane element [m].

        Returns
        -------
        Element
            The element.

        Raises
        ------
        IdKindError
            A node or material of the wrong kind.
        ModelError
            A node count the kind has no element for; at the analysis, a degenerate element
            (non-positive Jacobian: node order or distortion).
        """
        m = self._m
        k = coerce(ElementKind, kind, "elements.add kind").value
        i = m._call(m._raw.add_continuum, k, [m._ref(x, Node, "elements.add") for x in nodes],
                    m._ref(material, Material, "elements.add material"), t=t)
        m._added("element", i)
        return Element(m, i)

class Tendons(Collection[Tendon]):
    """The prestressing tendons of a model (bar tendons; shell tendons by ``shell``)."""

    _entity = Tendon
    _sort = "tendon"
    _plural = "tendons"

    def add(self, bars: Sequence[Bar], tendon: Any) -> Tendon:
        """A prestressing tendon through a chain of bars.

        Parameters
        ----------
        bars : sequence of Bar
            The bars the tendon runs through, in order.
        tendon : keta.params.Tendon
            Jacking force, profile or segments, friction, draw-in, steel.

        Returns
        -------
        Tendon
            The tendon: tensioned by the phases of ``m.construction.phased``, or put in a static case by
            ``case.tendon``.

        Raises
        ------
        IdKindError
            A bar of the wrong kind.
        TypeError
            ``tendon`` is not a keta.params.Tendon.
        ModelError
            Tendon data the kernel refuses (the message names the rule).
        """
        from keta import params

        m = self._m
        if not isinstance(tendon, params.Tendon):
            raise TypeError(f"tendons.add: a keta.params.Tendon is expected, got {tendon!r}")
        d = tendon._raw()
        jack = coerce(Jack, d.pop("jack"), "Tendon jack").value
        P0 = d.pop("P0")  # noqa: N806
        i = m._call(m._raw.add_tendon, m._refs(bars, Bar, "tendons.add bars"), P0, jack=jack, **d)
        m._added("tendon", i)
        return Tendon(m, i)

    def shell(self, points: Sequence[Vec3], *, P0: float, mu: float = 0.0, k: float = 0.0,  # noqa: N803
              jack: Jack | str = Jack.START, slab: int = 0) -> ShellTendon:
        """A tendon in the shells, at its true position.

        Parameters
        ----------
        points : sequence of tuple of 3 float
            The polyline of the tendon [m].
        P0 : float
            The jacking force [N].
        mu : float
            Friction coefficient [1/rad].
        k : float
            Wobble coefficient [1/m].
        jack : Jack or str
            ``"start"``, ``"end"`` or ``"both"``.
        slab : int
            The label of the slab it runs in (0: every shell).

        Returns
        -------
        ShellTendon
            The tendon; ``case.shell_prestress`` loads it.

        Raises
        ------
        ModelError
            At the analysis, fewer than two points.

        Notes
        -----
        The force along the tendon is P0 exp(-(mu theta + k x)) from the jacked end (EN 1992-1-1
        5.10.5.2).
        """
        m = self._m
        i = m._call(m._raw.add_shell_tendon, [g.triple("tendons.shell", "points", p) for p in points], P0, mu=mu,
                    k=k, jack=coerce(Jack, jack, "tendons.shell jack").value, slab=slab)
        m._added("shell_tendon", i)
        return ShellTendon(m, i)

class Masses:
    """The added masses of a model: point masses, nodal mass matrices, bar line masses."""

    def __init__(self, model: Model) -> None:
        self._m = model
        self._n = 0

    def add(self, node: Node, mass: float, *, inertia: Vec3 | None = None) -> Mass:
        """A mass and rotary inertia lumped on a node.

        Parameters
        ----------
        node : Node
            The node.
        mass : float
            The mass [kg].
        inertia : tuple of 3 float or None
            The rotary inertia (Ixx, Iyy, Izz) [kg m^2].

        Returns
        -------
        Mass
            The added mass.

        Raises
        ------
        IdKindError
            ``node`` is not a Node of this model's lineage (an int: write ``m.nodes[i]``).
        NotFoundError
            ``node`` is of this model's lineage but absent from this model.

        Examples
        --------
        A mass on a spring: f = sqrt(k / m) / 2 pi.

        >>> import keta, math
        >>> m = keta.Model()
        >>> n = m.nodes.add(0, 0, 0)
        >>> m.supports.add(n, block="dx dy rx ry rz", springs={"dz": 4e6})
        Support(node=1, blocked='dx dy rx ry rz')
        >>> _ = m.masses.add(n, 1000.0)
        >>> f = m.dynamics.modal(n_modes=1).frequencies[0]
        >>> round(float(f), 9), round(math.sqrt(4e6 / 1000) / (2 * math.pi), 9)
        (10.065842421, 10.065842421)
        """
        m = self._m
        i = m._call(m._raw.add_point_mass, m._ref(node, Node, "masses.add"), mass,
                    inertia=None if inertia is None else list(g.triple("masses.add", "inertia", inertia)))
        return Mass(m, i)

    def matrix(self, node: Node, *, diag: Sequence[float] | None = None, matrix: Sequence[float] | None = None,
               add: bool = False) -> None:
        """A nodal mass matrix, global axes.

        Parameters
        ----------
        node : Node
            The node.
        diag : sequence of float or None
            The 6 diagonal terms (dx dy dz rx ry rz) [kg, kg m^2].
        matrix : sequence of float or None
            The full matrix: 36 terms by rows, or 21 terms of the lower triangle [kg, kg m, kg m^2].
        add : bool
            False: replaces the node's earlier matrix; True: adds to it.

        Raises
        ------
        IdKindError
            ``node`` is not a Node of this model's lineage (an int: write ``m.nodes[i]``).
        NotFoundError
            ``node`` is of this model's lineage but absent from this model.
        ModelError
            Neither or both of ``diag`` and ``matrix``, or a wrong count; at the analysis, a negative
            diagonal term.
        """
        m = self._m
        m._call(m._raw.add_nodal_mass, m._ref(node, Node, "masses.matrix"),
                diag=None if diag is None else [float(v) for v in diag],
                matrix=None if matrix is None else [float(v) for v in matrix], add=add)

    def bar(self, bar: Bar, *, kind: BarMassKind | str = BarMassKind.UNIFORM, m1: float = 0.0, m2: float = 0.0,
            m3: float = 0.0, offset_origin: Vec3 | None = None, offset_end: Vec3 | None = None) -> None:
        """A line mass added to a bar, or the bar's automatic mass removed.

        Parameters
        ----------
        bar : Bar
            The bar.
        kind : BarMassKind or str
            ``"uniform"`` (m1), ``"linear"`` (m1 to m2), ``"parabolic"`` (m1, m2 at mid-length, m3),
            ``"none"`` (removes the automatic rho A mass) or ``"auto"`` (keeps it).
        m1, m2, m3 : float
            The line masses [kg/m].
        offset_origin, offset_end : tuple of 3 float or None
            The offsets of the mass line from the bar axis at its ends, global axes [m].

        Raises
        ------
        IdKindError
            ``bar`` is not a Bar of this model's lineage (an int: write ``m.bars[i]``).
        NotFoundError
            ``bar`` is of this model's lineage but absent from this model.
        ModelError
            A negative line mass, or an unknown kind.
        """
        m = self._m
        m._call(m._raw.add_bar_mass, m._ref(bar, Bar, "masses.bar"), kind=coerce(BarMassKind, kind,
                                                                                  "masses.bar kind").value,
                m1=m1, m2=m2, m3=m3,
                ecc_origin=None if offset_origin is None else g.triple("masses.bar", "offset_origin", offset_origin),
                ecc_end=None if offset_end is None else g.triple("masses.bar", "offset_end", offset_end))

class Cases(Collection[Case]):
    """The load cases of a model, by id or by name: ``m.cases[1]``, ``m.cases["G"]``."""

    _entity = Case
    _sort = "case"
    _plural = "cases"

    def __getitem__(self, key: Any) -> Case:
        if isinstance(key, str):
            for c in self:
                if c.name == key:
                    return c
            names = [c.name for c in self]
            raise NotFoundError(f"no case named {key!r}{g.suggest(key, names)}", kind="case", id=key)
        return super().__getitem__(key)

    def __contains__(self, item: object) -> bool:
        if isinstance(item, str):
            return any(c.name == item for c in self)
        return super().__contains__(item)

    def add(self, name: str, kind: CaseKind | str = CaseKind.PERMANENT) -> Case:
        """A new, empty load case.

        Parameters
        ----------
        name : str
            Its name, unique among the cases and the combinations.
        kind : CaseKind or str
            The nature of its action: ``"permanent"``, ``"variable"``, ``"accidental"``, ``"seismic"``
            or ``"settlement"`` (read by the EN 1990 combinations).

        Returns
        -------
        Case
            The case; its methods add the loads.

        Raises
        ------
        ModelError
            A name taken already, or an unknown kind (the closest one is named).

        Examples
        --------
        >>> import keta
        >>> m = keta.Model()
        >>> m.cases.add("G"), m.cases.add("Q", kind="variable")
        (Case(1, 'G', permanent), Case(2, 'Q', variable))
        >>> m.cases["Q"].id
        2
        """
        m = self._m
        k = coerce(CaseKind, kind, "cases.add kind")
        m._new_name(name, "cases.add")
        ids = m._idset("case")
        cid = max(ids) + 1 if ids else 1
        m._call(m._raw.name_case, cid, name)
        m._added("case", cid)
        m._meta["case_kinds"][cid] = k
        return Case(m, cid)

    def unit_prestress(self, bar: Bar, *, name: str, P: float = 1.0) -> Case:  # noqa: N803
        """A new case tensioning a bar where it can shorten freely: the unit case of cable tuning.

        Parameters
        ----------
        bar : Bar
            The tensioned bar (a stay, a hanger).
        name : str
            The name of the new case.
        P : float
            The tension [N]: an imposed strain -P / EA.

        Returns
        -------
        Case
            The new case, of kind permanent.

        Raises
        ------
        IdKindError
            ``bar`` is not a Bar of this model's lineage (an int: write ``m.bars[i]``).
        NotFoundError
            ``bar`` is of this model's lineage but absent from this model.
        ModelError
            A name taken already.
        """
        m = self._m
        m._new_name(name, "cases.unit_prestress")
        cid = int(m._call(m._raw.add_unit_prestress_case, m._ref(bar, Bar, "cases.unit_prestress"), P=P))
        m._call(m._raw.name_case, cid, name)
        m._invalidate()
        m._meta["case_kinds"][cid] = CaseKind.PERMANENT
        return Case(m, cid)

    def _rows(self) -> tuple[list[str], list[tuple[Any, ...]]]:
        return ["name", "kind", "n_loads"], [(c.id, c.name, c.kind.value, c.n_loads) for c in self]

class Combinations(Collection[Combination]):
    """The combinations of a model, by id or by name: ``m.combinations["ELU"]``."""

    _entity = Combination
    _sort = "combination"
    _plural = "combinations"

    def __getitem__(self, key: Any) -> Combination:
        if isinstance(key, str):
            for c in self:
                if c.name == key:
                    return c
            names = [c.name for c in self]
            raise NotFoundError(f"no combination named {key!r}{g.suggest(key, names)}", kind="combination", id=key)
        return super().__getitem__(key)

    def __contains__(self, item: object) -> bool:
        if isinstance(item, str):
            return any(c.name == item for c in self)
        return super().__contains__(item)

    def add(self, name: str, terms: Mapping[Case, float]) -> Combination:
        """A linear combination of cases.

        Parameters
        ----------
        name : str
            Its name, unique among the cases and the combinations.
        terms : mapping of Case to float
            The factor of each case [-]: ``{G: 1.35, Q: 1.5}``.

        Returns
        -------
        Combination
            The combination: its results are the sum of the factored results of its cases.

        Raises
        ------
        IdKindError
            A key that is not a Case of this model's lineage.
        ModelError
            A name taken already, empty terms, or a factor that is not a finite number.

        Notes
        -----
        A combination adds results; with a nonlinear support or law it is not the analysis of the
        summed loads.

        Examples
        --------
        >>> import keta
        >>> m = keta.Model()
        >>> a, b = m.nodes.add(0, 0, 0), m.nodes.add(5, 0, 0)
        >>> bar = m.bars.add(a, b, section=m.sections.rect(0.3, 0.5), material=m.materials.steel())
        >>> m.supports.fix(a)
        Support(node=1, blocked='dx dy dz rx ry rz')
        >>> G, Q = m.cases.add("G"), m.cases.add("Q", kind="variable")
        >>> G.point(b, fz=-10e3)
        >>> Q.point(b, fz=-4e3)
        >>> uls = m.combinations.add("ULS", {G: 1.35, Q: 1.5})
        >>> round(m.analyze()[uls].reactions[a].fz)
        19500
        """
        m = self._m
        m._new_name(name, "combinations.add")
        if not isinstance(terms, Mapping) or not terms:
            raise ModelError("combinations.add: terms is a non-empty {case: factor} mapping")
        raw_terms = [(g.number("combinations.add", "factor", f), m._ref(c, Case, "combinations.add"))
                     for c, f in terms.items()]
        i = m._call(m._raw.add_combination, raw_terms, name=name)
        m._added("combination", i)
        return Combination(m, i)

    def generate(self, *, permanent: Sequence[Any], variable: Sequence[Any] = (), state: State | str = State.ULS,
                 name: str | None = None, eq_610ab: bool = False, xi: float = 0.85) -> list[Combination]:
        """The combinations of EN 1990, each variable action leading in turn, as one named set.

        Parameters
        ----------
        permanent : sequence of Case or keta.params.Permanent
            The permanent (or settlement) cases, with their (gamma_sup, gamma_inf) [-].
        variable : sequence of keta.params.Variable
            The variable cases, with their family (French annex psi values) or psi0, psi1, psi2 and
            gamma_q [-].
        state : State or str
            ``"uls"`` (6.10, or 6.10a and 6.10b), ``"characteristic"``, ``"frequent"`` or
            ``"quasi_permanent"``.
        name : str or None
            The name of the set (None: the state); its combinations are prefixed by it.
        eq_610ab : bool
            True: the ULS pair 6.10a / 6.10b instead of 6.10.
        xi : float
            The reduction factor of the unfavourable permanent actions in 6.10b [-].

        Returns
        -------
        list of Combination
            The combinations of the set.

        Raises
        ------
        TypeError
            A permanent or variable entry of the wrong type.
        ModelError
            A case of the wrong kind, no permanent case, permanent cases with different factors, or
            names taken already.

        Notes
        -----
        Generating a set of the same name again replaces it, and it only: no duplicate arises. A
        permanent action enters with gamma_sup and with gamma_inf (favourable).

        Examples
        --------
        >>> import keta
        >>> from keta.params import Variable
        >>> m = keta.Model()
        >>> G, Q = m.cases.add("G"), m.cases.add("Q", kind="variable")
        >>> W = m.cases.add("W", kind="variable")
        >>> uls = m.combinations.generate(permanent=[G], variable=[Variable(Q, psi0=0.7, psi1=0.5, psi2=0.3),
        ...                                                         Variable(W, psi0=0.6, psi1=0.2, psi2=0.0)])
        >>> [(c.name, c.terms[G], c.terms[Q]) for c in uls[:2]]
        [('ULS lead Q Gsup', 1.35, 1.5), ('ULS lead Q Ginf', 1.0, 1.5)]
        >>> len(uls)
        4
        """
        from keta import params

        m = self._m
        st = coerce(State, state, "combinations.generate state")
        set_name = st.value if name is None else str(name)
        perm, var = [], []
        for p in permanent:
            if isinstance(p, Case):
                p = params.Permanent(p)
            if not isinstance(p, params.Permanent):
                raise TypeError(f"combinations.generate permanent: a Case or keta.params.Permanent, got {p!r}")
            cid = m._ref(p.case, Case, "combinations.generate permanent")
            if p.case.kind not in (CaseKind.PERMANENT, CaseKind.SETTLEMENT):
                raise ModelError(f"combinations.generate: {p.case!r} is not a permanent case")
            perm.append({"case": cid, "gamma_sup": p.gamma_sup, "gamma_inf": p.gamma_inf})
        for v in variable:
            if not isinstance(v, params.Variable):
                raise TypeError(f"combinations.generate variable: a keta.params.Variable, got {v!r}")
            cid = m._ref(v.case, Case, "combinations.generate variable")
            if v.case.kind is not CaseKind.VARIABLE:
                raise ModelError(f"combinations.generate: {v.case!r} is not a variable case")
            var.append(v._raw(cid))
        if not perm:
            raise ModelError("combinations.generate: give at least one permanent case")
        if len({(p["gamma_sup"], p["gamma_inf"]) for p in perm}) > 1:
            raise ModelError("combinations.generate: the permanent actions share one pair (gamma_sup, gamma_inf)")
        self._remove_set(set_name)
        taken = {c.name for c in m.cases} | {c.name for c in self}
        ids = [int(i) for i in m._call(m._raw.generate_combinations, perm, var, state=st.value,
                                       use_610ab=eq_610ab, xi=xi)]
        m._invalidate()
        names = [m._raw._combination(i)[0] for i in ids]
        if name is not None:
            names = [f"{set_name}: {n}" for n in names]
        clash = sorted(set(names) & taken)
        if clash:
            m._raw_remove_combinations(ids)
            raise ModelError(f"combinations.generate: names taken already {clash}: give the set another name=")
        out = []
        for i, n in zip(ids, names):
            m._raw._name_combination(i, n)
            m._meta["combination_sets"][i] = set_name
            out.append(Combination(m, i))
        return out

    def extreme(self, effects: Mapping[Case, float], *, actions: Sequence[Any] = (), state: State | str = State.ULS,
                maximise: bool = True, rules: Any = None) -> Any:
        """The EN 1990 combination that is the exact extreme of one response.

        Parameters
        ----------
        effects : mapping of Case to float
            The response under each case at unit factor [its unit].
        actions : sequence of keta.params.Action
            The factors of the cases (required for a variable case: its psi factors).
        state : State or str
            ``"uls"``, ``"characteristic"``, ``"frequent"`` or ``"quasi_permanent"``.
        maximise : bool
            True: the maximum; False: the minimum.
        rules : keta.params.CombinationRules or None
            The rules (6.10 or 6.10a/b, xi ...).

        Returns
        -------
        CombinationExtreme
            The extreme value, its label and the factor of each case.

        Raises
        ------
        TypeError
            An action that is not a keta.params.Action.
        ModelError
            A case of a kind outside permanent, settlement and variable, a variable case without its
            psi factors, or an action naming a case absent from the effects.

        Notes
        -----
        Each permanent case takes the unfavourable or favourable factor by the sign of its effect; the
        leading variable action is chosen to reach the extreme (no enumeration is lost).

        Examples
        --------
        >>> import keta
        >>> from keta.params import Action
        >>> m = keta.Model()
        >>> G, Q = m.cases.add("G"), m.cases.add("Q", kind="variable")
        >>> ext = m.combinations.extreme({G: 100.0, Q: 40.0}, actions=[Action(Q, psi0=0.7, psi1=0.5, psi2=0.3)])
        >>> round(ext.value, 9)
        195.0
        """
        import dataclasses

        from keta import _keta, params
        from keta.results import CombinationExtreme

        m = self._m
        st = coerce(State, state, "combinations.extreme state")
        given: dict[int, Any] = {}
        for a in actions:
            if not isinstance(a, params.Action):
                raise TypeError(f"combinations.extreme: actions are keta.params.Action, got {a!r}")
            given[m._ref(a.case, Case, "Action")] = a
        values, raw = [], []
        for c, v in effects.items():
            cid = m._ref(c, Case, "combinations.extreme effects")
            kind = c.kind
            if kind not in (CaseKind.PERMANENT, CaseKind.SETTLEMENT, CaseKind.VARIABLE):
                raise ModelError(f"combinations.extreme: {c!r} is {kind.value}: permanent, settlement or variable")
            d: dict[str, Any] = {"case": cid, "name": c.name, "kind": kind.value}
            a = given.pop(cid, None)
            if a is not None:
                d.update(params._clean({k: getattr(a, k) for k in ("gamma_sup", "gamma_inf", "psi0", "psi1", "psi2",
                                                                    "exclusive", "may_lead")}))
            if kind is CaseKind.VARIABLE and (a is None or a.psi0 is None):
                raise ModelError(f"combinations.extreme: the variable {c!r} needs a keta.params.Action with its psi factors")
            values.append(g.number("combinations.extreme", "effect", v))
            raw.append(d)
        if given:
            raise ModelError("combinations.extreme: an action names a case absent from the effects")
        r = {} if rules is None else params._clean(dataclasses.asdict(rules))
        try:
            out = _keta.combine_extreme(values, raw, state=st.value, maximise=maximise, rules=r)
        except (ValueError, KeyError) as e:
            raise _from_extension(e) from None
        return CombinationExtreme(float(out["value"]), str(out["label"]),
                                  {Case(m, int(i)): float(f) for i, f in out["terms"]})

    def _remove_set(self, set_name: str) -> None:
        m = self._m
        old = [i for i, s in m._meta["combination_sets"].items() if s == set_name]
        if old:
            m._raw_remove_combinations(old)
            for i in old:
                del m._meta["combination_sets"][i]

    def _rows(self) -> tuple[list[str], list[tuple[Any, ...]]]:
        return ["name", "terms"], [(c.id, c.name, {k.name: f for k, f in c.terms.items()}) for c in self]

for _cls in (Nodes, Materials, Sections, Bars, Cables, Supports, Links, Shells, Elements, Tendons, Masses, Cases,
             Combinations, NodeChain):
    g.checked_class(_cls)
del _cls
