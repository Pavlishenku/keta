"""The model (SPEC_API_PYTHON_2.md § 5): collections, options, lineage.

A ``keta.Model`` wraps the raw model of the extension. Its options belong to
it (no process-wide state); its entities are handles read through the
extension's accessors. A model derived from another (a copy, an imperfect
model, a model re-read from the JSON it wrote ...) inherits its lineage: the
entities of the source stay valid in it.
"""

from __future__ import annotations

import contextlib
import copy as _copy
import functools
import uuid
import weakref
from collections.abc import Iterable, Iterator, Mapping, Sequence
from typing import TYPE_CHECKING, Any, TypeVar

from keta import _guard as g
from keta import _keta
from keta._cases import Case
from keta._containers import (
    Bars,
    Cables,
    Cases,
    Combinations,
    Elements,
    Links,
    Masses,
    Materials,
    Nodes,
    Sections,
    Shells,
    Supports,
    Tendons,
)
from keta._entities import Bar, Entity, Node
from keta._enums import ShearAreas, coerce
from keta._options import solver_threads
from keta.errors import IdKindError, KetaError, ModelError, NotFoundError
from keta.errors import _from_extension as _translate

if TYPE_CHECKING:
    from keta._analyses import (Construction, Dynamics, Fire, Influence, MaterialNonlinear, SoilFamily, Stability,
                                SuspensionFamily, Wind)
    from keta.results import Results

E = TypeVar("E", bound=Entity)

__all__ = ["Model"]

_GRAVITY = 9.80665
_PLURAL = {"node": "nodes", "bar": "bars", "section": "sections", "material": "materials", "case": "cases",
           "combination": "combinations", "cable": "cables", "link": "links", "shell": "shells",
           "element": "elements", "tendon": "tendons"}

class _Lineage:
    """The identity shared by a model and the models derived from it."""

    __slots__ = ("key", "__weakref__")
    _alive: weakref.WeakValueDictionary[str, _Lineage] = weakref.WeakValueDictionary()

    def __init__(self, key: str | None = None) -> None:
        self.key = key or uuid.uuid4().hex

    @classmethod
    def of(cls, key: str) -> _Lineage:
        """The live lineage of that key, or a new one carrying it."""
        found = cls._alive.get(key)
        if found is None:
            found = cls(key)
            cls._alive[key] = found
        return found

    @classmethod
    def new(cls) -> _Lineage:
        lin = cls()
        cls._alive[lin.key] = lin
        return lin

def translate(e: BaseException, model: Model | None = None) -> BaseException:
    """keta's exception for an error of the extension (``keta.errors.translate``), a mechanism
    naming its node as an entity of ``model``."""
    from keta._entities import Node

    return _translate(e, None if model is None else (lambda i: Node(model, i)))

class Model:
    """A structural model: nodes, bars, sections, materials, supports, load cases ...

    Parameters
    ----------
    shear_areas : keta.kinds.ShearAreas or str
        The shear areas of the parametric sections: ``"energy"`` (default,
        the energy-consistent ones of Saint-Venant flexure for the material's
        Poisson ratio) or ``"shape_factor"`` (the classical factors 5/6 of the
        rectangle, 0.9 of the circle).
    gravity : float
        The acceleration of the self-weight [m/s^2] (default the standard
        9.80665).
    selective_bar_mass : bool
        Only the bars given ``m.masses.bar(kind="auto")`` keep their automatic
        rho A mass in the dynamic analyses.

    Examples
    --------
    >>> import keta
    >>> m = keta.Model()
    >>> a, b = m.nodes.add(0, 0, 0), m.nodes.add(6, 0, 0)
    >>> bar = m.bars.add(a, b, section=m.sections.catalog("IPE300"), material=m.materials.steel())
    >>> bar.length, bar.section.name
    (6.0, 'IPE300')
    """

    def __init__(self, *, shear_areas: ShearAreas | str = ShearAreas.ENERGY, gravity: float = _GRAVITY,
                 selective_bar_mass: bool = False) -> None:
        self._setup(_keta.Model(), _Lineage.new(), None)
        self._shear = coerce(ShearAreas, shear_areas, "Model shear_areas")
        self._gravity = g.number("Model", "gravity", gravity)
        if not self._gravity > 0:
            raise ModelError(f"Model: gravity must be > 0, got {gravity!r}")
        self._selective = bool(selective_bar_mass)
        if self._selective:
            self._raw.set_bar_mass_selective(True)

    def _setup(self, raw: Any, lineage: _Lineage, meta: dict[str, Any] | None) -> None:
        self._raw = raw
        self._lineage = lineage
        self._meta: dict[str, Any] = meta if meta is not None else {
            "case_kinds": {}, "materials": {}, "combination_sets": {}}
        self._cache: dict[str, dict[int, None]] = {}

    @classmethod
    def _derived(cls, raw: Any, source: Model) -> Model:
        """A model of the source's lineage around a raw model derived from it."""
        m = cls.__new__(cls)
        m._setup(raw, source._lineage, _copy.deepcopy(source._meta))
        m._shear, m._gravity, m._selective = source._shear, source._gravity, source._selective
        return m

    @functools.cached_property
    def nodes(self) -> Nodes:
        """The nodes: ``add(x, y, z)``, ``grid``, ``[id]``, ``near``, ``where``, ``to_frame``."""
        return Nodes(self)

    @functools.cached_property
    def materials(self) -> Materials:
        """The materials: ``steel(grade=)``, ``concrete(cls=)``, ``add(E=, nu=, ...)``."""
        return Materials(self)

    @functools.cached_property
    def sections(self) -> Sections:
        """The sections: ``catalog``, ``rect``, ``tube``, ``i_shape``, ``polygon``, ``props``."""
        return Sections(self)

    @functools.cached_property
    def bars(self) -> Bars:
        """The bars: ``add(n1, n2, section=, material=)``, ``line``, ``chain``, ``release`` ..."""
        return Bars(self)

    @functools.cached_property
    def cables(self) -> Cables:
        """The elastic catenaries: ``add(n1, n2, ea=, ...)``."""
        return Cables(self)

    @functools.cached_property
    def supports(self) -> Supports:
        """The supports, by node: ``add(node, block=, springs=)``, ``fix``, ``pin``, ``roller`` ..."""
        return Supports(self)

    @functools.cached_property
    def links(self) -> Links:
        """The links between nodes: ``add`` (elastic), ``rigid``, ``constraint``, ``law``."""
        return Links(self)

    @functools.cached_property
    def shells(self) -> Shells:
        """The flat shells: ``add(n1, n2, n3, t=, material=)``."""
        return Shells(self)

    @functools.cached_property
    def elements(self) -> Elements:
        """The continuum elements: ``add(kind, nodes, material=)``."""
        return Elements(self)

    @functools.cached_property
    def tendons(self) -> Tendons:
        """The prestressing tendons: ``shell`` (in the shells)."""
        return Tendons(self)

    @functools.cached_property
    def masses(self) -> Masses:
        """The added masses: ``add`` (point), ``matrix`` (nodal), ``bar`` (line)."""
        return Masses(self)

    @functools.cached_property
    def cases(self) -> Cases:
        """The load cases: ``add(name, kind=)``, ``[id]``, ``["G"]``."""
        return Cases(self)

    @functools.cached_property
    def combinations(self) -> Combinations:
        """The combinations: ``add(name, {G: 1.35, Q: 1.5})``, ``generate`` (EN 1990), ``["ELU"]``."""
        return Combinations(self)

    @functools.cached_property
    def stability(self) -> Stability:
        """Buckling, second order, large displacements, imperfections, tangents."""
        from keta._analyses import Stability

        return Stability(self)

    @functools.cached_property
    def dynamics(self) -> Dynamics:
        """Modes, forced vibration, spectra, time histories."""
        from keta._analyses import Dynamics

        return Dynamics(self)

    @functools.cached_property
    def construction(self) -> Construction:
        """Staged construction, launching, camber."""
        from keta._analyses import Construction

        return Construction(self)

    @functools.cached_property
    def suspension(self) -> SuspensionFamily:
        """Suspension bridges: assembly, form finding, responses."""
        from keta._analyses import SuspensionFamily

        return SuspensionFamily(self)

    @functools.cached_property
    def influence(self) -> Influence:
        """Influence lines and surfaces."""
        from keta._analyses import Influence

        return Influence(self)

    @functools.cached_property
    def wind(self) -> Wind:
        """Mean wind, buffeting, flutter, the wind loop."""
        from keta._analyses import Wind

        return Wind(self)

    @functools.cached_property
    def fire(self) -> Fire:
        """The fire analysis of the frame, the scalar conduction."""
        from keta._analyses import Fire

        return Fire(self)

    @functools.cached_property
    def soil(self) -> SoilFamily:
        """Statics on zoned and pseudo-plastic soils."""
        from keta._analyses import SoilFamily

        return SoilFamily(self)

    @functools.cached_property
    def material_nonlinear(self) -> MaterialNonlinear:
        """Fiber frames, nonlinear continua, nonlinear link laws."""
        from keta._analyses import MaterialNonlinear

        return MaterialNonlinear(self)

    @property
    def shear_areas(self) -> ShearAreas:
        """The shear-area convention of the parametric sections of this model."""
        return self._shear

    @property
    def gravity(self) -> float:
        """The acceleration of the self-weight [m/s^2]."""
        return self._gravity

    @property
    def selective_bar_mass(self) -> bool:
        """Whether only the bars marked ``m.masses.bar(kind="auto")`` keep their rho A mass."""
        return self._selective

    @contextlib.contextmanager
    def _shear_context(self) -> Iterator[None]:
        """The model's shear-area convention while a bar is added (the kernel reads it then)."""
        current = _keta.shear_areas()
        if current == self._shear.value:
            yield
            return
        _keta.set_shear_areas(self._shear.value)
        try:
            yield
        finally:
            _keta.set_shear_areas(current)

    def _idset(self, kind: str) -> dict[int, None]:
        ids = self._cache.get(kind)
        if ids is None:
            ids = dict.fromkeys(int(i) for i in self._raw._ids(kind))
            self._cache[kind] = ids
        return ids

    def _added(self, kind: str, i: int) -> None:
        ids = self._cache.get(kind)
        if ids is not None:
            ids[int(i)] = None

    def _invalidate(self) -> None:
        self._cache.clear()

    def _ref(self, obj: Any, cls: type[Entity], where: str) -> int:
        """The id of an entity of this model's lineage, of the kind ``cls``."""
        if isinstance(obj, cls):
            if obj._m._lineage is not self._lineage:
                raise ModelError(f"{where}: {obj!r} belongs to another model (another lineage)")
            if obj.id not in self._idset(cls._sort):
                raise NotFoundError(f"{where}: {cls._sort} {obj.id} is not in this model", kind=cls._sort, id=obj.id)
            return int(obj.id)
        name = ("an " if cls.__name__[0] in "AEIOU" else "a ") + cls.__name__
        if isinstance(obj, bool):
            raise IdKindError(f"{where}: {name} is expected, got {obj!r}")
        if isinstance(obj, int) or type(obj).__name__.startswith(("int", "uint")):
            plural = _PLURAL.get(cls._sort)
            hint = (f"write m.{plural}[{int(obj)}]" if plural is not None
                    else f"pass the {cls.__name__} returned when it was created")
            raise IdKindError(f"{where}: {name} is expected, got the int {int(obj)}: {hint}")
        if isinstance(obj, Entity):
            raise IdKindError(f"{where}: {name} is expected, got {obj!r}")
        raise IdKindError(f"{where}: {name} is expected, got {type(obj).__name__} {obj!r}")

    def _refs(self, objs: Any, cls: type[Entity], where: str) -> list[int]:
        """The ids of one entity or of an iterable of entities of the kind ``cls``."""
        if isinstance(objs, Entity) or isinstance(objs, (int, str, bytes)):
            return [self._ref(objs, cls, where)]
        try:
            items = list(objs)
        except TypeError:
            return [self._ref(objs, cls, where)]
        if not items:
            raise ModelError(f"{where}: no {cls._sort} given")
        return [self._ref(x, cls, where) for x in items]

    def _call(self, fn: Any, *args: Any, **kwargs: Any) -> Any:
        try:
            return fn(*args, **kwargs)
        except (ValueError, KeyError, RuntimeError) as e:
            raise translate(e, self) from None

    def _new_name(self, name: Any, where: str) -> None:
        if not isinstance(name, str) or not name:
            raise ModelError(f"{where}: the name must be a non-empty string, got {name!r}")
        for cid in self._idset("case"):
            if self._raw._case(cid)[0] == name:
                raise ModelError(f"{where}: a case named {name!r} exists already")
        for cid in self._idset("combination"):
            if self._raw._combination(cid)[0] == name:
                raise ModelError(f"{where}: a combination named {name!r} exists already")

    def _raw_remove_combinations(self, ids: list[int]) -> None:
        self._raw._remove_combinations(ids)
        self._invalidate()

    def analyze(self, stations: int = 11, *, at_m: Mapping[Bar, Sequence[float]] | None = None,
                threads: int | None = None) -> Results:
        """The linear static analysis of every case and combination.

        Parameters
        ----------
        stations : int
            The study stations per bar, evenly spaced, ends included (>= 2).
        at_m : mapping of Bar to sequence of float or None
            Extra stations of some bars, at abscissae in metres from the bar's origin [m].
        threads : int or None
            The factorization's thread count for this call (None: ``keta.options``, else sequential).

        Returns
        -------
        Results
            ``results[case]`` or ``results["name"]``: displacements, reactions, bar forces, deflections
            and stresses of each case and combination; envelopes and concomitant values.

        Raises
        ------
        ModelError
            ``stations`` not an int >= 2, invalid model data (the message names it: ``m.validate()``
            lists them all), or a nonlinear support or law that did not settle.
        MechanismError
            The stiffness is singular: the model contains a mechanism (``.node``, ``.dof``).
        IdKindError
            A key of ``at_m`` that is not a Bar of this model's lineage.

        Notes
        -----
        SI units, global Z up: displacements [m], rotations [rad], forces [N], moments [N m]. Bar forces
        are in the bar's local axes (N > 0 tension). The factorization is done once for all the cases.

        Examples
        --------
        A cantilever under a tip load: tip deflection P L^3 / 3 EI, fixed-end moment P L.

        >>> import keta
        >>> m = keta.Model()
        >>> a, b = m.nodes.add(0, 0, 0), m.nodes.add(3, 0, 0)
        >>> bar = m.bars.add(a, b, section=m.sections.props(A=0.01, Iy=1e-4, Iz=1e-4, J=1e-4),
        ...                  material=m.materials.add(E=200e9, nu=0.3))
        >>> m.supports.fix(a)
        Support(node=1, blocked='dx dy dz rx ry rz')
        >>> P = m.cases.add("P")
        >>> P.point(b, fz=-1e3)
        >>> res = m.analyze()
        >>> round(res[P].displacement(b).uz, 12), round(-1e3 * 3**3 / (3 * 200e9 * 1e-4), 12)
        (-0.00045, -0.00045)
        >>> round(res["P"].forces(bar).at(xi=0.0).My)
        3000
        """
        from keta.results import Results

        if isinstance(stations, bool) or not isinstance(stations, int) or stations < 2:
            raise ModelError(f"analyze: stations must be an int >= 2, got {stations!r}")
        abs_ = None
        if at_m is not None:
            abs_ = {self._ref(b, Bar, "analyze at_m"): [g.number("analyze", "at_m", x) for x in xs]
                    for b, xs in at_m.items()}
        with solver_threads(threads):
            raw = self._call(self._raw.analyze, stations=stations, stations_abs=abs_)
        return Results(raw, self)

    def set_active(self, *, bars: Iterable[Bar] | None = None, supports: Iterable[Node] | None = None) -> None:
        """The bars and the supported nodes that the analyses which follow see.

        Parameters
        ----------
        bars : iterable of Bar or None
            The active bars (None: all of them).
        supports : iterable of Node or None
            The supported nodes whose supports are active (None: all of them).

        Raises
        ------
        IdKindError
            An entry that is not a Bar (or a Node) of this model's lineage (an int: write ``m.bars[i]``).
        NotFoundError
            An entity of this lineage absent from this model.

        Notes
        -----
        Loads and added masses on inactive bars are dropped; a node left without any element is held
        still. A phased analysis starts from the active structure and activates its bars phase by phase
        within it.
        """
        b = None if bars is None else [self._ref(x, Bar, "set_active bars") for x in bars]
        s = None if supports is None else [self._ref(x, Node, "set_active supports") for x in supports]
        self._call(self._raw.set_active, bars=b, supports=s)

    def validate(self) -> list[str]:
        """The problems keta finds without solving (an empty list: a sound model).

        Returns
        -------
        list of str
            Invalid data first (a non-positive area, a zero-length bar ...); with valid data, the
            diagnostics of the errors: a floating island, a degenerate property, a mechanism (the
            stiffness factored without load, the mechanism localized to its nodes).

        Examples
        --------
        >>> import keta
        >>> m = keta.Model()
        >>> a, b = m.nodes.add(0, 0, 0), m.nodes.add(4, 0, 0)
        >>> _ = m.bars.add(a, b, section=m.sections.rect(0.2, 0.4), material=m.materials.steel())
        >>> m.supports.pin(a)
        Support(node=1, blocked='dx dy dz')
        >>> len(m.validate()) > 0
        True
        >>> m.supports.pin(b)
        Support(node=2, blocked='dx dy dz')
        >>> any("mechanism" in p for p in m.validate())
        True
        """
        problems = [str(x) for x in self._call(self._raw.validate)]
        if problems:
            return problems
        for kind, severity, nodes, _bars, _dof, message, suggestion in self._call(self._raw._diagnose, True):
            if severity == "error":
                at = f" (nodes {', '.join(str(n) for n in nodes)})" if nodes else ""
                problems.append(f"{kind}: {message}{at}" + (f" — {suggestion}" if suggestion else ""))
        return problems

    def copy(self) -> Model:
        """An independent copy of the model, of the same lineage.

        Returns
        -------
        Model
            The copy: the entities of this model stay valid in it, and changing one model leaves the
            other as it was.

        Examples
        --------
        >>> import keta
        >>> m = keta.Model()
        >>> n = m.nodes.add(0, 0, 0)
        >>> c = m.copy()
        >>> _ = c.nodes.add(1, 0, 0)
        >>> len(m.nodes), len(c.nodes), c.nodes[n.id] == n
        (1, 2, True)
        """
        return Model._derived(self._raw._copy(), self)

    def summary(self) -> str:
        """A text summary of the model.

        Returns
        -------
        str
            The counts (nodes, bars, sections, materials, supports), each case with its kind and load
            count, each combination with its terms, and the outcome of ``validate()``.
        """
        lines = [f"keta model: {len(self.nodes)} nodes, {len(self.bars)} bars, {len(self.sections)} sections, "
                 f"{len(self.materials)} materials, {len(self.supports)} supports (SI: m, N, Pa, kg)"]
        for c in self.cases:
            lines.append(f"  case {c.id:3d} {c.name!r} ({c.kind.value}): {c.n_loads} load(s)")
        for co in self.combinations:
            terms = " + ".join(f"{f:g} {k.name}" for k, f in co.terms.items())
            lines.append(f"  combination {co.id:3d} {co.name!r} = {terms}")
        problems = self.validate()
        lines.append("  validate(): " + ("no problem" if not problems else "; ".join(problems)))
        return "\n".join(lines)

    def __repr__(self) -> str:
        return (f"<keta.Model: {len(self.nodes)} nodes, {len(self.bars)} bars, {len(self.cases)} cases, "
                f"{len(self.combinations)} combinations>")

g.checked_class(Model)
