"""Results of the analyses (SPEC_API_PYTHON_2.md § 6).

``m.analyze()`` gives :class:`Results`, indexed by the name or the entity of
a case or a combination (``r["ELU"]``, ``r[Q]``); each element is a static
state with the accessors of the :class:`StaticState` protocol, shared by
every class of states (cases, envelope bounds, second order, cables ...):

* ``displacement(node)`` -> :class:`Displacement` (ux, uy, uz, rx, ry, rz)
  [m, rad], global axes; ``displacements``: ``Mapping[Node, Displacement]``;
* ``forces(bar)`` -> :class:`BarForces`, the internal forces at the study
  stations, named numpy columns ``xi`` (x / L), ``x`` [m], ``N``, ``Vy``,
  ``Vz`` [N], ``T``, ``My``, ``Mz`` [N m], local axes;
* ``reactions``: ``Mapping[Node, Forces]`` (fx, fy, fz, mx, my, mz) [N, N m];
* ``end_forces(bar)`` -> :class:`EndForces` (origin, end), local axes;
* tables: ``forces_frame``, ``displacements_frame``, ``reactions_frame``
  (pandas).

Sign convention, the same everywhere and without option: ``N > 0`` is
tension; ``My > 0`` stretches the fibre ``+z`` of the section and ``Mz > 0``
compresses the fibre ``+y`` (a beam bending under gravity has a negative
``My`` in its span; a cantilever along x loaded toward +y at its tip has a
positive ``Mz`` at its root); ``Vz`` and ``Vy`` are the shear forces along local z and y.
"""

from __future__ import annotations

import dataclasses
import math
import importlib
from collections.abc import Iterable, Iterator, Mapping, Sequence
from typing import TYPE_CHECKING, Any, NamedTuple, Protocol, runtime_checkable

import numpy as np
import numpy.typing as npt

from keta import _guard as g
from keta._cases import Case
from keta._entities import Bar, Cable, Combination, Element, Link, Node, Shell
from keta._enums import COMPONENTS, Component, coerce
from keta.errors import _from_extension
from keta.errors import ModelError, NotFoundError

if TYPE_CHECKING:
    from keta._model import Model

__all__ = [
    "Displacement", "Forces", "EndForces", "Station", "StressPoint", "Resultant", "Deflection", "BarForces",
    "StaticState", "CaseState", "Bound", "Results", "Concomitant", "CombinationExtreme",
    "SecondOrder", "LinkLaws", "Nonlinear", "CableEnd", "CableState", "CableStatic", "ErnstSubstitute", "Mode",
    "Buckling", "Modal", "Harmonic", "Psd", "Spectrum", "ArcTrace", "Tangent", "WarpingDisplacement",
    "WarpingForces", "Warping", "WarpingBuckling", "TendonForce", "CablePhase", "PhaseState", "Phased",
    "Extremes", "IntensityExtreme", "RailSweep", "SweepPoint", "InfluenceLine", "InfluenceSurface", "CloudSurface", "FireState", "PseState", "Pse",
]

Array = npt.NDArray[np.float64]
REACTION_COMPONENTS: tuple[str, ...] = ("fx", "fy", "fz", "mx", "my", "mz")
DISPLACEMENT_COMPONENTS: tuple[str, ...] = ("ux", "uy", "uz", "rx", "ry", "rz")

class Displacement(NamedTuple):
    """The displacement of a node, global axes: translations [m], rotations [rad]."""

    ux: float
    uy: float
    uz: float
    rx: float
    ry: float
    rz: float

class Forces(NamedTuple):
    """Forces [N] and moments [N m]: a reaction (global axes) or the forces at a bar end (local axes)."""

    fx: float
    fy: float
    fz: float
    mx: float
    my: float
    mz: float

class EndForces(NamedTuple):
    """The member end forces of a bar, local axes: at its origin and at its end."""

    origin: Forces
    end: Forces

class Station(NamedTuple):
    """The internal forces at one study station of a bar, local axes.

    ``xi`` = x / L (0 at the origin, 1 at the end), ``x`` [m]; ``N``, ``Vy``,
    ``Vz`` [N]; ``T``, ``My``, ``Mz`` [N m]. ``My > 0`` stretches the fibre
    ``+z``, ``Mz > 0`` compresses the fibre ``+y``, ``N > 0`` is tension.
    """

    xi: float
    x: float
    N: float  # noqa: N815
    Vy: float  # noqa: N815
    Vz: float  # noqa: N815
    T: float  # noqa: N815
    My: float  # noqa: N815
    Mz: float  # noqa: N815

class StressPoint(NamedTuple):
    """The stresses at a named stress point of a section, at one station [Pa]."""

    xi: float
    x: float
    point: str
    sigma: float
    tau: float
    von_mises: float

class Deflection(NamedTuple):
    """The displacements of a bar at one station, local axes [m, rad] (``ry`` = -dw/dx)."""

    xi: float
    x: float
    ux: float
    uy: float
    uz: float
    rx: float
    ry: float
    rz: float

class Resultant(NamedTuple):
    """The resultant force of the reactions, global axes [N]."""

    fx: float
    fy: float
    fz: float

class BarForces:
    """The internal forces of a bar at its study stations, as named numpy columns.

    ``xi`` (x / L) and ``x`` [m] are the abscissae; ``N``, ``Vy``, ``Vz`` [N],
    ``T``, ``My``, ``Mz`` [N m] the components, local axes (``My > 0``
    stretches the fibre ``+z``). ``at(xi=)`` / ``at(x=)`` reads one station;
    ``max("My")``, ``f.My.max()`` an extreme.
    """

    __slots__ = ("bar", "length", "xi", "x", "N", "Vy", "Vz", "T", "My", "Mz")

    def __init__(self, bar: Bar, length: float, rows: Sequence[Sequence[float]]) -> None:
        a = np.asarray(rows, dtype=float).reshape(-1, 7)
        self.bar = bar
        self.length = float(length)
        self.xi: Array = a[:, 0].copy()
        self.x: Array = a[:, 0] * self.length
        self.N: Array = a[:, 1].copy()
        self.Vy: Array = a[:, 2].copy()
        self.Vz: Array = a[:, 3].copy()
        self.T: Array = a[:, 4].copy()
        self.My: Array = a[:, 5].copy()
        self.Mz: Array = a[:, 6].copy()

    def __len__(self) -> int:
        return len(self.xi)

    def __iter__(self) -> Iterator[Station]:
        for i in range(len(self.xi)):
            yield self._station(i)

    def _station(self, i: int) -> Station:
        return Station(float(self.xi[i]), float(self.x[i]), float(self.N[i]), float(self.Vy[i]),
                       float(self.Vz[i]), float(self.T[i]), float(self.My[i]), float(self.Mz[i]))

    def index(self, *, xi: float | None = None, x: float | None = None, tol: float = 1e-9) -> int:
        """The position of the station at ``xi`` (relative) or ``x`` [m], within ``tol`` (relative)."""
        if (xi is None) == (x is None):
            raise ModelError("BarForces: give the abscissa relative (xi=) or in metres (x=), one of them")
        target = float(xi) if xi is not None else float(x) / self.length  # type: ignore[arg-type]
        hits = np.nonzero(np.abs(self.xi - target) <= tol)[0]
        if len(hits) == 0:
            raise NotFoundError(f"no study station of bar {self.bar.id} at xi = {target:g}: the stations are "
                                f"xi = {', '.join(f'{v:g}' for v in self.xi)} (analyze(stations=) or at_m=)",
                                kind="station", id=None)
        return int(hits[0])

    def at(self, *, xi: float | None = None, x: float | None = None) -> Station:
        """The station at ``xi`` (relative) or ``x`` [m] (it must be a study station: no interpolation)."""
        return self._station(self.index(xi=xi, x=x))

    def max(self, comp: str) -> float:
        """The largest value of a component (``"My"`` ...) along the bar."""
        return float(getattr(self, _comp(comp)).max())

    def min(self, comp: str) -> float:
        """The smallest value of a component (``"My"`` ...) along the bar."""
        return float(getattr(self, _comp(comp)).min())

    def to_numpy(self) -> Array:
        """An (n, 8) array: xi, x, N, Vy, Vz, T, My, Mz."""
        return np.column_stack([self.xi, self.x, self.N, self.Vy, self.Vz, self.T, self.My, self.Mz])

    def to_frame(self) -> Any:
        """A pandas DataFrame with the columns xi, x, N, Vy, Vz, T, My, Mz (pandas required)."""
        return _pd().DataFrame(self.to_numpy(), columns=list(Station._fields))

    def __repr__(self) -> str:
        return f"<BarForces of bar {self.bar.id}: {len(self)} stations, My in [{self.My.min():.6g}, {self.My.max():.6g}]>"

def _comp(comp: str) -> str:
    return coerce(Component, comp, "component").value

def _pd() -> Any:
    try:
        return importlib.import_module("pandas")
    except ImportError:  # pragma: no cover - pandas is optional
        raise ImportError("the tables need pandas (pip install pandas)") from None

@runtime_checkable
class StaticState(Protocol):
    """The accessors every static state has (a case, a combination, an envelope bound,
    a second-order state, a cable state, a phase ...)."""

    @property
    def name(self) -> str: ...

    def displacement(self, node: Node) -> Displacement: ...

    @property
    def displacements(self) -> Mapping[Node, Displacement]: ...

    @property
    def reactions(self) -> Mapping[Node, Forces]: ...

    def forces(self, bar: Bar) -> BarForces: ...

    def end_forces(self, bar: Bar) -> EndForces: ...

    def max_displacement(self) -> float: ...

    def sum_reactions(self) -> Resultant: ...

    def forces_frame(self, bars: Iterable[Bar] | None = None) -> Any: ...

    def displacements_frame(self, nodes: Iterable[Node] | None = None) -> Any: ...

    def reactions_frame(self) -> Any: ...

class _State:
    """The accessors of a raw state of the extension, in the 2.0 vocabulary."""

    __slots__ = ("_raw", "_m", "_label")

    def __init__(self, raw: Any, model: Model, label: str | None = None) -> None:
        self._raw = raw
        self._m = model
        self._label = label

    @property
    def name(self) -> str:
        """The state's name (the case's or the combination's, ``"minimum"`` of an envelope ...)."""
        if self._label is not None:
            return self._label
        for attr in ("name", "label"):
            v = getattr(self._raw, attr, None)
            if isinstance(v, str):
                return v
        return type(self).__name__

    def _node(self, node: Node, where: str) -> int:
        return self._m._ref(node, Node, where)

    def _fn(self, name: str, what: str) -> Any:
        """The extension's accessor ``name`` of this state, or a ModelError saying the state does
        not keep ``what`` (a fire or a nonlinear state keeps no station forces ...)."""
        fn = getattr(self._raw, name, None)
        if fn is None:
            raise ModelError(f"{type(self).__name__}: this state does not keep {what}")
        return fn

    def _bar_ids(self) -> list[int]:
        ids = getattr(self._raw, "bar_ids", None)
        if ids is None:
            return [int(i) for i in self._m._idset("bar")]
        return [int(i) for i in ids]

    def _node_ids(self) -> list[int]:
        ids = getattr(self._raw, "node_ids", None)
        if ids is None:
            return [int(i) for i in self._m._idset("node")]
        return [int(i) for i in ids]

    def displacement(self, node: Node) -> Displacement:
        """The displacement of a node, global axes [m, rad]."""
        return Displacement(*self._m._call(self._raw.displacement, self._node(node, "displacement")))

    @property
    def nodes(self) -> list[Node]:
        """The nodes the state holds displacements for."""
        return [Node(self._m, i) for i in self._node_ids()]

    @property
    def displacements(self) -> dict[Node, Displacement]:
        """{node: displacement} of every node of the state."""
        fn = self._fn("displacement", "node displacements")
        return {Node(self._m, i): Displacement(*self._m._call(fn, i)) for i in self._node_ids()}

    @property
    def reactions(self) -> dict[Node, Forces]:
        """{supported node: reaction} [N, N m], global axes."""
        return {Node(self._m, int(n)): Forces(*f) for n, f in self._m._call(self._raw.reactions)}

    def sum_reactions(self) -> Resultant:
        """The resultant force of the reactions [N], global axes."""
        fn = getattr(self._raw, "sum_reactions", None)
        if fn is not None:
            return Resultant(*self._m._call(fn))
        fx = fy = fz = 0.0
        for f in self.reactions.values():
            fx, fy, fz = fx + f.fx, fy + f.fy, fz + f.fz
        return Resultant(fx, fy, fz)

    def max_displacement(self) -> float:
        """The largest translation of a node [m]."""
        fn = getattr(self._raw, "max_displacement", None)
        if fn is not None:
            return float(self._m._call(fn))
        return max((math.hypot(d.ux, d.uy, d.uz) for d in self.displacements.values()), default=0.0)

    def _bar(self, bar: Bar, where: str) -> int:
        return self._m._ref(bar, Bar, where)

    @property
    def bars(self) -> list[Bar]:
        """The bars the state holds forces for."""
        return [Bar(self._m, i) for i in self._bar_ids()]

    def forces(self, bar: Bar) -> BarForces:
        """The internal forces of a bar at its study stations (local axes; ``My > 0`` stretches ``+z``)."""
        bid = self._bar(bar, "forces")
        fn = self._fn("bar_forces", "station forces")
        return BarForces(Bar(self._m, bid), Bar(self._m, bid).length, self._m._call(fn, bid))

    def end_forces(self, bar: Bar) -> EndForces:
        """The member end forces of a bar, local axes: (origin, end)."""
        bid = self._bar(bar, "end_forces")
        fn = getattr(self._raw, "end_forces", None) or self._fn("bar_end_forces", "end forces")
        v = list(self._m._call(fn, bid))
        return EndForces(Forces(*v[:6]), Forces(*v[6:12]))

    def deflections(self, bar: Bar) -> list[Deflection]:
        """The displacements of a bar at its study stations, local axes [m, rad]."""
        bid = self._bar(bar, "deflections")
        length = Bar(self._m, bid).length
        return [Deflection(r[0], r[0] * length, *r[1:7]) for r in self._m._call(self._fn("bar_deflections", "deflections"), bid)]

    def stresses(self, bar: Bar) -> list[StressPoint]:
        """The stresses at the named stress points of the bar's section, at every station [Pa]."""
        bid = self._bar(bar, "stresses")
        length = Bar(self._m, bid).length
        return [StressPoint(r[0], r[0] * length, r[1], r[2], r[3], r[4])
                for r in self._m._call(self._raw.stresses, bid)]

    def soil_pressure(self, bar: Bar) -> Array:
        """The foundation reaction along a bar, local axes: rows (xi, px, py, pz, mx) [N/m, N m/m]."""
        return np.asarray(self._m._call(self._raw.soil_pressure, self._bar(bar, "soil_pressure")), dtype=float)

    def link_force(self, link: Link) -> Forces:
        """The force in an elastic link or a ground spring, link frame [N, N m] (a ground spring:
        ``fx`` along its direction, > 0 tension)."""
        return Forces(*self._m._call(self._fn("link_force", "link forces"), self._m._ref(link, Link, "link_force")))

    def shell_forces(self, shell: Shell) -> dict[str, Any]:
        """The resultants of a shell at its centroid, local axes: n, m, q and principal values."""
        return dict(self._m._call(self._fn("shell_forces", "shell forces"), self._m._ref(shell, Shell, "shell_forces")))

    def element_stress(self, element: Element, at: Sequence[float] = (0.0, 0.0, 0.0)) -> list[float]:
        """The stress of a continuum element at the natural point ``at`` [Pa]."""
        return list(self._m._call(self._raw.continuum_stress, self._m._ref(element, Element, "element_stress"),
                                  list(at)))

    def constraint_forces(self) -> list[float]:
        """The forces of the linear constraints, in their order [N]."""
        return list(self._m._call(self._raw.constraint_forces))

    def skew_reactions(self) -> dict[Node, tuple[Forces, Forces]]:
        """{node: (local, global)} reactions of the skew supports."""
        return {Node(self._m, int(n)): (Forces(*a), Forces(*b)) for n, a, b in self._m._call(self._raw.skew_reactions)}

    def forces_frame(self, bars: Iterable[Bar] | None = None) -> Any:
        """A DataFrame of the bar forces: columns case, bar, xi, x, N, Vy, Vz, T, My, Mz."""
        pd = _pd()
        ids = self._bar_ids() if bars is None else self._m._refs(bars, Bar, "forces_frame")
        rows = []
        name = self.name
        for bid in ids:
            length = Bar(self._m, bid).length
            for r in self._m._call(self._fn("bar_forces", "station forces"), bid):
                rows.append((name, bid, r[0], r[0] * length, *r[1:7]))
        return pd.DataFrame(rows, columns=["case", "bar", *Station._fields])

    def displacements_frame(self, nodes: Iterable[Node] | None = None) -> Any:
        """A DataFrame of the displacements: columns case, node, ux, uy, uz, rx, ry, rz."""
        pd = _pd()
        ids = [int(i) for i in self._raw.node_ids] if nodes is None else self._m._refs(nodes, Node,
                                                                                      "displacements_frame")
        name = self.name
        rows = [(name, n, *self._m._call(self._raw.displacement, n)) for n in ids]
        return pd.DataFrame(rows, columns=["case", "node", *Displacement._fields])

    def reactions_frame(self) -> Any:
        """A DataFrame of the reactions: columns case, node, fx, fy, fz, mx, my, mz."""
        pd = _pd()
        name = self.name
        rows = [(name, int(n), *f) for n, f in self._m._call(self._raw.reactions)]
        return pd.DataFrame(rows, columns=["case", "node", *Forces._fields])

    def __repr__(self) -> str:
        return f"<{type(self).__name__} {self.name!r}>"

class CaseState(_State):
    """The linear static state of a load case or of a combination (``r["G"]``, ``r[elu]``)."""

    __slots__ = ()

    @property
    def case(self) -> Case | Combination:
        """The case or the combination."""
        i = int(self._raw.id)
        return Combination(self._m, i) if self._raw.is_combination else Case(self._m, i)

    @property
    def is_combination(self) -> bool:
        """Whether it is a combination's state."""
        return bool(self._raw.is_combination)

class Bound(_State):
    """A bound of an envelope (``minimum`` or ``maximum``), or the state concomitant with an extreme:
    each component taken independently over the states."""

    __slots__ = ()

@dataclasses.dataclass(frozen=True)
class CombinationExtreme:
    """The EN 1990 combination that is the exact extreme of one response.

    Attributes
    ----------
    value : float
        The extreme of the response.
    label : str
        The combination formula that governs (``"ULS 6.10, leading: Q"``).
    terms : dict
        {case: factor} of the acting cases.
    """

    value: float
    label: str
    terms: dict[Case, float]

@dataclasses.dataclass(frozen=True)
class Concomitant:
    """The extremes of one component over states, and the complete states that go with them.

    Attributes
    ----------
    max, min : float
        The extremes of the component.
    source_max, source_min : keta.kinds.Case or keta.kinds.Combination
        The case or combination that governs each.
    state_max, state_min : Bound
        Its complete state (every other result concomitant with the extreme).
    """

    max: float
    min: float
    source_max: Case | Combination
    source_min: Case | Combination
    state_max: Bound
    state_min: Bound

class Results:
    """The results of ``m.analyze()``: a state per case and per combination.

    ``r["ELU"]``, ``r[elu]``, ``r[Q]`` give a :class:`CaseState`; ``r.cases``
    and ``r.combinations`` the lists; iterating gives every state, cases
    first. They are a snapshot: changing the model afterwards leaves them as
    they were.
    """

    __slots__ = ("_raw", "_m")

    def __init__(self, raw: Any, model: Model) -> None:
        self._raw = raw
        self._m = model

    def _state(self, key: Any) -> CaseState:
        raw, m = self._raw, self._m
        if isinstance(key, CaseState):
            return key
        if isinstance(key, Combination):
            m._ref(key, Combination, "results[...]")
            if int(key.id) in raw.combo_ids:
                return CaseState(raw.combo(key.id), m)
            raise NotFoundError(f"no result of {key!r}: added after the analysis?", kind="combination", id=key.id)
        if isinstance(key, Case):
            m._ref(key, Case, "results[...]")
            if int(key.id) in raw.case_ids:
                return CaseState(raw.case(key.id), m)
            raise NotFoundError(f"no result of {key!r}: added after the analysis?", kind="case", id=key.id)
        if isinstance(key, str):
            states = list(self)
            for s in states:
                if s.name == key:
                    return s
            raise NotFoundError(f"no case or combination named {key!r}{g.suggest(key, [s.name for s in states])}",
                                kind="case", id=key)
        if isinstance(key, int) and not isinstance(key, bool):
            raise TypeError(f"results[...] takes a name or an entity, got the int {key}: write r[m.cases[{key}]] "
                            f"or r[m.combinations[{key}]]")
        raise TypeError(f"results[...] takes a name, a Case or a Combination, got {key!r}")

    def __getitem__(self, key: str | Case | Combination) -> CaseState:
        return self._state(key)

    @property
    def cases(self) -> list[CaseState]:
        """The states of the load cases, in their order."""
        return [CaseState(self._raw.case(i), self._m) for i in self._raw.case_ids]

    @property
    def combinations(self) -> list[CaseState]:
        """The states of the combinations, in their order."""
        return [CaseState(self._raw.combo(i), self._m) for i in self._raw.combo_ids]

    def __iter__(self) -> Iterator[CaseState]:
        yield from self.cases
        yield from self.combinations

    def __len__(self) -> int:
        return len(self._raw.case_ids) + len(self._raw.combo_ids)

    def __contains__(self, key: object) -> bool:
        try:
            self._state(key)
        except (KeyError, TypeError, ModelError):
            return False
        return True

    def _split(self, states: Iterable[Any] | None, where: str) -> tuple[list[int] | None, list[int] | None]:
        if states is None:
            return None, None
        cases: list[int] = []
        combos: list[int] = []
        for s in states:
            st = self._state(s)
            (combos if st.is_combination else cases).append(int(st._raw.id))
        if not cases and not combos:
            raise ModelError(f"{where}: no state given")
        return cases, combos

    def envelope(self, states: Iterable[str | Case | Combination | CaseState] | None = None) -> tuple[Bound, Bound]:
        """The envelope (minimum, maximum) of states (default: every case and combination), each
        component taken independently (displacements, reactions, forces at every station)."""
        cases, combos = self._split(states, "envelope")
        lo, hi = self._m._call(self._raw.envelope, cases=cases, combos=combos)
        return Bound(lo, self._m), Bound(hi, self._m)

    def envelope_factored(self, terms: Mapping[Case, tuple[float, float]]) -> tuple[Bound, Bound]:
        """The envelope of factored cases: {case: (c_min, c_max)}; every case is taken alone with
        the factor of [c_min, c_max] that makes each component largest (resp. smallest). Not a
        combination: the cases are not summed."""
        raw_terms = [(self._m._ref(c, Case, "envelope_factored"), float(lo), float(hi)) for c, (lo, hi) in terms.items()]
        lo, hi = self._m._call(self._raw.envelope_factored, raw_terms)
        return Bound(lo, self._m), Bound(hi, self._m)

    def concomitant(self, of: Bar | Node, *, comp: str, at: float | None = None, at_m: float | None = None,
                    states: Iterable[str | Case | Combination | CaseState] | None = None) -> Concomitant:
        """The extremes of one component over states and the states concomitant with them.

        ``of`` a bar: ``comp`` an internal force (``"My"`` ...) at the station
        ``at`` (relative) or ``at_m`` [m]; ``of`` a node: ``comp`` a reaction
        (``"fz"`` ...) or a displacement (``"uz"`` ...) component.
        """
        m = self._m
        cases, combos = self._split(states, "concomitant")
        if isinstance(of, Bar):
            bid = m._ref(of, Bar, "concomitant")
            c = COMPONENTS.index(_comp(comp))
            if (at is None) == (at_m is None):
                raise ModelError("concomitant: give the station relative (at=) or in metres (at_m=), one of them")
            first = next(iter(self))
            f = first.forces(Bar(m, bid))
            station = f.index(xi=at) if at is not None else f.index(x=at_m)
            d = m._call(self._raw.concomitant, "bar_force", bar=bid, station=station, comp=c, cases=cases,
                        combos=combos)
        elif isinstance(of, Node):
            nid = m._ref(of, Node, "concomitant")
            if at is not None or at_m is not None:
                raise ModelError("concomitant: a node has no station (at= / at_m= are for a bar)")
            key = str(comp).lower()
            if key in REACTION_COMPONENTS:
                what, c = "reaction", REACTION_COMPONENTS.index(key)
            elif key in DISPLACEMENT_COMPONENTS:
                what, c = "displacement", DISPLACEMENT_COMPONENTS.index(key)
            else:
                raise ModelError(f"concomitant: {comp!r} is neither a reaction (fx ... mz) nor a displacement "
                                 f"(ux ... rz){g.suggest(str(comp), REACTION_COMPONENTS + DISPLACEMENT_COMPONENTS)}")
            d = m._call(self._raw.concomitant, what, node=nid, comp=c, cases=cases, combos=combos)
        else:
            raise TypeError(f"concomitant: a Bar or a Node is expected, got {of!r}")
        return Concomitant(float(d["max"]), float(d["min"]), self._source(d["source_max"]),
                           self._source(d["source_min"]), Bound(d["state_max"], m), Bound(d["state_min"], m))

    def _source(self, text: str) -> Case | Combination:
        kind, _, num = str(text).partition(" ")
        return Combination(self._m, int(num)) if kind == "combination" else Case(self._m, int(num))

    def _states(self, states: Iterable[Any] | None) -> list[CaseState]:
        return list(self) if states is None else [self._state(s) for s in states]

    def forces_frame(self, bars: Iterable[Bar] | None = None, states: Iterable[Any] | None = None) -> Any:
        """A DataFrame of the bar forces of several states: columns case, bar, xi, x, N, Vy, Vz, T, My, Mz."""
        pd = _pd()
        return pd.concat([s.forces_frame(bars) for s in self._states(states)], ignore_index=True)

    def displacements_frame(self, nodes: Iterable[Node] | None = None, states: Iterable[Any] | None = None) -> Any:
        """A DataFrame of the displacements of several states: columns case, node, ux ... rz."""
        pd = _pd()
        return pd.concat([s.displacements_frame(nodes) for s in self._states(states)], ignore_index=True)

    def reactions_frame(self, states: Iterable[Any] | None = None) -> Any:
        """A DataFrame of the reactions of several states: columns case, node, fx ... mz."""
        pd = _pd()
        return pd.concat([s.reactions_frame() for s in self._states(states)], ignore_index=True)

    def save(self, path: str, *, note: str = "") -> None:
        """Write the results to a JSON store (schema, provenance with ``note``, sign convention,
        every case and combination); ``keta.files.read_results`` reads it back bit for bit."""
        self._m._call(self._raw.save, str(path), note=note)

    def __repr__(self) -> str:
        return f"<keta.results.Results: {len(self._raw.case_ids)} cases, {len(self._raw.combo_ids)} combinations>"

for _cls in (BarForces, _State, CaseState, Bound, Results):
    g.checked_class(_cls)
del _cls

DOF_NAMES: tuple[str, ...] = ("dx", "dy", "dz", "rx", "ry", "rz")

def _dof(dof: str) -> int:
    from keta._enums import Dof

    return DOF_NAMES.index(coerce(Dof, dof, "dof").value)

def _number_from_1(i: Any, n: int, what: str) -> int:
    """The 0-based index of an item numbered from 1 among n."""
    if isinstance(i, bool) or not isinstance(i, int):
        raise TypeError(f"{what}: numbered from 1, got {i!r}")
    if not 1 <= i <= n:
        raise NotFoundError(f"no {what} {i}: {n} available, numbered from 1", kind=what, id=i)
    return i - 1

class SecondOrder(_State):
    """The second-order (P-Delta) state of a case or a combination."""

    __slots__ = ()

    @property
    def iterations(self) -> int:
        """The iterations to convergence."""
        return int(self._raw.iterations)

class LinkLaws(_State):
    """The static state of a case with the nonlinear laws of the elastic links."""

    __slots__ = ()

    @property
    def iterations(self) -> int:
        """The Newton iterations."""
        return int(self._raw.iterations)

@dataclasses.dataclass(frozen=True)
class CableEnd:
    """The tensions of a catenary cable at its two ends [N]."""

    t1: float
    t2: float

class Nonlinear(_State):
    """The geometrically nonlinear (co-rotational) static state of a case.

    Its station forces are not kept: ``end_forces`` gives the member end
    forces in the deformed state.
    """

    __slots__ = ()

    @property
    def iterations(self) -> int:
        """The Newton iterations."""
        return int(self._raw.iterations)

    @property
    def substeps(self) -> int:
        """The load substeps."""
        return int(self._raw.substeps)

    def cable_tension(self, cable: Any) -> CableEnd:
        """The end tensions of a cable in the deformed state (exact catenary) [N]."""
        from keta._entities import Cable

        t1, t2 = self._m._call(self._raw.cable_tension, self._m._ref(cable, Cable, "cable_tension"))
        return CableEnd(float(t1), float(t2))

    def tangent(self) -> Tangent:
        """The tangent about the converged state (catenary cables included)."""
        return Tangent(self._m._call(self._raw.tangent), self._m)

@dataclasses.dataclass(frozen=True)
class CableState:
    """A catenary cable at the converged state.

    Attributes
    ----------
    H : float
        Horizontal tension [N].
    V1, V2 : float
        Vertical end forces [N].
    T_max : float
        Largest tension [N].
    L0 : float
        Unstrained length [m].
    """

    H: float  # noqa: N815
    V1: float  # noqa: N815
    V2: float  # noqa: N815
    T_max: float  # noqa: N815
    L0: float  # noqa: N815

class CableStatic(_State):
    """The coupled state of the catenary cables and the frame (non-superposable)."""

    __slots__ = ()

    @property
    def iterations(self) -> int:
        """The iterations to convergence."""
        return int(self._raw.iterations)

    @property
    def cables(self) -> list[Any]:
        """The cables of the state."""
        from keta._entities import Cable

        return [Cable(self._m, int(i)) for i in self._raw.cable_ids]

    def cable(self, cable: Cable) -> CableState:
        """A cable at the converged state: H, V1, V2, T_max [N], L0 [m]."""
        from keta._entities import Cable

        return CableState(*map(float, self._m._call(self._raw.cable, self._m._ref(cable, Cable, "cable"))))

    def cable_shape(self, cable: Cable) -> Array:
        """21 points (x, y, z) [m] along the converged cable, end 1 to end 2."""
        from keta._entities import Cable

        return np.asarray(self._m._call(self._raw.cable_shape, self._m._ref(cable, Cable, "cable_shape")),
                          dtype=float)

    def tangent(self) -> Tangent:
        """The tangent about the state: frame K + Kg(N) and the catenary tangents."""
        return Tangent(self._m._call(self._raw.tangent), self._m)

    def ernst_substitute(self) -> ErnstSubstitute:
        """The linear substitute of the state: a model whose cables are trusses of their Ernst
        stiffness, of this model's lineage for the frame."""
        from keta._model import Model

        raw_model, axial, chi = self._m._call(self._raw.ernst_substitute)
        sub = Model._derived(raw_model, self._m)
        return ErnstSubstitute(sub, {Bar(sub, int(b)): float(v) for b, v in axial.items()},
                               {Bar(sub, int(b)): float(v) for b, v in chi.items()})

@dataclasses.dataclass(frozen=True)
class ErnstSubstitute:
    """The linear substitute of a cable state (Ernst's equivalent trusses).

    Attributes
    ----------
    model : keta.Model
        The substitute model (cables as trusses after the frame's bars).
    axial : dict
        {substitute truss: its axial force [N]}.
    chi : dict
        {substitute truss: the ratio of the cable's sag flexibility to its total flexibility}.
    """

    model: Any
    axial: dict[Bar, float]
    chi: dict[Bar, float]

@dataclasses.dataclass(frozen=True)
class Mode:
    """A mode (of vibration or of buckling): its number from 1, its value, its shape.

    Attributes
    ----------
    number : int
        From 1.
    value : float
        The frequency [Hz] of a vibration mode, the load factor of a buckling mode.
    shape : dict
        {node: Displacement} of the mode (unit crest for buckling).
    """

    number: int
    value: float
    shape: dict[Node, Displacement]

    def displacement(self, node: Node) -> Displacement:
        """The mode's displacement at a node."""
        try:
            return self.shape[node]
        except KeyError:
            raise NotFoundError(f"mode {self.number}: no node {node!r}", kind="node", id=getattr(node, "id", None))

class Buckling:
    """Linear buckling: the load factors and the unit-crest modes (``mode(1)``: the first)."""

    __slots__ = ("_raw", "_m")

    def __init__(self, raw: Any, model: Model) -> None:
        self._raw = raw
        self._m = model

    @property
    def factors(self) -> Array:
        """The load factors, ascending."""
        return np.asarray(self._raw.factors, dtype=float)

    @property
    def n_modes(self) -> int:
        """The number of modes."""
        return int(self._raw.n_modes)

    @property
    def nodes(self) -> list[Node]:
        """The nodes of the mode shapes."""
        return [Node(self._m, int(i)) for i in self._raw.node_ids]

    def mode(self, number: int) -> Mode:
        """Mode ``number`` (from 1): its load factor and unit-crest shape."""
        i = _number_from_1(number, self.n_modes, "mode")
        shape = {Node(self._m, int(n)): Displacement(*d) for n, d in self._raw.mode(i)}
        return Mode(number, float(self._raw.factors[i]), shape)

    def __repr__(self) -> str:
        return f"<keta.results.Buckling: {self.n_modes} mode(s), first factor {self.factors[0]:.6g}>"

class Modal:
    """Free vibration: frequencies, periods and modes (``mode(1)``: the first)."""

    __slots__ = ("_raw", "_m")

    def __init__(self, raw: Any, model: Model) -> None:
        self._raw = raw
        self._m = model

    @property
    def frequencies(self) -> Array:
        """The natural frequencies [Hz], ascending."""
        return np.asarray(self._raw.frequencies, dtype=float)

    @property
    def omegas(self) -> Array:
        """The circular frequencies [rad/s]."""
        return np.asarray(self._raw.omegas, dtype=float)

    @property
    def periods(self) -> Array:
        """The periods [s]."""
        return np.asarray(self._raw.periods, dtype=float)

    @property
    def n_modes(self) -> int:
        """The number of modes."""
        return int(self._raw.n_modes)

    @property
    def nodes(self) -> list[Node]:
        """The nodes of the mode shapes."""
        return [Node(self._m, int(i)) for i in self._raw.node_ids]

    def mode(self, number: int) -> Mode:
        """Mode ``number`` (from 1): its frequency [Hz] and its shape, scaled to a unit crest (the
        largest component 1)."""
        i = _number_from_1(number, self.n_modes, "mode")
        shape = {Node(self._m, int(n)): Displacement(*d) for n, d in self._raw.mode(i)}
        return Mode(number, float(self._raw.frequencies[i]), shape)

    def participation(self) -> Array:
        """The participation factors, (n_modes, 6): dx dy dz rx ry rz."""
        return np.asarray(self._raw.participation(), dtype=float)

    def effective_mass(self) -> Array:
        """The effective masses, (n_modes, 6) [kg, kg m^2]."""
        return np.asarray(self._raw.effective_mass(), dtype=float)

    @property
    def total_mass(self) -> Array:
        """The total mass per direction (6) [kg, kg m^2]."""
        return np.asarray(self._raw.total_mass(), dtype=float)

    def mass_ratio(self) -> Array:
        """The effective mass ratio of each mode, (n_modes, 6): its effective mass over the total."""
        return np.asarray(self._raw.mass_ratio(), dtype=float)

    def to_frame(self) -> Any:
        """A DataFrame, one row per mode (from 1): f, T, omega, then per direction the effective
        mass ``m_<dof>``, its ratio ``ratio_<dof>`` and the cumulated ratio ``cum_<dof>``."""
        pd = _pd()
        df = pd.DataFrame({"mode": np.arange(1, self.n_modes + 1), "f": self.frequencies, "T": self.periods,
                           "omega": self.omegas})
        eff, ratio = self.effective_mass(), self.mass_ratio()
        for k, d in enumerate(DOF_NAMES):
            df[f"m_{d}"] = eff[:, k]
            df[f"ratio_{d}"] = ratio[:, k]
            df[f"cum_{d}"] = np.cumsum(ratio[:, k])
        return df.set_index("mode")

    def __repr__(self) -> str:
        f = self.frequencies
        return f"<keta.results.Modal: f_1 = {f[0]:.4g} Hz, {self.n_modes} mode(s)>" if len(f) else "<keta.results.Modal>"

def _frequency_index(freqs: Array, frequency: float) -> int:
    hits = np.nonzero(np.abs(freqs - float(frequency)) <= 1e-12 * max(1.0, abs(float(frequency))))[0]
    if len(hits) == 0:
        raise NotFoundError(f"no frequency {frequency:g} Hz in the sweep", kind="frequency", id=None)
    return int(hits[0])

class Harmonic:
    """The steady-state harmonic response of a case over a frequency sweep [Hz]."""

    __slots__ = ("_raw", "_m", "_stations")

    def __init__(self, raw: Any, model: Model, stations: int = 11) -> None:
        self._raw = raw
        self._m = model
        self._stations = stations

    def __repr__(self) -> str:
        f = self.frequencies
        return (f"<keta.results.Harmonic: {len(f)} frequencies"
                + (f" {f[0]:g} .. {f[-1]:g} Hz" if len(f) else "") + f", {self.n_modes} modes>")

    @property
    def frequencies(self) -> Array:
        """The frequencies of the sweep [Hz]."""
        return np.asarray(self._raw.freqs(), dtype=float)

    @property
    def omegas(self) -> Array:
        """The circular frequencies of the modes [rad/s]."""
        return np.asarray(self._raw.omegas, dtype=float)

    @property
    def zetas(self) -> Array:
        """The modal damping ratios."""
        return np.asarray(self._raw.zetas, dtype=float)

    @property
    def n_modes(self) -> int:
        """The modes of the superposition."""
        return int(self._raw.n_modes)

    @property
    def nodes(self) -> list[Node]:
        """The nodes of the response."""
        return [Node(self._m, int(i)) for i in self._raw.node_ids]

    @property
    def bars(self) -> list[Bar]:
        """The bars of the response."""
        return [Bar(self._m, int(i)) for i in self._raw.bar_ids]

    def _nd(self, node: Node, dof: str) -> tuple[int, int]:
        return self._m._ref(node, Node, "harmonic"), _dof(dof)

    def amplitude(self, node: Node, dof: str) -> Array:
        """The amplitude of a DOF at every frequency [m, rad]."""
        return np.asarray(self._m._call(self._raw.amplitude, *self._nd(node, dof)), dtype=float)

    def real(self, node: Node, dof: str) -> Array:
        """The real part of a DOF's response at every frequency."""
        n, d = self._nd(node, dof)
        return np.array([self._raw.real(i, n, d) for i in range(len(self.frequencies))], dtype=float)

    def imag(self, node: Node, dof: str) -> Array:
        """The imaginary part of a DOF's response at every frequency."""
        n, d = self._nd(node, dof)
        return np.array([self._raw.imag(i, n, d) for i in range(len(self.frequencies))], dtype=float)

    def phase(self, node: Node, dof: str) -> Array:
        """The phase of a DOF's response at every frequency [rad]."""
        n, d = self._nd(node, dof)
        return np.array([self._raw.phase(i, n, d) for i in range(len(self.frequencies))], dtype=float)

    def amplitude_at(self, node: Node, dof: str, *, frequency: float) -> float:
        """The amplitude of a DOF at one frequency of the sweep."""
        n, d = self._nd(node, dof)
        return float(self._raw.amplitude_at(_frequency_index(self.frequencies, frequency), n, d))

    def peak(self, node: Node, dof: str) -> tuple[float, float]:
        """(frequency [Hz], amplitude) of the largest response (the first maximum)."""
        f, a = self._m._call(self._raw.peak, *self._nd(node, dof))
        return float(f), float(a)

    def stress_amplitude(self, bar: Bar, *, at: float, y: float, z: float) -> Array:
        """|sigma| of the complex normal stress N/A + My z/Iy - Mz y/Iz at the fibre (y, z) [m] of the
        station ``at`` (relative) of a bar, at every frequency [Pa]."""
        bid = self._m._ref(bar, Bar, "stress_amplitude")
        st = _station_of(self._stations, at)
        return np.array([self._raw.stress_amplitude(i, bid, st, y, z) for i in range(len(self.frequencies))],
                        dtype=float)

def _station_of(n: int, at: float) -> int:
    """The index of the station at ``at`` among n evenly spaced stations (ends included)."""
    k = round(float(at) * (n - 1))
    if abs(k / (n - 1) - float(at)) > 1e-9:
        raise NotFoundError(f"no study station at {at:g}: the {n} stations are evenly spaced", kind="station", id=None)
    return int(k)

class Psd:
    """The random response to a fully correlated load pattern of input PSD."""

    __slots__ = ("_raw", "_m", "_stations")

    def __init__(self, raw: Any, model: Model, stations: int = 11) -> None:
        self._raw = raw
        self._m = model
        self._stations = stations

    def __repr__(self) -> str:
        f = self.frequencies
        return (f"<keta.results.Psd: {len(f)} frequencies"
                + (f" {f[0]:g} .. {f[-1]:g} Hz" if len(f) else "") + f", {self.n_modes} modes>")

    @property
    def frequencies(self) -> Array:
        """The frequencies [Hz]."""
        return np.asarray(self._raw.freqs(), dtype=float)

    @property
    def input_psd(self) -> Array:
        """The input PSD at each frequency."""
        return np.asarray(self._raw.input_psd(), dtype=float)

    @property
    def n_modes(self) -> int:
        """The modes of the superposition."""
        return int(self._raw.n_modes)

    @property
    def nodes(self) -> list[Node]:
        """The nodes of the response."""
        return [Node(self._m, int(i)) for i in self._raw.node_ids]

    @property
    def bars(self) -> list[Bar]:
        """The bars of the response."""
        return [Bar(self._m, int(i)) for i in self._raw.bar_ids]

    def _nd(self, node: Node, dof: str) -> tuple[int, int]:
        return self._m._ref(node, Node, "psd"), _dof(dof)

    def displacement_psd(self, node: Node, dof: str) -> Array:
        """The displacement PSD of a DOF at every frequency."""
        return np.asarray(self._m._call(self._raw.disp_psd, *self._nd(node, dof)), dtype=float)

    def peak_displacement_psd(self, node: Node, dof: str) -> tuple[float, float]:
        """(frequency [Hz], value) of the largest displacement PSD of a DOF."""
        f, v = self._m._call(self._raw.peak_disp_psd, *self._nd(node, dof))
        return float(f), float(v)

    def displacement_rms(self, node: Node, dof: str) -> float:
        """The RMS displacement of a DOF: the root of the trapezoidal integral of its PSD."""
        return float(self._m._call(self._raw.disp_rms, *self._nd(node, dof)))

    def displacement_psd_at(self, node: Node, dof: str, *, frequency: float) -> float:
        """The displacement PSD of a DOF at one frequency of the sweep."""
        n, d = self._nd(node, dof)
        return float(self._raw.disp_psd_at(_frequency_index(self.frequencies, frequency), n, d))

    def stress_rms(self, bar: Bar, *, at: float, y: float, z: float) -> float:
        """The RMS normal stress at the fibre (y, z) of the station ``at`` of a bar [Pa]."""
        bid = self._m._ref(bar, Bar, "stress_rms")
        return float(self._m._call(self._raw.stress_rms, bid, _station_of(self._stations, at), y, z))

    def stress_psd(self, bar: Bar, *, at: float, y: float, z: float) -> Array:
        """The normal-stress PSD at the fibre (y, z) of the station ``at`` of a bar, every frequency."""
        bid = self._m._ref(bar, Bar, "stress_psd")
        st = _station_of(self._stations, at)
        return np.array([self._raw.stress_psd(i, bid, st, y, z) for i in range(len(self.frequencies))], dtype=float)

    def harmonic(self) -> Harmonic:
        """The unit-pattern harmonic response behind the PSDs."""
        return Harmonic(self._raw.harmonic(), self._m, self._stations)

class Spectrum:
    """A response-spectrum analysis: modal and combined displacements, base shears."""

    __slots__ = ("_raw", "_m")

    def __init__(self, raw: Any, model: Model) -> None:
        self._raw = raw
        self._m = model

    def __repr__(self) -> str:
        return f"<keta.results.Spectrum: {self.n_modes} modes, direction {self.direction}>"

    @property
    def direction(self) -> str | None:
        """The DOF of the spectrum's direction (``"dz"`` ...), None for a vector of translations."""
        d = int(self._raw.dir)
        return DOF_NAMES[d] if 0 <= d < 6 else None

    @property
    def n_modes(self) -> int:
        """The modes combined."""
        return int(self._raw.n_modes)

    @property
    def nodes(self) -> list[Node]:
        """The nodes of the response."""
        return [Node(self._m, int(i)) for i in self._raw.node_ids]

    @property
    def frequencies(self) -> Array:
        """The frequencies of the modes [Hz]."""
        return np.asarray(self._raw.frequencies(), dtype=float)

    @property
    def omegas(self) -> Array:
        """The circular frequencies of the modes [rad/s]."""
        return np.asarray(self._raw.omegas(), dtype=float)

    @property
    def zetas(self) -> Array:
        """The modal damping ratios."""
        return np.asarray(self._raw.zetas(), dtype=float)

    @property
    def participation(self) -> Array:
        """The participation factors in the direction."""
        return np.asarray(self._raw.participation(), dtype=float)

    @property
    def effective_mass(self) -> Array:
        """The effective masses in the direction [kg]."""
        return np.asarray(self._raw.effective_mass(), dtype=float)

    @property
    def total_mass(self) -> float:
        """The total mass in the direction [kg]."""
        return float(self._raw.total_mass())

    def displacement(self, node: Node) -> Displacement:
        """The combined displacement of a node (the modal rule)."""
        return Displacement(*self._m._call(self._raw.combined_disp, self._m._ref(node, Node, "displacement")))

    def modal_displacement(self, mode: int, node: Node) -> Displacement:
        """The displacement of a node in mode ``mode`` (from 1)."""
        i = _number_from_1(mode, self.n_modes, "mode")
        return Displacement(*self._m._call(self._raw.modal_disp, i, self._m._ref(node, Node, "modal_displacement")))

    @property
    def base_shear(self) -> float:
        """The combined base shear [N]."""
        return float(self._raw.base_shear())

    @property
    def modal_base_shear(self) -> Array:
        """The base shear of each mode [N]."""
        return np.asarray(self._raw.modal_base_shear(), dtype=float)

class ArcTrace:
    """An arc-length trace: its points, numbered from 1, with their load factor and state."""

    __slots__ = ("_raw", "_m")

    def __init__(self, raw: Any, model: Model) -> None:
        self._raw = raw
        self._m = model

    def __repr__(self) -> str:
        lam = self.load_factors
        top = f", load factor up to {max(lam):g}" if len(lam) else ""
        return f"<keta.results.ArcTrace: {len(self)} points{top}, crossings at {self.crossings}>"

    def __len__(self) -> int:
        return int(self._raw.n_points)

    @property
    def load_factors(self) -> Array:
        """The load factor of each point."""
        return np.asarray(self._raw.lambdas(), dtype=float)

    def _point(self, point: int) -> int:
        return _number_from_1(point, len(self), "point")

    def negative_pivots(self, point: int) -> int:
        """The negative pivots of the tangent at a point (from 1): the eigenvalues crossed."""
        return int(self._raw.n_neg(self._point(point)))

    @property
    def crossings(self) -> list[int]:
        """The points (from 1) where the negative-pivot count changes (limit or bifurcation points):
        the first point that carries the new count."""
        return [int(i) + 1 for i in self._raw.crossings()]

    def displacement(self, point: int, node: Node) -> Displacement:
        """The displacement of a node at a point (from 1)."""
        return Displacement(*self._m._call(self._raw.node_disp, self._point(point),
                                           self._m._ref(node, Node, "displacement")))

    def max_displacement(self, point: int) -> float:
        """The largest translation of a node at a point (from 1) [m]."""
        return float(self._raw.max_disp(self._point(point)))

class Tangent:
    """A saved tangent K + Kg about a state (linear, cable, nonlinear or phased)."""

    __slots__ = ("_raw", "_m")

    def __init__(self, raw: Any, model: Model) -> None:
        self._raw = raw
        self._m = model

    @property
    def source(self) -> str:
        """The analysis it was saved from."""
        return str(self._raw.source)

    @property
    def name(self) -> str:
        """Its label."""
        return str(self._raw.label)

    @property
    def case(self) -> Case | None:
        """The case of the state (None for a phase)."""
        i = int(self._raw.case_id)
        return Case(self._m, i) if i > 0 and i in self._m._idset("case") else None

    @property
    def converged(self) -> bool:
        """Whether the state converged."""
        return bool(self._raw.converged)

    @property
    def asymmetry(self) -> float:
        """The relative asymmetry of the saved tangent."""
        return float(self._raw.asymmetry)

    @property
    def bars(self) -> list[Bar]:
        """The bars of the state."""
        return [Bar(self._m, int(i)) for i in self._raw.bar_ids if int(i) in self._m._idset("bar")]

    def axial(self, bar: Bar) -> float:
        """The axial force of a bar in the state [N] (tension +)."""
        return float(self._m._call(self._raw.axial, self._m._ref(bar, Bar, "axial")))

    def displacement(self, node: Node) -> Displacement:
        """The displacement of a node in the state."""
        return Displacement(*self._m._call(self._raw.displacement, self._m._ref(node, Node, "displacement")))

    def modal(self, n_modes: int = 6, *, lumped: bool = False) -> Modal:
        """The modes of the loaded structure about the saved tangent."""
        return Modal(self._m._call(self._raw.modal, n_modes=n_modes, lumped=lumped), self._m)

    def buckling(self, case: Case, *, n_modes: int = 3) -> Buckling:
        """The buckling of the additional loads of ``case`` about the saved state."""
        cid = self._m._ref(case, Case, "tangent buckling")
        return Buckling(self._m._call(self._raw.buckling, self._m._raw, cid, n_modes=n_modes), self._m)

class WarpingDisplacement(NamedTuple):
    """The displacement of a node with its warping: ``psi`` = theta_x' [1/m]."""

    ux: float
    uy: float
    uz: float
    rx: float
    ry: float
    rz: float
    psi: float

@dataclasses.dataclass(frozen=True)
class WarpingForces:
    """The torsion of a bar in non-uniform (Vlasov) torsion, at its ends (i, j).

    Attributes
    ----------
    N : float
        Axial force [N].
    MT : tuple of float
        Total torque [N m]; MT1 the Saint-Venant part, MT2 the warping part,
        MT3 the Wagner part.
    Mw : tuple of float
        Bimoment [N m^2].
    end_forces : list of float
        The 12 local member end forces and the two bimoments.
    """

    N: float  # noqa: N815
    MT: tuple[float, float]  # noqa: N815
    MT1: tuple[float, float]  # noqa: N815
    MT2: tuple[float, float]  # noqa: N815
    MT3: tuple[float, float]  # noqa: N815
    Mw: tuple[float, float]  # noqa: N815
    end_forces: list[float]

class Warping:
    """A non-uniform (Vlasov) torsion state: displacements with the warping psi."""

    __slots__ = ("_raw", "_m")

    def __init__(self, raw: Any, model: Model) -> None:
        self._raw = raw
        self._m = model

    @property
    def iterations(self) -> int:
        """The iterations (second-order theory)."""
        return int(self._raw.iterations)

    def displacement(self, node: Node) -> WarpingDisplacement:
        """(ux, uy, uz, rx, ry, rz, psi) of a node."""
        return WarpingDisplacement(*self._m._call(self._raw.displacement, self._m._ref(node, Node, "displacement")))

    @property
    def reactions(self) -> dict[Node, tuple[float, ...]]:
        """{node: (fx, fy, fz, mx, my, mz, bimoment)}."""
        return {Node(self._m, int(n)): tuple(map(float, f)) for n, f in self._m._call(self._raw.reactions)}

    def forces(self, bar: Bar) -> WarpingForces:
        """The torsion of a bar at its ends."""
        d = self._m._call(self._raw.bar, self._m._ref(bar, Bar, "forces"))

        def pair(k: str) -> tuple[float, float]:
            v = d[k]
            return (float(v[0]), float(v[1]))

        return WarpingForces(float(d["N"]), pair("MT"), pair("MT1"), pair("MT2"), pair("MT3"), pair("Mw"),
                             [float(x) for x in d["end_forces"]])

class WarpingBuckling:
    """Lateral-torsional buckling: the load factors and the modes with warping."""

    __slots__ = ("_raw", "_m")

    def __init__(self, raw: Any, model: Model) -> None:
        self._raw = raw
        self._m = model

    @property
    def factors(self) -> Array:
        """The load factors, ascending."""
        return np.asarray(self._raw.factors, dtype=float)

    def mode(self, number: int, node: Node) -> WarpingDisplacement:
        """The unit-crest mode ``number`` (from 1) at a node."""
        i = _number_from_1(number, len(self.factors), "mode")
        return WarpingDisplacement(*self._m._call(self._raw.mode, i, self._m._ref(node, Node, "mode")))

@dataclasses.dataclass(frozen=True)
class TendonForce:
    """A tendon at the end of a phase: jacked force, cumulated loss and effective force [N]."""

    tendon: Any
    jacked: float
    loss: float
    effective: float

@dataclasses.dataclass(frozen=True)
class CablePhase:
    """A catenary cable at the end of a phase: active, unstrained length [m], H, T1, T2 [N]."""

    cable: Any
    active: bool
    L0: float  # noqa: N815
    H: float  # noqa: N815
    T1: float  # noqa: N815
    T2: float  # noqa: N815

class PhaseState(_State):
    """The cumulated state at the end of a phase of a staged construction."""

    __slots__ = ()

    @property
    def time(self) -> float:
        """The date of the phase [days]."""
        return float(self._raw.time)

    def increment_displacement(self, node: Node) -> Displacement:
        """The displacement of a node during the phase alone."""
        return Displacement(*self._m._call(self._raw.increment_displacement,
                                           self._m._ref(node, Node, "increment_displacement")))

    def increment_forces(self, bar: Bar) -> BarForces:
        """The internal forces of a bar during the phase alone."""
        bid = self._m._ref(bar, Bar, "increment_forces")
        return BarForces(Bar(self._m, bid), Bar(self._m, bid).length,
                         self._m._call(self._raw.increment_bar_forces, bid))

    def tendons(self) -> list[TendonForce]:
        """Each tendon: jacked force, cumulated loss, effective force [N]."""
        from keta._entities import Tendon

        return [TendonForce(Tendon(self._m, int(t)), float(j), float(lo), float(e))
                for t, j, lo, e in self._m._call(self._raw.tendons)]

    def cables(self) -> list[CablePhase]:
        """Each catenary cable: active, L0 [m], H, T1, T2 [N]."""
        from keta._entities import Cable

        m = self._m
        max_bar = max(m._idset("bar"), default=0)
        cables = list(m._idset("cable"))
        out = []
        for b, active, l0, h, t1, t2 in m._call(self._raw.cables):
            k = int(b) - max_bar - 1
            out.append(CablePhase(Cable(m, cables[k]), bool(active), float(l0), float(h), float(t1), float(t2)))
        return out

    def tangent(self) -> Tangent:
        """The tangent about the end of the phase: its active substructure (``keep_structures=True``)."""
        return Tangent(self._m._call(self._raw.tangent), self._m)

class Phased:
    """A staged construction: its phases, numbered from 1 or named (``phased[1]``, ``phased["clavage"]``)."""

    __slots__ = ("_raw", "_m")

    def __init__(self, raw: Any, model: Model) -> None:
        self._raw = raw
        self._m = model

    def __len__(self) -> int:
        return len(self._raw)

    @property
    def names(self) -> list[str]:
        """The names of the phases, in their order."""
        return [str(n) for n in self._raw.names()]

    def __getitem__(self, key: int | str) -> PhaseState:
        if isinstance(key, str):
            names = self.names
            if key not in names:
                raise NotFoundError(f"no phase named {key!r}{g.suggest(key, names)}", kind="phase", id=key)
            return PhaseState(self._raw.phase(names.index(key)), self._m)
        return PhaseState(self._raw.phase(_number_from_1(key, len(self), "phase")), self._m)

    def __iter__(self) -> Iterator[PhaseState]:
        for i in range(len(self)):
            yield PhaseState(self._raw.phase(i), self._m)

    def __repr__(self) -> str:
        return f"<keta.results.Phased: {len(self)} phase(s)>"

@dataclasses.dataclass(frozen=True)
class Extremes:
    """The extremes of an effect: (max, min) and where they are reached (the reference abscissa or
    position of the load)."""

    max: float
    min: float
    at_max: Any
    at_min: Any

@dataclasses.dataclass(frozen=True)
class SweepPoint:
    """The envelopes at one speed of a railway speed sweep, one value per observed (node, DOF).

    Attributes
    ----------
    speed : float
        [m/s].
    u_max, u_min : tuple of float
        The extreme displacements [m, rad].
    a_max : tuple of float
        The largest absolute accelerations [m/s^2, rad/s^2].
    """

    speed: float
    u_max: tuple[float, ...]
    u_min: tuple[float, ...]
    a_max: tuple[float, ...]

@dataclasses.dataclass(frozen=True)
class RailSweep:
    """A railway speed sweep: one value per observed (node, DOF) in each tuple.

    Attributes
    ----------
    points : tuple of SweepPoint
        One per speed.
    static_max, static_min : tuple of float
        The static envelope of the train crossing slowly.
    dynamic_factor : tuple of float
        The largest dynamic over static displacement.
    critical_speed : tuple of float
        The speed of the largest displacement [m/s].
    """

    points: tuple[SweepPoint, ...]
    static_max: tuple[float, ...]
    static_min: tuple[float, ...]
    dynamic_factor: tuple[float, ...]
    critical_speed: tuple[float, ...]

@dataclasses.dataclass(frozen=True)
class IntensityExtreme:
    """The worst loading of a length-dependent UDL on an influence line.

    Attributes
    ----------
    value : float
        The effect.
    length : float
        The loaded length [m].
    zones : tuple of (s_start, s_end, area)
        The zones loaded (``InfluenceLine.zones``).
    """

    value: float
    length: float
    zones: tuple[tuple[float, float, float], ...]

def _wrap(fn: Any, *args: Any, **kwargs: Any) -> Any:
    try:
        return fn(*args, **kwargs)
    except (ValueError, KeyError) as e:
        raise _from_extension(e) from None

def _convoy(convoy: Any) -> Any:
    from keta import params

    if not isinstance(convoy, params.Convoy):
        raise TypeError(f"a keta.params.Convoy is expected, got {convoy!r}")
    return convoy._raw()

class InfluenceLine:
    """An influence line: the ordinates eta of a response under a unit load at the path abscissa s [m]."""

    __slots__ = ("_raw",)

    def __init__(self, raw: Any) -> None:
        self._raw = raw

    @staticmethod
    def from_samples(s: Sequence[float], eta: Sequence[float]) -> InfluenceLine:
        """A line given by its samples (s ascending [m], eta)."""
        from keta import _keta

        return InfluenceLine(_keta.InfluenceLine.from_samples([float(x) for x in s], [float(x) for x in eta]))

    @property
    def s(self) -> Array:
        """The abscissae along the path [m]."""
        return np.asarray(self._raw.s, dtype=float)

    @property
    def eta(self) -> Array:
        """The ordinates."""
        return np.asarray(self._raw.eta, dtype=float)

    def at(self, s: float) -> float:
        """The ordinate at s (0 off the path)."""
        return float(self._raw.at(float(s)))

    def integral(self, a: float, b: float) -> float:
        """The area between a and b [m]."""
        return float(self._raw.integral(float(a), float(b)))

    @property
    def integral_positive(self) -> float:
        """The area of the positive zones."""
        return float(self._raw.integral_pos())

    @property
    def integral_negative(self) -> float:
        """The area of the negative zones."""
        return float(self._raw.integral_neg())

    def point_extreme(self) -> tuple[float, float]:
        """(max, min) under a single unit load."""
        a, b = self._raw.point_extreme()
        return float(a), float(b)

    def zones(self, sign: int = 1) -> list[tuple[float, float, float]]:
        """The zones of one sign (+1 / -1): [(s_start, s_end, area)]."""
        return [(float(a), float(b), float(c)) for a, b, c in self._raw.zones(sign)]

    def _call(self, name: str, *args: Any, **kwargs: Any) -> Any:
        from keta import _keta

        try:
            return getattr(_keta, name)(self._raw, *args, **kwargs)
        except (ValueError, KeyError) as e:
            raise _from_extension(e) from None

    def convoy_extreme(self, convoy: Any, *, steps: int = 500) -> Extremes:
        """The extremes of a convoy (``keta.params.Convoy``) slid along the line (axles off it count
        zero); ``at_max`` / ``at_min`` the position of its reference [m]."""
        a, b, ra, rb = self._call("convoy_extreme", _convoy(convoy), steps=steps)
        return Extremes(float(a), float(b), float(ra), float(rb))

    def convoy_history(self, convoy: Any, *, exact: bool = True, steps: int = 500) -> Array:
        """The effect history of a convoy crossing the line: an array of two rows, the reference
        positions r [m] and the effects E(r) (``r, e = line.convoy_history(c)``)."""
        return np.asarray(self._call("convoy_history", _convoy(convoy), exact=exact, steps=steps), dtype=float)

    def udl_extreme(self, q: float) -> Extremes:
        """A UDL q [N/m] free to load any zones: (q A+, q A-)."""
        a, b, ra, rb = self._call("udl_extreme", float(q))
        return Extremes(float(a), float(b), ra, rb)

    def intensity_udl_extreme(self, density: Any, *, sign: int = 1) -> IntensityExtreme:
        """A UDL whose density q(L) [N/m] (a function of the loaded length L [m]) depends on the loaded
        length: the exact worst subset of the zones of ``sign`` (+1 / -1)."""
        value, length, idx = self._call("intensity_udl_extreme", density, sign=sign)
        zones = self.zones(sign)
        return IntensityExtreme(float(value), float(length), tuple(zones[int(i)] for i in idx))

    def multi_vehicle_extreme(self, vehicles: Sequence[Any], *, udl: float = 0.0, steps: int = 200) -> Extremes:
        """Several vehicles (``keta.params.Vehicle``) with disjoint occupancies and a concomitant UDL
        q [N/m] removed under them: the exact extreme over ``steps`` + 1 reference positions;
        ``at_max`` / ``at_min`` the reference of each vehicle, in the order given [m]."""
        from keta import params

        raw = []
        for v in vehicles:
            if not isinstance(v, params.Vehicle):
                raise TypeError(f"multi_vehicle_extreme: vehicles are keta.params.Vehicle, got {v!r}")
            raw.append(v._raw())
        a, b, ra, rb = self._call("multi_vehicle_extreme", raw, udl=float(udl), steps=steps)
        return Extremes(float(a), float(b), tuple(float(x) for x in ra), tuple(float(x) for x in rb))

    def separable_surface(self, ky: Sequence[float], k: Sequence[float]) -> InfluenceSurface:
        """The influence surface IL(x) K(y) on the grid (line samples) x (ky)."""
        return InfluenceSurface(self._call("separable_surface", [float(x) for x in ky], [float(x) for x in k]))

class InfluenceSurface:
    """An influence surface on a plan grid: ordinates eta[y][x] under a unit load at (x, y) [m]."""

    __slots__ = ("_raw",)

    def __init__(self, raw: Any) -> None:
        self._raw = raw

    @staticmethod
    def from_grid(x: Sequence[float], y: Sequence[float], eta: Sequence[Sequence[float]]) -> InfluenceSurface:
        """A surface given on a grid: x and y ascending [m], eta[j][i] at (x_i, y_j)."""
        from keta import _keta

        try:
            return InfluenceSurface(_keta.InfluenceSurface.from_grid([float(v) for v in x], [float(v) for v in y],
                                                                     [[float(v) for v in row] for row in eta]))
        except (ValueError, KeyError) as e:
            raise _from_extension(e) from None

    @property
    def x(self) -> Array:
        """The grid abscissae [m]."""
        return np.asarray(self._raw.x, dtype=float)

    @property
    def y(self) -> Array:
        """The grid ordinates [m]."""
        return np.asarray(self._raw.y, dtype=float)

    @property
    def eta(self) -> Array:
        """The ordinates, (ny, nx)."""
        return np.asarray(self._raw.eta, dtype=float)

    def at(self, x: float, y: float) -> float:
        """The bilinear ordinate at (x, y) (0 outside the grid)."""
        return float(self._raw.at(float(x), float(y)))

    @property
    def integral(self) -> float:
        """The integral of the ordinates."""
        return float(self._raw.integral())

    @property
    def integral_positive(self) -> float:
        """The integral of the positive ordinates."""
        return float(self._raw.integral_pos())

    @property
    def integral_negative(self) -> float:
        """The integral of the negative ordinates."""
        return float(self._raw.integral_neg())

    def integral_box(self, x0: float, x1: float, y0: float, y1: float) -> float:
        """The exact integral over a box (clipped to the grid)."""
        return float(self._raw.integral_box(x0, x1, y0, y1))

    def point_extreme(self) -> tuple[float, float]:
        """(max, min) of a single unit load."""
        a, b = self._raw.point_extreme()
        return float(a), float(b)

    def patch_extreme(self, a: float, b: float, p: float, *, steps_x: int = 60, steps_y: int = 60) -> dict[str, Any]:
        """The extremes of a rectangular patch a x b [m] of pressure p [N/m^2] slid over the grid."""
        return dict(self._raw.patch_extreme(a, b, p, steps_x=steps_x, steps_y=steps_y))

    def udl_extreme(self, p: float) -> dict[str, Any]:
        """A free UDL p [N/m^2] on the favourable zones."""
        return dict(self._raw.udl_extreme(p))

    def wheel_set_extreme(self, wheels: Sequence[tuple[float, float, float]], *, steps_x: int = 60,
                          steps_y: int = 60) -> dict[str, Any]:
        """A wheel set [(dx, dy, P)] slid over the grid (wheels off the deck count zero)."""
        return dict(self._raw.wheel_set_extreme([list(map(float, w)) for w in wheels], steps_x=steps_x,
                                                steps_y=steps_y))

    def wheel_set_value(self, wheels: Sequence[tuple[float, float, float]], *, rx: float, ry: float) -> float:
        """The effect of a wheel set at the reference (rx, ry)."""
        return float(self._raw.wheel_set_value([list(map(float, w)) for w in wheels], rx, ry))

    def vehicle_extreme(self, wheels: Sequence[tuple[float, float, float]], *, y0: float = -1e300,
                        y1: float = 1e300, both_directions: bool = True, minimise: bool = False) -> dict[str, Any]:
        """The exact extreme of a vehicle [(dx, dy, P)] whose wheels stay within y0..y1 [m]."""
        return dict(_wrap(self._raw.vehicle_extreme, [list(map(float, w)) for w in wheels], y0=y0, y1=y1,
                          both_directions=both_directions, minimise=minimise))

    def load_group(self, group: str, *, y0: float, y1: float, minimise: bool = False, factors: Any = "class1",
                   footways: Sequence[tuple[float, float]] = (), vehicle: Sequence[tuple[float, float, float]] = (),
                   clear: float = 0.0, step_y: float = 0.05,
                   concomitant: Sequence[InfluenceSurface] = ()) -> dict[str, Any]:
        """An EN 1991-2 group of loads placed for the extreme on the carriageway y0..y1 [m]: ``"gr1a"``
        (LM1 and the footways [(y0, y1)] at 3 kN/m^2), ``"gr4"`` (crowd 5 kN/m^2), ``"gr5"`` (the
        special ``vehicle`` [(dx, dy, P)] with the frequent LM1 kept ``clear`` m beyond its axles);
        ``factors`` a ``keta.kinds.AdjustmentClass``; ``concomitant`` surfaces of other responses on the
        same grid, whose values under the arrangement found are returned."""
        from keta._enums import AdjustmentClass, coerce

        for s in concomitant:
            if not isinstance(s, InfluenceSurface):
                raise TypeError(f"load_group: concomitant surfaces are keta.results.InfluenceSurface, got {s!r}")
        f = coerce(AdjustmentClass, factors, "load_group factors").value if isinstance(factors, str) else factors
        return dict(_wrap(self._raw.load_group, group, y0, y1, minimise=minimise, factors=f,
                          footways=[(float(a), float(b)) for a, b in footways],
                          vehicle=[list(map(float, w)) for w in vehicle], clear=clear, step_y=step_y,
                          concomitant=[s._raw for s in concomitant]))

class CloudSurface:
    """An influence surface on any set of deck nodes (Delaunay, linear on each triangle)."""

    __slots__ = ("_raw",)

    def __init__(self, raw: Any) -> None:
        self._raw = raw

    def at(self, x: float, y: float) -> float:
        """The ordinate at (x, y) (0 outside the hull)."""
        return float(self._raw.at(float(x), float(y)))

    @property
    def integral(self) -> float:
        """The integral of the ordinates."""
        return float(self._raw.integral())

    @property
    def integral_positive(self) -> float:
        """The integral of the positive ordinates."""
        return float(self._raw.integral_pos())

    @property
    def integral_negative(self) -> float:
        """The integral of the negative ordinates."""
        return float(self._raw.integral_neg())

    def wheels_value(self, wheels: Sequence[tuple[float, float, float]], *, rx: float, ry: float) -> float:
        """The effect of wheels [(dx, dy, P)] at the reference (rx, ry)."""
        return float(self._raw.wheels_value([list(map(float, w)) for w in wheels], rx, ry))

    def wheels_extreme(self, wheels: Sequence[tuple[float, float, float]], *, steps_x: int = 60,
                       steps_y: int = 60) -> Extremes:
        """(max, min) of the wheel set swept over the cloud, and the positions (x, y) of each."""
        a, b, pa, pb = self._raw.wheels_extreme([list(map(float, w)) for w in wheels], steps_x=steps_x, steps_y=steps_y)
        return Extremes(float(a), float(b), tuple(pa), tuple(pb))

class FireState(_State):
    """The state of a frame at the end of a fire: hot rigidities, thermal strains (the station
    forces of the heated frame)."""

    __slots__ = ()

    @property
    def iterations(self) -> int:
        """The iterations to convergence of the frame."""
        return int(self._raw.iterations)

    def sections(self) -> list[dict[str, Any]]:
        """The hot state of each fire bar's section: rigidities, stiffness centroid, thermal
        resultants, temperatures (``theta_max``, ``theta_rebar_max`` ...)."""
        return [dict(x) for x in self._m._call(self._raw.sections)]

class PseState(_State):
    """The static state of one load case on zoned and pseudo-plastic soils."""

    __slots__ = ()

    @property
    def iterations(self) -> int:
        """The active-set iterations."""
        return int(self._raw.iterations)

    @property
    def plastic(self) -> bool:
        """Whether a soil threshold was reached."""
        return bool(self._raw.plastic)

    def soil(self, bar: Bar) -> dict[str, Any]:
        """The soil reaction along a bar: p per station (local) [N/m], m [N m/m], totals and segments."""
        return dict(self._m._call(self._raw.soil, self._m._ref(bar, Bar, "soil")))

class Pse:
    """Statics of every load case on zoned and pseudo-plastic soils: ``pse[case]``."""

    __slots__ = ("_raw", "_m")

    def __init__(self, raw: Any, model: Model) -> None:
        self._raw = raw
        self._m = model

    def __getitem__(self, case: Case) -> PseState:
        return PseState(self._m._call(self._raw.case, self._m._ref(case, Case, "pse[...]")), self._m)

    @property
    def n_combinations(self) -> int:
        """The combinations formed (none when a soil is one-sided or capped: not superposable)."""
        return int(self._raw.n_combos)
