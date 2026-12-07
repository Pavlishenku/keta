"""The analysis families of a model (SPEC_API_PYTHON_2.md § 8), one level under it.

``m.stability``, ``m.dynamics``, ``m.construction``, ``m.suspension``,
``m.influence``, ``m.wind``, ``m.fire``, ``m.soil``, ``m.material_nonlinear``
(and the cable analyses on ``m.cables``). Each method takes entities,
named components and parameter objects (``keta.params``), numbers modes,
phases and points from 1, and returns a result of ``keta.results`` or a
frozen dataclass. A single-case analysis also takes a combination: it runs on
a copy of the model holding the combination's loads as one case.
"""

from __future__ import annotations

import dataclasses
from collections.abc import Iterable, Iterator, Mapping, Sequence
from typing import TYPE_CHECKING, Any

import numpy as np
import numpy.typing as npt

from keta import _guard as g
from keta import params as P
from keta import results as R
from keta._cases import Case
from keta._entities import Bar, Cable, Combination, Element, Link, Material, Node, Section, Shell
from keta._enums import DOFS, EigenMethod, Scheme, SpectrumRule, Theory, coerce
from keta._options import solver_threads
from keta.errors import _from_extension
from keta.errors import ModelError

if TYPE_CHECKING:
    from keta._model import Model

Array = npt.NDArray[np.float64]
Vec3 = tuple[float, float, float]

def _dof(where: str, dof: str) -> int:
    d = str(dof).lower()
    if d not in DOFS:
        raise ModelError(f"{where}: unknown DOF {dof!r} (dx dy dz rx ry rz){g.suggest(str(dof), DOFS)}")
    return DOFS.index(d)

def _floats(v: Any) -> tuple[float, ...]:
    return tuple(float(x) for x in v)

class _Family:
    """A family of analyses of a model."""

    __slots__ = ("_m",)

    def __init__(self, model: Model) -> None:
        self._m = model

    def _on(self, state: Case | Combination, where: str) -> tuple[Model, int]:
        """(model, case id) to run a single-case analysis of a case or a combination on."""
        m = self._m
        if isinstance(state, Combination):
            cid = m._ref(state, Combination, where)
            from keta._model import Model

            raw = m._raw._copy()
            case_id = int(m._call(raw._combination_case, cid, f"{state.name} (combination)"))
            return Model._derived(raw, m), case_id
        return m, m._ref(state, Case, where)

    def __repr__(self) -> str:
        names = [n for n in dir(self) if not n.startswith("_")]
        return f"<{type(self).__name__}: {', '.join(names)}>"

@dataclasses.dataclass(frozen=True)
class StateBuckling:
    """Buckling on a fixed state plus an amplified one: K + Kg(N_constant) + lambda Kg(N_variable).

    Attributes
    ----------
    factors : numpy.ndarray
        The critical factors of the variable state.
    residuals : numpy.ndarray
        The relative residuals of the modes.
    modes : list of dict
        Each mode {node: Displacement}, unit crest.
    N_constant, N_variable : numpy.ndarray
        The frozen axial forces of the two states, per bar [N].
    gen_stiffness : numpy.ndarray
        The generalized geometric stiffness x^T KG x of each unit-crest mode, KG = -Kg(N_variable).
    participation : numpy.ndarray
        The participation factor gamma = phi^T KG R of each mode normalized on KG, R the unit
        vector of every free DOF (modal stiffness gamma^2, ratio gamma^2 / total_kg).
    total_kg : float
        R^T KG R.
    """

    factors: Array
    residuals: Array
    modes: list[dict[Node, R.Displacement]]
    N_constant: Array  # noqa: N815
    N_variable: Array  # noqa: N815
    gen_stiffness: Array
    participation: Array
    total_kg: float

@dataclasses.dataclass(frozen=True)
class Ruin:
    """The first-failure load bracket: lower <= lambda_ruin <= upper, and the oracle that decided."""

    lower: float
    upper: float
    oracle: str

class Stability(_Family):
    """Buckling, second order, large displacements, imperfections, tangents (``m.stability``)."""

    __slots__ = ()

    def buckling(self, state: Case | Combination, *, n_modes: int = 6) -> R.Buckling:
        """Linear buckling of a case or a combination: the critical factors of its loads.

        Parameters
        ----------
        state : Case or Combination
            The loading (a combination is analysed as the case of its factored loads).
        n_modes : int
            The number of buckling modes.

        Returns
        -------
        Buckling
            ``factors`` (lambda_i: the loads times lambda_i buckle; empty when the loads put nothing
            in compression) and ``mode(i)`` (from 1).

        Raises
        ------
        IdKindError
            ``state`` is not a Case or a Combination of this model's lineage.
        MechanismError
            The stiffness is singular (``.node``, ``.dof`` name the mechanism).

        Notes
        -----
        The eigenproblem (K + lambda Kg(N)) phi = 0 with N from the linear statics of ``state``; the
        factors scale every load of the state. Mesh each member in a few bars (Hermite elements).

        Examples
        --------
        A pinned column under P: lambda P = pi^2 EI / L^2 (Euler), within the mesh error.

        >>> import keta, math
        >>> m = keta.Model()
        >>> col = m.bars.line((0, 0, 0), (0, 0, 5), n=8, section=m.sections.props(A=0.01, Iy=1e-5, Iz=1e-5, J=1e-5),
        ...                   material=m.materials.add(E=200e9, nu=0.3))
        >>> m.supports.add(col.nodes[0], block="dx dy dz rz")
        Support(node=1, blocked='dx dy dz rz')
        >>> m.supports.add(col.nodes[-1], block="dx dy")
        Support(node=9, blocked='dx dy')
        >>> P = m.cases.add("P")
        >>> P.point(col.nodes[-1], fz=-1e3)
        >>> lam = m.stability.buckling(P, n_modes=1).factors[0]
        >>> round(float(lam) * 1e3 / (math.pi**2 * 200e9 * 1e-5 / 5**2), 4)
        1.0
        """
        m, cid = self._on(state, "buckling")
        with solver_threads(None):
            return R.Buckling(m._call(m._raw.buckling, case=cid, n_modes=n_modes), m)

    def buckling_on_state(self, variable: Case | Combination, *, constant: Case | Combination | None = None,
                          n_modes: int = 2, tension_stiffening: bool = False, bisection: bool = False,
                          exact_stability: bool = True) -> StateBuckling:
        """Buckling on a fixed state plus an amplified one: K + Kg(N_constant) + lambda Kg(N_variable).

        Parameters
        ----------
        variable : Case or Combination
            The amplified loading.
        constant : Case or Combination or None
            The fixed loading (None: none).
        n_modes : int
            The number of modes.
        tension_stiffening : bool
            True: tension stiffens (Kg of the tensioned members kept).
        bisection : bool
            True: the critical factor alone, by LDLT inertia bisection with the exact stability
            functions (one element per member then suffices).
        exact_stability : bool
            True: the member tangent is the closed-form beam-column solution.

        Returns
        -------
        StateBuckling
            ``factors``, ``modes``, the frozen axial fields ``N_constant`` and ``N_variable`` [N], and
            the modal quantities.

        Raises
        ------
        IdKindError
            A state that is not a Case or a Combination of this model's lineage.
        ModelError
            A variable state with no compression to amplify, or a combination where the analysis
            needs cases.
        MechanismError
            The stiffness is singular.
        """
        m, vid = self._on(variable, "buckling_on_state variable")
        cid = 0
        if constant is not None:
            if isinstance(constant, Combination) or isinstance(variable, Combination):
                raise ModelError("buckling_on_state: give cases (a combination is a case of its own here)")
            cid = m._ref(constant, Case, "buckling_on_state constant")
        d = m._call(m._raw.buckling_cte_var, cid, vid, n_modes=n_modes, tension_stiffening=tension_stiffening,
                    bisection=bisection, exact_stability=exact_stability)
        nodes = [Node(m, int(i)) for i in d.get("nodes", [])]
        modes = [{n: R.Displacement(*v) for n, v in zip(nodes, mode)} for mode in d.get("modes", [])]
        return StateBuckling(np.asarray(d["factors"], float), np.asarray(d.get("residuals", []), float), modes,
                             np.asarray(d.get("N_cte", []), float), np.asarray(d.get("N_var", []), float),
                             np.asarray(d.get("gen_stiffness", []), float),
                             np.asarray(d.get("participation", []), float), float(d.get("total_kg", 0.0)))

    def _warping_spec(self, m: Model, Iw: Mapping[Section, float] | None, warping_fixed: Iterable[Node],  # noqa: N803
                      load_offset: Mapping[Bar, tuple[float, float]] | None) -> dict[str, Any]:
        return {"Iw": {m._ref(s, Section, "Iw"): float(v) for s, v in (Iw or {}).items()},
                "warping_fixed": [m._ref(n, Node, "warping_fixed") for n in warping_fixed],
                "load_offset": {m._ref(b, Bar, "load_offset"): (float(e[0]), float(e[1]))
                                for b, e in (load_offset or {}).items()}}

    def warping(self, state: Case | Combination, *, Iw: Mapping[Section, float] | None = None,  # noqa: N803
                warping_fixed: Iterable[Node] = (), load_offset: Mapping[Bar, tuple[float, float]] | None = None,
                theory: Theory | str = Theory.FIRST, max_iterations: int = 50, tol: float = 1e-10) -> R.Warping:
        """Non-uniform (Vlasov) torsion: a seventh DOF psi = theta_x' per node.

        Parameters
        ----------
        state : Case or Combination
            The loading (a combination is analysed as the case of its factored loads).
        Iw : mapping of Section to float or None
            Warping constants C_M overriding the sections' own [m^6].
        warping_fixed : iterable of Node
            The nodes whose warping is restrained (psi = 0).
        load_offset : mapping of Bar to (float, float) or None
            The height (ey, ez) of each bar's span loads above the shear centre [m].
        theory : Theory or str
            ``"first"`` or ``"second"`` (adds the flexural-torsional coupling and iterates).
        max_iterations : int
            The iteration cap of the second-order theory.
        tol : float
            The relative tolerance of those iterations [-].

        Returns
        -------
        Warping
            ``displacement(node)`` (with psi), ``reactions``, ``forces(bar)`` (with the bimoment B [N m^2]
            and the warping torsion), ``iterations``.

        Raises
        ------
        IdKindError
            ``state`` is not a Case or a Combination of this model's lineage.
        MechanismError
            The stiffness is singular (``.node``, ``.dof`` name the mechanism).
        ConvergenceError
            The second-order iterations did not converge.

        Notes
        -----
        For doubly symmetric straight bars.
        """
        m, cid = self._on(state, "warping")
        th = coerce(Theory, theory, "warping theory").value
        return R.Warping(m._call(m._raw.warping, case=cid, **self._warping_spec(m, Iw, warping_fixed, load_offset),
                                 theory=th, max_iter=max_iterations, tol=tol), m)

    def lateral_buckling(self, state: Case | Combination, *, Iw: Mapping[Section, float] | None = None,  # noqa: N803
                         warping_fixed: Iterable[Node] = (),
                         load_offset: Mapping[Bar, tuple[float, float]] | None = None,
                         n_modes: int = 3) -> R.WarpingBuckling:
        """Flexural-torsional (lateral-torsional) buckling about the first-order state.

        Parameters
        ----------
        state : Case or Combination
            The loading (a combination is analysed as the case of its factored loads).
        Iw : mapping of Section to float or None
            Warping constants overriding the sections' own [m^6].
        warping_fixed : iterable of Node
            The nodes whose warping is restrained.
        load_offset : mapping of Bar to (float, float) or None
            The height (ey, ez) of each bar's span loads above the shear centre [m] (destabilizing when
            above).
        n_modes : int
            The number of modes.

        Returns
        -------
        WarpingBuckling
            ``factors`` (they scale the loads) and ``mode(i)``.

        Raises
        ------
        IdKindError
            ``state`` is not a Case or a Combination of this model's lineage.
        MechanismError
            The stiffness is singular (``.node``, ``.dof`` name the mechanism).

        Notes
        -----
        A Hermite discretization: mesh the members (convergence in h^2 to h^4). The elastic critical
        moment of a simply supported beam under uniform moment is M_cr = pi / L sqrt(EIz GJ (1 + pi^2
        EIw / (L^2 GJ))).
        """
        m, cid = self._on(state, "lateral_buckling")
        return R.WarpingBuckling(m._call(m._raw.lateral_buckling, case=cid,
                                         **self._warping_spec(m, Iw, warping_fixed, load_offset), n_modes=n_modes), m)

    def second_order(self, state: Case | Combination, *, stations: int = 11, max_iterations: int = 30,
                     exact_stability: bool = False, threads: int | None = None) -> R.SecondOrder:
        """Second-order (P-Delta) statics of a case or a combination.

        Parameters
        ----------
        state : Case or Combination
            The loading (a combination is analysed as the case of its factored loads).
        stations : int
            The study stations per bar.
        max_iterations : int
            The cap of the axial-force iterations.
        exact_stability : bool
            True: the member tangent is the closed-form beam-column solution (exact with one element per
            member); False: the consistent geometric stiffness Kg.
        threads : int or None
            The factorization's thread count for this call (None: ``keta.options``, else sequential).

        Returns
        -------
        SecondOrder
            The state (displacements, reactions, bar forces in the deformed equilibrium) and
            ``iterations``.

        Raises
        ------
        IdKindError
            ``state`` is not a Case or a Combination of this model's lineage.
        MechanismError
            The stiffness is singular (``.node``, ``.dof`` name the mechanism).
        ConvergenceError
            The axial forces did not settle (beyond the critical load): ``.residual``, ``.iterations``.

        Notes
        -----
        Not superposable: a combination is analysed as its factored loads, never as a sum of results.

        Examples
        --------
        A cantilever column under an axial load P and a tip force H: with the exact stability
        functions one element gives the beam-column deflection H L^3 / 3EI x 3 (tan u - u) / u^3,
        u = L sqrt(P / EI).

        >>> import keta, math
        >>> m = keta.Model()
        >>> a, b = m.nodes.add(0, 0, 0), m.nodes.add(0, 0, 4)
        >>> bar = m.bars.add(a, b, section=m.sections.props(A=0.01, Iy=1e-5, Iz=1e-5, J=1e-5),
        ...                  material=m.materials.add(E=200e9, nu=0.3))
        >>> m.supports.fix(a)
        Support(node=1, blocked='dx dy dz rx ry rz')
        >>> c = m.cases.add("P + H")
        >>> c.point(b, fx=1e3, fz=-50e3)
        >>> ux = m.stability.second_order(c, exact_stability=True).displacement(b).ux
        >>> EI, u = 200e9 * 1e-5, 4 * math.sqrt(50e3 / (200e9 * 1e-5))
        >>> round(ux, 12), round(1e3 * 4**3 / (3 * EI) * 3 * (math.tan(u) - u) / u**3, 12)
        (0.012703105076, 0.012703105076)
        """
        m, cid = self._on(state, "second_order")
        with solver_threads(threads):
            return R.SecondOrder(m._call(m._raw.second_order, case=cid, stations=stations,
                                         max_iterations=max_iterations, exact_stability=exact_stability), m,
                                 state.name)

    def nonlinear(self, state: Case | Combination, *, substeps: int = 1, max_iterations: int = 30,
                  threads: int | None = None) -> R.Nonlinear:
        """Geometrically nonlinear (co-rotational) statics, catenary cables included.

        Parameters
        ----------
        state : Case or Combination
            The loading (a combination is analysed as the case of its factored loads).
        substeps : int
            The load increments.
        max_iterations : int
            The Newton iteration cap per increment.
        threads : int or None
            The factorization's thread count for this call (None: ``keta.options``, else sequential).

        Returns
        -------
        Nonlinear
            The state, ``iterations``, ``substeps``, ``cable_tension(cable)`` and ``tangent``.

        Raises
        ------
        IdKindError
            ``state`` is not a Case or a Combination of this model's lineage.
        MechanismError
            The stiffness is singular (``.node``, ``.dof`` name the mechanism).
        ConvergenceError
            Newton did not converge: ``.iterations``, ``.load_factor`` reached, ``.residual`` [N].
        """
        m, cid = self._on(state, "nonlinear")
        with solver_threads(threads):
            return R.Nonlinear(m._call(m._raw.nonlinear, case=cid, substeps=substeps,
                                       max_iterations=max_iterations), m, state.name)

    def arc_length(self, state: Case | Combination, *, arc_length: float = 1.0, max_steps: int = 100,
                   desired_iterations: int = 0, stop_load_factor: float | None = None,
                   stop_displacement: float | None = None) -> R.ArcTrace:
        """Arc-length continuation of a case through limit points.

        Parameters
        ----------
        state : Case or Combination
            The loading (a combination is analysed as the case of its factored loads).
        arc_length : float
            The norm of the displacement increment of a step [m].
        max_steps : int
            The step cap.
        desired_iterations : int
            The iterations per step the arc length adapts to (0: a fixed arc length).
        stop_load_factor : float or None
            Stop once the load factor reaches it [-].
        stop_displacement : float or None
            Stop once the largest displacement reaches it [m].

        Returns
        -------
        ArcTrace
            ``load_factors``, ``displacement(step, node)``, ``max_displacement``, the negative pivots and
            their crossings (the limit and bifurcation points passed).

        Raises
        ------
        IdKindError
            ``state`` is not a Case or a Combination of this model's lineage.
        ConvergenceError
            A step did not converge even at the smallest arc length (a mechanism too: its singular
            tangent fails every cut).
        """
        m, cid = self._on(state, "arc_length")
        return R.ArcTrace(m._call(m._raw.arc_length, case=cid, arc_length=arc_length, max_steps=max_steps,
                                  desired_iterations=desired_iterations, stop_lambda=stop_load_factor,
                                  stop_disp=stop_displacement), m)

    def ruin(self, state: Case | Combination) -> Ruin:
        """The first-failure load bracket of a case or a combination.

        Parameters
        ----------
        state : Case or Combination
            The loading (a combination is analysed as the case of its factored loads).

        Returns
        -------
        Ruin
            ``lower`` and ``upper``: the load factors bracketing the first failure; ``oracle``: what
            failed.

        Raises
        ------
        IdKindError
            ``state`` is not a Case or a Combination of this model's lineage.
        """
        m, cid = self._on(state, "ruin")
        lo, hi, oracle = m._call(m._raw.ruin, case=cid)
        return Ruin(float(lo), float(hi), str(oracle))

    def imperfect(self, *, buckling: R.Buckling | None = None, mode: int = 1,
                  shape: Mapping[Node, Sequence[float]] | None = None, scale: float = 1.0) -> Model:
        """A derived model whose nodes are offset by a scaled shape: an initial imperfection.

        Parameters
        ----------
        buckling : Buckling or None
            A buckling result of this model; its mode ``mode`` gives the shape (translations, unit crest).
        mode : int
            The mode number, from 1.
        shape : mapping of Node to sequence of float or None
            An explicit shape {node: (dx, dy, dz, rx, ry, rz)} [m, rad].
        scale : float
            The factor of the shape [m for a unit-crest mode, else -].

        Returns
        -------
        Model
            The imperfect model, of the same lineage (the entities of this model stay valid in it).

        Raises
        ------
        ModelError
            Neither or both of ``buckling`` and ``shape``, or a buckling result of another model.
        TypeError
            ``buckling`` is not a keta.results.Buckling.

        Notes
        -----
        EN 1993-1-1 5.3.2(11): an imperfection of the shape of the first buckling mode with the
        amplitude e0 of the member.
        """
        from keta._model import Model

        m = self._m
        if (buckling is None) == (shape is None):
            raise ModelError("imperfect: give a buckling result with its mode, or a shape, one of them")
        if buckling is not None:
            if not isinstance(buckling, R.Buckling):
                raise TypeError(f"imperfect: a keta.results.Buckling is expected, got {buckling!r}")
            if buckling._m._lineage is not m._lineage:
                raise ModelError("imperfect: the buckling result belongs to another model")
            i = R._number_from_1(mode, buckling.n_modes, "mode")
            raw = m._call(m._raw.apply_imperfection, buckling._raw, mode=i, scale=scale)
        else:
            assert shape is not None
            ids = [m._ref(n, Node, "imperfect shape") for n in shape]
            rows = [tuple(float(x) for x in v) for v in shape.values()]
            raw = m._call(m._raw.apply_imperfection_shape, rows, ids, scale=scale)
        return Model._derived(raw, m)

    def tangent(self, state: Case | Combination) -> R.Tangent:
        """The tangent stiffness K + Kg(N) about the linear static state of a case or a combination.

        Parameters
        ----------
        state : Case or Combination
            The loading (a combination is analysed as the case of its factored loads).

        Returns
        -------
        Tangent
            The tangent: its axial forces, displacement, and its own ``modal()`` and ``buckling()``.

        Raises
        ------
        IdKindError
            ``state`` is not a Case or a Combination of this model's lineage.
        MechanismError
            The stiffness is singular (``.node``, ``.dof`` name the mechanism).
        """
        m, cid = self._on(state, "tangent")
        return R.Tangent(m._call(m._raw.tangent, case=cid), m)

@dataclasses.dataclass(frozen=True)
class SubstructuredModal:
    """A modal analysis by superelements (Guyan + Craig-Bampton).

    Attributes
    ----------
    modal : keta.results.Modal
        The modes of the reduced model.
    n_boundary, n_reduced : int
        The boundary DOFs and the DOFs of the reduced model.
    fixed_interface_hz : list of list of float
        The fixed-interface frequencies kept, per substructure [Hz].
    """

    modal: R.Modal
    n_boundary: int
    n_reduced: int
    fixed_interface_hz: list[list[float]]

@dataclasses.dataclass(frozen=True)
class TimeHistory:
    """A time history: the times and the observed (node, dof) histories.

    Attributes
    ----------
    t : numpy.ndarray
        The times [s].
    u, v, a : dict
        {(node, dof): history} of displacements [m, rad], velocities and
        accelerations (0 on a blocked DOF); ``dof`` is ``"dx"`` ... ``"rz"``.
    extra : dict
        The other outputs of the analysis (energy balance, static states ...).
    """

    t: Array
    u: dict[tuple[Node, str], Array]
    v: dict[tuple[Node, str], Array]
    a: dict[tuple[Node, str], Array]
    extra: dict[str, Any]

    def displacement(self, node: Node, dof: str) -> Array:
        """The displacement history of a DOF.

        Parameters
        ----------
        node : Node
            An observed node.
        dof : str or Dof
            ``"dx"`` ... ``"rz"`` (any case).

        Returns
        -------
        numpy.ndarray
            The displacement at each time of ``t`` [m, rad].

        Raises
        ------
        KeyError
            A (node, dof) pair that the analysis did not observe.
        """
        return self.u[(node, str(dof).lower())]

def _history(m: Model, d: Mapping[str, Any]) -> TimeHistory:
    def series(key: str) -> dict[tuple[Node, str], Array]:
        raw = d.get(key, {})
        return {(Node(m, int(n)), DOFS[int(c)]): np.asarray(h, dtype=float) for (n, c), h in raw.items()}

    def keyed(v: Any) -> Any:
        if isinstance(v, dict) and v and all(isinstance(k, tuple) and len(k) == 2 for k in v):
            return {(Node(m, int(n)), DOFS[int(c)]): (np.asarray(x, dtype=float) if isinstance(x, list) else x)
                    for (n, c), x in v.items()}
        return v

    extra = {k: keyed(v) for k, v in d.items() if k not in ("t", "u", "v", "a")}
    return TimeHistory(np.asarray(d.get("t", []), dtype=float), series("u"), series("v"), series("a"), extra)

@dataclasses.dataclass(frozen=True)
class FloorSpectrum:
    """A floor response spectrum: the absolute acceleration history and its pseudo-accelerations.

    Attributes
    ----------
    accel : numpy.ndarray
        The absolute acceleration history of the floor DOF [m/s^2].
    periods : numpy.ndarray
        The periods [s].
    sa : numpy.ndarray
        The pseudo-acceleration at each period [m/s^2].
    """

    accel: Array
    periods: Array
    sa: Array

class Dynamics(_Family):
    """Modes, forced vibration, spectra, time histories (``m.dynamics``)."""

    __slots__ = ()

    def modal(self, n_modes: int = 6, *, method: EigenMethod | str = EigenMethod.AUTO, f_max: float | None = None,
              mass_ratio: float | None = None, increment: int = 10, threads: int | None = None) -> R.Modal:
        """Free-vibration frequencies and modes.

        Parameters
        ----------
        n_modes : int
            The number of modes (unless ``f_max`` or ``mass_ratio`` is given).
        method : EigenMethod or str
            ``"auto"``, ``"lanczos"`` or ``"dense"``.
        f_max : float or None
            Every mode below this frequency [Hz].
        mass_ratio : float or None
            Enough modes for every direction carrying mass to reach this share of its total mass [-]
            (EN 1998-1 4.3.3.3: 0.9).
        increment : int
            The growth of the mode count while seeking ``mass_ratio``.
        threads : int or None
            The factorization's thread count for this call (None: ``keta.options``, else sequential).

        Returns
        -------
        Modal
            ``frequencies`` [Hz], ``omegas`` [rad/s], ``periods`` [s], ``mode(i)`` (mass-normalized),
            ``participation``, ``effective_mass`` [kg], ``mass_ratio``.

        Raises
        ------
        MechanismError
            A mechanism without mass, met by the factorization of the Lanczos path
            (``method="lanczos"``); a mechanism carrying mass gives rigid-body modes at 0 Hz.
        ModelError
            The model has no mass, contradictory options, or a mechanism without mass on the other
            paths.

        Notes
        -----
        The masses are the bars' rho A (consistent), the shells' and elements', and ``m.masses``. The
        count is certified by a Sturm sequence: no mode below the last one is missed.

        Examples
        --------
        A slender simply supported beam: f1 = pi / (2 L^2) sqrt(EI / (rho A)), within the mesh error
        (the rotary inertia rho I, which keta keeps, lowers it by about pi^2 I / (2 A L^2)).

        >>> import keta, math
        >>> m = keta.Model()
        >>> sec = m.sections.props(A=0.01, Iy=1e-6, Iz=1e-6, J=1e-6)
        >>> line = m.bars.line((0, 0, 0), (10, 0, 0), n=10, section=sec,
        ...                    material=m.materials.add(E=200e9, nu=0.3, rho=7850))
        >>> m.supports.add(line.nodes[0], block="dx dy dz rx")
        Support(node=1, blocked='dx dy dz rx')
        >>> m.supports.add(line.nodes[-1], block="dy dz")
        Support(node=11, blocked='dy dz')
        >>> f1 = float(m.dynamics.modal(n_modes=1).frequencies[0])
        >>> round(f1 / (math.pi / (2 * 10**2) * math.sqrt(200e9 * 1e-6 / (7850 * 0.01))), 4)
        1.0
        """
        m = self._m
        meth = coerce(EigenMethod, method, "modal method").value
        with solver_threads(threads):
            return R.Modal(m._call(m._raw.modal, n_modes=n_modes, method=meth, f_max=f_max, mass_ratio=mass_ratio,
                                   increment=increment), m)

    def modal_rotating(self, omega: float, *, axis: Vec3 = (1.0, 0.0, 0.0), point: Vec3 = (0.0, 0.0, 0.0),
                       n_modes: int = 6, stiffening: bool = True, softening: bool = True,
                       lumped: bool = False) -> R.Modal:
        """The modes of the structure spinning about an axis: centrifugal prestress and spin softening.

        Parameters
        ----------
        omega : float
            The spin rate [rad/s].
        axis : tuple of 3 float
            The direction of the spin axis [-].
        point : tuple of 3 float
            A point of the axis [m].
        n_modes : int
            The number of modes.
        stiffening : bool
            True: the centrifugal prestress stiffens.
        softening : bool
            True: the spin softening -omega^2 M_perp.
        lumped : bool
            True: lumped masses.

        Returns
        -------
        Modal
            The modes in the rotating frame.

        Raises
        ------
        MechanismError
            The stiffness is singular.
        ModelError
            A spin axis without a direction.
        """
        m = self._m
        return R.Modal(m._call(m._raw.modal_rotating, omega, axis=list(g.triple("modal_rotating", "axis", axis)),
                               point=list(g.triple("modal_rotating", "point", point)), n_modes=n_modes,
                               stiffening=stiffening, softening=softening, lumped=lumped), m)

    def modal_substructured(self, substructures: Sequence[P.Substructure], *, masters: Iterable[Node] = (),
                            n_modes: int = 6) -> SubstructuredModal:
        """A modal analysis by superelements: Guyan condensation on their boundary plus their
        fixed-interface modes (Craig-Bampton).

        Parameters
        ----------
        substructures : sequence of keta.params.Substructure
            The superelements (their bars and fixed-interface mode counts).
        masters : iterable of Node
            Nodes kept in the reduced model.
        n_modes : int
            The number of modes of the reduced model.

        Returns
        -------
        SubstructuredModal
            ``modal`` (the modes), ``n_boundary``, ``n_reduced`` and ``fixed_interface_hz``.

        Raises
        ------
        TypeError
            A substructure that is not a keta.params.Substructure.
        MechanismError
            A singular superelement or reduced stiffness.
        """
        m = self._m
        subs = []
        for s in substructures:
            if not isinstance(s, P.Substructure):
                raise TypeError(f"modal_substructured: a keta.params.Substructure is expected, got {s!r}")
            subs.append({"bars": [m._ref(b, Bar, "Substructure bars") for b in s.bars],
                         "shells": [m._ref(x, Shell, "Substructure shells") for x in s.shells],
                         "n_modes": int(s.n_modes)})
        d = m._call(m._raw.modal_substructured, subs, masters=[m._ref(n, Node, "masters") for n in masters],
                    n_modes=n_modes)
        return SubstructuredModal(R.Modal(d["modal"], m), int(d["n_boundary"]), int(d["n_reduced"]),
                                  [list(map(float, x)) for x in d["fixed_interface_hz"]])

    def harmonic(self, case: Case, *, frequencies: Sequence[float], damping: P.Damping, n_modes: int = 0,
                 stations: int = 11) -> R.Harmonic:
        """The steady-state harmonic response of a case over a frequency sweep, by modal superposition.

        Parameters
        ----------
        case : Case
            The load pattern P of the force P sin(omega t).
        frequencies : sequence of float
            The excitation frequencies [Hz].
        damping : keta.params.Damping
            The modal damping (a ratio, Rayleigh coefficients or a ratio per mode).
        n_modes : int
            The modes superposed (0: every mode).
        stations : int
            The study stations per bar.

        Returns
        -------
        Harmonic
            Complex amplitudes per frequency: ``amplitude``, ``real``, ``imag``, ``phase`` of the
            displacements [m], ``amplitude_at``, ``peak`` and ``stress_amplitude``.

        Raises
        ------
        TypeError
            ``damping`` is not a keta.params.Damping.
        IdKindError
            ``case`` is not a Case of this model's lineage.
        ModelError
            A mechanism without mass (a mechanism carrying mass is a rigid-body mode at 0 Hz).
        """
        m = self._m
        cid = m._ref(case, Case, "harmonic")
        if not isinstance(damping, P.Damping):
            raise TypeError(f"harmonic: damping is a keta.params.Damping, got {damping!r}")
        return R.Harmonic(m._call(m._raw.harmonic, freqs=[float(f) for f in frequencies], n_modes=n_modes,
                                  stations_per_bar=stations, case_id=cid, **damping._kwargs()), m, stations)

    def psd(self, case: Case, *, frequencies: Sequence[float], damping: P.Damping,
            psd: float | Sequence[tuple[float, float]], n_modes: int = 0, stations: int = 11) -> R.Psd:
        """The random response to the load pattern of a case: F(t) = alpha(t) P, alpha of a given PSD.

        Parameters
        ----------
        case : Case
            The load pattern P.
        frequencies : sequence of float
            The frequency grid [Hz].
        damping : keta.params.Damping
            The modal damping (a ratio, Rayleigh coefficients or a ratio per mode).
        psd : float or sequence of (float, float)
            The one-sided PSD of alpha: a constant, or a table (f [Hz], S [1/Hz]).
        n_modes : int
            The modes superposed (0: every mode).
        stations : int
            The study stations per bar.

        Returns
        -------
        Psd
            The displacement PSDs and RMS [m], the stress RMS [Pa], and the underlying ``harmonic``.

        Raises
        ------
        TypeError
            ``damping`` is not a keta.params.Damping.
        IdKindError
            ``case`` is not a Case of this model's lineage.
        ModelError
            A mechanism without mass (a mechanism carrying mass is a rigid-body mode at 0 Hz).
        """
        m = self._m
        cid = m._ref(case, Case, "psd")
        if not isinstance(damping, P.Damping):
            raise TypeError(f"psd: damping is a keta.params.Damping, got {damping!r}")
        kw: dict[str, Any] = ({"psd": float(psd)} if isinstance(psd, (int, float))
                              else {"psd_table": [(float(f), float(s)) for f, s in psd]})
        return R.Psd(m._call(m._raw.psd, freqs=[float(f) for f in frequencies], n_modes=n_modes,
                             stations_per_bar=stations, case_id=cid, **damping._kwargs(), **kw), m, stations)

    def response_spectrum(self, spectrum: Sequence[tuple[float, float]], *, direction: str | Vec3,
                          damping: P.Damping, rule: SpectrumRule | str = SpectrumRule.SRSS, n_modes: int = 0,
                          table_zeta: float = 0.0, duration: float = 20.0) -> R.Spectrum:
        """A response-spectrum analysis in one direction.

        Parameters
        ----------
        spectrum : sequence of (float, float)
            The design spectrum (period T [s], pseudo-acceleration Sa [m/s^2]).
        direction : str or tuple of 3 float
            A DOF (``"dx"``, ``"dy"``, ``"dz"``) or a vector of translations [-].
        damping : keta.params.Damping
            The modal damping (a ratio, Rayleigh coefficients or a ratio per mode).
        rule : SpectrumRule or str
            The modal combination: ``"srss"``, ``"cqc"``, ``"10%"``, ``"double_sum"``, ``"abs"`` or
            ``"nrl"``.
        n_modes : int
            The modes combined (0: every mode).
        table_zeta : float
            > 0: the damping the table is given at [-]; each mode's Sa is corrected to its own damping by
            eta = sqrt(10 / (5 + 100 zeta)) of EN 1998-1 3.2.2.2.
        duration : float
            The strong-motion duration of the rules that need it [s].

        Returns
        -------
        Spectrum
            Combined ``displacement`` [m] and ``base_shear`` [N], with the modal ones, ``participation``
            and ``effective_mass`` [kg].

        Raises
        ------
        TypeError
            ``damping`` is not a keta.params.Damping.
        ModelError
            A spectrum that is not increasing in T, an unknown direction or rule, or a mechanism
            without mass (a mechanism carrying mass is a rigid-body mode at 0 Hz).
        """
        m = self._m
        if not isinstance(damping, P.Damping):
            raise TypeError(f"response_spectrum: damping is a keta.params.Damping, got {damping!r}")
        if isinstance(direction, str):
            dir_kw: dict[str, Any] = {"dir": _dof("response_spectrum direction", direction)}
        else:
            dir_kw = {"direction": g.triple("response_spectrum", "direction", direction)}
        return R.Spectrum(m._call(m._raw.response_spectrum, spectrum=[(float(t), float(a)) for t, a in spectrum],
                                  rule=coerce(SpectrumRule, rule, "response_spectrum rule").value, n_modes=n_modes,
                                  table_zeta=table_zeta, duration=duration, **dir_kw, **damping._kwargs()), m)

    def _loads(self, loads: Sequence[P.CaseHistory], where: str) -> list[tuple[int, list[float], list[float]]]:
        m = self._m
        out = []
        for c in loads:
            if not isinstance(c, P.CaseHistory):
                raise TypeError(f"{where}: loads are keta.params.CaseHistory, got {c!r}")
            out.append((m._ref(c.case, Case, where), [float(t) for t in c.times], [float(v) for v in c.values]))
        return out

    def _observe(self, observe: Iterable[tuple[Node, str]], where: str) -> list[tuple[int, int]]:
        return [(self._m._ref(n, Node, where), _dof(where, d)) for n, d in observe]

    def time_history(self, *, dt: float, steps: int, loads: Sequence[P.CaseHistory] = (),
                     ground: P.GroundMotion | None = None, harmonic: P.HarmonicForce | None = None,
                     damping: P.Damping | None = None, scheme: Scheme | str = Scheme.AVERAGE, hht_alpha: float = 0.0,
                     modal: R.Modal | None = None, lumped: bool = False,
                     observe: Iterable[tuple[Node, str]] = ()) -> TimeHistory:
        """A linear time history, direct (Newmark or HHT on M, C, K) or by modal superposition.

        Parameters
        ----------
        dt : float
            The time step [s].
        steps : int
            The number of steps.
        loads : sequence of keta.params.CaseHistory
            Cases times piecewise linear functions of time.
        ground : keta.params.GroundMotion or None
            A ground acceleration [m/s^2] (relative displacements then).
        harmonic : keta.params.HarmonicForce or None
            A harmonic force.
        damping : keta.params.Damping or None
            The damping (None: none).
        scheme : Scheme or str
            ``"average"`` (constant average acceleration), ``"linear"`` (linear acceleration) or
            ``"hht"`` (Hilber-Hughes-Taylor, with ``hht_alpha``).
        hht_alpha : float
            The HHT alpha in [-1/3, 0] [-] (0: Newmark).
        modal : Modal or None
            A modal result: modal superposition on its modes (None: direct integration).
        lumped : bool
            True: lumped masses.
        observe : iterable of (Node, str)
            The (node, DOF) recorded.

        Returns
        -------
        TimeHistory
            ``t`` [s], ``u``, ``v``, ``a`` of the observed DOFs [m, m/s, m/s^2], ``displacement``.

        Raises
        ------
        TypeError
            An excitation of the wrong type.
        MechanismError
            A mechanism without mass (a mechanism carrying mass moves as a rigid body).
        ModelError
            A non-positive dt or step count, or an unknown DOF.
        """
        m = self._m
        gr = None
        if ground is not None:
            gr = (_dof("time_history ground", ground.direction), [float(a) for a in ground.accelerations])
        hm = None
        if harmonic is not None:
            hm = (m._ref(harmonic.node, Node, "time_history harmonic"), _dof("time_history", harmonic.dof),
                  float(harmonic.amplitude), float(harmonic.omega))
        d = m._call(m._raw.time_history, dt=dt, steps=steps, cases=self._loads(loads, "time_history"), ground=gr,
                    harmonic=hm, damping=None if damping is None else damping._object(),
                    scheme=coerce(Scheme, scheme, "time_history scheme").value, hht_alpha=hht_alpha,
                    modal=None if modal is None else modal._raw, lumped=lumped,
                    observe=self._observe(observe, "time_history observe"))
        return _history(m, d)

    def rupture_history(self, *, dt: float, steps: int, rupture_step: int, bars: Iterable[Bar],
                        loads: Sequence[P.CaseHistory] = (), damping: P.Damping | None = None,
                        scheme: Scheme | str = Scheme.AVERAGE, hht_alpha: float = 0.0, lumped: bool = False,
                        start_static: bool = True, observe: Iterable[tuple[Node, str]] = ()) -> TimeHistory:
        """A linear time history in which bars vanish at an instant (a cut stay).

        Parameters
        ----------
        dt : float
            The time step [s].
        steps : int
            The number of steps.
        rupture_step : int
            The step at which the bars vanish: t = rupture_step dt.
        bars : iterable of Bar
            The bars that vanish.
        loads : sequence of keta.params.CaseHistory
            Cases times functions of time.
        damping : keta.params.Damping or None
            The damping.
        scheme : Scheme or str
            The Newmark scheme.
        hht_alpha : float
            The HHT alpha [-].
        lumped : bool
            True: lumped masses.
        start_static : bool
            True: start from the static state of the loads at t = 0.
        observe : iterable of (Node, str)
            The (node, DOF) recorded.

        Returns
        -------
        TimeHistory
            The observed histories; displacements and velocities are continuous at the rupture, the
            acceleration jumps.

        Raises
        ------
        IdKindError
            A bar of the wrong kind.
        MechanismError
            The stiffness is singular before or after the rupture.

        Notes
        -----
        The dynamic amplification of a sudden rupture (EN 1993-1-11 and the PTI recommendations take a
        factor of 2 as an upper bound) is read from the peaks against the static state.
        """
        m = self._m
        d = m._call(m._raw.rupture_history, dt=dt, steps=steps, rupture_step=rupture_step,
                    bars=m._refs(bars, Bar, "rupture_history bars"), cases=self._loads(loads, "rupture_history"),
                    damping=None if damping is None else damping._object(),
                    scheme=coerce(Scheme, scheme, "rupture_history scheme").value, hht_alpha=hht_alpha,
                    lumped=lumped, start_static=start_static, observe=self._observe(observe, "rupture_history"))
        return _history(m, d)

    def nonlinear_time_history(self, devices: Sequence[P.Device], *, dt: float, steps: int,
                               loads: Sequence[P.CaseHistory] = (), ground: P.GroundMotion | None = None,
                               ground_times: Sequence[float] | None = None,
                               rayleigh: tuple[float, float] = (0.0, 0.0),
                               observe: Iterable[tuple[Node, str]] = ()) -> TimeHistory:
        """A nonlinear time history with seismic devices on elastic links (Newmark and Newton).

        Parameters
        ----------
        devices : sequence of keta.params.Device
            The devices, each on one component of an elastic link (lead-rubber bearing, friction
            pendulum, bilinear hysteresis, viscous damper).
        dt : float
            The time step [s].
        steps : int
            The number of steps.
        loads : sequence of keta.params.CaseHistory
            Cases times functions of time.
        ground : keta.params.GroundMotion or None
            A ground acceleration [m/s^2].
        ground_times : sequence of float or None
            The instants of the ground accelerations [s] (None: one per step, k dt).
        rayleigh : (float, float)
            Rayleigh coefficients (a0 [1/s], a1 [s]): C = a0 M + a1 K.
        observe : iterable of (Node, str)
            The (node, DOF) recorded.

        Returns
        -------
        TimeHistory
            ``u`` the observed displacements; ``extra``: the energy balance (``kinetic``, ``strain``,
            ``rayleigh_work``, ``device_work``, ``input_work``) [J], and ``device_force`` [N] and
            ``device_deformation`` [m], one row per time and one column per device.

        Raises
        ------
        TypeError
            A device that is not a keta.params.Device.
        ConvergenceError
            Newton did not converge at a step (``.residual``).
        """
        m = self._m
        devs = []
        for dv in devices:
            if not isinstance(dv, P.Device):
                raise TypeError(f"nonlinear_time_history: devices are keta.params.Device, got {dv!r}")
            devs.append({"link": m._ref(dv.link, Link, "Device link"), "comp": _dof("Device", dv.dof), **dv._raw()})
        gd = None
        gm = None
        if ground is not None:
            gd = _dof("nonlinear_time_history ground", ground.direction)
            times = [i * dt for i in range(len(ground.accelerations))] if ground_times is None else list(ground_times)
            gm = (times, [float(a) for a in ground.accelerations])
        obs = self._observe(observe, "nonlinear_time_history")
        d = dict(m._call(m._raw.nonlinear_time_history, devs, dt, steps,
                         cases=[(c, t, v) for c, t, v in self._loads(loads, "nonlinear_time_history")], ground_dir=gd,
                         ground=gm, rayleigh_a=rayleigh[0], rayleigh_b=rayleigh[1], observe=obs))
        u = np.asarray(d.pop("u"), dtype=float).reshape(-1, len(obs))
        d["u"] = {key: u[:, j] for j, key in enumerate(obs)}
        for k in ("device_force", "device_deformation"):
            d[k] = np.asarray(d[k], dtype=float).reshape(-1, len(devs))
        return _history(m, d)

    def large_displacement_time_history(self, case: Case, *, dt: float = 0.01, steps: int = 100,
                                        f: tuple[Sequence[float], Sequence[float]] | None = None,
                                        observe: Iterable[tuple[Node, str]] = (), lumped: bool = True,
                                        rayleigh: tuple[float, float] = (0.0, 0.0),
                                        initial_velocity: Mapping[Node, Sequence[float]] | None = None,
                                        rho_inf: float | None = None, initial_state: R.Nonlinear | None = None,
                                        rupture_step: int | None = None, rupture_bars: Iterable[Bar] = (),
                                        rupture_cables: Iterable[Cable] = ()) -> TimeHistory:
        """A time history in large displacements (co-rotational Newmark), catenary cables included.

        Parameters
        ----------
        case : Case
            The load pattern.
        dt : float
            The time step [s].
        steps : int
            The number of steps.
        f : (sequence of float, sequence of float) or None
            The load function (times [s], values [-]), piecewise linear (None: 1 throughout).
        observe : iterable of (Node, str)
            The (node, DOF) recorded.
        lumped : bool
            True: lumped masses.
        rayleigh : (float, float)
            Rayleigh coefficients (a0 [1/s], a1 [s]).
        initial_velocity : mapping of Node to sequence of float or None
            Initial velocities [m/s, rad/s].
        rho_inf : float or None
            The spectral radius at infinity of the generalized-alpha scheme, in [0, 1] [-] (None: the
            average acceleration).
        initial_state : Nonlinear or None
            A nonlinear static state to start from (None: rest).
        rupture_step : int or None
            The step at which ``rupture_bars`` and ``rupture_cables`` vanish.
        rupture_bars : iterable of Bar
            The bars cut.
        rupture_cables : iterable of Cable
            The cables cut.

        Returns
        -------
        TimeHistory
            The observed histories.

        Raises
        ------
        IdKindError
            An entity of the wrong kind.
        ConvergenceError
            Newton did not converge at a step (``.residual``).
        """
        m = self._m
        cid = m._ref(case, Case, "large_displacement_time_history")
        iv = {m._ref(n, Node, "initial_velocity"): [float(x) for x in v] for n, v in (initial_velocity or {}).items()}
        obs = self._observe(observe, "large_displacement_time_history")
        d = m._call(m._raw.large_displacement_time_history, case=cid, dt=dt, steps=steps,
                    f=None if f is None else ([float(t) for t in f[0]], [float(v) for v in f[1]]),
                    observe=obs, lumped=lumped,
                    rayleigh_a=rayleigh[0], rayleigh_b=rayleigh[1], initial_velocity=iv,
                    rho_inf=-1.0 if rho_inf is None else rho_inf,
                    initial_state=None if initial_state is None else initial_state._raw, rupture_step=rupture_step,
                    rupture_bars=[m._ref(b, Bar, "rupture_bars") for b in rupture_bars],
                    rupture_cables=[m._ref(c, Cable, "rupture_cables") for c in rupture_cables])
        rows = np.asarray(d.get("u", []), dtype=float).reshape(-1, len(obs)) if obs else np.zeros((0, 0))
        u = {(Node(m, n), DOFS[c]): rows[:, k].copy() for k, (n, c) in enumerate(obs)}
        extra = {k: v for k, v in d.items() if k not in ("t", "u", "final")}
        extra["final"] = {Node(m, int(n)): R.Displacement(*v) for n, v in d.get("final", {}).items()}
        return TimeHistory(np.asarray(d.get("t", []), dtype=float), u, {}, {}, extra)

    def floor_spectrum(self, modal: R.Modal, node: Node, dof: str, *, direction: str, accel: Sequence[float],
                       dt: float, periods: Sequence[float], zeta_floor: float = 0.05,
                       damping: P.Damping | None = None) -> FloorSpectrum:
        """A floor response spectrum: the absolute acceleration of a DOF under a ground acceleration, then
        its pseudo-acceleration spectrum.

        Parameters
        ----------
        modal : Modal
            The modes of the structure.
        node : Node
            The floor node.
        dof : str
            Its DOF (``"dx"`` ...).
        direction : str
            The direction of the ground motion (``"dx"``, ``"dy"`` or ``"dz"``).
        accel : sequence of float
            The ground acceleration, one value per step [m/s^2].
        dt : float
            The time step of ``accel`` [s].
        periods : sequence of float
            The periods of the floor spectrum [s].
        zeta_floor : float
            The damping of the floor spectrum's oscillators [-].
        damping : keta.params.Damping or None
            The damping of the structure (None: none).

        Returns
        -------
        FloorSpectrum
            ``accel`` (the floor's absolute acceleration history), ``periods`` and ``sa`` [m/s^2].

        Raises
        ------
        IdKindError
            ``node`` of the wrong kind.
        ModelError
            An unknown DOF or direction.
        """
        m = self._m
        d = m._call(m._raw.floor_spectrum, modal._raw, m._ref(node, Node, "floor_spectrum"), _dof("floor_spectrum", dof),
                    _dof("floor_spectrum direction", direction), [float(a) for a in accel], dt,
                    [float(p) for p in periods], zeta_floor=zeta_floor,
                    damping=None if damping is None else damping._object())
        return FloorSpectrum(np.asarray(d["accel"], float), np.asarray(d["periods"], float), np.asarray(d["sa"], float))

    def strain_energy_damping(self, modal: R.Modal, *, zeta: Mapping[Material, float] | None = None,
                              zeta_links: float = 0.0) -> Array:
        """The composite modal damping weighted by the modal strain energies.

        Parameters
        ----------
        modal : Modal
            The modes.
        zeta : mapping of Material to float or None
            The damping ratio of each material [-] (None: the ratio each material was given).
        zeta_links : float
            The damping ratio of the elastic links [-].

        Returns
        -------
        numpy.ndarray
            zeta_i = sum_e zeta_e E_e,i / sum_e E_e,i for each mode i [-].

        Raises
        ------
        IdKindError
            A key of ``zeta`` that is not a Material of this model's lineage.
        """
        m = self._m
        z = None if zeta is None else {m._ref(k, Material, "strain_energy_damping"): float(v) for k, v in zeta.items()}
        return np.asarray(m._call(m._raw.strain_energy_damping, modal._raw, zeta=z, zeta_links=zeta_links), float)

    def pedestrian_load(self, modal: R.Modal, mode: int, *, q: float, case: Case, direction: str = "dz",
                        bars: Iterable[Bar] | None = None, sign_cancelled: bool = False) -> int:
        """Add to a case the pedestrian load that follows a mode: q sign(phi) along a direction.

        Parameters
        ----------
        modal : Modal
            The modes.
        mode : int
            The mode number, from 1.
        q : float
            The load intensity [N/m].
        case : Case
            The case the loads are added to.
        direction : str
            ``"dx"``, ``"dy"`` or ``"dz"``.
        bars : iterable of Bar or None
            The loaded bars (None: every bar).
        sign_cancelled : bool
            True: the load is q |phi|-signed as the mode (no cancellation between lobes).

        Returns
        -------
        int
            The number of bar loads added.

        Raises
        ------
        ModelError
            A direction outside dx, dy, dz.
        NotFoundError
            A mode number out of range.

        Notes
        -----
        Each bar is cut at the zeros of its modal shape so that the load changes sign with the mode
        (the footbridge guide of Setra, 2006, 2.4.4).
        """
        m = self._m
        i = R._number_from_1(mode, modal.n_modes, "mode")
        comp = _dof("pedestrian_load direction", direction)
        if comp > 2:
            raise ModelError("pedestrian_load: direction 'dx', 'dy' or 'dz'")
        return int(m._call(m._raw.pedestrian_load, modal._raw, i, q, comp=comp,
                           bars=None if bars is None else m._refs(bars, Bar, "pedestrian_load bars"),
                           case=m._ref(case, Case, "pedestrian_load"), sign_cancelled=sign_cancelled))

    def rail_speed_sweep(self, path: Iterable[Bar], train: Any, *, speeds: Sequence[float],
                         observe: Iterable[tuple[Node, str]], zeta: float = 0.02, n_modes: int = 10,
                         free_time: float = 0.0, steps_per_period: int = 20, max_travel: float = 0.5) -> R.RailSweep:
        """A railway speed sweep: a train crossing a bar path at each speed, by exact modal moving loads.

        Parameters
        ----------
        path : iterable of Bar
            The bars of the track, in order.
        train : str or keta.params.Convoy or sequence of keta.params.SprungAxle
            ``"hslm_a1"`` ... ``"hslm_a10"`` (EN 1991-2 Table E.4), a convoy of point axles behind its
            first axle, or sprung axles (vehicle-bridge interaction).
        speeds : sequence of float
            The speeds [m/s].
        observe : iterable of (Node, str)
            The (node, DOF) whose displacements and accelerations are enveloped.
        zeta : float
            The modal damping ratio [-] (EN 1991-2 Table 6.6).
        n_modes : int
            The modes superposed.
        free_time : float
            The free vibration after the train leaves [s].
        steps_per_period : int
            The time steps per period of the highest mode.
        max_travel : float
            The largest advance of the train per step [m].

        Returns
        -------
        RailSweep
            ``points`` (per speed: displacement and acceleration extremes), ``static_max``,
            ``static_min``, ``dynamic_factor`` and ``critical_speed`` [m/s].

        Raises
        ------
        TypeError
            A train of the wrong type.
        ModelError
            A convoy with an axle ahead of the first one, or a path that is not a chain.
        """
        m = self._m
        if isinstance(train, str):
            raw_train: Any = train
        elif isinstance(train, P.Convoy):
            if train.segments or any(x < 0 for x, _ in train.axles):
                raise ModelError("rail_speed_sweep: a convoy of point axles at offsets >= 0 behind the first")
            raw_train = [(-float(x), float(p)) for x, p in train.axles]
        elif isinstance(train, Sequence) and train and all(isinstance(a, P.SprungAxle) for a in train):
            raw_train = [a._raw() for a in train]
        else:
            raise TypeError("rail_speed_sweep: the train is 'hslm_a1'..'hslm_a10', a keta.params.Convoy or "
                            f"keta.params.SprungAxle objects, got {train!r}")
        d = m._call(m._raw.rail_speed_sweep, m._refs(path, Bar, "rail_speed_sweep path"), raw_train,
                    [float(v) for v in speeds], self._observe(observe, "rail_speed_sweep"), zeta=zeta,
                    n_modes=n_modes, free_time=free_time, steps_per_period=steps_per_period, max_travel=max_travel)
        pts = tuple(R.SweepPoint(float(p["speed"]), _floats(p["u_max"]), _floats(p["u_min"]), _floats(p["a_max"]))
                    for p in d["points"])
        return R.RailSweep(pts, _floats(d["static_max"]), _floats(d["static_min"]), _floats(d["dynamic_factor"]),
                           _floats(d["critical_speed"]))

def _blocks(where: str, text: str) -> dict[str, bool]:
    words = str(text).lower().split()
    for w in words:
        if w not in DOFS:
            raise ModelError(f"{where}: unknown DOF {w!r}{g.suggest(w, DOFS)}")
    return {d: d in words for d in DOFS}

def _phase_raw(m: Model, ph: P.Phase, i: int) -> dict[str, Any]:
    from keta._entities import Tendon

    w = f"phase {i + 1}"
    d: dict[str, Any] = {"time": float(ph.time)}
    if ph.name is not None:
        d["name"] = ph.name
    if ph.activate:
        d["activate"] = [m._ref(b, Bar, f"{w} activate") for b in ph.activate]
    if ph.deactivate:
        d["deactivate"] = [m._ref(b, Bar, f"{w} deactivate") for b in ph.deactivate]
    if ph.add_supports:
        d["add_supports"] = [{"node": m._ref(s.node, Node, f"{w} add_supports"), **_blocks(f"{w} add_supports", s.block)}
                             for s in ph.add_supports]
    if ph.remove_supports:
        d["remove_supports"] = [m._ref(n, Node, f"{w} remove_supports") for n in ph.remove_supports]
    if ph.cases:
        d["cases"] = [m._ref(c, Case, f"{w} cases") for c in ph.cases]
    if ph.tension:
        d["tension"] = [{"tendon": m._ref(t.tendon, Tendon, f"{w} tension"), "fraction": t.fraction, "mode": t.mode,
                         "unbonded": t.unbonded, "group": t.group} for t in ph.tension]
    if ph.inject:
        d["inject"] = [m._ref(t, Tendon, f"{w} inject") for t in ph.inject]
    if ph.inject_partial:
        d["inject_partial"] = [(m._ref(t, Tendon, f"{w} inject_partial"), float(s0), float(s1))
                               for t, s0, s1 in ph.inject_partial]
    if ph.activate_age:
        d["activate_age"] = {m._ref(b, Bar, f"{w} activate_age"): float(a) for b, a in ph.activate_age.items()}
    d["regime"] = ph.regime
    if ph.imperfection:
        d["imperfection"] = [(m._ref(n, Node, f"{w} imperfection"), [float(x) for x in v])
                             for n, v in ph.imperfection.items()]
    if ph.modify_sections:
        d["modify_sections"] = [(m._ref(b, Bar, f"{w} modify_sections"), m._ref(s, Section, f"{w} modify_sections"))
                                for b, s in ph.modify_sections.items()]
    for key in ("place_hinges", "close_hinges"):
        hs = getattr(ph, key)
        if hs:
            d[key] = [{"bar": m._ref(h.bar, Bar, f"{w} {key}"), "end": int(h.end) - 1, "dofs": h.dofs} for h in hs]
    if ph.cable_actions:
        d["cable_actions"] = [{"cable": m._ref(a.cable, Cable, f"{w} cable_actions"), "kind": a.kind,
                               "value": float(a.value)} for a in ph.cable_actions]
    return d

@dataclasses.dataclass(frozen=True)
class LaunchPosition:
    """A position of an incremental launching.

    Attributes
    ----------
    advance : float
        The ground abscissa of the front end [m].
    stable : bool
        Whether the girder rests on at least two piers.
    contact_s : numpy.ndarray
        The contact abscissa of each pier along the girder from its rear end [m] (NaN off the girder).
    reaction, guide : numpy.ndarray
        The vertical reaction and the lateral force of each pier [N].
    moment : numpy.ndarray
        The girder's My at each contact [N m].
    uplift : list of bool
        The piers lifting off.
    front_overhang, rear_overhang : float
        [m].
    """

    advance: float
    stable: bool
    contact_s: Array
    reaction: Array
    guide: Array
    moment: Array
    uplift: list[bool]
    front_overhang: float
    rear_overhang: float

@dataclasses.dataclass(frozen=True)
class Launch:
    """An incremental launching: the positions and the envelopes of My over the stable ones."""

    positions: list[LaunchPosition]
    m_min: Array
    m_max: Array

@dataclasses.dataclass(frozen=True)
class Camber:
    """A fabrication camber: {node: offset [m], + = fabricated high}, {node: remaining deviation [m]},
    the iterations and the trace of the largest deviation."""

    camber: dict[Node, float]
    deviation: dict[Node, float]
    iterations: int
    trace: list[float]

class Construction(_Family):
    """Staged construction, launching, camber (``m.construction``)."""

    __slots__ = ()

    def phased(self, phases: Sequence[P.Phase], *, creep: P.Creep | None = None, stations: int = 11,
               exact_losses: bool = True, origin_ledgers: bool = False, modulus: Any = None,
               keep_structures: bool = False) -> R.Phased:
        """A staged construction, with creep, shrinkage and the tendons' time-dependent losses.

        Parameters
        ----------
        phases : sequence of keta.params.Phase
            The phases in date order: activated bars and supports, cases, tendons, dates [days].
        creep : keta.params.Creep or None
            The creep and shrinkage options (the materials' laws: ``m.materials.creep_law``).
        stations : int
            The study stations per bar.
        exact_losses : bool
            True: the tendons' relaxation and the creep and shrinkage losses step by step.
        origin_ledgers : bool
            True: each phase's results are also kept by origin (loads, creep, prestress).
        modulus : callable or None
            ``f(bar, age_days) -> E [Pa]``: the modulus of each increment at the age of the bar's
            concrete (None: the material's E).
        keep_structures : bool
            True: each phase's active substructure is kept, for its tangent.

        Returns
        -------
        Phased
            The state at the end of each phase (``names``; ``phased[name]`` or by index).

        Raises
        ------
        TypeError
            A phase that is not a keta.params.Phase.
        MechanismError
            A phase's active structure is a mechanism.
        ModelError
            Phases the kernel refuses (the message names the rule).
        """
        m = self._m
        cr = creep or P.Creep()
        raw_phases = []
        for i, ph in enumerate(phases):
            if not isinstance(ph, P.Phase):
                raise TypeError(f"phased: the phases are keta.params.Phase, got {ph!r}")
            raw_phases.append(_phase_raw(m, ph, i))
        fn = None
        if modulus is not None:
            def fn(bar_id: int, age: float) -> float:
                return float(modulus(Bar(m, bar_id), age))
        return R.Phased(m._call(m._raw.phased, raw_phases, creep_engine=cr.engine, stations=stations,
                                exact_losses=exact_losses, creep_substeps_per_decade=cr.substeps_per_decade,
                                creep_along_bar=cr.along_bar, origin_ledgers=origin_ledgers, modulus=fn,
                                keep_structures=keep_structures), m)

    def staged_large_displacements(self, stages: Sequence[P.Stage]) -> list[dict[Node, R.Displacement]]:
        """A staged construction in large displacements.

        Parameters
        ----------
        stages : sequence of keta.params.Stage
            The stages: bars activated, cases applied.

        Returns
        -------
        list of dict of Node to Displacement
            Per stage, the displacement of every node [m, rad].

        Raises
        ------
        TypeError
            A stage that is not a keta.params.Stage.
        ConvergenceError
            A stage did not converge.

        Notes
        -----
        New nodes are placed stress-free on the deformed geometry (a segment set in the extension of the
        deflected cantilever).
        """
        m = self._m
        raw = []
        for st in stages:
            if not isinstance(st, P.Stage):
                raise TypeError(f"staged_large_displacements: stages are keta.params.Stage, got {st!r}")
            d: dict[str, Any] = {"activate": [m._ref(b, Bar, "Stage activate") for b in st.activate]}
            if st.case is not None:
                d["case"] = m._ref(st.case, Case, "Stage case")
            if st.cable_l0:
                d["cable_l0"] = {m._ref(c, Cable, "Stage cable_l0"): float(v) for c, v in st.cable_l0.items()}
            raw.append(d)
        out = m._call(m._raw.staged_large_displacements, raw)
        return [{Node(m, int(n)): R.Displacement(*v) for n, v in stage.items()} for stage in out]

    def launch_on_path(self, chain: Sequence[Bar], *, piers: Sequence[float], advances: Sequence[float],
                       kind: str = "straight", origin: Vec3 = (0.0, 0.0, 0.0), heading: float = 0.0,
                       radius: float = 0.0, grade: float = 0.0, stations: int = 5, path_tol: float = 1e-6) -> Launch:
        """An incremental launching of a girder under its self-weight, position by position.

        Parameters
        ----------
        chain : sequence of Bar
            The girder, rear to front, its nodes on the path.
        piers : sequence of float
            The ground abscissae of the piers [m].
        advances : sequence of float
            The positions: the ground abscissa of the front end at each [m].
        kind : str
            The path: ``"straight"``, ``"circular"`` or ``"helical"``.
        origin : tuple of 3 float
            The start of the path [m].
        heading : float
            The plan direction at the start, from X [rad].
        radius : float
            The plan radius of a circular or helical path [m] (> 0 turning left).
        grade : float
            The grade of a helical path [-].
        stations : int
            The study stations per bar.
        path_tol : float
            The tolerance of the nodes on the path [m].

        Returns
        -------
        Launch
            ``positions`` (per advance: support reactions and moments) and the envelope ``m_min``,
            ``m_max`` [N m].

        Raises
        ------
        IdKindError
            A bar of the wrong kind.
        ModelError
            A node off the path, or an unknown kind.

        Notes
        -----
        The model's supports and cases are ignored: the piers carry the girder where it rests on them.
        """
        m = self._m
        d = m._call(m._raw.launch_on_path, m._refs(chain, Bar, "launch_on_path chain"), [float(p) for p in piers],
                    [float(a) for a in advances], kind=kind, origin=g.triple("launch_on_path", "origin", origin),
                    heading=heading, radius=radius, grade=grade, stations=stations, path_tol=path_tol)
        pos = [LaunchPosition(float(p["advance"]), bool(p["stable"]), np.asarray(p["contact_s"], float),
                              np.asarray(p["reaction"], float), np.asarray(p["guide"], float),
                              np.asarray(p["moment"], float), [k in set(int(u) for u in p["uplift"]) for k in range(len(piers))],
                              float(p["front_overhang"]), float(p["rear_overhang"])) for p in d["positions"]]
        return Launch(pos, np.asarray(d["m_min"], float), np.asarray(d["m_max"], float))

    @staticmethod
    def path_point(s: float, *, kind: str = "straight", origin: Vec3 = (0.0, 0.0, 0.0), heading: float = 0.0,
                   radius: float = 0.0, grade: float = 0.0) -> tuple[Vec3, Vec3]:
        """The point and the unit tangent of a launching path at an arc length.

        Parameters
        ----------
        s : float
            The arc length from the origin [m].
        kind : str
            ``"straight"``, ``"circular"`` or ``"helical"``.
        origin : tuple of 3 float
            The start of the path [m].
        heading : float
            The plan direction at the start, from X [rad].
        radius : float
            The plan radius [m] (> 0 turning left).
        grade : float
            The grade of a helical path [-].

        Returns
        -------
        (tuple of 3 float, tuple of 3 float)
            The point [m] and the unit tangent [-].

        Raises
        ------
        ModelError
            An unknown kind, or a circular path without a radius.

        Examples
        --------
        A quarter of a circle of radius 100 m turning left from X: the point (100, 100, 0).

        >>> import keta, math
        >>> p, t = keta.Model().construction.path_point(50 * math.pi, kind="circular", radius=100.0)
        >>> [round(v, 9) for v in p], [round(v, 9) for v in t]
        ([100.0, 100.0, 0.0], [0.0, 1.0, 0.0])
        """
        from keta import _keta

        try:
            p, t = _keta.launch_path_point(float(s), kind=kind, origin=g.triple("path_point", "origin", origin),
                                           heading=heading, radius=radius, grade=grade)
        except ValueError as e:
            raise _from_extension(e) from None
        return (float(p[0]), float(p[1]), float(p[2])), (float(t[0]), float(t[1]), float(t[2]))

    def deck_camber(self, case: Case, *, targets: Mapping[Node, float], max_iterations: int = 30,
                    tol: float = 1e-9) -> Camber:
        """The fabrication camber: the offsets that bring target nodes to their elevations under a case.

        Parameters
        ----------
        case : Case
            The dead load the profile is wanted under.
        targets : mapping of Node to float
            The elevation z of each target node after the dead load [m].
        max_iterations : int
            The iteration cap (the geometry is updated each time).
        tol : float
            The tolerance on the elevations [m].

        Returns
        -------
        Camber
            ``camber`` (the vertical offset of each node [m]), ``deviation``, ``iterations`` and
            ``trace``.

        Raises
        ------
        IdKindError
            An entity of the wrong kind.
        ConvergenceError
            The profile did not converge within ``max_iterations``.
        """
        m = self._m
        d = m._call(m._raw.deck_camber, m._ref(case, Case, "deck_camber"),
                    {m._ref(n, Node, "deck_camber targets"): float(z) for n, z in targets.items()},
                    max_iterations=max_iterations, tol=tol)
        return Camber({Node(m, int(n)): float(v) for n, v in d["camber"].items()},
                      {Node(m, int(n)): float(v) for n, v in d["deviation"].items()},
                      int(d["iterations"]), [float(x) for x in d.get("trace", [])])

@dataclasses.dataclass(frozen=True)
class Tuning:
    """The result of a tuning: the unknowns' values, the targets achieved.

    Attributes
    ----------
    x : numpy.ndarray
        The values of the unknowns, in their order (unstrained lengths [m], lacks of fit [m],
        case factors).
    achieved : numpy.ndarray
        The value of each target reached.
    iterations : int
    displacement : dict
        {node: Displacement} of the tuned state (cable tuning).
    """

    x: Array
    achieved: Array
    iterations: int
    displacement: dict[Node, R.Displacement]

_REACTIONS = ("fx", "fy", "fz", "mx", "my", "mz")

def _target_raw(m: Model, t: P.Target, *, cables: bool) -> dict[str, Any]:
    from keta._enums import COMPONENTS

    if not isinstance(t, P.Target):
        raise TypeError(f"tuning: targets are keta.params.Target, got {t!r}")
    d: dict[str, Any] = {"value": float(t.value), "mode": t.mode, "weight": float(t.weight)}
    comp = str(t.comp)
    if isinstance(t.of, Node):
        d["id"] = m._ref(t.of, Node, "Target")
        if comp.lower() in DOFS:
            d["kind"], d["comp"] = "displacement", DOFS.index(comp.lower())
        elif comp.lower() in _REACTIONS:
            d["kind"], d["comp"] = "reaction", _REACTIONS.index(comp.lower())
        else:
            raise ModelError(f"Target: a node takes a DOF (dx ... rz) or a reaction (fx ... mz), got {comp!r}")
    elif isinstance(t.of, Bar):
        d["id"] = m._ref(t.of, Bar, "Target")
        c = coerce(_component(), comp, "Target comp").value
        d["kind"], d["comp"] = "bar_force", COMPONENTS.index(c)
        d["station"] = R._station_of(11, t.at)
    elif isinstance(t.of, Cable) and cables:
        d["id"] = m._ref(t.of, Cable, "Target")
        if comp != "tension":
            raise ModelError("Target: a cable takes comp='tension'")
        if t.at not in (0.0, 1.0):
            raise ModelError(f"Target: the tension of a cable at its origin (at=0) or its end (at=1), got at={t.at!r}")
        d["kind"], d["comp"] = "cable_tension", int(t.at)
    elif isinstance(t.of, Link) and not cables:
        d["id"] = m._ref(t.of, Link, "Target")
        d["kind"], d["comp"] = "link_force", _dof("Target", comp)
    else:
        raise TypeError(f"Target: of a node, a bar{', a cable' if cables else ', a link'}, got {t.of!r}")
    return d

def _component() -> Any:
    from keta._enums import Component

    return Component

def _unknown_raw(m: Model, u: Any, kinds: tuple[type, ...]) -> Any:
    item = u.of if isinstance(u, P.Unknown) else u
    base = {} if not isinstance(u, P.Unknown) else {"lower": u.lower, "upper": u.upper, "cost": u.cost, "ref": u.ref}
    if isinstance(item, Cable) and Cable in kinds:
        return {"cable": m._ref(item, Cable, "Unknown"), **base}
    if isinstance(item, Bar) and Bar in kinds:
        return {"bar": m._ref(item, Bar, "Unknown"), **base}
    if isinstance(item, Case) and Case in kinds:
        return {"case": m._ref(item, Case, "Unknown"), **base}
    raise TypeError(f"tuning: an unknown is one of {', '.join(k.__name__ for k in kinds)} (or a "
                    f"keta.params.Unknown of one), got {item!r}")

def _tuning(m: Model, d: Mapping[str, Any]) -> Tuning:
    disp = {Node(m, int(n)): R.Displacement(*v) for n, v in d.get("displacement", {}).items()}
    return Tuning(np.asarray(d["x"], float), np.asarray(d["achieved"], float), int(d.get("iterations", 0)), disp)

def cable_static(m: Model, state: Case | Combination | None, stations: int, substeps: int) -> R.CableStatic:
    if state is None:
        return R.CableStatic(m._call(m._raw.cable_static, stations=stations, substeps=substeps), m)
    mm, cid = _Family(m)._on(state, "cables.static")
    return R.CableStatic(mm._call(mm._raw.cable_static, case=cid, stations=stations, substeps=substeps), mm,
                         state.name)

def tune_cables(m: Model, case: Case, unknowns: Sequence[Any], targets: Sequence[P.Target], tol: float,
                max_iterations: int, substeps: int, large_displacements: bool) -> Tuning:
    us = [_unknown_raw(m, u, (Cable, Bar)) for u in unknowns]
    ts = [_target_raw(m, t, cables=True) for t in targets]
    return _tuning(m, m._call(m._raw.tune_cables, m._ref(case, Case, "cables.tune"), us, ts, tol=tol,
                              max_iter=max_iterations, substeps=substeps, large_displacements=large_displacements))

def tune_linear(m: Model, base: Sequence[Case], unknowns: Sequence[Any], targets: Sequence[P.Target]) -> Tuning:
    us = [_unknown_raw(m, u, (Case,)) for u in unknowns]
    ts = [_target_raw(m, t, cables=False) for t in targets]
    return _tuning(m, m._call(m._raw.tune_linear, [m._ref(c, Case, "cables.tune_linear base") for c in base], us, ts))

def _response_raw(m: Model, r: P.Response) -> dict[str, Any]:
    from keta._enums import COMPONENTS

    if not isinstance(r, P.Response):
        raise TypeError(f"influence: the response is a keta.params.Response, got {r!r}")
    comp = str(r.comp)
    if isinstance(r.of, Node):
        nid = m._ref(r.of, Node, "Response")
        if r.at is not None or r.at_m is not None:
            raise ModelError("Response: a node has no abscissa (at= / at_m= are for a bar)")
        if comp.lower() in DOFS:
            return {"kind": "displacement", "node": nid, "comp": DOFS.index(comp.lower())}
        if comp.lower() in _REACTIONS:
            return {"kind": "reaction", "node": nid, "comp": _REACTIONS.index(comp.lower())}
        raise ModelError(f"Response: a node takes a DOF (dx ... rz) or a reaction (fx ... mz), got {comp!r}")
    if isinstance(r.of, Bar):
        bid = m._ref(r.of, Bar, "Response")
        if (r.at is None) == (r.at_m is None):
            raise ModelError("Response: give the abscissa on the bar relative (at=) or in metres (at_m=), one of them")
        x = float(r.at_m) if r.at_m is not None else float(r.at) * Bar(m, bid).length  # type: ignore[arg-type]
        if comp.lower() in DOFS:
            return {"kind": "bar_displacement", "bar": bid, "x": x, "comp": DOFS.index(comp.lower())}
        return {"kind": "bar_force", "bar": bid, "x": x,
                "comp": COMPONENTS.index(coerce(_component(), comp, "Response comp").value)}
    raise TypeError(f"Response: of a node or a bar, got {r.of!r}")

@dataclasses.dataclass(frozen=True)
class Lm1Lane:
    """A notional lane of an LM1 placement (EN 1991-2 4.2.4, 4.3.2).

    Attributes
    ----------
    rank : int
        The lane's number, 1 for the most adverse.
    y_start : float
        Its edge across the carriageway [m]: the lane is [y_start, y_start + 3].
    tandem : bool
        Whether its tandem system is placed (False: unfavourable nowhere, left off).
    ts_x : float
        The abscissa of the tandem's first axle along the surface [m].
    ts : float
        The tandem's contribution to the response (the response's unit per N).
    udl : float
        The contribution of the lane's uniformly distributed load on its unfavourable zones.
    """

    rank: int
    y_start: float
    tandem: bool
    ts_x: float
    ts: float
    udl: float

@dataclasses.dataclass(frozen=True)
class Lm1Placement:
    """The LM1 placement for the extreme of a response on an influence surface.

    Attributes
    ----------
    value : float
        The extreme response (the response's unit: N, N m or m), the sum of the lanes'
        contributions and of the remaining area.
    lanes : tuple of Lm1Lane
        The loaded lanes, by rank (at most 3 carry a tandem).
    remaining : float
        The contribution of the remaining area (and of the lanes of rank > 3).
    """

    value: float
    lanes: tuple[Lm1Lane, ...]
    remaining: float

class Influence(_Family):
    """Influence lines and surfaces (``m.influence``)."""

    __slots__ = ()

    def line(self, bars: Sequence[Bar], response: P.Response, *, direction: Vec3 = (0.0, 0.0, -1.0),
             per_bar: int = 11) -> R.InfluenceLine:
        """The influence line of a response for a unit load travelling along a chain of bars.

        Parameters
        ----------
        bars : sequence of Bar
            The chain, in travel order.
        response : keta.params.Response
            The response: a displacement or a reaction component of a node, or an internal force of a bar
            at a section.
        direction : tuple of 3 float
            The direction of the unit moving load [-] (downward by default).
        per_bar : int
            The stations per bar.

        Returns
        -------
        InfluenceLine
            ``s`` [m] and ``eta`` [response per N] (the stations, shared nodes once), integrals, and the
            extremes of points, convoys and UDLs over the zones of one sign.

        Raises
        ------
        IdKindError
            A bar of the wrong kind.
        MechanismError
            The stiffness is singular.

        Notes
        -----
        One factorization and one adjoint solve (Mueller-Breslau): exact at the stations.

        Examples
        --------
        The reaction of a simply supported span: eta(s) = 1 - s / L.

        >>> import keta
        >>> from keta.params import Response
        >>> m = keta.Model()
        >>> line = m.bars.line((0, 0, 0), (10, 0, 0), n=2, section=m.sections.rect(0.3, 0.6),
        ...                    material=m.materials.concrete())
        >>> a = line.nodes[0]
        >>> m.supports.add(a, block="dx dy dz rx")
        Support(node=1, blocked='dx dy dz rx')
        >>> m.supports.add(line.nodes[-1], block="dy dz")
        Support(node=3, blocked='dy dz')
        >>> il = m.influence.line(line.bars, Response(a, "fz"), per_bar=3)
        >>> [round(float(e), 9) for e in il.eta]
        [1.0, 0.75, 0.5, 0.25, 0.0]
        """
        m = self._m
        return R.InfluenceLine(m._call(m._raw.influence_line, m._refs(bars, Bar, "influence.line bars"),
                                       _response_raw(m, response),
                                       dir=list(g.triple("influence.line", "direction", direction)), per_bar=per_bar))

    def surface(self, nodes: Sequence[Node], *, nx: int, ny: int, response: P.Response,
                direction: Vec3 = (0.0, 0.0, -1.0)) -> R.InfluenceSurface:
        """The influence surface of a response on a plan-rectangular grid of nodes.

        Parameters
        ----------
        nodes : sequence of Node
            The grid, row-major (nx along x, ny rows).
        nx, ny : int
            The grid size.
        response : keta.params.Response
            The response: a displacement or a reaction component of a node, or an internal force of a bar
            at a section.
        direction : tuple of 3 float
            The direction of the unit moving load [-] (downward by default).

        Returns
        -------
        InfluenceSurface
            ``x``, ``y`` [m], ``eta`` [response per N], integrals, and the extremes of points, patches,
            wheel sets and vehicles.

        Raises
        ------
        IdKindError
            A node of the wrong kind.
        ModelError
            A node count other than nx ny, or a grid of fewer than 2 x 2 nodes.
        """
        m = self._m
        return R.InfluenceSurface(m._call(m._raw.influence_surface, [m._ref(n, Node, "influence.surface") for n in nodes],
                                          nx, ny, _response_raw(m, response),
                                          dir=list(g.triple("influence.surface", "direction", direction))))

    def surface_cloud(self, nodes: Sequence[Node], response: P.Response, *,
                      direction: Vec3 = (0.0, 0.0, -1.0)) -> R.CloudSurface:
        """The influence surface of a response on any set of deck nodes.

        Parameters
        ----------
        nodes : sequence of Node
            The deck nodes.
        response : keta.params.Response
            The response: a displacement or a reaction component of a node, or an internal force of a bar
            at a section.
        direction : tuple of 3 float
            The direction of the unit moving load [-] (downward by default).

        Returns
        -------
        CloudSurface
            ``at(x, y)`` (linear on the Delaunay triangles of the plan positions, zero outside the hull),
            integrals and wheel-set extremes.

        Raises
        ------
        IdKindError
            A node of the wrong kind.
        ModelError
            Fewer than three nodes, or collinear nodes in plan.
        """
        m = self._m
        return R.CloudSurface(m._call(m._raw.influence_surface_cloud,
                                      [m._ref(n, Node, "influence.surface_cloud") for n in nodes],
                                      _response_raw(m, response),
                                      dir=list(g.triple("influence.surface_cloud", "direction", direction))))

    def lm1_surface(self, nodes: Sequence[Node], *, nx: int, ny: int, response: P.Response, y0: float, y1: float,
                    minimise: bool = False, step_y: float = 0.05, factors: str = "class1") -> Lm1Placement:
        """EN 1991-2 Load Model 1 placed on an influence surface for the extreme of a response.

        Parameters
        ----------
        nodes : sequence of Node
            The grid, row-major.
        nx, ny : int
            The grid size.
        response : keta.params.Response
            The response: a displacement or a reaction component of a node, or an internal force of a bar
            at a section.
        y0, y1 : float
            The edges of the carriageway, across the deck [m].
        minimise : bool
            True: the minimum; False: the maximum.
        step_y : float
            The transverse search step of the lanes [m].
        factors : str
            The adjustment factors alpha_Q, alpha_q: ``"class1"`` or ``"class2"`` (French annex).

        Returns
        -------
        Lm1Placement
            ``value`` (the extreme [response unit]), ``lanes`` (each lane's position, tandem and UDL)
            and ``remaining`` (the remaining area).

        Raises
        ------
        IdKindError
            A node of the wrong kind.
        ModelError
            A node count other than nx ny, or a grid of fewer than 2 x 2 nodes.

        Notes
        -----
        Notional lanes of 3 m (EN 1991-2 4.2.3), tandem axles of 4.2.4 with alpha_Q, UDL with alpha_q on
        the unfavourable zones only.
        """
        m = self._m
        d = m._call(m._raw.lm1_surface, [m._ref(n, Node, "influence.lm1_surface") for n in nodes], nx, ny,
                    _response_raw(m, response), y0, y1, minimise=minimise, step_y=step_y, factors=factors)
        lanes = tuple(Lm1Lane(int(x["rank"]), float(x["y_start"]), bool(x["tandem"]), float(x["ts_x"]),
                              float(x["ts"]), float(x["udl"])) for x in d["lanes"])
        return Lm1Placement(float(d["value"]), lanes, float(d["remaining"]))

def _wind(spec: P.WindSpec) -> dict[str, Any]:
    if not isinstance(spec, P.WindSpec):
        raise TypeError(f"wind: the spec is a keta.params.WindSpec, got {spec!r}")
    return spec._raw()

@dataclasses.dataclass(frozen=True)
class BuffetingResponse:
    """The buffeting response of one requested (node, dof).

    Attributes
    ----------
    sigma : float
        The standard deviation [m, rad]; sigma_b its background part, sigma_r its resonant part.
    nu : float
        The up-crossing frequency [Hz].
    g : float
        The peak factor.
    """

    sigma: float
    sigma_b: float
    sigma_r: float
    nu: float
    g: float

@dataclasses.dataclass(frozen=True)
class Buffeting:
    """The spectral buffeting responses, a sequence of ``BuffetingResponse`` (one per requested
    (node, dof), in their order).

    Attributes
    ----------
    responses : list of BuffetingResponse
    modal_cov : numpy.ndarray
        The covariance matrix of the modal coordinates (n_modes x n_modes).
    """

    responses: list[BuffetingResponse]
    modal_cov: Array

    def __len__(self) -> int:
        return len(self.responses)

    def __iter__(self) -> Iterator[BuffetingResponse]:
        return iter(self.responses)

    def __getitem__(self, i: int) -> BuffetingResponse:
        return self.responses[i]

@dataclasses.dataclass(frozen=True)
class BuffetingHistory:
    """The time history of one requested (node, dof) under the synthesized wind.

    Attributes
    ----------
    node : Node
        The node of the request.
    dof : str
        Its degree of freedom (``"dx"`` ... ``"rz"``).
    sigma : float
        The standard deviation of ``series`` about its mean [m or rad].
    max, min : float
        The extremes of ``series`` [m or rad].
    series : numpy.ndarray
        The response at each time step of the kept periods (the first period of the synthesis is
        discarded as transient), one sample every ``dt`` [m or rad].
    """

    node: Node
    dof: str
    sigma: float
    max: float
    min: float
    series: Array

@dataclasses.dataclass(frozen=True)
class TemporalBuffeting:
    """The time-domain buffeting responses, a sequence of ``BuffetingHistory`` (one per requested
    (node, dof), in their order).

    Attributes
    ----------
    dt : float
        The time step of the synthesis and of the integration [s].
    responses : list of BuffetingHistory
    """

    dt: float
    responses: list[BuffetingHistory]

    def __len__(self) -> int:
        return len(self.responses)

    def __iter__(self) -> Iterator[BuffetingHistory]:
        return iter(self.responses)

    def __getitem__(self, i: int) -> BuffetingHistory:
        return self.responses[i]

@dataclasses.dataclass(frozen=True)
class WindLoop:
    """The second-order wind loop at its last pass.

    Attributes
    ----------
    sigma : float
        The standard deviation of the target's buffeting response [m or rad], on the modes about
        the last axial state.
    g : float
        Its peak factor.
    extreme : float
        The target under permanent + mean wind + LRC peak loads, second order [m or rad].
    iterations : int
        The passes made.
    converged : bool
        Whether sigma and the extreme settled within the tolerance.
    frequencies_hz : numpy.ndarray
        The natural frequencies about the last axial state [Hz].
    """

    sigma: float
    g: float
    extreme: float
    iterations: int
    converged: bool
    frequencies_hz: Array

class Wind(_Family):
    """Mean wind, buffeting, flutter, the second-order wind loop (``m.wind``)."""

    __slots__ = ()

    def _requests(self, requests: Iterable[tuple[Node, str]], where: str) -> list[tuple[int, int]]:
        return [(self._m._ref(n, Node, where), _dof(where, d)) for n, d in requests]

    def mean_case(self, spec: P.WindSpec, case: Case) -> None:
        """Add the mean wind to a case: drag, lift and moment at the mean incidence.

        Parameters
        ----------
        spec : keta.params.WindSpec
            The wind: mean speed profile, turbulence, the strips' aerodynamic coefficients.
        case : Case
            The case the loads are added to.

        Raises
        ------
        TypeError
            ``spec`` is not a keta.params.WindSpec.
        IdKindError
            ``case`` is not a Case of this model's lineage.

        Notes
        -----
        The mean pressure q(z) = rho U(z)^2 / 2 with U(z) = c_r(z) c_o v_b of EN 1991-1-4 4.3; each bar
        of a strip carries q B c_d (drag), q B c_l (lift) and q B^2 c_m (moment).
        """
        m = self._m
        m._call(m._raw.add_mean_wind_case, _wind(spec), case=m._ref(case, Case, "wind.mean_case"))

    def buffeting(self, spec: P.WindSpec, requests: Iterable[tuple[Node, str]], *,
                  n_modes: int = 6) -> Buffeting:
        """Spectral buffeting: the RMS response to the u and w turbulence.

        Parameters
        ----------
        spec : keta.params.WindSpec
            The wind: mean speed profile, turbulence, the strips' aerodynamic coefficients.
        requests : iterable of (Node, str)
            The (node, DOF) responses wanted.
        n_modes : int
            The modes superposed.

        Returns
        -------
        Buffeting
            ``responses`` (the RMS sigma and the peak factor g of each request) and ``modal_cov``.

        Raises
        ------
        TypeError
            ``spec`` is not a keta.params.WindSpec.
        ModelError
            A mechanism: a rigid-body mode at 0 Hz leaves no frequency grid, and the modal solve
            refuses a mechanism without mass.

        Notes
        -----
        Drag, lift and moment, coherence and aerodynamic admittance, exact cross-modal terms;
        aeroelastic damping and stiffness when ``spec.aeroelastic``.
        """
        m = self._m
        d = m._call(m._raw.buffeting, _wind(spec), self._requests(requests, "wind.buffeting"), n_modes=n_modes)
        return Buffeting([BuffetingResponse(float(r["sigma"]), float(r["sigma_b"]), float(r["sigma_r"]),
                                            float(r["nu"]), float(r["g"])) for r in d["responses"]],
                         np.asarray(d["modal_cov"], float))

    def temporal_buffeting(self, spec: P.WindSpec, requests: Iterable[tuple[Node, str]], *, n_modes: int = 6,
                           n_max: float = 5.0, n_freq: int = 1024, seed: int = 1,
                           periods: int = 2) -> TemporalBuffeting:
        """Time-domain buffeting: the wind synthesized at the strips, quasi-steady forces, Newmark on the
        modes.

        Parameters
        ----------
        spec : keta.params.WindSpec
            The wind: mean speed profile, turbulence, the strips' aerodynamic coefficients.
        requests : iterable of (Node, str)
            The (node, DOF) responses wanted.
        n_modes : int
            The modes superposed.
        n_max : float
            The highest frequency of the synthesis [Hz].
        n_freq : int
            The number of frequencies of the synthesis.
        seed : int
            The seed of the random phases.
        periods : int
            The number of periods of the synthesized record.

        Returns
        -------
        TemporalBuffeting
            The time step ``dt`` [s] and, per request in its order, a ``BuffetingHistory``: the node,
            the dof, ``sigma``, ``max``, ``min`` and the ``series`` [m or rad].

        Raises
        ------
        TypeError
            ``spec`` is not a keta.params.WindSpec.
        """
        m = self._m
        reqs = list(requests)
        ids = self._requests(reqs, "wind.temporal_buffeting")
        dt, res = m._call(m._raw.temporal_buffeting, _wind(spec), ids,
                          n_modes=n_modes, n_max=n_max, n_freq=n_freq, seed=seed, periods=periods)
        return TemporalBuffeting(float(dt), [
            BuffetingHistory(n, DOFS[d], float(r["sigma"]), float(r["max"]), float(r["min"]),
                             np.asarray(r["series"], float))
            for (n, _), (_, d), r in zip(reqs, ids, res, strict=True)])

    def flutter(self, *, half_chord: float, a: float = 0.0, n_modes: int = 6, wind_dir: Vec3 = (1.0, 0.0, 0.0),
                u_min: float = 1.0, u_max: float = 150.0, n_sweep: int = 80, zeta: float = 0.0,
                scanlan: Sequence[Sequence[float]] | None = None, rho: float = 1.225) -> tuple[bool, float, float]:
        """Multimodal flutter on the model's modes.

        Parameters
        ----------
        half_chord : float
            The half chord b of the deck [m].
        a : float
            The elastic axis, in half-chords aft of mid-chord [-].
        n_modes : int
            The modes coupled.
        wind_dir : tuple of 3 float
            The wind direction [-].
        u_min, u_max : float
            The swept wind speeds [m/s].
        n_sweep : int
            The number of speeds of the sweep.
        zeta : float
            The structural damping ratio [-].
        scanlan : sequence of sequence of float or None
            Scanlan flutter derivatives, rows (K, H1..H4, A1..A4) (None: the Theodorsen flat plate).
        rho : float
            The air density [kg/m^3].

        Returns
        -------
        (bool, float, float)
            (found, U_flutter [m/s], omega_flutter [rad/s]).

        Raises
        ------
        ModelError
            Not 0 < u_min < u_max, or a mechanism without mass.
        TypeError
            Scanlan rows that are not nine numbers each.
        """
        m = self._m
        found, u, w = m._call(m._raw.flutter, half_chord, a=a, n_modes=n_modes,
                              wind_dir=list(g.triple("flutter", "wind_dir", wind_dir)), u_min=u_min, u_max=u_max,
                              n_sweep=n_sweep, zeta=zeta,
                              scanlan=None if scanlan is None else [list(map(float, r)) for r in scanlan], rho=rho)
        return bool(found), float(u), float(w)

    def loop(self, spec: P.WindSpec, target: tuple[Node, str], *, permanent_case: Case | None = None,
             n_modes: int = 6, max_iterations: int = 20, tol: float = 1e-6) -> WindLoop:
        """The second-order wind loop, to convergence of a target's response.

        Parameters
        ----------
        spec : keta.params.WindSpec
            The wind: mean speed profile, turbulence, the strips' aerodynamic coefficients.
        target : (Node, str)
            The (node, DOF) whose RMS and extreme must settle.
        permanent_case : Case or None
            The permanent loads of the statics (None: none).
        n_modes : int
            The modes of the buffeting.
        max_iterations : int
            The pass cap.
        tol : float
            The relative tolerance on sigma and the extreme [-].

        Returns
        -------
        WindLoop
            ``sigma`` [m or rad], ``g``, ``extreme``, ``iterations``, ``converged`` and
            ``frequencies_hz``.

        Raises
        ------
        TypeError
            ``spec`` is not a keta.params.WindSpec.
        MechanismError
            The stiffness is singular.

        Notes
        -----
        Each pass: second-order statics of the permanent loads, the mean wind and the LRC peak load,
        then the modes about those axial forces, then the buffeting.
        """
        m = self._m
        (tn, td), = self._requests([target], "wind.loop")
        d = m._call(m._raw.wind_loop, _wind(spec), (tn, td),
                    permanent_case=None if permanent_case is None else m._ref(permanent_case, Case, "wind.loop"),
                    n_modes=n_modes, max_iterations=max_iterations, tol=tol)
        return WindLoop(float(d["sigma"]), float(d["g"]), float(d["extreme"]), int(d["iterations"]),
                        bool(d["converged"]), np.asarray(d["frequencies_hz"], dtype=float))

    def lrc_peak_case(self, spec: P.WindSpec, target: tuple[Node, str], case: Case, *,
                      n_modes: int = 6) -> tuple[float, float]:
        """Add to a case the LRC equivalent static load of the buffeting peak of a target.

        Parameters
        ----------
        spec : keta.params.WindSpec
            The wind: mean speed profile, turbulence, the strips' aerodynamic coefficients.
        target : (Node, str)
            The (node, DOF) whose peak is reproduced.
        case : Case
            The case the loads are added to.
        n_modes : int
            The modes of the buffeting.

        Returns
        -------
        (float, float)
            (sigma [m or rad], g): a static solve of the case gives g sigma at the target.

        Raises
        ------
        TypeError
            ``spec`` is not a keta.params.WindSpec.
        IdKindError
            An entity of the wrong kind.
        """
        m = self._m
        (tn, td), = self._requests([target], "wind.lrc_peak_case")
        sigma, gg = m._call(m._raw.lrc_peak_case, _wind(spec), (tn, td), n_modes=n_modes,
                            case=m._ref(case, Case, "wind.lrc_peak_case"))
        return float(sigma), float(gg)

class Fire(_Family):
    """The fire analysis of the frame and the scalar conduction (``m.fire``)."""

    __slots__ = ()

    def analyze(self, bars: Sequence[P.FireBar], exposures: Sequence[P.Exposure], *, duration: float = 60.0,
                t_init: float = 20.0, dt: float = 30.0, preload: Case | None = None, local: bool = False,
                tol: float = 1e-3, max_iterations: int = 500, centroid_var: bool = True) -> R.FireState:
        """The fire analysis of a frame: heat conduction in the sections, hot rigidities, the frame
        re-solved.

        Parameters
        ----------
        bars : sequence of keta.params.FireBar
            The bars exposed, with their sections and materials.
        exposures : sequence of keta.params.Exposure
            The fire curves on the faces (numbered from 1 in the sections).
        duration : float
            The fire duration [min].
        t_init : float
            The initial temperature [degC].
        dt : float
            The time step of the conduction [s].
        preload : Case or None
            The loads the frame carries during the fire.
        local : bool
            True: the local hot rigidities; False: the section's secant ones.
        tol : float
            The tolerance of the frame iterations [-].
        max_iterations : int
            The iteration cap.
        centroid_var : bool
            True: the shift of the hot centroid is taken.

        Returns
        -------
        FireState
            ``sections`` (temperature fields, hot rigidities) and ``iterations``; the frame state.

        Raises
        ------
        TypeError
            A bar that is not a keta.params.FireBar.
        ConvergenceError
            The displacements did not settle: the structure fails.

        Notes
        -----
        EN 1992-1-2 thermal properties; the section frame has the thickness along the bar's local y and
        the width along z.
        """
        m = self._m
        raw_bars = []
        for fb in bars:
            if not isinstance(fb, P.FireBar):
                raise TypeError(f"fire: the bars are keta.params.FireBar, got {fb!r}")
            d: dict[str, Any] = {"bar": m._ref(fb.bar, Bar, "FireBar"), "section": fb.section._raw()}
            for k in ("fck", "tension", "aggregate", "moisture", "lambda_alpha"):
                v = getattr(fb, k)
                if v is not None:
                    d[k] = v
            if fb.rebars:
                d["rebars"] = [rb._raw() for rb in fb.rebars]
            raw_bars.append(d)
        return R.FireState(m._call(m._raw.fire, raw_bars, [e._raw() for e in exposures], duration=duration,
                                   t_init=t_init, dt=dt,
                                   preload_case=None if preload is None else m._ref(preload, Case, "fire preload"),
                                   local=local, tol=tol, max_iter=max_iterations, centroid_var=centroid_var), m)

    def conduction(self, conductivity: Mapping[Material, float | P.Conductivity], *,
                   fixed: Mapping[Node, float] | None = None, faces: Sequence[P.ConductionFace] = (),
                   sources: Mapping[Node, float] | None = None, links: Sequence[P.ConductionLink] = (),
                   times: Sequence[float] = (), substeps: int = 1, initial: float = 0.0,
                   initial_nodes: Mapping[Node, float] | None = None) -> Conduction:
        """Steady or transient scalar conduction (heat, seepage) on the continuum elements.

        Parameters
        ----------
        conductivity : mapping of Material to float or keta.params.Conductivity
            The conductivity of each material [W/(m K)], or a full conductivity (anisotropic, capacity).
        fixed : mapping of Node to float or None
            Fixed nodal values [K or m].
        faces : sequence of keta.params.ConductionFace
            Face conditions: flux or convection.
        sources : mapping of Node to float or None
            Nodal sources [W].
        links : sequence of keta.params.ConductionLink
            Conductances between nodes.
        times : sequence of float
            The output times of a transient analysis [s] (empty: steady).
        substeps : int
            The backward Euler substeps between two times.
        initial : float
            The initial value everywhere [K or m].
        initial_nodes : mapping of Node to float or None
            Initial values of some nodes.

        Returns
        -------
        Conduction
            ``u`` (the nodal values, per time), ``reactions`` (fluxes at the fixed nodes),
            ``iterations``.

        Raises
        ------
        TypeError
            A face or a link of the wrong type.
        IdKindError
            A key of the wrong kind.
        ModelError
            The model has no continuum element, or data the solver refuses (the message names it).
        """
        m = self._m
        from keta._entities import Element

        mats: dict[int, Any] = {}
        for k, v in conductivity.items():
            if isinstance(v, P.Conductivity):
                mats[m._ref(k, Material, "conduction")] = v._raw()
            else:
                mats[m._ref(k, Material, "conduction")] = g.number("conduction", "k", v)
        raw_faces = []
        for f in faces:
            if not isinstance(f, P.ConductionFace):
                raise TypeError(f"conduction: faces are keta.params.ConductionFace, got {f!r}")
            raw_faces.append(P._clean({"element": m._ref(f.element, Element, "ConductionFace"),
                                       "face": R._number_from_1(f.face, 1 << 30, "face"), "q": f.q, "h": f.h,
                                       "u_env": f.u_env}))
        raw_links = []
        for lk in links:
            if not isinstance(lk, P.ConductionLink):
                raise TypeError(f"conduction: links are keta.params.ConductionLink, got {lk!r}")
            raw_links.append(P._clean({"a": m._ref(lk.a, Node, "ConductionLink"),
                                       "b": 0 if lk.b is None else m._ref(lk.b, Node, "ConductionLink"), "k": lk.k,
                                       "u_env": lk.u_env}))
        d = m._call(m._raw.conduction, mats, fixed={m._ref(n, Node, "fixed"): float(v) for n, v in (fixed or {}).items()},
                    faces=raw_faces, sources={m._ref(n, Node, "sources"): float(v) for n, v in (sources or {}).items()},
                    links=raw_links, times=[float(t) for t in times], substeps=substeps, initial=initial,
                    initial_nodes={m._ref(n, Node, "initial_nodes"): float(v)
                                   for n, v in (initial_nodes or {}).items()})
        return Conduction([{Node(m, int(n)): float(v) for n, v in step.items()} for step in d.get("u", [])],
                          [{Node(m, int(n)): float(v) for n, v in step.items()} for step in d.get("reactions", [])],
                          [int(x) for x in d.get("iterations", [])] if isinstance(d.get("iterations"), list)
                          else d.get("iterations"))

@dataclasses.dataclass(frozen=True)
class Conduction:
    """A scalar conduction: per step {node: value} of the field u and of the reactions (the flux the
    fixed nodes supply), and the Newton iterations."""

    u: list[dict[Node, float]]
    reactions: list[dict[Node, float]]
    iterations: Any

class SoilFamily(_Family):
    """Statics on zoned and pseudo-plastic soils (``m.soil``)."""

    __slots__ = ()

    def pse(self, soils: Mapping[Bar, P.Soil], *, sub_per_zone: int = 10, max_iterations: int = 50,
            tol: float = 1e-8, exact: bool = True) -> R.Pse:
        """The statics of every load case on zoned and pseudo-plastic soils.

        Parameters
        ----------
        soils : mapping of Bar to keta.params.Soil
            The soil under each bar: zones of subgrade modulus, side, caps.
        sub_per_zone : int
            The sub-elements per soil zone.
        max_iterations : int
            The cap of the contact iterations.
        tol : float
            Their tolerance [-].
        exact : bool
            True: the exact beam-on-foundation kernel.

        Returns
        -------
        Pse
            The state of each case (``pse[case]``), ``n_combinations``.

        Raises
        ------
        TypeError
            A soil that is not a keta.params.Soil.
        ConvergenceError
            The contact did not settle.

        Notes
        -----
        p = k u (local); a one-sided side keeps the soil where p >= 0 (``"pos"``) or <= 0 (``"neg"``);
        a one-sided or capped soil is not superposable, and no combination is formed then.
        """
        m = self._m
        raw: dict[int, Any] = {}
        for b, sl in soils.items():
            if not isinstance(sl, P.Soil):
                raise TypeError(f"pse: the soils are keta.params.Soil, got {sl!r}")
            d: dict[str, Any] = {"zones": [P._clean(dataclasses.asdict(z)) for z in sl.zones]}
            if sl.plastic is not None:
                d["plastic"] = P._clean(dataclasses.asdict(sl.plastic))
            raw[m._ref(b, Bar, "pse")] = d
        return R.Pse(m._call(m._raw.pse, raw, sub_per_zone=sub_per_zone, max_iter=max_iterations, tol=tol,
                             exact=exact), m)

@dataclasses.dataclass(frozen=True)
class LinkPath:
    """A static path through nonlinear link laws, one row per point of the trace.

    Attributes
    ----------
    load_factor : numpy.ndarray
        The factor of the case at each point (n,).
    control : numpy.ndarray
        The controlled displacement at each point (n,) [m or rad].
    deformation : numpy.ndarray
        The deformation of each law component at each point (n, k) [m or rad]: the model's laws
        in their order, then those of the hinge families.
    force : numpy.ndarray
        The force of each law component (n, k) [N or N m].
    """

    load_factor: Array
    control: Array
    deformation: Array
    force: Array

    def __len__(self) -> int:
        return len(self.load_factor)

@dataclasses.dataclass(frozen=True)
class FiberFrame:
    """The result of a fiber frame analysis (``m.material_nonlinear.fiber_frame``).

    Attributes
    ----------
    displacements : dict of Node to Displacement
        The final displacements of the nodes [m, rad].
    load_factor : float
        The load factor reached.
    trace_load_factor : numpy.ndarray
        The load factor at each point of the trace.
    trace_control : numpy.ndarray
        The controlled displacement at each point of the trace [m or rad] (0 under load control).
    time : numpy.ndarray
        The time of each point of the trace of a staged run [days from the start] (empty otherwise).
    stage_end : tuple of int
        The index in the trace of the point that closes each stage.
    humidity : dict of Bar to numpy.ndarray
        The final relative humidity of each fibre of each drying bar [-].
    """

    displacements: dict[Node, R.Displacement]
    load_factor: float
    trace_load_factor: Array
    trace_control: Array
    time: Array
    stage_end: tuple[int, ...]
    humidity: dict[Bar, Array]

    def displacement(self, node: Node) -> R.Displacement:
        """The final displacement of ``node`` [m, rad].

        Parameters
        ----------
        node : Node
            A node of the model.

        Returns
        -------
        Displacement
            (ux, uy, uz, rx, ry, rz) in the global axes.
        """
        return self.displacements[node]

@dataclasses.dataclass(frozen=True)
class ContinuumNonlinear:
    """The result of a nonlinear continuum analysis (``m.material_nonlinear.continuum_nonlinear``).

    Attributes
    ----------
    steps : list of dict of Node to Displacement
        The displacements at each converged load factor [m, rad].
    load_factors : numpy.ndarray
        The converged load factors.
    reactions : list of dict of Node to Forces
        The support reactions at each converged load factor [N, N m], global axes.
    gauss : dict of Element to numpy.ndarray
        The final state at each stiffness Gauss point of each element (g, 7): the stresses
        (xx, yy, zz, xy, yz, zx) [Pa] — axisymmetric (rr, zz, tt, rz, 0, 0) — and the
        equivalent plastic strain [-].
    iterations : int
        The Newton iterations made in all.
    limit_reached : bool
        Whether a load step found no equilibrium (with ``stop_at_limit``): the factors stop at the
        last converged one.
    """

    steps: list[dict[Node, R.Displacement]]
    load_factors: Array
    reactions: list[dict[Node, R.Forces]]
    gauss: dict[Element, Array]
    iterations: int
    limit_reached: bool

_FIBER_FRAME_LAWS = ("ElasticLaw", "KinematicSteelLaw", "MixedSteelLaw", "KarsanJirsaConcreteLaw", "SarginLaw",
                     "HardeningSteelLaw", "StrandLaw", "TensionSofteningConcreteLaw", "UhpfrcLaw")
_FIBER_FRAME_KINDS = frozenset(getattr(P, n)._kind for n in _FIBER_FRAME_LAWS)

class MaterialNonlinear(_Family):
    """Fiber frames, nonlinear continua, nonlinear link laws (``m.material_nonlinear``)."""

    __slots__ = ()

    def link_laws(self, state: Case | Combination, *, stations: int = 11) -> R.LinkLaws:
        """The statics of a case with the nonlinear laws of the elastic links.

        Parameters
        ----------
        state : Case or Combination
            The loading (a combination is analysed as the case of its factored loads).
        stations : int
            The study stations per bar.

        Returns
        -------
        LinkLaws
            The state (displacements, reactions, bar forces, ``link_force(link)``) and ``iterations``.

        Raises
        ------
        IdKindError
            ``state`` is not a Case or a Combination of this model's lineage.
        MechanismError
            The stiffness is singular (``.node``, ``.dof`` name the mechanism).

        Notes
        -----
        Exact: a finite Newton method on the convex energy of the laws. Not superposable.
        """
        m, cid = self._on(state, "link_laws")
        return R.LinkLaws(m._call(m._raw.analyze_link_laws, case=cid, stations=stations), m, state.name)

    def link_laws_path(self, case: Case, *, node: Node, dof: str, targets: Sequence[float] = (), steps: int = 20,
                       dead_case: Case | None = None, families: Sequence[P.HingeFamily] = (),
                       arc: P.ArcControl | None = None) -> LinkPath:
        """A static path through softening link laws, under displacement or arc-length control.

        Parameters
        ----------
        case : Case
            The load pattern.
        node : Node
            The controlled node.
        dof : str
            The controlled DOF (``"dz"`` ...).
        targets : sequence of float
            The successive values of the controlled DOF [m or rad] (empty: arc length).
        steps : int
            The steps per leg.
        dead_case : Case or None
            A constant load applied first.
        families : sequence of keta.params.HingeFamily
            M-theta laws that follow the link's axial force.
        arc : keta.params.ArcControl or None
            Event-to-event arc-length tracing (snap-backs).

        Returns
        -------
        LinkPath
            ``load_factor``, ``control`` (the controlled DOF), and per point the ``deformation`` and
            ``force`` of each law.

        Raises
        ------
        IdKindError
            An entity of the wrong kind.
        ConvergenceError
            A point did not converge (``.residual``).
        """
        m = self._m
        fams = [{"link": m._ref(f.link, Link, "HingeFamily"), "comp": _dof("HingeFamily", f.dof),
                 "axial_comp": _dof("HingeFamily", f.axial_dof), "N": list(f.N),
                 "laws": [[tuple(p) for p in law] for law in f.laws]} for f in families]
        arc_d = None if arc is None else P._clean(dataclasses.asdict(arc))
        tr = m._call(m._raw.link_laws_path, m._ref(case, Case, "link_laws_path"), m._ref(node, Node, "link_laws_path"),
                     _dof("link_laws_path", dof), [float(t) for t in targets], steps=steps,
                     dead_case=None if dead_case is None else m._ref(dead_case, Case, "dead_case"),
                     families=fams, arc=arc_d)
        k = len(tr[0]["d"]) if tr else 0
        return LinkPath(np.array([float(p["lambda"]) for p in tr]), np.array([float(p["u"]) for p in tr]),
                        np.array([list(p["d"]) for p in tr], dtype=float).reshape(len(tr), k),
                        np.array([list(p["F"]) for p in tr], dtype=float).reshape(len(tr), k))

    def fiber_frame(self, sections: Mapping[Bar, P.FiberSection], *, case: Case | None = None, load_steps: int = 10,
                    corotational: bool = False, control: P.DisplacementControl | None = None,
                    stages: Sequence[P.FiberStage] = ()) -> FiberFrame:
        """A force-based fiber frame: material nonlinearity in fiber sections.

        Parameters
        ----------
        sections : mapping of Bar to keta.params.FiberSection
            The fiber section of each nonlinear bar (the typed laws of keta.params).
        case : Case or None
            The load pattern of load control.
        load_steps : int
            The load steps.
        corotational : bool
            True: large displacements (co-rotational).
        control : keta.params.DisplacementControl or None
            Displacement control of a (node, DOF) along targets.
        stages : sequence of keta.params.FiberStage
            Stages with creep and shrinkage between them (instead of ``case``).

        Returns
        -------
        FiberFrame
            ``displacements`` ({node: Displacement}), ``load_factor``, the trace ``trace_load_factor`` /
            ``trace_control``, ``time`` [days], ``stage_end`` and ``humidity``.

        Raises
        ------
        IdKindError
            A key that is not a Bar of this model's lineage.
        TypeError
            A section that is not a keta.params.FiberSection, or a law of its fibers or rebars that a
            fiber frame does not follow (the laws it follows are named).
        ConvergenceError
            A step did not converge (``.residual``).
        """
        m = self._m
        secs = {}
        for b, s in sections.items():
            if not isinstance(s, P.FiberSection):
                raise TypeError(f"fiber_frame: the section of {b!r} is a keta.params.FiberSection, got {s!r}")
            for law in (s.law, *(r.law for r in s.rebars)):
                if not isinstance(law, P.Law) or law.kind not in _FIBER_FRAME_KINDS:
                    raise TypeError(f"fiber_frame: a fiber frame follows the laws {', '.join(_FIBER_FRAME_LAWS)} "
                                    f"(or a CreepingLaw of one of them), got {law!r}")
            d: dict[str, Any] = {"rect": (s.b, s.h, s.ny, s.nz), "law": s.law._raw(),
                                 "rebars": [{"y": r.y, "z": r.z, "A": r.A, "law": r.law._raw(),
                                             **({"eps0": r.eps0} if r.eps0 else {})} for r in s.rebars]}
            if s.drying is not None:
                d["drying"] = s.drying._raw()
            secs[m._ref(b, Bar, "fiber_frame")] = d
        ctrl = None
        if control is not None:
            ctrl = {"node": m._ref(control.node, Node, "DisplacementControl"), "comp": _dof("control", control.dof),
                    "targets": list(control.targets), "steps_per_leg": control.steps_per_leg}
        raw_stages = []
        for st in stages:
            sd: dict[str, Any] = {"activate": [m._ref(b, Bar, "FiberStage") for b in st.activate],
                                  "load_steps": st.load_steps, "duration": st.duration, "time_steps": st.time_steps}
            if st.case is not None:
                sd["case"] = m._ref(st.case, Case, "FiberStage")
            if st.activation_age is not None:
                sd["activation_age"] = st.activation_age
            raw_stages.append(sd)
        cid = None if case is None else m._ref(case, Case, "fiber_frame")
        out = m._call(m._raw.fiber_frame, secs, case=cid, load_steps=load_steps, corotational=corotational,
                      control=ctrl, stages=raw_stages)
        trace = [(float(a), float(b)) for a, b in out["trace"]]
        return FiberFrame({Node(m, int(n)): R.Displacement(*v) for n, v in out["node_disp"].items()},
                          float(out["lambda"]), np.array([t[0] for t in trace]), np.array([t[1] for t in trace]),
                          np.asarray(out["time"], dtype=float), tuple(int(i) for i in out["stage_end"]),
                          {Bar(m, int(b)): np.asarray(h, dtype=float) for b, h in out["humidity"].items()})

    def continuum_nonlinear(self, case: Case, *, load_factors: Sequence[float] = (1.0,), substeps: int = 4,
                            plastic: Mapping[Material, Sequence[float]] | None = None,
                            large_displacements: bool = False, times: Sequence[float] = (),
                            frictional: Mapping[Material, P.MohrCoulombLaw | P.DruckerPragerLaw] | None = None,
                            stop_at_limit: bool = False,
                            temperature: Mapping[Node, float] | None = None) -> ContinuumNonlinear:
        """A nonlinear analysis of the continuum elements.

        Parameters
        ----------
        case : Case
            The load pattern.
        load_factors : sequence of float
            The successive factors of the case [-].
        substeps : int
            The substeps between two factors.
        plastic : mapping of Material to sequence of float or None
            Von Mises plasticity: (sigma_y [Pa], H [Pa]), or (sigma_y, H, A, n, m[, Q]) with time-hardening
            creep.
        large_displacements : bool
            True: total Lagrangian large displacements (elastic materials).
        times : sequence of float
            The times of the factors, for creep [s].
        frictional : mapping of Material to MohrCoulombLaw or DruckerPragerLaw or None
            Frictional plasticity (c [Pa], phi, psi [rad], H [Pa]).
        stop_at_limit : bool
            True: stop at the limit load instead of failing.
        temperature : mapping of Node to float or None
            Nodal temperatures [K].

        Returns
        -------
        ContinuumNonlinear
            ``steps``, ``load_factors``, ``reactions``, ``gauss`` (stresses and equivalent plastic
            strain at the Gauss points), ``iterations`` and ``limit_reached``.

        Raises
        ------
        TypeError
            A frictional law of the wrong type.
        ConvergenceError
            A step did not converge (beyond the limit load without ``stop_at_limit``).
        """
        m = self._m
        for law in (frictional or {}).values():
            if not isinstance(law, (P.MohrCoulombLaw, P.DruckerPragerLaw)):
                raise TypeError(f"continuum_nonlinear: frictional laws are keta.params.MohrCoulombLaw or "
                                f"DruckerPragerLaw, got {law!r}")
        out = m._call(m._raw.continuum_nonlinear, case=m._ref(case, Case, "continuum_nonlinear"),
                           lambdas=[float(x) for x in load_factors], substeps=substeps,
                           plastic={m._ref(k, Material, "plastic"): [float(x) for x in v]
                                    for k, v in (plastic or {}).items()},
                           large_displacements=large_displacements, times=[float(t) for t in times],
                           frictional={m._ref(k, Material, "frictional"): v._raw() for k, v in (frictional or {}).items()},
                           stop_at_limit=stop_at_limit,
                           temperature={m._ref(n, Node, "temperature"): float(v)
                                        for n, v in (temperature or {}).items()})
        elements = list(m._idset("element"))
        if len(elements) != len(out["gauss"]):  # pragma: no cover - the kernel keeps the model's order
            raise ModelError("continuum_nonlinear: the Gauss states do not match the elements")
        return ContinuumNonlinear(
            [{Node(m, int(n)): R.Displacement(*v) for n, v in st.items()} for st in out["steps"]],
            np.asarray(out["lambdas"], dtype=float),
            [{Node(m, int(n)): R.Forces(*v) for n, v in st.items()} for st in out["reactions"]],
            {Element(m, int(e)): np.asarray(gp, dtype=float).reshape(-1, 7) for e, gp in zip(elements, out["gauss"])},
            int(out["iterations"]), bool(out["limit_reached"]))

@dataclasses.dataclass(frozen=True)
class SuspensionModel:
    """A suspension assembled in the model.

    Attributes
    ----------
    form : dict
        The form finding: H, sag, nodes, segment_l0, total_l0, hanger_tension, saddle forces.
    cable_nodes : list of Node
    cables : list of Cable
        One per segment, at its unstrained length.
    hanger_bars : list of Bar
    hanger_l0 : list of float
        The unstrained length of each hanger [m].
    backstays : list of Cable
    anchor_nodes, deck_nodes : lists of Node
    deck_bars : list of Bar
    extra : dict
        The other outputs (saddle displacements and iterations on towers, corrected lengths and
        deviations of the two-stage form finding).
    """

    form: dict[str, Any]
    cable_nodes: list[Node]
    cables: list[Cable]
    hanger_bars: list[Bar]
    hanger_l0: list[float]
    backstays: list[Cable]
    anchor_nodes: list[Node]
    deck_nodes: list[Node]
    deck_bars: list[Bar]
    extra: dict[str, Any]
    _raw: dict[str, Any] = dataclasses.field(repr=False, compare=False)

@dataclasses.dataclass(frozen=True)
class SuspensionResponse:
    """The response of a suspension under one case (cable statics of the whole, not superposable).

    Attributes
    ----------
    cable_H : float
        The horizontal tension of the main cable's first segment [N].
    cable_Tmax : float
        The largest tension anywhere in the main cable [N].
    segment_H : numpy.ndarray
        The horizontal tension of each main-cable segment [N].
    hanger_tension : numpy.ndarray
        The axial force of each hanger [N], tension positive.
    deck_my_max, deck_my_min : float
        The extreme station moments My over the deck bars [N m].
    deck_dz_min, deck_dz_max : float
        The extreme vertical displacements of the deck nodes [m].
    backstay_H, backstay_Tmax : numpy.ndarray
        The horizontal and the largest tension of each backstay [N].
    """

    cable_H: float
    cable_Tmax: float
    segment_H: Array
    hanger_tension: Array
    deck_my_max: float
    deck_my_min: float
    deck_dz_min: float
    deck_dz_max: float
    backstay_H: Array
    backstay_Tmax: Array

def _suspension_response(d: Mapping[str, Any]) -> SuspensionResponse:
    def a(k: str) -> Array:
        return np.asarray(d[k], dtype=float)

    return SuspensionResponse(float(d["cable_H"]), float(d["cable_Tmax"]), a("segment_H"), a("hanger_tension"),
                              float(d["deck_my_max"]), float(d["deck_my_min"]), float(d["deck_dz_min"]),
                              float(d["deck_dz_max"]), a("backstay_H"), a("backstay_Tmax"))

@dataclasses.dataclass(frozen=True)
class SuspensionLive:
    """The effect of a live load on a suspension: the dead and the total states, and their differences.

    Attributes
    ----------
    dead, total : SuspensionResponse
        The dead case alone, and the dead and live loads in one case.
    hanger_delta : numpy.ndarray
        total - dead for each hanger's force [N].
    cable_H_delta : float
        total - dead for the cable's horizontal tension [N].
    deck_my_max_delta, deck_my_min_delta : float
        total - dead for the extreme deck moments [N m].
    """

    dead: SuspensionResponse
    total: SuspensionResponse
    hanger_delta: Array
    cable_H_delta: float
    deck_my_max_delta: float
    deck_my_min_delta: float

def _suspension_args(m: Model, spec: P.Suspension) -> tuple[list[Any], dict[str, Any]]:
    if not isinstance(spec, P.Suspension):
        raise TypeError(f"suspension: a keta.params.Suspension is expected, got {spec!r}")
    args = [g.triple("Suspension", "left", spec.left), g.triple("Suspension", "right", spec.right),
            [float(x) for x in spec.hanger_x], [float(x) for x in spec.hanger_load],
            [m._ref(n, Node, "Suspension hanger_deck_nodes") for n in spec.hanger_deck_nodes]]
    kw: dict[str, Any] = {
        "cable_material": m._ref(spec.cable_material, Material, "Suspension cable_material"),
        "cable_section": m._ref(spec.cable_section, Section, "Suspension cable_section"),
        "hanger_material": m._ref(spec.hanger_material, Material, "Suspension hanger_material"),
        "hanger_section": m._ref(spec.hanger_section, Section, "Suspension hanger_section"),
        "target_sag": spec.target_sag, "target_h": spec.target_h,
        "hanger_kind": "frame" if spec.hanger_kind == "beam" else spec.hanger_kind,
        "deck_bars": [m._ref(b, Bar, "Suspension deck_bars") for b in spec.deck_bars],
        "hanger_deck": [tuple(map(float, p)) for p in spec.hanger_deck], "hanger_weight": spec.hanger_weight}
    for side in ("left_node", "right_node"):
        v = getattr(spec, side)
        kw[side] = 0 if v is None else m._ref(v, Node, f"Suspension {side}")
    for side in ("back_left", "back_right"):
        bs = getattr(spec, side)
        if bs is not None:
            kw[side] = {"anchor": g.triple("Backstay", "anchor", bs.anchor), "regime": bs.regime,
                        "back_h": bs.back_h,
                        "anchor_node": 0 if bs.anchor_node is None else m._ref(bs.anchor_node, Node, "Backstay")}
    return args, kw

def _suspension_model(m: Model, d: Mapping[str, Any]) -> SuspensionModel:
    known = ("form", "cable_nodes", "cables", "hanger_bars", "hanger_l0", "backstays", "anchor_nodes", "deck_nodes",
             "deck_bars")
    m._invalidate()
    return SuspensionModel(dict(d["form"]), [Node(m, int(i)) for i in d["cable_nodes"]],
                           [Cable(m, int(i)) for i in d["cables"]], [Bar(m, int(i)) for i in d["hanger_bars"]],
                           [float(x) for x in d["hanger_l0"]], [Cable(m, int(i)) for i in d["backstays"]],
                           [Node(m, int(i)) for i in d.get("anchor_nodes", [])],
                           [Node(m, int(i)) for i in d.get("deck_nodes", [])],
                           [Bar(m, int(i)) for i in d.get("deck_bars", [])],
                           {k: v for k, v in d.items() if k not in known}, dict(d))

class SuspensionFamily(_Family):
    """Suspension bridges: assembly, form finding, responses (``m.suspension``)."""

    __slots__ = ()

    def build(self, spec: P.Suspension, *, hanger_fit_case: Case | None = None) -> SuspensionModel:
        """Form-find a main cable and assemble it with its hangers in the model.

        Parameters
        ----------
        spec : keta.params.Suspension
            The suspension: anchors or tower tops, sag, hangers, deck, cable rigidity and weight.
        hanger_fit_case : Case or None
            A case that receives the lack of fit of the hangers, so that the deck hangs at its drawn
            level.

        Returns
        -------
        SuspensionModel
            The form (the cable's profile and tensions) and the entities added: cable nodes, cables,
            hanger bars, backstays, anchors, deck nodes and bars.

        Raises
        ------
        TypeError
            ``spec`` is not a keta.params.Suspension.
        ConvergenceError
            The form finding did not converge.

        Notes
        -----
        Solve the assembled model with ``m.cables.static``.
        """
        m = self._m
        args, kw = _suspension_args(m, spec)
        kw["fix_saddles"] = spec.fix_saddles
        kw["hanger_fit_case"] = 0 if hanger_fit_case is None else m._ref(hanger_fit_case, Case, "hanger_fit_case")
        return _suspension_model(m, m._call(m._raw.build_suspension, *args, **kw))

    def build_on_towers(self, spec: P.Suspension, case: Case, *, saddle_tol: float = 1e-8,
                        max_iterations: int = 40) -> SuspensionModel:
        """A suspension on flexible towers: the cable form-found with its saddles where the towers stand
        under a permanent case.

        Parameters
        ----------
        spec : keta.params.Suspension
            The suspension: anchors or tower tops, sag, hangers, deck, cable rigidity and weight.
        case : Case
            The permanent case.
        saddle_tol : float
            The tolerance on the saddle positions [m].
        max_iterations : int
            The iteration cap.

        Returns
        -------
        SuspensionModel
            The form and the entities added.

        Raises
        ------
        TypeError
            ``spec`` is not a keta.params.Suspension.
        ConvergenceError
            The saddles did not settle.
        """
        m = self._m
        args, kw = _suspension_args(m, spec)
        return _suspension_model(m, m._call(m._raw.build_suspension_on_towers, m._ref(case, Case, "build_on_towers"),
                                            *args, saddle_tol=saddle_tol, max_iterations=max_iterations, **kw))

    def solve_uelm(self, spec: P.Suspension, case: Case, *, tol: float = 1e-9, max_iterations: int = 50) -> SuspensionModel:
        """The two-stage form finding of a suspension.

        Parameters
        ----------
        spec : keta.params.Suspension
            The suspension: anchors or tower tops, sag, hangers, deck, cable rigidity and weight.
        case : Case
            The permanent case of stage 2.
        tol : float
            The tolerance on the hanger nodes' return to the stage-1 profile [m].
        max_iterations : int
            The iteration cap.

        Returns
        -------
        SuspensionModel
            The form and the entities added, with the corrected unstrained lengths.

        Raises
        ------
        ModelError
            A spec with backstays or inclined hangers (straight hangers only).
        ConvergenceError
            The unstrained lengths did not converge.

        Notes
        -----
        Stage 1 form-finds and assembles the cable; stage 2 solves ``case`` on the whole and corrects the
        unstrained lengths until every hanger node is back on the stage-1 profile.
        """
        m = self._m
        if spec.back_left is not None or spec.back_right is not None or spec.hanger_deck:
            raise ModelError("solve_uelm: the two-stage form finding takes no backstays and straight hangers only")
        args, kw = _suspension_args(m, spec)
        kw.pop("hanger_deck", None)
        kw["fix_saddles"] = spec.fix_saddles
        return _suspension_model(m, m._call(m._raw.solve_uelm, m._ref(case, Case, "solve_uelm"), *args, tol=tol,
                                            max_iterations=max_iterations, **kw))

    def response(self, suspension: SuspensionModel, case: Case) -> SuspensionResponse:
        """The response of a suspension under a case, by the cable statics of the whole.

        Parameters
        ----------
        suspension : SuspensionModel
            The suspension built by ``build``, ``build_on_towers`` or ``solve_uelm``.
        case : Case
            The loading.

        Returns
        -------
        SuspensionResponse
            ``cable_H``, ``cable_Tmax`` [N], ``segment_H``, ``hanger_tension`` [N], ``deck_my_max`` /
            ``deck_my_min`` [N m], ``deck_dz_min`` / ``deck_dz_max`` [m], backstay terms.

        Raises
        ------
        IdKindError
            ``case`` of the wrong kind.
        ConvergenceError
            The cable statics did not converge.
        """
        m = self._m
        return _suspension_response(m._call(m._raw.suspension_response, suspension._raw,
                                            m._ref(case, Case, "suspension.response")))

    def live_response(self, suspension: SuspensionModel, dead_case: Case, live_case: Case) -> SuspensionLive:
        """The effect of a live load on a suspension: dead, total and their difference.

        Parameters
        ----------
        suspension : SuspensionModel
            The suspension.
        dead_case : Case
            The dead load.
        live_case : Case
            The live load, added to the dead one.

        Returns
        -------
        SuspensionLive
            ``dead``, ``total`` (two SuspensionResponse) and the deltas of the hanger tensions, the cable
            H and the deck moments.

        Raises
        ------
        IdKindError
            A case of the wrong kind.
        ConvergenceError
            The cable statics did not converge.

        Notes
        -----
        The cables do not superpose: the live effect is total minus dead, both solved in full.
        """
        m = self._m
        d = m._call(m._raw.suspension_live_response, suspension._raw, m._ref(dead_case, Case, "dead_case"),
                    m._ref(live_case, Case, "live_case"))
        return SuspensionLive(_suspension_response(d["dead"]), _suspension_response(d["total"]),
                              np.asarray(d["hanger_delta"], dtype=float), float(d["cable_H_delta"]),
                              float(d["deck_my_max_delta"]), float(d["deck_my_min_delta"]))

for _family in (Stability, Dynamics, Construction, Influence, Wind, Fire, SoilFamily, MaterialNonlinear,
                SuspensionFamily):
    g.checked_class(_family)
