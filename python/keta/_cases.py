"""The load case entity and its loads (SPEC_API_PYTHON_2.md § 5.3).

A case is created by ``m.cases.add(name, kind=...)``; its methods are the
model's load commands for that case (the case keeps no data of its own).
Abscissae along a bar are relative (``at``, ``x1``, ``x2`` in [0, 1]) or in
metres from the bar's origin (``at_m``, ``x1_m``, ``x2_m``), never both.
"""

from __future__ import annotations

from collections.abc import Iterable, Mapping, Sequence
from typing import TYPE_CHECKING, Any

from keta import _guard as g
from keta._entities import Bar, Element, Entity, Node, ShellTendon, Tendon, case_kind
from keta._enums import AreaLoadMode, CaseKind, Frame, SurfaceFrame, coerce
from keta.errors import ModelError

if TYPE_CHECKING:
    from keta._model import Model

__all__ = ["Case"]

Bars = Bar | Iterable[Bar]
Vec3 = tuple[float, float, float]

def _range(where: str, x1: float | None, x2: float | None, x1_m: float | None,
           x2_m: float | None) -> tuple[float | None, float | None, bool]:
    """(x1, x2, absolute) of a loaded range given relative or in metres."""
    rel = x1 is not None or x2 is not None
    met = x1_m is not None or x2_m is not None
    if rel and met:
        raise ModelError(f"{where}: give the range relative (x1, x2) or in metres (x1_m, x2_m), not both")
    if met:
        return (None if x1_m is None else g.number(where, "x1_m", x1_m),
                None if x2_m is None else g.number(where, "x2_m", x2_m), True)
    return (None if x1 is None else g.number(where, "x1", x1), None if x2 is None else g.number(where, "x2", x2),
            False)

def _at(where: str, at: float | None, at_m: float | None) -> tuple[float, bool]:
    if (at is None) == (at_m is None):
        raise ModelError(f"{where}: give the abscissa relative (at=, in [0, 1]) or in metres (at_m=), one of them")
    return (g.number(where, "at", at), False) if at is not None else (g.number(where, "at_m", at_m), True)

class Case(Entity):
    """A load case: a named set of loads of one nature (``kind``).

    Created by ``m.cases.add``. Its methods add loads to it; every force is in
    N, every line load in N/m, every moment in N m, global axes unless
    ``frame=`` says otherwise.
    """

    __slots__ = ()
    _sort = "case"

    @property
    def name(self) -> str:
        """Its name."""
        return str(self._m._raw._case(self.id)[0])

    @property
    def kind(self) -> CaseKind:
        """The nature of its action (``CaseKind.PERMANENT``, ``VARIABLE`` ...)."""
        return case_kind(self._m, self.id)

    @property
    def n_loads(self) -> int:
        """The number of loads it holds."""
        return int(self._m._raw._case(self.id)[1])

    def __repr__(self) -> str:
        return f"Case({self.id}, {self.name!r}, {self.kind.value})"

    def _bars(self, bars: Bars, where: str) -> list[int]:
        return self._m._refs(bars, Bar, where)

    def _raw(self) -> Any:
        self._m._ref(self, Case, "load")
        return self._m._raw

    def point(self, node: Node, *, fx: float = 0.0, fy: float = 0.0, fz: float = 0.0, mx: float = 0.0,
              my: float = 0.0, mz: float = 0.0) -> None:
        """A concentrated force and couple on a node, global axes.

        Parameters
        ----------
        node : Node
            The loaded node.
        fx, fy, fz : float
            Force components along global X, Y, Z [N].
        mx, my, mz : float
            Couple components about global X, Y, Z [N m] (right-hand rule).

        Raises
        ------
        IdKindError
            ``node`` is not a Node of this model's lineage (an int: write ``m.nodes[i]``).
        ModelError
            At the analysis, a component that is not a finite number.
        TypeError
            An unknown keyword (``Fz`` for ``fz``): the closest one is named.

        Notes
        -----
        Loads add up: two calls on the same node give the sum.

        Examples
        --------
        A cantilever of length L under a tip force P: tip deflection P L^3 / 3 EI (shear-rigid section).

        >>> import keta
        >>> m = keta.Model()
        >>> a, b = m.nodes.add(0, 0, 0), m.nodes.add(4, 0, 0)
        >>> sec = m.sections.props(A=0.08, Iy=1e-3, Iz=1e-3, J=1e-3)
        >>> bar = m.bars.add(a, b, section=sec, material=m.materials.add(E=30e9, nu=0.2))
        >>> m.supports.fix(a)
        Support(node=1, blocked='dx dy dz rx ry rz')
        >>> P = m.cases.add("P")
        >>> P.point(b, fz=-10e3)
        >>> round(m.analyze()[P].displacement(b).uz, 9), round(-10e3 * 4**3 / (3 * 30e9 * 1e-3), 9)
        (-0.007111111, -0.007111111)
        """
        raw = self._raw()
        n = self._m._ref(node, Node, "point")
        self._m._call(raw.add_point_load, n, fx=fx, fy=fy, fz=fz, mx=mx, my=my, mz=mz, case=self.id)

    def udl(self, bars: Bars, *, wx: float = 0.0, wy: float = 0.0, wz: float = 0.0, mx: float = 0.0,
            my: float = 0.0, mz: float = 0.0, frame: Frame | str = Frame.GLOBAL, x1: float | None = None,
            x2: float | None = None, x1_m: float | None = None, x2_m: float | None = None) -> None:
        """A uniform line load and distributed couple on one bar or a sequence of bars.

        Parameters
        ----------
        bars : Bar or iterable of Bar
            The loaded bars (each one receives the whole load).
        wx, wy, wz : float
            Line load components [N/m], in the axes of ``frame``.
        mx, my, mz : float
            Distributed couple components [N m/m], in the axes of ``frame``.
        frame : Frame or str
            ``"global"`` (global axes, per unit length of the bar), ``"local"`` (bar axes x, y, z) or
            ``"projected"`` (global axes, per unit of horizontal projection).
        x1, x2 : float or None
            The loaded range, relative to the bar length [-] (None: the bar's ends).
        x1_m, x2_m : float or None
            The loaded range in metres from the bar's origin [m] (instead of ``x1``, ``x2``).

        Raises
        ------
        IdKindError
            ``bars`` holds something other than a Bar of this model's lineage (an int: write ``m.bars[i]``).
        ModelError
            A bound of the range that is not a finite number, or the range given both relative and in
            metres; at the analysis, an intensity that is not a finite number.
        TypeError
            An unknown keyword: the closest one is named.

        Notes
        -----
        A projected load on an inclined bar of slope angle a is the global load times cos a.

        Examples
        --------
        A simply supported beam under q: mid-span moment q L^2 / 8 (My < 0 sagging, z up).

        >>> import keta
        >>> m = keta.Model()
        >>> line = m.bars.line((0, 0, 0), (8, 0, 0), n=2, section=m.sections.rect(0.3, 0.6),
        ...                    material=m.materials.concrete())
        >>> m.supports.add(line.nodes[0], block="dx dy dz rx")
        Support(node=1, blocked='dx dy dz rx')
        >>> m.supports.add(line.nodes[-1], block="dy dz")
        Support(node=3, blocked='dy dz')
        >>> q = m.cases.add("q")
        >>> q.udl(line.bars, wz=-20e3)
        >>> round(m.analyze()[q].forces(line.bars[0]).at(xi=1.0).My), round(-20e3 * 8**2 / 8)
        (-160000, -160000)
        """
        raw = self._raw()
        f = coerce(Frame, frame, "udl frame").value
        a, b, absolute = _range("udl", x1, x2, x1_m, x2_m)
        for bid in self._bars(bars, "udl"):
            self._m._call(raw.add_udl, bid, wx=wx, wy=wy, wz=wz, case=self.id, frame=f, mx=mx, my=my, mz=mz,
                          x1=a, x2=b, absolute=absolute)

    def linear(self, bars: Bars, *, w1: Vec3, w2: Vec3, m1: Vec3 | None = None, m2: Vec3 | None = None,
               frame: Frame | str = Frame.GLOBAL, x1: float | None = None, x2: float | None = None,
               x1_m: float | None = None, x2_m: float | None = None) -> None:
        """A line load ramping linearly from ``w1`` to ``w2`` over a range of each bar.

        Parameters
        ----------
        bars : Bar or iterable of Bar
            The loaded bars.
        w1, w2 : tuple of 3 float
            The load (wx, wy, wz) at the start and at the end of the range [N/m].
        m1, m2 : tuple of 3 float or None
            Distributed couples (mx, my, mz) at the two ends of the range [N m/m] (None: none).
        frame : Frame or str
            ``"global"``, ``"local"`` or ``"projected"`` (as for ``udl``).
        x1, x2 : float or None
            The loaded range, relative [-] (None: the bar's ends).
        x1_m, x2_m : float or None
            The loaded range in metres from the bar's origin [m].

        Raises
        ------
        IdKindError
            ``bars`` holds something other than a Bar of this model's lineage (an int: write ``m.bars[i]``).
        ModelError
            A value that is not a finite number, or the range given both relative and in metres.

        Examples
        --------
        A triangular load from 0 to w on a simply supported span: reactions w L / 6 and w L / 3.

        >>> import keta
        >>> m = keta.Model()
        >>> a, b = m.nodes.add(0, 0, 0), m.nodes.add(6, 0, 0)
        >>> bar = m.bars.add(a, b, section=m.sections.rect(0.3, 0.6), material=m.materials.concrete())
        >>> m.supports.add(a, block="dx dy dz rx")
        Support(node=1, blocked='dx dy dz rx')
        >>> m.supports.add(b, block="dy dz")
        Support(node=2, blocked='dy dz')
        >>> c = m.cases.add("tri")
        >>> c.linear(bar, w1=(0, 0, 0), w2=(0, 0, -12e3))
        >>> R = m.analyze()[c].reactions
        >>> round(R[a].fz), round(R[b].fz)
        (12000, 24000)
        """
        raw = self._raw()
        f = coerce(Frame, frame, "linear frame").value
        a, b, absolute = _range("linear", x1, x2, x1_m, x2_m)
        for bid in self._bars(bars, "linear"):
            lo, hi = self._ends(bid, a, b, absolute)
            self._m._call(raw.add_linear_load, bid, g.triple("linear", "w1", w1), g.triple("linear", "w2", w2),
                          x1=lo, x2=hi, case=self.id, frame=f,
                          m1=None if m1 is None else g.triple("linear", "m1", m1),
                          m2=None if m2 is None else g.triple("linear", "m2", m2), absolute=absolute)

    def parabolic(self, bars: Bars, *, w1: Vec3, wmid: Vec3, w2: Vec3, frame: Frame | str = Frame.GLOBAL,
                  x1: float | None = None, x2: float | None = None, x1_m: float | None = None,
                  x2_m: float | None = None) -> None:
        """A line load along the parabola through ``w1`` (start), ``wmid`` (mid-range) and ``w2`` (end).

        Parameters
        ----------
        bars : Bar or iterable of Bar
            The loaded bars.
        w1, wmid, w2 : tuple of 3 float
            The load (wx, wy, wz) at the start, the middle and the end of the range [N/m].
        frame : Frame or str
            ``"global"``, ``"local"`` or ``"projected"`` (as for ``udl``).
        x1, x2 : float or None
            The loaded range, relative [-] (None: the bar's ends).
        x1_m, x2_m : float or None
            The loaded range in metres from the bar's origin [m].

        Raises
        ------
        IdKindError
            ``bars`` holds something other than a Bar of this model's lineage (an int: write ``m.bars[i]``).
        ModelError
            A value that is not a finite number, or the range given both relative and in metres.

        Notes
        -----
        The resultant of the parabola over a range of length a is a (w1 + 4 wmid + w2) / 6 (Simpson).
        """
        raw = self._raw()
        f = coerce(Frame, frame, "parabolic frame").value
        a, b, absolute = _range("parabolic", x1, x2, x1_m, x2_m)
        for bid in self._bars(bars, "parabolic"):
            lo, hi = self._ends(bid, a, b, absolute)
            self._m._call(raw.add_parabolic_load, bid, g.triple("parabolic", "w1", w1),
                          g.triple("parabolic", "wmid", wmid), g.triple("parabolic", "w2", w2), x1=lo, x2=hi,
                          case=self.id, frame=f, absolute=absolute)

    def _ends(self, bid: int, a: float | None, b: float | None, absolute: bool) -> tuple[float, float]:
        if absolute:
            length = Bar(self._m, bid).length
            return (0.0 if a is None else a), (length if b is None else b)
        return (0.0 if a is None else a), (1.0 if b is None else b)

    def bar_point(self, bar: Bar, *, at: float | None = None, at_m: float | None = None, fx: float = 0.0,
                  fy: float = 0.0, fz: float = 0.0, mx: float = 0.0, my: float = 0.0, mz: float = 0.0,
                  frame: Frame | str = Frame.GLOBAL) -> None:
        """A concentrated force and couple on a bar, between its nodes.

        Parameters
        ----------
        bar : Bar
            The loaded bar.
        at : float or None
            The abscissa relative to the bar length [-], in [0, 1].
        at_m : float or None
            The abscissa in metres from the bar's origin [m] (give ``at`` or ``at_m``).
        fx, fy, fz : float
            Force components [N], in the axes of ``frame``.
        mx, my, mz : float
            Couple components [N m], in the axes of ``frame``.
        frame : Frame or str
            ``"global"`` or ``"local"`` (bar axes).

        Raises
        ------
        IdKindError
            ``bar`` is not a Bar of this model's lineage.
        ModelError
            Neither or both of ``at`` and ``at_m``, or an abscissa that is not a finite number; at the
            analysis, a component that is not a finite number.

        Examples
        --------
        A force P at a third of a simply supported span: reactions 2P/3 and P/3.

        >>> import keta
        >>> m = keta.Model()
        >>> a, b = m.nodes.add(0, 0, 0), m.nodes.add(9, 0, 0)
        >>> bar = m.bars.add(a, b, section=m.sections.rect(0.3, 0.6), material=m.materials.concrete())
        >>> m.supports.add(a, block="dx dy dz rx")
        Support(node=1, blocked='dx dy dz rx')
        >>> m.supports.add(b, block="dy dz")
        Support(node=2, blocked='dy dz')
        >>> c = m.cases.add("P")
        >>> c.bar_point(bar, at_m=3.0, fz=-90e3)
        >>> R = m.analyze()[c].reactions
        >>> round(R[a].fz), round(R[b].fz)
        (60000, 30000)
        """
        raw = self._raw()
        x, absolute = _at("bar_point", at, at_m)
        bid = self._m._ref(bar, Bar, "bar_point")
        self._m._call(raw.add_bar_point_load, bid, x, fx=fx, fy=fy, fz=fz, case=self.id,
                      frame=coerce(Frame, frame, "bar_point frame").value, mx=mx, my=my, mz=mz, absolute=absolute)

    def thermal(self, bars: Bars, *, dt: float, gy: float = 0.0, gz: float = 0.0) -> None:
        """A uniform temperature change and linear gradients across the section of bars.

        Parameters
        ----------
        bars : Bar or iterable of Bar
            The heated bars.
        dt : float
            Uniform temperature change [K] (> 0 heating, lengthening the bar by alpha dt).
        gy, gz : float
            Temperature gradients along the section's local y and z [K/m].

        Raises
        ------
        IdKindError
            ``bars`` holds something other than a Bar of this model's lineage (an int: write ``m.bars[i]``).
        ModelError
            At the analysis, a value that is not a finite number.

        Notes
        -----
        The free strain is alpha dt (alpha: the material's expansion coefficient [1/K]); a gradient gz
        imposes the curvature -alpha gz about local y.

        Examples
        --------
        A bar free to lengthen: its end moves by alpha dt L.

        >>> import keta
        >>> m = keta.Model()
        >>> a, b = m.nodes.add(0, 0, 0), m.nodes.add(10, 0, 0)
        >>> bar = m.bars.add(a, b, section=m.sections.rect(0.3, 0.6), material=m.materials.add(E=30e9, nu=0.2, alpha=1e-5))
        >>> m.supports.fix(a)
        Support(node=1, blocked='dx dy dz rx ry rz')
        >>> T = m.cases.add("T")
        >>> T.thermal(bar, dt=30.0)
        >>> round(m.analyze()[T].displacement(b).ux, 12), round(1e-5 * 30 * 10, 12)
        (0.003, 0.003)
        """
        raw = self._raw()
        for bid in self._bars(bars, "thermal"):
            self._m._call(raw.add_thermal, bid, dt, gy=gy, gz=gz, case=self.id)

    def support_displacement(self, node: Node, *, dx: float | None = None, dy: float | None = None,
                             dz: float | None = None, rx: float | None = None, ry: float | None = None,
                             rz: float | None = None) -> None:
        """An imposed displacement or rotation of blocked DOFs of a support (a settlement).

        Parameters
        ----------
        node : Node
            The supported node.
        dx, dy, dz : float or None
            Imposed translations [m] along global X, Y, Z (None: not imposed).
        rx, ry, rz : float or None
            Imposed rotations [rad] about global X, Y, Z (None: not imposed).

        Raises
        ------
        IdKindError
            ``node`` is not a Node of this model's lineage.
        ModelError
            At the analysis, a value that is not a finite number, or an
            imposed DOF that no support blocks rigidly.

        Examples
        --------
        A beam fixed at both ends, one end settling by d: end moments 6 EI d / L^2.

        >>> import keta
        >>> m = keta.Model()
        >>> a, b = m.nodes.add(0, 0, 0), m.nodes.add(5, 0, 0)
        >>> sec = m.sections.props(A=0.1, Iy=2e-3, Iz=2e-3, J=1e-3)
        >>> bar = m.bars.add(a, b, section=sec, material=m.materials.add(E=30e9, nu=0.2))
        >>> _ = m.supports.fix(a), m.supports.fix(b)
        >>> S = m.cases.add("settlement")
        >>> S.support_displacement(b, dz=-0.01)
        >>> round(abs(m.analyze()[S].forces(bar).at(xi=0.0).My)), round(6 * 30e9 * 2e-3 * 0.01 / 5**2)
        (144000, 144000)
        """
        raw = self._raw()
        n = self._m._ref(node, Node, "support_displacement")
        self._m._call(raw.add_support_disp, n, dx=dx, dy=dy, dz=dz, rx=rx, ry=ry, rz=rz, case=self.id)

    def self_weight(self, *, factor: float = 1.0, g: Vec3 | None = None) -> None:
        """The self-weight of every bar, shell and continuum element: density times volume times the
        acceleration.

        Parameters
        ----------
        factor : float
            The multiplier of the acceleration [-].
        g : tuple of 3 float or None
            The acceleration vector [m/s^2] (None: (0, 0, -gravity) with the model's gravity).

        Raises
        ------
        ModelError
            A ``g`` that is not three finite numbers; at the analysis, a factor that is not finite.

        Notes
        -----
        ``g=(0.1 * 9.81, 0, 0)`` gives a horizontal seismic coefficient of 0.1 on the masses of the
        structure; added masses (``m.masses``) are not loaded.

        Examples
        --------
        The vertical reaction of a cantilever is rho g A L.

        >>> import keta
        >>> m = keta.Model()
        >>> a, b = m.nodes.add(0, 0, 0), m.nodes.add(6, 0, 0)
        >>> bar = m.bars.add(a, b, section=m.sections.rect(0.2, 0.5), material=m.materials.add(E=30e9, nu=0.2, rho=2500))
        >>> m.supports.fix(a)
        Support(node=1, blocked='dx dy dz rx ry rz')
        >>> G = m.cases.add("G")
        >>> G.self_weight()
        >>> round(m.analyze()[G].reactions[a].fz, 6), round(2500 * 9.80665 * 0.2 * 0.5 * 6, 6)
        (14709.975, 14709.975)
        """
        raw = self._raw()
        vec = None
        if g is not None:
            vec = _guard_triple("self_weight", "g", g)
        elif self._m._gravity != 9.80665:
            vec = (0.0, 0.0, -self._m._gravity)
        self._m._call(raw.add_self_weight, case=self.id, factor=factor, g=vec)

    def area(self, polygon: Sequence[Vec3], *, qx: float = 0.0, qy: float = 0.0, qz: float = 0.0,
             mode: AreaLoadMode | str = AreaLoadMode.TWO_WAY, span: Vec3 = (1.0, 0.0, 0.0)) -> int:
        """A uniform area load on a convex panel bounded by bars, handed to those bars.

        Parameters
        ----------
        polygon : sequence of tuple of 3 float
            The corners of the panel [m], in order.
        qx, qy, qz : float
            Area load components, global axes [N/m^2].
        mode : AreaLoadMode or str
            ``"two_way"`` (each point to its nearest edge, 45-degree lines) or ``"one_way"`` (strips
            along ``span`` to the two edges they cross).
        span : tuple of 3 float
            The direction of the strips of a one-way panel [-] (a direction, any length).

        Returns
        -------
        int
            The number of bar loads added.

        Raises
        ------
        ModelError
            A panel that is not convex or not bounded by bars, or a value that is not a finite number.

        Examples
        --------
        A 4 m x 3 m panel carrying q: the reactions sum to q times its area.

        >>> import keta
        >>> m = keta.Model()
        >>> ns = [m.nodes.add(*p) for p in ((0, 0, 0), (4, 0, 0), (4, 3, 0), (0, 3, 0))]
        >>> _ = m.bars.chain([*ns, ns[0]], section=m.sections.rect(0.3, 0.5), material=m.materials.concrete())
        >>> for n in ns:
        ...     _ = m.supports.pin(n)
        >>> q = m.cases.add("q")
        >>> q.area([n.xyz for n in ns], qz=-5e3)
        10
        >>> round(m.analyze()[q].sum_reactions().fz)
        60000
        """
        raw = self._raw()
        pts = [_guard_triple("area", "polygon", p) for p in polygon]
        return int(self._m._call(raw.add_area_load, pts, qx=qx, qy=qy, qz=qz,
                                 mode=coerce(AreaLoadMode, mode, "area mode").value,
                                 span=_guard_triple("area", "span", span), case=self.id))

    def polygon_pressure(self, polygon: Sequence[Vec3], *, qx: float = 0.0, qy: float = 0.0, qz: float = 0.0,
                         holes: Sequence[Sequence[Vec3]] = (), slab: int = 0) -> None:
        """A uniform pressure on the part of the shells inside a polygon (holes excepted).

        Parameters
        ----------
        polygon : sequence of tuple of 3 float
            The outline of the loaded region [m] (projected on the shells' plane).
        qx, qy, qz : float
            Pressure components, global axes [N/m^2].
        holes : sequence of sequence of tuple of 3 float
            Outlines of unloaded regions inside ``polygon`` [m].
        slab : int
            The label of the loaded slab (0: every shell).

        Raises
        ------
        ModelError
            A vertex that is not three finite numbers; at the analysis, a load that is not finite.

        Notes
        -----
        Each shell receives the pressure times the area of its intersection with the polygon.
        """
        raw = self._raw()
        self._m._call(raw.add_polygon_pressure, [_guard_triple("polygon_pressure", "polygon", p) for p in polygon],
                      qx=qx, qy=qy, qz=qz,
                      holes=[[_guard_triple("polygon_pressure", "holes", p) for p in h] for h in holes],
                      slab=slab, case=self.id)

    def surface_pressure(self, slab: int, *, qx: float = 0.0, qy: float = 0.0, qz: float = 0.0,
                         frame: SurfaceFrame | str = SurfaceFrame.GLOBAL) -> None:
        """A uniform pressure on every shell of a slab.

        Parameters
        ----------
        slab : int
            The label of the slab (``m.shells.add(..., slab=)``).
        qx, qy, qz : float
            Pressure components [N/m^2], in the axes of ``frame``.
        frame : SurfaceFrame or str
            ``"global"`` (global axes) or ``"local"`` (each shell's axes, z its normal).

        Raises
        ------
        ModelError
            At the analysis, a value that is not a finite number.
        """
        raw = self._raw()
        self._m._call(raw.add_surface_pressure, slab, qx=qx, qy=qy, qz=qz,
                      frame=coerce(SurfaceFrame, frame, "surface_pressure frame").value, case=self.id)

    def hydrostatic(self, *, gamma: float, surface_point: Vec3, slab: int = 0, side: float = 1.0,
                    down: Vec3 = (0.0, 0.0, -1.0)) -> None:
        """A hydrostatic pressure on the shells below a free surface: gamma times the depth.

        Parameters
        ----------
        gamma : float
            Unit weight of the fluid [N/m^3] (water: about 9.81e3).
        surface_point : tuple of 3 float
            A point of the free surface [m].
        slab : int
            The label of the loaded slab (0: every shell).
        side : float
            +1 or -1 [-]: the side of the shells the fluid pushes from, along their normal.
        down : tuple of 3 float
            The downward direction [-] (depth measured along it).

        Raises
        ------
        ModelError
            A point or a direction that is not three finite numbers; at the analysis, a ``gamma`` that
            is not a finite number >= 0.

        Notes
        -----
        Shells above the free surface are not loaded; the pressure varies linearly over each shell.
        """
        raw = self._raw()
        self._m._call(raw.add_hydrostatic, gamma, list(_guard_triple("hydrostatic", "surface_point", surface_point)),
                      slab=slab, side=side, down=list(_guard_triple("hydrostatic", "down", down)), case=self.id)

    def element_traction(self, element: Element, *, face: int, traction: Vec3) -> None:
        """A uniform traction on a face of a continuum element.

        Parameters
        ----------
        element : Element
            The loaded element.
        face : int
            The face number, from 1 (the element's face numbering).
        traction : tuple of 3 float
            The traction vector, global axes [N/m^2].

        Raises
        ------
        IdKindError
            ``element`` is not an Element of this model's lineage.
        ModelError
            A face number below 1 or beyond the element's faces, or a value that is not a finite number.
        """
        raw = self._raw()
        e = self._m._ref(element, Element, "element_traction")
        self._m._call(raw.add_continuum_traction, e, _face(face), list(_guard_triple("element_traction",
                                                                                      "traction", traction)),
                      case=self.id)

    def element_pressure(self, element: Element, *, face: int, p: float) -> None:
        """A normal pressure on a face of a continuum element.

        Parameters
        ----------
        element : Element
            The loaded element.
        face : int
            The face number, from 1.
        p : float
            The pressure [N/m^2] (> 0 pushing into the element).

        Raises
        ------
        IdKindError
            ``element`` is not an Element of this model's lineage.
        ModelError
            A face number below 1 or beyond the element's faces.
        """
        raw = self._raw()
        e = self._m._ref(element, Element, "element_pressure")
        self._m._call(raw.add_continuum_pressure, e, _face(face), p, case=self.id)

    def element_thermal(self, element: Element, *, T: Mapping[Node, float], T0: float = 0.0) -> None:  # noqa: N803
        """Nodal temperatures of a continuum element, from a reference temperature.

        Parameters
        ----------
        element : Element
            The heated element.
        T : mapping of Node to float
            The temperature of each node of the element [K or degC, as ``T0``].
        T0 : float
            The reference (stress-free) temperature [K or degC].

        Raises
        ------
        IdKindError
            ``element`` or a key of ``T`` of the wrong kind.
        ModelError
            A node of the element without its temperature.

        Notes
        -----
        The free strain is alpha (T - T0), alpha the material's expansion coefficient [1/K].
        """
        raw = self._raw()
        e = self._m._ref(element, Element, "element_thermal")
        temps = {self._m._ref(n, Node, "element_thermal"): float(t) for n, t in T.items()}
        self._m._call(raw.add_continuum_thermal, e, temps, T0=T0, case=self.id)

    def shell_prestress(self, tendon: ShellTendon, *, factor: float = 1.0) -> None:
        """The equivalent loads of a shell tendon: anchor forces, deviation forces and friction.

        Parameters
        ----------
        tendon : ShellTendon
            The tendon (``m.tendons.shell``).
        factor : float
            The multiplier of the tendon force [-].

        Raises
        ------
        IdKindError
            ``tendon`` is not a ShellTendon of this model's lineage.
        ModelError
            At the analysis, a factor that is not a finite number.
        """
        raw = self._raw()
        t = self._m._ref(tendon, ShellTendon, "shell_prestress")
        self._m._call(raw.add_shell_prestress, t, factor=factor, case=self.id)

    def tendon(self, tendon: Tendon, *, fraction: float = 1.0) -> int:
        """The equivalent loads of a bar tendon after friction and draw-in.

        Parameters
        ----------
        tendon : Tendon
            The tendon (``m.tendons.add``).
        fraction : float
            The multiplier of the force after the instantaneous losses [-] (0.8: 20 % of long-term
            losses taken flat).

        Returns
        -------
        int
            The number of loads added.

        Raises
        ------
        IdKindError
            ``tendon`` is not a Tendon of this model's lineage.
        ModelError
            A fraction above 1 or not a number.

        Notes
        -----
        Without the time-dependent losses; a phased analysis (``m.construction.phased``) tensions the
        tendons itself and does not take these loads.
        """
        raw = self._raw()
        t = self._m._ref(tendon, Tendon, "tendon")
        return int(self._m._call(raw.add_tendon_loads, t, case=self.id, fraction=fraction))

    def prestrain(self, bars: Bars, *, strain: float = 0.0, ky: float = 0.0, kz: float = 0.0,
                  kx: float = 0.0) -> None:
        """A uniform imposed strain on bars: axial strain, curvatures and twist rate.

        Parameters
        ----------
        bars : Bar or iterable of Bar
            The strained bars.
        strain : float
            Axial strain [-] (> 0 lengthening).
        ky, kz : float
            Curvatures about local y and z [1/m].
        kx : float
            Twist rate [rad/m].

        Raises
        ------
        IdKindError
            ``bars`` holds something other than a Bar of this model's lineage (an int: write ``m.bars[i]``).
        ModelError
            At the analysis, a value that is not a finite number.

        Notes
        -----
        ``ky > 0`` lengthens the fibre -z (the same as a thermal gradient gz = -ky / alpha); ``kz > 0``
        lengthens the fibre +y.

        Examples
        --------
        A free bar takes its imposed strain: its end moves by strain x L.

        >>> import keta
        >>> m = keta.Model()
        >>> a, b = m.nodes.add(0, 0, 0), m.nodes.add(5, 0, 0)
        >>> bar = m.bars.add(a, b, section=m.sections.rect(0.3, 0.6), material=m.materials.concrete())
        >>> m.supports.fix(a)
        Support(node=1, blocked='dx dy dz rx ry rz')
        >>> S = m.cases.add("shrinkage")
        >>> S.prestrain(bar, strain=-3e-4)
        >>> round(m.analyze()[S].displacement(b).ux, 12)
        -0.0015
        """
        raw = self._raw()
        for bid in self._bars(bars, "prestrain"):
            self._m._call(raw.add_prestrain, bid, strain=strain, ky=ky, kz=kz, case=self.id, kx=kx)

    def prestrain_linear(self, bars: Bars, *, start: Vec3, end: Vec3, kx: tuple[float, float] = (0.0, 0.0)) -> None:
        """An imposed strain varying linearly along bars.

        Parameters
        ----------
        bars : Bar or iterable of Bar
            The strained bars.
        start, end : tuple of 3 float
            (strain [-], ky [1/m], kz [1/m]) at the origin and at the end of each bar.
        kx : tuple of 2 float
            The twist rate at the origin and at the end [rad/m].

        Raises
        ------
        IdKindError
            ``bars`` holds something other than a Bar of this model's lineage (an int: write ``m.bars[i]``).
        ModelError
            ``start`` or ``end`` not three finite numbers; at the analysis, a ``kx`` that is not finite.
        """
        raw = self._raw()
        for bid in self._bars(bars, "prestrain_linear"):
            self._m._call(raw.add_prestrain_linear, bid, _guard_triple("prestrain_linear", "start", start),
                          _guard_triple("prestrain_linear", "end", end), case=self.id,
                          kx=(float(kx[0]), float(kx[1])))

    def prestrain_parabolic(self, bars: Bars, *, start: Vec3, mid: Vec3, end: Vec3,
                            kx: Vec3 = (0.0, 0.0, 0.0)) -> None:
        """An imposed strain varying along bars as the parabola through three values.

        Parameters
        ----------
        bars : Bar or iterable of Bar
            The strained bars.
        start, mid, end : tuple of 3 float
            (strain [-], ky [1/m], kz [1/m]) at the origin, the middle and the end of each bar.
        kx : tuple of 3 float
            The twist rate at the origin, the middle and the end [rad/m].

        Raises
        ------
        IdKindError
            ``bars`` holds something other than a Bar of this model's lineage (an int: write ``m.bars[i]``).
        ModelError
            A value that is not a finite number.
        """
        raw = self._raw()
        for bid in self._bars(bars, "prestrain_parabolic"):
            self._m._call(raw.add_prestrain_parabolic, bid, _guard_triple("prestrain_parabolic", "start", start),
                          _guard_triple("prestrain_parabolic", "mid", mid),
                          _guard_triple("prestrain_parabolic", "end", end), case=self.id,
                          kx=_guard_triple("prestrain_parabolic", "kx", kx))

    def prestrain_point(self, bar: Bar, *, at: float | None = None, at_m: float | None = None, dx: float = 0.0,
                        dy: float = 0.0, dz: float = 0.0, rx: float = 0.0, ry: float = 0.0,
                        rz: float = 0.0) -> None:
        """A concentrated dislocation in a bar, local axes: a gap or a kink at one section.

        Parameters
        ----------
        bar : Bar
            The bar.
        at : float or None
            The abscissa relative to the bar length [-], in [0, 1].
        at_m : float or None
            The abscissa in metres from the bar's origin [m] (give ``at`` or ``at_m``).
        dx, dy, dz : float
            Gaps along local x, y, z [m] (dx > 0 opens the bar).
        rx, ry, rz : float
            Kinks about local x, y, z [rad].

        Raises
        ------
        IdKindError
            ``bar`` is not a Bar of this model's lineage.
        ModelError
            Neither or both of ``at`` and ``at_m``, or an abscissa that is not a finite number; at the
            analysis, a component that is not a finite number.

        Notes
        -----
        In a statically determinate structure a dislocation moves the structure without forces; in a
        hyperstatic one it induces the forces that close it (the influence line of a force by
        Mueller-Breslau).
        """
        raw = self._raw()
        x, absolute = _at("prestrain_point", at, at_m)
        bid = self._m._ref(bar, Bar, "prestrain_point")
        self._m._call(raw.add_prestrain_point, bid, x, dx=dx, ry=ry, rz=rz, dy=dy, dz=dz, rx=rx,
                      absolute=absolute, case=self.id)

    def surface_thermal(self, slab: int, *, dt: float, grad: float = 0.0) -> None:
        """A uniform temperature change and a gradient through the thickness of the shells of a slab.

        Parameters
        ----------
        slab : int
            The label of the slab.
        dt : float
            Uniform temperature change [K].
        grad : float
            Temperature gradient through the thickness, along the shells' normal [K/m].

        Raises
        ------
        ModelError
            At the analysis, a value that is not a finite number.
        """
        raw = self._raw()
        self._m._call(raw.add_surface_thermal, slab, dt, grad=grad, case=self.id)

def _guard_triple(where: str, name: str, v: Any) -> Vec3:
    return g.triple(where, name, v)

def _face(face: int) -> int:
    if isinstance(face, bool) or not isinstance(face, int) or face < 1:
        raise ModelError(f"a face is numbered from 1, got {face!r}")
    return face - 1

g.checked_class(Case)
