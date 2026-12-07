"""Road traffic loads: EN 1991-2 (load models LM1 to LM4, fatigue FLM1 to FLM4, Annex A
special vehicles) and the Fascicule 61 titre II; transverse distribution.

A vehicle is a ``keta.params.Convoy`` (axles and distributed segments) for
the extremes on an influence line (``keta.results.InfluenceLine``), or a
wheel set [(dx, dy, P)] for an influence surface.
"""

from __future__ import annotations

from collections.abc import Sequence
from typing import Any

from keta._enums import AdjustmentClass, coerce
from keta._guard import keywords
from keta._norms import call
from keta.params import Convoy
from keta.results import Extremes, InfluenceLine

__all__ = ["lm1_tandem", "lm1_udl", "lm1_lane_extreme", "lm2_axle", "lm2_wheels", "lm4_crowd", "lane_division",
           "annex_a_vehicle", "flm1_tandem", "flm1_udl", "flm2_lorry", "flm3_vehicle", "flm3_double", "flm4_lorry",
           "flm4_share", "fasc61_a_of_l", "fasc61_a1", "fasc61_a2", "fasc61_a_lane_load", "fasc61_bc", "fasc61_bt",
           "fasc61_mc120", "fasc61_delta", "courbon_coefficients"]

def _convoy(d: Any) -> Convoy:
    return Convoy(tuple((float(a), float(p)) for a, p in d["axles"]),
                  tuple((float(s[0]), float(s[1]), float(s[2])) for s in d["segments"]))

def _wheels(w: Any) -> list[tuple[float, float, float]]:
    return [(float(a), float(b), float(c)) for a, b, c in w]

@keywords
def lm1_tandem(rank: int, *, factors: AdjustmentClass | str = AdjustmentClass.CLASS1) -> Convoy:
    """The tandem system of Load Model 1 for a lane.

    Parameters
    ----------
    rank : int
        The lane's rank (1, 2, 3; 4 and over carry no tandem).
    factors : keta.kinds.AdjustmentClass or str
        The adjustment factors alpha_Q (French annex classes ``CLASS1``, ``CLASS2``).

    Returns
    -------
    keta.params.Convoy
        Two axles 1.2 m apart, alpha_Q Q_k each.

    References
    ----------
    EN 1991-2:2003, 4.3.2, Table 4.2; French national annex, Table 4.2.

    Examples
    --------
    >>> import keta
    >>> keta.road.lm1_tandem(1).axles      # 2 axles of 300 kN, 1.2 m apart
    ((0.0, 300000.0), (1.2, 300000.0))
    >>> keta.road.lm1_tandem(1, factors="class2").axles[0][1], 0.9 * 300e3
    (270000.0, 270000.0)
    """
    return _convoy(call("lm1_tandem", rank, factors=coerce(AdjustmentClass, factors, "lm1_tandem factors").value))

@keywords
def lm1_udl(rank: int, lane_width: float, *, factors: AdjustmentClass | str = AdjustmentClass.CLASS1) -> float:
    """The uniformly distributed load of Load Model 1 on a lane.

    Parameters
    ----------
    rank : int
        The lane's rank.
    lane_width : float
        Its width [m].
    factors : keta.kinds.AdjustmentClass or str
        The adjustment factors alpha_q.

    Returns
    -------
    float
        alpha_q q_k w [N/m]: q_k = 9 kN/m^2 on lane 1, 2.5 kN/m^2 elsewhere.

    References
    ----------
    EN 1991-2:2003, 4.3.2, Table 4.2.

    Examples
    --------
    >>> import keta
    >>> from keta.units import kN_m
    >>> keta.road.lm1_udl(1, 3.0) / kN_m, keta.road.lm1_udl(2, 3.0) / kN_m
    (27.0, 7.5)
    >>> round(keta.road.lm1_udl(1, 3.0, factors="class2") / kN_m, 9), 0.7 * 9 * 3.0
    (18.9, 18.9)
    """
    return float(call("lm1_udl", rank, lane_width, factors=coerce(AdjustmentClass, factors, "lm1_udl factors").value))

@keywords
def lm1_lane_extreme(line: InfluenceLine, rank: int, *, lane_width: float,
                     factors: AdjustmentClass | str = AdjustmentClass.CLASS1, steps: int = 500) -> Extremes:
    """The extremes of LM1 in one lane on an influence line: its tandem slid along the line and its UDL
    on the zones of the sign.

    Parameters
    ----------
    line : keta.results.InfluenceLine
    rank : int
        The lane's rank.
    lane_width : float
        [m].
    factors : keta.kinds.AdjustmentClass or str
    steps : int
        The positions of the tandem along the line.

    Returns
    -------
    keta.results.Extremes

    References
    ----------
    EN 1991-2:2003, 4.3.2.

    Examples
    --------
    >>> import keta
    >>> il = keta.results.InfluenceLine.from_samples([0.0, 5.0, 10.0], [0.0, 2.5, 0.0])   # M at mid-span
    >>> e = keta.road.lm1_lane_extreme(il, 1, lane_width=3.0)
    >>> # the tandem centred on the peak: 300 kN x (2.5 + 2 x 2.2) / 2 ... plus the UDL 27 kN/m x 12.5
    >>> round(e.max / 1e3, 3), round((300 * (2.5 - 0.6 / 2) * 2 + 27 * 12.5), 3)
    (1657.5, 1657.5)
    """
    if not isinstance(line, InfluenceLine):
        raise TypeError(f"lm1_lane_extreme: a keta.results.InfluenceLine is expected, got {line!r}")
    a, b, ra, rb = call("lm1_lane_extreme", line._raw, rank, lane_width,
                        factors=coerce(AdjustmentClass, factors, "lm1_lane_extreme factors").value, steps=steps)
    return Extremes(float(a), float(b), ra, rb)

@keywords
def lm2_axle(*, beta_q: float = 1.0, french_na: bool = False) -> Convoy:
    """The single axle of Load Model 2.

    Parameters
    ----------
    beta_q : float
        The adjustment factor beta_Q.
    french_na : bool
        The French national annex (beta_Q = 0.8 for class 1).

    Returns
    -------
    keta.params.Convoy
        One axle of beta_Q x 400 kN.

    References
    ----------
    EN 1991-2:2003, 4.3.3; French national annex.

    Examples
    --------
    >>> import keta
    >>> keta.road.lm2_axle().axles, keta.road.lm2_axle(french_na=True).axles
    (((0.0, 400000.0),), ((0.0, 320000.0),))
    """
    return _convoy(call("lm2_axle", beta_q=beta_q, french_na=french_na))

@keywords
def lm2_wheels(*, beta_q: float = 1.0) -> list[tuple[float, float, float]]:
    """The two wheels of Load Model 2 for an influence surface.

    Parameters
    ----------
    beta_q : float
        The adjustment factor beta_Q.

    Returns
    -------
    list of (dx, dy, P)
        beta_Q x 200 kN on each wheel, 2.00 m apart [m, m, N].

    References
    ----------
    EN 1991-2:2003, 4.3.3, Figure 4.3.

    Examples
    --------
    >>> import keta
    >>> keta.road.lm2_wheels()
    [(0.0, -1.0, 200000.0), (0.0, 1.0, 200000.0)]
    """
    return _wheels(call("lm2_wheels", beta_q=beta_q))

@keywords
def lm4_crowd(lane_width: float) -> float:
    """The crowd loading of Load Model 4 on a lane.

    Parameters
    ----------
    lane_width : float
        [m].

    Returns
    -------
    float
        5 kN/m^2 x w [N/m].

    References
    ----------
    EN 1991-2:2003, 4.3.5.

    Examples
    --------
    >>> import keta
    >>> from keta.units import kN_m
    >>> keta.road.lm4_crowd(3.0) / kN_m
    15.0
    """
    return float(call("lm4_crowd", lane_width))

@keywords
def lane_division(width: float) -> tuple[int, float, float]:
    """The division of the carriageway into notional lanes.

    Parameters
    ----------
    width : float
        The carriageway width w [m].

    Returns
    -------
    (int, float, float)
        The number of lanes, their width [m], the remaining width [m].

    References
    ----------
    EN 1991-2:2003, 4.2.3, Table 4.1.

    Examples
    --------
    >>> import keta
    >>> keta.road.lane_division(10.5)           # w >= 6 m: int(w / 3) lanes of 3 m
    (3, 3.0, 1.5)
    >>> keta.road.lane_division(5.6)            # 5.4 <= w < 6 m: two lanes of w / 2
    (2, 2.8, 0.0)
    """
    n, w, rest = call("en_lane_division", width)
    return int(n), float(w), float(rest)

@keywords
def annex_a_vehicle(name: str, layout: Sequence[tuple[float, float]]) -> list[tuple[float, float, float]]:
    """An EN 1991-2 Annex A special vehicle as wheels for an influence surface.

    Parameters
    ----------
    name : str
        ``"600/150"`` ... ``"3600/240/240"``: total load [kN] / axle load [kN].
    layout : sequence of (dy, fraction)
        The transverse layout of the axle line: each wheel's offset [m] and share of the axle.

    Returns
    -------
    list of (dx, dy, P)
        The wheels [m, m, N]: axle lines 1.50 m apart (12 m between double bogies).

    References
    ----------
    EN 1991-2:2003, Annex A, Table A.1 and Figure A.1.

    Examples
    --------
    >>> import keta
    >>> w = keta.road.annex_a_vehicle("600/150", [(0.0, 0.5), (1.5, 0.5)])
    >>> len(w) // 2, sum(p for _, _, p in w) / 1e3     # 4 axles of 150 kN, 600 kN in all
    (4, 600.0)
    """
    return _wheels(call("annex_a_vehicle", name, [(float(a), float(b)) for a, b in layout]))

@keywords
def flm1_tandem(lane: int) -> Convoy:
    """The tandem of the fatigue load model 1 (0.7 alpha Q_k of LM1).

    Parameters
    ----------
    lane : int
        The lane's rank.

    Returns
    -------
    keta.params.Convoy

    References
    ----------
    EN 1991-2:2003, 4.6.2.

    Examples
    --------
    >>> import keta
    >>> keta.road.flm1_tandem(1).axles, 0.7 * 300e3
    (((0.0, 210000.0), (1.2, 210000.0)), 210000.0)
    """
    return _convoy(call("flm1_tandem", lane))

@keywords
def flm1_udl(lane: int, lane_width: float) -> float:
    """The UDL of the fatigue load model 1 (0.3 alpha q_k of LM1).

    Parameters
    ----------
    lane : int
        The lane's rank.
    lane_width : float
        [m].

    Returns
    -------
    float
        [N/m].

    References
    ----------
    EN 1991-2:2003, 4.6.2.

    Examples
    --------
    >>> import keta
    >>> round(keta.road.flm1_udl(1, 3.0), 6), round(0.3 * 9e3 * 3.0, 6), round(keta.road.flm1_udl(2, 3.0), 6)
    (8100.0, 8100.0, 2250.0)
    """
    return float(call("flm1_udl", lane, lane_width))

@keywords
def flm2_lorry(i: int) -> Convoy:
    """A frequent lorry of the fatigue load model 2 (Table 4.6).

    Parameters
    ----------
    i : int
        The lorry, 1 to 5.

    Returns
    -------
    keta.params.Convoy

    References
    ----------
    EN 1991-2:2003, 4.6.3, Table 4.6.

    Examples
    --------
    >>> import keta
    >>> keta.road.flm2_lorry(1).axles           # 90 kN and 190 kN, 4.5 m apart
    ((0.0, 90000.0), (4.5, 190000.0))
    """
    return _convoy(call("flm2_lorry", i))

@keywords
def flm3_vehicle() -> Convoy:
    """The single vehicle of the fatigue load model 3: four axles of 120 kN.

    Returns
    -------
    keta.params.Convoy

    References
    ----------
    EN 1991-2:2003, 4.6.4, Figure 4.8.

    Examples
    --------
    >>> import keta
    >>> keta.road.flm3_vehicle().axles
    ((0.0, 120000.0), (1.2, 120000.0), (7.2, 120000.0), (8.4, 120000.0))
    """
    return _convoy(call("flm3_vehicle"))

@keywords
def flm3_double(*, gap: float = 40.0) -> Convoy:
    """FLM3 followed by a second vehicle of 36 kN axles at ``gap`` (4.6.4(3)).

    Parameters
    ----------
    gap : float
        The distance between the first axles of the two vehicles [m].

    Returns
    -------
    keta.params.Convoy

    References
    ----------
    EN 1991-2:2003, 4.6.4(3).

    Examples
    --------
    >>> import keta
    >>> c = keta.road.flm3_double()
    >>> len(c.axles), c.axles[4], 0.3 * 120e3
    (8, (40.0, 36000.0), 36000.0)
    """
    return _convoy(call("flm3_double", gap=gap))

@keywords
def flm4_lorry(i: int) -> Convoy:
    """An equivalent lorry of the fatigue load model 4 (Table 4.7).

    Parameters
    ----------
    i : int
        The lorry, 1 to 5.

    Returns
    -------
    keta.params.Convoy

    References
    ----------
    EN 1991-2:2003, 4.6.5, Table 4.7.

    Examples
    --------
    >>> import keta
    >>> keta.road.flm4_lorry(1).axles
    ((0.0, 70000.0), (4.5, 130000.0))
    """
    return _convoy(call("flm4_lorry", i))

@keywords
def flm4_share(i: int, traffic: str) -> float:
    """The share of an FLM4 lorry in a traffic type.

    Parameters
    ----------
    i : int
        The lorry, 1 to 5.
    traffic : {'long', 'medium', 'local'}
        The traffic type (long distance, medium distance, local).

    Returns
    -------
    float
        The share [%].

    References
    ----------
    EN 1991-2:2003, 4.6.5, Table 4.7.

    Examples
    --------
    >>> import keta
    >>> keta.road.flm4_share(1, "long"), keta.road.flm4_share(1, "medium"), keta.road.flm4_share(1, "local")
    (20.0, 40.0, 80.0)
    """
    return float(call("flm4_share", i, traffic))

@keywords
def fasc61_a_of_l(loaded_length: float) -> float:
    """The uniform road load A(l) of the Fascicule 61 titre II.

    Parameters
    ----------
    loaded_length : float
        l [m].

    Returns
    -------
    float
        A(l) = 230 + 36000 / (l + 12) kgf/m^2 [N/m^2].

    References
    ----------
    Fascicule 61 titre II (1971), art. 4.2.

    Examples
    --------
    >>> import keta
    >>> round(keta.road.fasc61_a_of_l(50.0), 1), round((230 + 36000 / (50 + 12)) * 9.80665, 1)
    (7949.7, 7949.7)
    """
    return float(call("fasc61_a_of_l", loaded_length))

@keywords
def fasc61_a1(bridge_class: int, loaded_lanes: int) -> float:
    """The coefficient a1 of the A(l) load by the bridge class and the loaded lanes.

    Parameters
    ----------
    bridge_class : int
        1, 2 or 3.
    loaded_lanes : int
        The number of loaded lanes.

    Returns
    -------
    float
        a1 [-].

    References
    ----------
    Fascicule 61 titre II (1971), art. 4.2, table of a1.

    Examples
    --------
    >>> import keta
    >>> [keta.road.fasc61_a1(1, n) for n in range(1, 6)], [keta.road.fasc61_a1(3, n) for n in (1, 2)]
    ([1.0, 1.0, 0.9, 0.75, 0.7], [0.9, 0.8])
    """
    return float(call("fasc61_a1", bridge_class, loaded_lanes))

@keywords
def fasc61_a2(bridge_class: int, lane_width: float) -> float:
    """The coefficient a2 = v0 / v of the A(l) load.

    Parameters
    ----------
    bridge_class : int
        1, 2 or 3 (v0 = 3.5, 3.0, 2.75 m).
    lane_width : float
        v [m].

    Returns
    -------
    float
        a2 [-].

    References
    ----------
    Fascicule 61 titre II (1971), art. 4.2.

    Examples
    --------
    >>> import keta
    >>> keta.road.fasc61_a2(1, 3.5), round(keta.road.fasc61_a2(1, 3.0), 12), round(3.5 / 3.0, 12)
    (1.0, 1.166666666667, 1.166666666667)
    """
    return float(call("fasc61_a2", bridge_class, lane_width))

@keywords
def fasc61_a_lane_load(loaded_length: float, bridge_class: int, lane_width: float) -> float:
    """The A(l) load of one lane: a1 a2 A(l) times the lane width.

    Parameters
    ----------
    loaded_length : float
        l [m].
    bridge_class : int
    lane_width : float
        [m].

    Returns
    -------
    float
        [N/m].

    References
    ----------
    Fascicule 61 titre II (1971), art. 4.2.

    Examples
    --------
    >>> import keta
    >>> a = keta.road.fasc61_a_of_l(50.0)
    >>> round(keta.road.fasc61_a_lane_load(50.0, 1, 3.5), 6), round(1.0 * 1.0 * a * 3.5, 6)
    (27823.996798, 27823.996798)
    """
    return float(call("fasc61_a_lane_load", loaded_length, bridge_class, lane_width))

@keywords
def fasc61_bc() -> Convoy:
    """The Bc lorry of the Fascicule 61 titre II (30 t: axles 6, 12, 12 t).

    Returns
    -------
    keta.params.Convoy
        Two lorries 4.5 m apart, axles in N (1 tf = 9806.65 N).

    References
    ----------
    Fascicule 61 titre II (1971), art. 5.2.

    Examples
    --------
    >>> import keta
    >>> c = keta.road.fasc61_bc()
    >>> [round(p / 9806.65, 6) for _, p in c.axles]
    [6.0, 12.0, 12.0, 6.0, 12.0, 12.0]
    """
    return _convoy(call("fasc61_bc"))

@keywords
def fasc61_bt() -> Convoy:
    """The Bt tandem of the Fascicule 61 titre II: two axles of 16 t, 1.35 m apart.

    Returns
    -------
    keta.params.Convoy

    References
    ----------
    Fascicule 61 titre II (1971), art. 5.4.

    Examples
    --------
    >>> import keta
    >>> [(x, round(p / 9806.65, 6)) for x, p in keta.road.fasc61_bt().axles]
    [(0.0, 16.0), (1.35, 16.0)]
    """
    return _convoy(call("fasc61_bt"))

@keywords
def fasc61_mc120() -> Convoy:
    """The Mc120 tracked military vehicle: 110 t over 6.10 m.

    Returns
    -------
    keta.params.Convoy
        One segment (start, length, total load).

    References
    ----------
    Fascicule 61 titre II (1971), art. 9.

    Examples
    --------
    >>> import keta
    >>> (s0, length, total), = keta.road.fasc61_mc120().segments
    >>> s0, length, round(total / 9806.65, 6)
    (0.0, 6.1, 110.0)
    """
    return _convoy(call("fasc61_mc120"))

@keywords
def fasc61_delta(element_length: float, *, permanent_load: float, max_axle_load: float) -> float:
    """The dynamic amplification delta of the B loads.

    Parameters
    ----------
    element_length : float
        L [m].
    permanent_load : float
        G, the permanent load of the element [N].
    max_axle_load : float
        S, the largest B load that can be placed on it [N].

    Returns
    -------
    float
        delta = 1 + 0.4 / (1 + 0.2 L) + 0.6 / (1 + 4 G / S) [-].

    References
    ----------
    Fascicule 61 titre II (1971), art. 5.5.

    Examples
    --------
    >>> import keta
    >>> d = keta.road.fasc61_delta(20.0, permanent_load=2e6, max_axle_load=5e5)
    >>> round(d, 12), round(1 + 0.4 / (1 + 0.2 * 20) + 0.6 / (1 + 4 * 2e6 / 5e5), 12)
    (1.115294117647, 1.115294117647)
    """
    return float(call("fasc61_delta", element_length, permanent_load, max_axle_load))

@keywords
def courbon_coefficients(girder_y: Sequence[float], *, y: float, weights: Sequence[float] = ()) -> list[float]:
    """Courbon's transverse distribution: the share of a unit load at y on each girder.

    Parameters
    ----------
    girder_y : sequence of float
        The transverse positions of the girders [m].
    y : float
        The position of the load [m].
    weights : sequence of float
        The relative stiffnesses of the girders (empty: equal).

    Returns
    -------
    list of float
        r_i = I_i / sum I + e I_i y_i / sum I y^2 (y about the centroid of the girders).

    References
    ----------
    J. Courbon, *Calcul des ponts à poutres multiples solidarisées par des entretoises*, Annales des Ponts
    et Chaussées (1940).

    Examples
    --------
    >>> import keta
    >>> [round(r, 12) for r in keta.road.courbon_coefficients([0, 2, 4, 6], y=1.0)]
    [0.55, 0.35, 0.15, -0.05]
    >>> [round(0.25 + (1 - 3) * (yi - 3) / 20, 12) for yi in (0, 2, 4, 6)]   # e = -2, sum y^2 = 20
    [0.55, 0.35, 0.15, -0.05]
    """
    return [float(x) for x in call("courbon_coefficients", [float(v) for v in girder_y],
                                   weights=[float(w) for w in weights], y=y)]
