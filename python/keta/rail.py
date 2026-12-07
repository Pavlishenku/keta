"""Railway actions: EN 1991-2 section 6 (load models, dynamic factors, horizontal forces), the
fatigue traffic of Annex D and the track-structure interaction of UIC 774-3.

A train is a ``keta.params.Convoy`` (axles and distributed segments), for the extremes on an
influence line (``keta.results.InfluenceLine``) or the speed sweeps of ``m.dynamics.rail_speed_sweep``.
"""

from __future__ import annotations

import dataclasses
from collections.abc import Sequence
from typing import Any

from keta._enums import RailModel, Sleeper, TrafficMix, coerce
from keta._guard import MODULUS, check_units, keywords
from keta._norms import call
from keta.params import Convoy

__all__ = ["lm71", "sw0", "sw2", "hslm_b", "unloaded_train", "phi2", "phi3", "nosing", "traction", "braking",
           "centrifugal_factor", "centrifugal_force", "eccentric", "ballast_patches", "n0_lower",
           "fatigue_dynamic_factor", "annex_d_train", "annex_d_mix", "uic774",
           "EccentricLoad", "Footprint", "ServiceTrain", "MixEntry", "TrackDeck", "TrainPass", "TrackState",
           "TrackInteraction"]

def _convoy(d: Any) -> Convoy:
    return Convoy(tuple((float(a), float(p)) for a, p in d["axles"]),
                  tuple((float(s[0]), float(s[1]), float(s[2])) for s in d["segments"]))

@keywords
def lm71(*, alpha: float = 1.0) -> Convoy:
    """Load Model 71: four axles of 250 kN and the distributed load of 80 kN/m on each side.

    Parameters
    ----------
    alpha : float
        The classification factor [-].

    Returns
    -------
    keta.params.Convoy
        Axles 1.6 m apart (offsets 0 to 4.8 m), segments of 20 m of alpha 80 kN/m
        0.8 m before the first axle and after the last; extend the segments to the loaded length.

    References
    ----------
    EN 1991-2:2003, 6.3.2, Figure 6.1.

    Examples
    --------
    >>> import keta
    >>> c = keta.rail.lm71()
    >>> c.axles                                    # 4 x 250 kN at 1.6 m
    ((0.0, 250000.0), (1.6, 250000.0), (3.2, 250000.0), (4.8, 250000.0))
    >>> c.segments[0][2] / c.segments[0][1], 80e3  # q_vk [N/m]
    (80000.0, 80000.0)
    >>> keta.rail.lm71(alpha=1.33).axles[0][1], 1.33 * 250e3
    (332500.0, 332500.0)
    """
    return _convoy(call("rail_lm71", alpha))

@keywords
def sw0(*, alpha: float = 1.0) -> Convoy:
    """Load Model SW/0: two segments of 15 m of 133 kN/m, 5.3 m apart.

    Parameters
    ----------
    alpha : float
        The classification factor [-].

    Returns
    -------
    keta.params.Convoy

    References
    ----------
    EN 1991-2:2003, 6.3.3, Figure 6.2 and Table 6.1.

    Examples
    --------
    >>> import keta
    >>> keta.rail.sw0().segments, 133e3 * 15
    (((0.0, 15.0, 1995000.0), (20.3, 15.0, 1995000.0)), 1995000.0)
    """
    return _convoy(call("rail_sw0", alpha))

@keywords
def sw2() -> Convoy:
    """Load Model SW/2 (heavy loads): two segments of 25 m of 150 kN/m, 7 m apart.

    Returns
    -------
    keta.params.Convoy

    References
    ----------
    EN 1991-2:2003, 6.3.3, Figure 6.2 and Table 6.1.

    Examples
    --------
    >>> import keta
    >>> keta.rail.sw2().segments, 150e3 * 25
    (((0.0, 25.0, 3750000.0), (32.0, 25.0, 3750000.0)), 3750000.0)
    """
    return _convoy(call("rail_sw2"))

@keywords
def hslm_b(n_axles: int, spacing: float) -> Convoy:
    """The universal dynamic train HSLM-B: point forces of 170 kN at a uniform spacing.

    Parameters
    ----------
    n_axles : int
        The number of forces N, read on Figure 6.12 for the span.
    spacing : float
        The spacing d [m], read on Figure 6.13.

    Returns
    -------
    keta.params.Convoy
        Axles at 0, d, 2 d ...; ``m.dynamics.rail_speed_sweep`` takes it as is (the train behind
        its first axle).

    References
    ----------
    EN 1991-2:2003, 6.4.6.1.1(5), Figures 6.12 and 6.13.

    Examples
    --------
    >>> import keta
    >>> keta.rail.hslm_b(3, 3.5).axles
    ((0.0, 170000.0), (3.5, 170000.0), (7.0, 170000.0))
    """
    return _convoy(call("rail_hslm_b", n_axles, spacing))

@keywords
def unloaded_train() -> float:
    """The vertical load of the unloaded train.

    Returns
    -------
    float
        10 kN/m [N/m].

    References
    ----------
    EN 1991-2:2003, 6.3.4.

    Examples
    --------
    >>> import keta
    >>> keta.rail.unloaded_train()
    10000.0
    """
    return float(call("rail_unloaded_train"))

@keywords
def phi2(L_phi: float) -> float:
    """The dynamic factor Phi2 for carefully maintained track.

    Parameters
    ----------
    L_phi : float
        The determinant length [m].

    Returns
    -------
    float
        Phi2 = 1.44 / (sqrt(L_phi) - 0.2) + 0.82, within [1.00, 1.67] [-].

    References
    ----------
    EN 1991-2:2003, 6.4.5.2, Expression (6.4).

    Examples
    --------
    >>> import keta, math
    >>> round(keta.rail.phi2(10.0), 4), round(1.44 / (math.sqrt(10.0) - 0.2) + 0.82, 4)
    (1.3061, 1.3061)
    >>> keta.rail.phi2(1.0), keta.rail.phi2(1000.0)     # the bounds
    (1.67, 1.0)
    """
    return float(call("rail_phi2", L_phi))

@keywords
def phi3(L_phi: float) -> float:
    """The dynamic factor Phi3 for track with standard maintenance.

    Parameters
    ----------
    L_phi : float
        The determinant length [m].

    Returns
    -------
    float
        Phi3 = 2.16 / (sqrt(L_phi) - 0.2) + 0.73, within [1.00, 2.00] [-].

    References
    ----------
    EN 1991-2:2003, 6.4.5.2, Expression (6.5).

    Examples
    --------
    >>> import keta, math
    >>> round(keta.rail.phi3(10.0), 4), round(2.16 / (math.sqrt(10.0) - 0.2) + 0.73, 4)
    (1.4592, 1.4592)
    """
    return float(call("rail_phi3", L_phi))

@keywords
def n0_lower(L_phi: float) -> float:
    """The lower limit of the first natural frequency of a railway bridge.

    Parameters
    ----------
    L_phi : float
        The span, 4 m to 100 m [m].

    Returns
    -------
    float
        n0 = 80 / L (4 m to 20 m), 23.58 L^-0.592 (20 m to 100 m) [Hz].

    References
    ----------
    EN 1991-2:2003, 6.4.4, Figure 6.10.

    Examples
    --------
    >>> import keta
    >>> keta.rail.n0_lower(16.0), 80 / 16.0
    (5.0, 5.0)
    >>> round(keta.rail.n0_lower(50.0), 6), round(23.58 * 50.0 ** -0.592, 6)
    (2.326771, 2.326771)
    """
    return float(call("rail_n0_lower", L_phi))

@keywords
def fatigue_dynamic_factor(v: float, L_phi: float, n0: float) -> float:
    """The dynamic factor of the real trains for fatigue, 1 + 0.5 (phi' + 0.5 phi'').

    Parameters
    ----------
    v : float
        The speed [m/s].
    L_phi : float
        The determinant length [m].
    n0 : float
        The first natural frequency [Hz].

    Returns
    -------
    float
        [-], with phi' = K / (1 - K + K^4), K = v / (2 L n0) (1.325 for K >= 0.76) and
        phi'' = alpha / 100 (56 e^-(L/10)^2 + 50 (L n0 / 80 - 1) e^-(L/20)^2), alpha = min(v / 22, 1).

    References
    ----------
    EN 1991-2:2003, Annex C, Expressions (C.1) to (C.4); Annex D, D.1(2).

    Examples
    --------
    >>> import keta, math
    >>> v, L, n0 = 30.0, 10.0, 8.0
    >>> K = v / (2 * L * n0)
    >>> p1 = K / (1 - K + K ** 4)
    >>> p2 = 1.0 / 100 * (56 * math.exp(-1) + 50 * (L * n0 / 80 - 1) * math.exp(-0.25))
    >>> round(keta.rail.fatigue_dynamic_factor(v, L, n0), 9), round(1 + 0.5 * (p1 + 0.5 * p2), 9)
    (1.166712483, 1.166712483)
    """
    return float(call("rail_fatigue_dynamic_factor", v, L_phi, n0))

@keywords
def nosing(*, alpha: float = 1.0) -> float:
    """The nosing force of railway traffic.

    Parameters
    ----------
    alpha : float
        The classification factor (applied when it exceeds 1) [-].

    Returns
    -------
    float
        Q_sk = 100 kN [N].

    References
    ----------
    EN 1991-2:2003, 6.5.2.

    Examples
    --------
    >>> import keta
    >>> keta.rail.nosing(), keta.rail.nosing(alpha=0.91), keta.rail.nosing(alpha=1.21)
    (100000.0, 100000.0, 121000.0)
    """
    return float(call("rail_nosing", alpha))

@keywords
def traction(loaded_length: float, *, alpha: float = 1.0) -> float:
    """The traction force of railway traffic.

    Parameters
    ----------
    loaded_length : float
        The influence length L [m].
    alpha : float
        The classification factor [-].

    Returns
    -------
    float
        Q_lak = alpha min(33 kN/m L, 1000 kN) [N].

    References
    ----------
    EN 1991-2:2003, 6.5.3, Expression (6.20).

    Examples
    --------
    >>> import keta
    >>> from keta.units import kN
    >>> keta.rail.traction(20.0) / kN, 33 * 20.0, keta.rail.traction(40.0) / kN
    (660.0, 660.0, 1000.0)
    """
    return float(call("rail_traction", loaded_length, alpha))

@keywords
def braking(loaded_length: float, *, model: RailModel | str = RailModel.LM71, alpha: float = 1.0) -> float:
    """The braking force of railway traffic.

    Parameters
    ----------
    loaded_length : float
        The influence length L [m].
    model : keta.kinds.RailModel or str
        ``LM71``, ``SW0``, ``HSLM``: alpha min(20 kN/m L, 6000 kN); ``SW2``: 35 kN/m L.
    alpha : float
        The classification factor (not applied to SW/2) [-].

    Returns
    -------
    float
        Q_lbk [N].

    References
    ----------
    EN 1991-2:2003, 6.5.3, Expressions (6.21) and (6.22).

    Examples
    --------
    >>> import keta
    >>> from keta.units import kN
    >>> keta.rail.braking(20.0) / kN, keta.rail.braking(20.0, model="SW2") / kN, 35 * 20.0
    (400.0, 700.0, 700.0)
    >>> keta.rail.braking(400.0) / kN       # the cap
    6000.0
    """
    return float(call("rail_braking", loaded_length, coerce(RailModel, model, "rail.braking model").value, alpha))

@keywords
def centrifugal_factor(v: float, L_f: float) -> float:
    """The reduction factor f of the centrifugal force.

    Parameters
    ----------
    v : float
        The maximum line speed [km/h].
    L_f : float
        The influence length of the loaded part of the curve [m].

    Returns
    -------
    float
        f = 1 - (V - 120) / 1000 (814 / V + 1.75) (1 - sqrt(2.88 / L_f)) [-]; 1 up to 120 km/h or
        for L_f <= 2.88 m; V above 300 km/h taken as 300, L_f above 150 m as 150.

    References
    ----------
    EN 1991-2:2003, 6.5.1(8), Expression (6.19).

    Examples
    --------
    >>> import keta, math
    >>> keta.rail.centrifugal_factor(120, 10.0)
    1.0
    >>> f = 1 - (200 - 120) / 1000 * (814 / 200 + 1.75) * (1 - math.sqrt(2.88 / 10.0))
    >>> round(keta.rail.centrifugal_factor(200, 10.0), 12), round(f, 12)
    (0.784267180078, 0.784267180078)
    """
    return float(call("rail_centrifugal_factor", v, L_f))

@keywords
def centrifugal_force(v: float, radius: float, *, q_vertical: float, L_f: float) -> float:
    """The centrifugal force of a vertical load on a curved track.

    Parameters
    ----------
    v : float
        The maximum line speed [km/h].
    radius : float
        The radius of the curve, ``math.inf`` for a straight track [m].
    q_vertical : float
        The vertical load (axle [N] or distributed [N/m]).
    L_f : float
        The influence length of the loaded part of the curve [m].

    Returns
    -------
    float
        Q_tk = V^2 / (127 r) f Q_vk, in the unit of ``q_vertical``.

    References
    ----------
    EN 1991-2:2003, 6.5.1, Expression (6.17).

    Examples
    --------
    >>> import keta
    >>> f = keta.rail.centrifugal_factor(200, 10.0)
    >>> round(keta.rail.centrifugal_force(200, 1000.0, q_vertical=250e3, L_f=10.0), 6)
    61753.321266
    >>> round(200 ** 2 / (127 * 1000.0) * f * 250e3, 6)
    61753.321266
    """
    return float(call("rail_centrifugal_force", v, radius, q_vertical, L_f))

@dataclasses.dataclass(frozen=True)
class EccentricLoad:
    """A vertical load shared unequally between the two rails.

    Attributes
    ----------
    q1 : float
        The lighter rail's share, in the unit of the total.
    q2 : float
        The heavier rail's share.
    eccentricity : float
        The resulting offset from the track centre-line [m].
    """

    q1: float
    q2: float
    eccentricity: float

@keywords
def eccentric(total: float, *, ratio: float = 1.25, gauge: float = 1.5) -> EccentricLoad:
    """The eccentricity of vertical loads: the rail loads in the ratio q2 / q1.

    Parameters
    ----------
    total : float
        The vertical load (axle [N] or distributed [N/m]).
    ratio : float
        q2 / q1, 1 to 1.25 [-].
    gauge : float
        The distance r between the wheel loads [m].

    Returns
    -------
    EccentricLoad
        q1 = total / (1 + ratio), q2 = total - q1, e = (q2 - q1) / total r / 2.

    References
    ----------
    EN 1991-2:2003, 6.3.5, Figure 6.4.

    Examples
    --------
    >>> import keta
    >>> e = keta.rail.eccentric(250e3)
    >>> round(e.q1, 6), round(250e3 / 2.25, 6), round(e.eccentricity, 9), round(1.5 / 18, 9)  # r / 18
    (111111.111111, 111111.111111, 0.083333333, 0.083333333)
    """
    q1, q2, e = call("eccentric_rail", total, ratio, gauge)
    return EccentricLoad(float(q1), float(q2), float(e))

@dataclasses.dataclass(frozen=True)
class Footprint:
    """A uniform pressure footprint of an axle under the ballast.

    Attributes
    ----------
    dx, dy : float
        The centre's offset from the axle, along and across the track [m].
    load : float
        The load of the footprint [N].
    ax, ay : float
        Its dimensions along and across the track [m].
    """

    dx: float
    dy: float
    load: float
    ax: float
    ay: float

@keywords
def ballast_patches(axle_load: float, *, depth: float = 0.3, sleeper: Sleeper | str = Sleeper.MONOBLOC,
                    three_sleepers: bool = True, spacing: float = 0.6) -> list[Footprint]:
    """The footprints of an axle spread through the ballast at 4:1 (sleepers 0.25 m wide; monobloc 2.6 m
    long, twin blocks 0.6 m under each rail of a 1.5 m gauge).

    Parameters
    ----------
    axle_load : float
        [N].
    depth : float
        The ballast depth under the sleeper h [m].
    sleeper : keta.kinds.Sleeper or str
        ``MONOBLOC`` (one footprint across the track) or ``TWIN_BLOCK`` (a block under each rail).
    three_sleepers : bool
        The axle shared 1/4, 1/2, 1/4 on three sleepers (Figure 6.5), else on one.
    spacing : float
        The sleeper spacing [m].

    Returns
    -------
    list of Footprint
        Each footprint 0.25 + h / 2 along the track, 2.6 + h / 2 (monobloc) or 0.6 + h / 2 (per
        block) across.

    References
    ----------
    EN 1991-2:2003, 6.3.6.1 and 6.3.6.2, Figures 6.5 and 6.6.

    Examples
    --------
    >>> import keta
    >>> p = keta.rail.ballast_patches(250e3)
    >>> [f.load for f in p], (p[1].ax, 0.25 + 0.3 / 2), (p[1].ay, 2.6 + 0.3 / 2)
    ([62500.0, 125000.0, 62500.0], (0.4, 0.4), (2.75, 2.75))
    >>> len(keta.rail.ballast_patches(250e3, sleeper="twin_block"))     # 2 blocks x 3 sleepers
    6
    """
    rows = call("ballast_patches", axle_load, depth, coerce(Sleeper, sleeper, "ballast_patches sleeper").value,
                three_sleepers, spacing)
    return [Footprint(*(float(v) for v in r)) for r in rows]

@dataclasses.dataclass(frozen=True)
class ServiceTrain:
    """A service train of EN 1991-2 Annex D.

    Attributes
    ----------
    number : int
        The train type, 1 to 12.
    convoy : keta.params.Convoy
        Its axles [m, N].
    mass : float
        Its mass [t].
    v_max : float
        Its maximum speed [km/h].
    """

    number: int
    convoy: Convoy
    mass: float
    v_max: float

@keywords
def annex_d_train(number: int) -> ServiceTrain:
    """A service train of the fatigue traffic.

    Parameters
    ----------
    number : int
        The train type, 1 to 12 (Figures D.1 to D.3).

    Returns
    -------
    ServiceTrain

    References
    ----------
    EN 1991-2:2003, Annex D, D.2.

    Examples
    --------
    >>> import keta
    >>> t = keta.rail.annex_d_train(1)                     # locomotive-hauled passenger train
    >>> t.mass, t.v_max, len(t.convoy.axles)
    (663.0, 200.0, 54)
    >>> round(sum(p for _, p in t.convoy.axles) / 1e4, 6)  # its axle loads [t, 10 kN to the tonne]
    663.0
    """
    d = call("annex_d_train", number)
    return ServiceTrain(int(d["number"]), _convoy(d), float(d["mass_t"]), float(d["v_max_kmh"]))

@dataclasses.dataclass(frozen=True)
class MixEntry:
    """A row of a traffic mix.

    Attributes
    ----------
    train : int
        The train type (``annex_d_train``).
    per_day : int
        The number of trains per day.
    tonnage : float
        The traffic of this train [10^6 t / year].
    """

    train: int
    per_day: int
    tonnage: float

@keywords
def annex_d_mix(mix: TrafficMix | str) -> list[MixEntry]:
    """A traffic mix of the fatigue assessment.

    Parameters
    ----------
    mix : keta.kinds.TrafficMix or str
        ``STANDARD``, ``HEAVY`` (25 t axles) or ``LIGHT``.

    Returns
    -------
    list of MixEntry
        Each row's tonnage is per_day x mass x 365 / 10^6.

    References
    ----------
    EN 1991-2:2003, Annex D, D.3, Tables D.1 to D.3.

    Examples
    --------
    >>> import keta
    >>> rows = keta.rail.annex_d_mix("standard")
    >>> rows[0].train, rows[0].per_day, rows[0].tonnage, round(12 * 663.0 * 365 / 1e6, 5)
    (1, 12, 2.90394, 2.90394)
    """
    rows = call("annex_d_mix", coerce(TrafficMix, mix, "annex_d_mix mix").value)
    return [MixEntry(int(a), int(b), float(c)) for a, b, c in rows]

@dataclasses.dataclass(frozen=True)
class TrackDeck:
    """A deck of a track-structure interaction model.

    Attributes
    ----------
    length : float
        [m].
    A, I : float
        The deck's area [m^2] and second moment of area [m^4].
    E : float
        Its modulus [Pa].
    alpha : float
        Its thermal expansion coefficient [1/K].
    e_track : float
        The neutral axis below the track level [m].
    e_bearing : float
        The bearings below the neutral axis [m].
    k_left, k_right : float
        The longitudinal stiffness of the bearings at each end, 0 for a sliding bearing [N/m].
    dT : float
        The uniform temperature change of the deck [K].
    """

    length: float
    A: float
    I: float  # noqa: E741
    E: float = 210e9
    alpha: float = 1e-5
    e_track: float = 0.0
    e_bearing: float = 0.0
    k_left: float = 0.0
    k_right: float = 0.0
    dT: float = 0.0

    def __post_init__(self) -> None:
        check_units("rail.TrackDeck", {"E": MODULUS}, {"E": self.E})

    def _raw(self) -> dict[str, float]:
        return {f.name: float(getattr(self, f.name)) for f in dataclasses.fields(self)}

@dataclasses.dataclass(frozen=True)
class TrainPass:
    """The passage of a train over the track.

    Attributes
    ----------
    length : float
        The train's length [m].
    horizontal : float
        The braking or traction force per unit length, signed along +x [N/m].
    vertical : float
        The downward load per unit length [N/m].
    forward : bool
        True: the train moves toward +x and occupies [front - length, front]; else [front, front + length].
    front_first, front_last : float
        The first and last positions of the front [m].
    positions : int
        The number of positions between them.
    """

    length: float = 300.0
    horizontal: float = 20e3
    vertical: float = 80e3
    forward: bool = True
    front_first: float = 0.0
    front_last: float = 0.0
    positions: int = 16

    def _raw(self) -> dict[str, Any]:
        return {"length": float(self.length), "horizontal": float(self.horizontal),
                "vertical": float(self.vertical), "forward": bool(self.forward),
                "front_first": float(self.front_first), "front_last": float(self.front_last),
                "positions": int(self.positions)}

@dataclasses.dataclass(frozen=True)
class TrackState:
    """A state of the track and the decks.

    Attributes
    ----------
    rail_min, rail_max : float
        The extreme rail stresses, compression negative [Pa].
    bearing : tuple of float
        The longitudinal bearing forces, two per deck (left, right) [N].
    rel_deck : float
        The largest relative displacement |track - deck| [m].
    rel_ground : float
        The largest relative displacement |track - embankment| [m].
    """

    rail_min: float
    rail_max: float
    bearing: tuple[float, ...]
    rel_deck: float
    rel_ground: float

@dataclasses.dataclass(frozen=True)
class TrackInteraction:
    """The result of a track-structure interaction.

    Attributes
    ----------
    thermal : TrackState
        Under the temperature changes, with the unloaded ballast.
    positions : tuple of TrackState
        Each train position, from the thermal state, with the loaded ballast under the train.
    envelope : TrackState
        The extremes over the positions (bearings: the largest |force|).
    """

    thermal: TrackState
    positions: tuple[TrackState, ...]
    envelope: TrackState

def _state(d: Any) -> TrackState:
    return TrackState(float(d["rail_min"]), float(d["rail_max"]), tuple(float(v) for v in d["bearing"]),
                      float(d["rel_deck"]), float(d["rel_ground"]))

@keywords
def uic774(decks: Sequence[TrackDeck], *, rail_A: float, rail_I: float, rail_dT: float, k_unloaded: float,
           r_unloaded: float, k_loaded: float, r_loaded: float, train: TrainPass, element: float = 2.0,
           emb_left: float = 300.0, emb_right: float = 300.0, rail_E: float = 210e9, rail_alpha: float = 1.2e-5,
           steps: int = 10) -> TrackInteraction:
    """The track-structure interaction of UIC 774-3: the thermal state with the unloaded ballast, then
    every train position from it with the loaded ballast under the train.

    The rails run continuously over the decks and the embankments; the ballast is an elastic-plastic
    resistance per unit length of track.

    Parameters
    ----------
    decks : sequence of TrackDeck
        The decks, end to end.
    rail_A, rail_I : float
        The area [m^2] and second moment of area [m^4] of the rails of the track.
    rail_dT : float
        The temperature change of the rails [K].
    k_unloaded, r_unloaded : float
        The ballast's elastic stiffness [N/m/m] and resistance [N/m], unloaded track.
    k_loaded, r_loaded : float
        The same under the train.
    train : TrainPass
    element : float
        The element length [m].
    emb_left, emb_right : float
        The modelled lengths of the embankments [m].
    rail_E : float
        [Pa].
    rail_alpha : float
        [1/K].
    steps : int
        The load steps of each state.

    Returns
    -------
    TrackInteraction

    References
    ----------
    UIC Code 774-3 (2001), 1.4 and Appendix D (test cases E1-3); EN 1991-2:2003, 6.5.4.

    Examples
    --------
    >>> import keta
    >>> deck = keta.rail.TrackDeck(length=60.0, A=0.74, I=2.59, e_track=1.21, e_bearing=4.79, k_left=6e8)
    >>> u = keta.rail.uic774([deck], rail_A=0.01534126, rail_I=6.07756e-5, rail_dT=50.0, k_unloaded=1e7,
    ...                      r_unloaded=2e4, k_loaded=3e7, r_loaded=6e4,
    ...                      train=keta.rail.TrainPass(front_first=300.0, front_last=450.0, positions=2))
    >>> # the deck does not move: the continuous rail is fully restrained, sigma = -E alpha dT
    >>> round(u.thermal.rail_min / 1e6, 3), round(u.thermal.rail_max / 1e6, 3), -210e9 * 1.2e-5 * 50 / 1e6
    (-126.0, -126.0, -126.0)
    """
    raw_decks = []
    for d in decks:
        if not isinstance(d, TrackDeck):
            raise TypeError(f"rail.uic774: decks are keta.rail.TrackDeck, got {d!r}")
        raw_decks.append(d._raw())
    if not isinstance(train, TrainPass):
        raise TypeError(f"rail.uic774: train is a keta.rail.TrainPass, got {train!r}")
    check_units("rail.uic774", {"rail_E": MODULUS}, {"rail_E": rail_E})
    r = call("track_bridge_uic774", raw_decks, rail_A, rail_I, rail_dT, k_unloaded, r_unloaded, k_loaded, r_loaded,
             train._raw(), element=element, emb_left=emb_left, emb_right=emb_right, rail_E=rail_E,
             rail_alpha=rail_alpha, steps=steps)
    return TrackInteraction(_state(r["thermal"]), tuple(_state(p) for p in r["positions"]), _state(r["envelope"]))
