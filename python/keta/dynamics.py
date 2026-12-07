"""Dynamics outside a model: the response spectrum of an accelerogram, the combination of the
seismic directions, the concomitant vertices of correlated effects, fatigue cycle counting,
periodic load factors and the damping of the high modes.

The dynamic analyses of a structure are ``m.dynamics``.
"""

from __future__ import annotations

import dataclasses
from collections.abc import Sequence

from keta._enums import DirectionalRule, coerce
from keta._guard import keywords
from keta._norms import call

__all__ = ["response_spectrum", "combine_directional", "equiprobable_polyhedron", "Cycle", "rainflow",
           "turning_points", "fourier_load_factors", "high_frequency_filtered_damping"]

Field = Sequence[Sequence[float]]

@keywords
def response_spectrum(accel: Sequence[float], dt: float, *, periods: Sequence[float],
                      zeta: float = 0.05) -> list[tuple[float, float]]:
    """The pseudo-acceleration response spectrum of an acceleration history (exact steps of the
    damped oscillator for an acceleration linear over each step).

    Parameters
    ----------
    accel : sequence of float
        The ground acceleration, sampled every dt [m/s^2].
    dt : float
        [s].
    periods : sequence of float
        [s].
    zeta : float
        The critical damping ratio [-].

    Returns
    -------
    list of (T, Sa)
        omega^2 max |u| [s, m/s^2]: the ``spectrum`` table of ``m.dynamics.response_spectrum``.

    References
    ----------
    Nigam and Jennings, Calculation of response spectra from strong-motion earthquake records,
    BSSA 59 (1969); Chopra, Dynamics of structures (2012), 5.2 and 6.

    Examples
    --------
    >>> import keta
    >>> keta.dynamics.response_spectrum([1.5] * 3001, 1e-3, periods=[0.4], zeta=0.0)[0][0]
    0.4
    >>> round(keta.dynamics.response_spectrum([1.5] * 3001, 1e-3, periods=[0.4], zeta=0.0)[0][1], 9)   # a step: 2 a0
    3.0
    """
    ps = [float(T) for T in periods]
    sa = call("response_spectrum_of", [float(a) for a in accel], dt, ps, zeta)
    return [(T, float(s)) for T, s in zip(ps, sa)]

@keywords
def combine_directional(fields: Sequence[Field], *, rule: DirectionalRule | str = DirectionalRule.SRSS) -> list[
        tuple[float, ...]]:
    """The combination of the peak fields of the seismic directions.

    Parameters
    ----------
    fields : sequence of fields
        One field per direction: a sequence of 6-tuples (the peak components of each point).
    rule : keta.kinds.DirectionalRule or str
        ``SRSS``: sqrt(sum E_i^2); ``THIRTY_PERCENT``: the largest over the leading direction of
        E_lead + 0.30 sum of the others.

    Returns
    -------
    list of 6-tuples

    References
    ----------
    EN 1998-1:2004, 4.3.3.5.1(2) and (3), Expressions (4.18) to (4.22).

    Examples
    --------
    >>> import keta
    >>> x, y = [(1.0, 2.0, 3.0, 4.0, 5.0, 6.0)], [(2.0, 1.0, 3.0, 4.0, 5.0, 6.0)]
    >>> c = keta.dynamics.combine_directional([x, y])
    >>> round(c[0][0], 12), round((1 + 4) ** 0.5, 12)
    (2.2360679775, 2.2360679775)
    >>> keta.dynamics.combine_directional([x, y], rule="30%")[0][:2], (2.0 + 0.3 * 1.0, 2.0 + 0.3 * 1.0)
    ((2.3, 2.3), (2.3, 2.3))
    """
    r = coerce(DirectionalRule, rule, "dynamics.combine_directional rule").value
    raw = [[tuple(float(v) for v in p) for p in f] for f in fields]
    return [tuple(float(v) for v in p) for p in call("combine_directional", raw, r)]

@keywords
def equiprobable_polyhedron(mean: Sequence[float], cov: Sequence[Sequence[float]], *, g: float) -> list[tuple[float, ...]]:
    """The vertices of the polyhedron circumscribing the equiprobability ellipse (two effects:
    8 vertices) or ellipsoid (three: 24) of correlated Gaussian effects.

    Parameters
    ----------
    mean : sequence of float
        The means of the 2 or 3 effects.
    cov : 2 x 2 or 3 x 3
        Their covariance matrix.
    g : float
        The peak factor [-].

    Returns
    -------
    list of tuples
        The concomitant values of the effects at each vertex.

    References
    ----------
    Capra and Davidovici, Calcul dynamique des structures en zone sismique (1980).

    Examples
    --------
    >>> import keta, math
    >>> v = keta.dynamics.equiprobable_polyhedron([0.0, 0.0], [[1.0, 0.0], [0.0, 1.0]], g=3.5)
    >>> len(v), v[0][0], round(v[0][1], 12), round(3.5 * (math.sqrt(2) - 1), 12)
    (8, 3.5, 1.449747468306, 1.449747468306)
    """
    rows = call("equiprobable_polyhedron", [float(m) for m in mean], [[float(c) for c in r] for r in cov], g)
    return [tuple(float(v) for v in r) for r in rows]

@dataclasses.dataclass(frozen=True)
class Cycle:
    """A cycle of a rainflow count.

    Attributes
    ----------
    range : float
        Its range, in the unit of the series.
    mean : float
    count : float
        1 (a full cycle) or 0.5 (a half cycle).
    """

    range: float
    mean: float
    count: float

@keywords
def rainflow(series: Sequence[float]) -> list[Cycle]:
    """The rainflow count of a load history.

    Parameters
    ----------
    series : sequence of float

    Returns
    -------
    list of Cycle

    References
    ----------
    ASTM E1049-85 (2017), 5.4.4; EN 1993-1-9:2005, Annex A.

    Examples
    --------
    >>> import keta
    >>> keta.dynamics.rainflow([0.0, 1.0, -1.0, 2.0, -2.0, 0.0])[:2]
    [Cycle(range=1.0, mean=0.5, count=0.5), Cycle(range=2.0, mean=0.0, count=0.5)]
    """
    return [Cycle(float(a), float(b), float(c)) for a, b, c in call("rainflow", [float(v) for v in series])]

@keywords
def turning_points(series: Sequence[float]) -> list[float]:
    """The peaks and valleys of a series (the intermediate points removed).

    Parameters
    ----------
    series : sequence of float

    Returns
    -------
    list of float

    References
    ----------
    ASTM E1049-85 (2017), 3.2.

    Examples
    --------
    >>> import keta
    >>> keta.dynamics.turning_points([0.0, 1.0, 2.0, 1.0, 3.0, -1.0])
    [0.0, 2.0, 1.0, 3.0, -1.0]
    """
    return [float(v) for v in call("turning_points", [float(v) for v in series])]

@keywords
def fourier_load_factors(a0: float, a_cos: Sequence[float], b_sin: Sequence[float], *, period: float, dt: float,
                         nsteps: int) -> list[float]:
    """A periodic load factor a0 + sum_i (a_i cos(2 pi i t / T) + b_i sin(2 pi i t / T)), sampled
    at t = n dt, n = 0 .. nsteps.

    Parameters
    ----------
    a0 : float
    a_cos, b_sin : sequence of float
        The coefficients of the harmonics, the first one first.
    period : float
        T [s].
    dt : float
        [s].
    nsteps : int

    Returns
    -------
    list of float

    References
    ----------
    Bachmann and Ammann, Vibrations in structures induced by man and machines (1987), 2.2.

    Examples
    --------
    >>> import keta
    >>> [round(f, 12) for f in keta.dynamics.fourier_load_factors(1.0, [0.5], [0.0], period=2.0, dt=0.5, nsteps=4)]
    [1.5, 1.0, 0.5, 1.0, 1.5]
    """
    return [float(v) for v in call("fourier_load_factors", a0, [float(v) for v in a_cos], [float(v) for v in b_sin],
                                   period, dt, nsteps)]

@keywords
def high_frequency_filtered_damping(freqs: Sequence[float], xi: Sequence[float], *, f_c: float,
                                    d_c: float) -> list[float]:
    """Per-mode damping ratios raised by d_c above a cut frequency, to filter the high modes.

    Parameters
    ----------
    freqs : sequence of float
        The natural frequencies [Hz].
    xi : sequence of float
        Their damping ratios [-].
    f_c : float
        The cut frequency [Hz].
    d_c : float
        The added damping ratio [-].

    Returns
    -------
    list of float
        The ``per_mode`` damping of ``keta.params.Damping``.

    References
    ----------
    Setra, Footbridges (2006), 4.2 (damping of the modes beyond the range of the pedestrians).

    Examples
    --------
    >>> import keta
    >>> [round(x, 12) for x in keta.dynamics.high_frequency_filtered_damping([1.0, 5.0, 10.0], [0.02] * 3, f_c=6.0,
    ...                                                                      d_c=0.1)]
    [0.02, 0.02, 0.12]
    """
    return [float(v) for v in call("high_frequency_filtered_damping", [float(f) for f in freqs],
                                   [float(x) for x in xi], f_c, d_c)]
