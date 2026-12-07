"""Footbridges under pedestrians: the Setra 2006 guide (classes, frequency and comfort ranges,
harmonic crowd loads) and the crowd load of the Fascicule 61 titre II.

The harmonic load that follows a mode is put on a model by ``m.dynamics.pedestrian_load``.
"""

from __future__ import annotations

import dataclasses

from keta._enums import Direction, FootbridgeClass, coerce
from keta._guard import keywords
from keta._norms import call

__all__ = ["LOCK_IN_ACCEL", "frequency_range", "comfort_range", "psi", "crowd_density", "load_cases",
           "equivalent_pedestrians", "pedestrian_mass", "surface_load", "fasc61_load", "SurfaceLoad"]

LOCK_IN_ACCEL: float = 0.1
"""The lateral acceleration that triggers the lock-in of the pedestrians [m/s^2] (Setra 2006, 2.3.2)."""

def _dir(direction: Direction | str, where: str) -> str:
    return coerce(Direction, direction, where).value

def _cls(footbridge_class: FootbridgeClass | int | str, where: str) -> int | str:
    if isinstance(footbridge_class, int) and not isinstance(footbridge_class, bool):
        return footbridge_class
    return coerce(FootbridgeClass, footbridge_class, where).value

@keywords
def frequency_range(f: float, *, direction: Direction | str = Direction.VERTICAL) -> int:
    """The frequency range of a natural frequency, 1 (maximum risk of resonance) to 4 (negligible).

    Parameters
    ----------
    f : float
        The natural frequency [Hz].
    direction : keta.kinds.Direction or str
        The direction of the mode: range 1 is 1.7 to 2.1 Hz vertically and longitudinally,
        0.5 to 1.1 Hz laterally.

    Returns
    -------
    int

    References
    ----------
    Setra, Footbridges: assessment of vibrational behaviour of footbridges under pedestrian
    loading (2006), 2.4.2, Tables 2.3 and 2.4.

    Examples
    --------
    >>> import keta
    >>> [keta.footbridge.frequency_range(f) for f in (2.0, 1.2, 3.0, 6.0)]
    [1, 2, 3, 4]
    >>> keta.footbridge.frequency_range(0.8, direction="lateral")
    1
    """
    return int(call("setra_frequency_range", f, _dir(direction, "footbridge.frequency_range direction")))

@keywords
def comfort_range(accel: float, *, direction: Direction | str = Direction.VERTICAL) -> int:
    """The comfort range of a peak acceleration, 1 (maximum comfort) to 4 (unacceptable).

    Parameters
    ----------
    accel : float
        The peak acceleration of the deck [m/s^2].
    direction : keta.kinds.Direction or str
        Vertical limits 0.5 / 1 / 2.5 m/s^2, horizontal 0.15 / 0.3 / 0.8 m/s^2.

    Returns
    -------
    int

    References
    ----------
    Setra (2006), 2.3.1, Tables 2.1 and 2.2.

    Examples
    --------
    >>> import keta
    >>> [keta.footbridge.comfort_range(a) for a in (0.5, 0.7, 2.0, 3.0)]
    [1, 2, 3, 4]
    >>> keta.footbridge.comfort_range(0.2, direction="lateral")
    2
    """
    return int(call("setra_comfort_range", accel, _dir(direction, "footbridge.comfort_range direction")))

@keywords
def psi(f: float, *, direction: Direction | str = Direction.VERTICAL, harmonic: int = 1) -> float:
    """The reduction factor psi of the pedestrian loads by the natural frequency.

    psi is a trapezoid: 0 outside the range, 1 on its plateau (vertical, harmonic 1: 0 below 1.0 Hz,
    1 from 1.7 Hz to 2.1 Hz, 0 above 2.6 Hz).

    Parameters
    ----------
    f : float
        The natural frequency [Hz].
    direction : keta.kinds.Direction or str
    harmonic : int
        1 or 2, the harmonic of the walking load.

    Returns
    -------
    float
        [-].

    References
    ----------
    Setra (2006), 2.4.4.2, Figures 2.3 and 2.4.

    Examples
    --------
    >>> import keta
    >>> keta.footbridge.psi(2.0), keta.footbridge.psi(1.0)
    (1.0, 0.0)
    >>> round(keta.footbridge.psi(1.35), 12), round((1.35 - 1.0) / (1.7 - 1.0), 12)    # the rising slope
    (0.5, 0.5)
    """
    return float(call("setra_psi", f, _dir(direction, "footbridge.psi direction"), harmonic))

@keywords
def crowd_density(footbridge_class: FootbridgeClass | int | str, load_case: int) -> float:
    """The crowd density of a load case.

    Parameters
    ----------
    footbridge_class : keta.kinds.FootbridgeClass, int or str
        ``I`` to ``IV`` (or 1 to 4).
    load_case : int
        1 (sparse and dense crowd: classes III and II), 2 (very dense crowd: class I) or
        3 (second harmonic: classes II and I).

    Returns
    -------
    float
        d [pedestrians/m^2]: 0.5 (class III), 0.8 (class II), 1.0 (class I).

    References
    ----------
    Setra (2006), 2.4.4, Table 2.6.

    Examples
    --------
    >>> import keta
    >>> keta.footbridge.crowd_density("III", 1), keta.footbridge.crowd_density("II", 1), \
keta.footbridge.crowd_density("I", 2)
    (0.5, 0.8, 1.0)
    """
    return float(call("setra_crowd_density", _cls(footbridge_class, "footbridge.crowd_density class"), load_case))

@keywords
def load_cases(footbridge_class: FootbridgeClass | int | str, frequency_range: int) -> list[int]:
    """The load cases to run for a mode in a frequency range.

    Parameters
    ----------
    footbridge_class : keta.kinds.FootbridgeClass, int or str
    frequency_range : int
        1 to 4 (``frequency_range``).

    Returns
    -------
    list of int
        The load cases (empty: no dynamic calculation).

    References
    ----------
    Setra (2006), 2.4.4, Table 2.5.

    Examples
    --------
    >>> import keta
    >>> keta.footbridge.load_cases("I", 1), keta.footbridge.load_cases("II", 3), keta.footbridge.load_cases("IV", 1)
    ([2], [3], [])
    """
    return [int(c) for c in call("setra_load_cases", _cls(footbridge_class, "footbridge.load_cases class"),
                                 frequency_range)]

@keywords
def equivalent_pedestrians(n: float, xi: float, *, very_dense: bool = False) -> float:
    """The equivalent number of pedestrians in phase.

    Parameters
    ----------
    n : float
        The number of pedestrians on the loaded area.
    xi : float
        The critical damping ratio of the mode [-].
    very_dense : bool
        A very dense crowd (random phases only).

    Returns
    -------
    float
        10.8 sqrt(xi n) (random frequencies and phases), 1.85 sqrt(n) (very dense crowd).

    References
    ----------
    Setra (2006), 2.4.4.2.

    Examples
    --------
    >>> import keta, math
    >>> keta.footbridge.equivalent_pedestrians(100, 0.01), 10.8 * math.sqrt(0.01 * 100)
    (10.8, 10.8)
    >>> keta.footbridge.equivalent_pedestrians(100, 0.01, very_dense=True)
    18.5
    """
    return float(call("setra_equivalent_pedestrians", n, xi, very_dense))

@keywords
def pedestrian_mass(density: float) -> float:
    """The mass of the pedestrians to add to the deck, 70 kg each.

    Parameters
    ----------
    density : float
        The crowd density [pedestrians/m^2].

    Returns
    -------
    float
        [kg/m^2].

    References
    ----------
    Setra (2006), 2.4.4.

    Examples
    --------
    >>> import keta
    >>> keta.footbridge.pedestrian_mass(0.8), 70 * 0.8
    (56.0, 56.0)
    """
    return float(call("setra_pedestrian_mass", density))

@dataclasses.dataclass(frozen=True)
class SurfaceLoad:
    """The harmonic surface load of a Setra load case.

    Attributes
    ----------
    density : float
        The crowd density d [pedestrians/m^2].
    pedestrians : float
        N = d x area.
    equivalent : float
        The equivalent pedestrians in phase n_eq.
    force : float
        The force of one pedestrian F0 for the direction and the harmonic [N].
    psi : float
        The reduction factor psi(f) [-].
    amplitude : float
        d F0 n_eq / N psi [N/m^2].
    frequency : float
        The frequency of the load, the mode's [Hz].
    """

    density: float
    pedestrians: float
    equivalent: float
    force: float
    psi: float
    amplitude: float
    frequency: float

@keywords
def surface_load(footbridge_class: FootbridgeClass | int | str, load_case: int, *,
                 direction: Direction | str = Direction.VERTICAL, f: float, xi: float, area: float) -> SurfaceLoad:
    """The harmonic surface load of a load case at the frequency of a mode.

    Parameters
    ----------
    footbridge_class : keta.kinds.FootbridgeClass, int or str
    load_case : int
        1, 2 or 3; case 3 is the second harmonic.
    direction : keta.kinds.Direction or str
        F0 = 280 / 140 / 35 N (vertical / longitudinal / lateral, first harmonic), 70 / 35 / 7 N (second).
    f : float
        The natural frequency of the mode [Hz].
    xi : float
        Its critical damping ratio [-].
    area : float
        The loaded area of the deck [m^2].

    Returns
    -------
    SurfaceLoad

    References
    ----------
    Setra (2006), 2.4.4.2, Tables 2.6 to 2.8.

    Examples
    --------
    >>> import keta, math
    >>> s = keta.footbridge.surface_load("II", 1, f=2.0, xi=0.01, area=100.0)
    >>> n_eq = 10.8 * math.sqrt(0.01 * 80.0)
    >>> round(s.amplitude, 9), round(0.8 * 280 * n_eq / 80.0 * 1.0, 9)
    (27.047478256, 27.047478256)
    """
    d = call("setra_surface_load", _cls(footbridge_class, "footbridge.surface_load class"), load_case,
             _dir(direction, "footbridge.surface_load direction"), f, xi, area)
    return SurfaceLoad(float(d["density"]), float(d["pedestrians"]), float(d["equivalent"]), float(d["force"]),
                       float(d["psi"]), float(d["amplitude"]), float(d["frequency"]))

@keywords
def fasc61_load(loaded_length: float) -> float:
    """The uniform crowd load of a footbridge reserved to pedestrians and cycles.

    Parameters
    ----------
    loaded_length : float
        The loaded length l [m].

    Returns
    -------
    float
        a(l) = 200 + 15000 / (l + 50) kgf/m^2 [N/m^2].

    References
    ----------
    Fascicule 61 titre II (1971), art. 13.2.

    Examples
    --------
    >>> import keta
    >>> round(keta.footbridge.fasc61_load(50.0), 4), round((200 + 15000 / (50 + 50)) * 9.80665, 4)
    (3432.3275, 3432.3275)
    """
    return float(call("fascicule61_footbridge_load", loaded_length))
