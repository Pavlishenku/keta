"""Unit constants: keta works in SI (m, N, Pa, kg, s, rad); these factors convert.

Multiply a value by its unit to get the SI number keta expects, divide an
SI result by a unit to read it back::

    >>> from keta.units import MPa, kN, kN_m, mm
    >>> 355 * MPa
    355000000.0
    >>> -20 * kN_m          # a line load of 20 kN/m, in N/m
    -20000.0
    >>> 12.5e3 / kN         # an SI force read in kN
    12.5

No dependency and no quantity type: the constants are plain floats, so the
code reads like a calculation note while keta keeps its SI interface.
"""

from __future__ import annotations

__all__ = [
    "m", "cm", "mm", "um", "km",
    "m2", "cm2", "mm2", "m3", "cm3", "m4", "cm4", "mm4",
    "N", "kN", "MN",
    "N_m", "kN_m", "MN_m", "Nm", "kNm", "MNm",
    "Pa", "kPa", "MPa", "GPa", "N_mm2", "kN_m2", "kN_m3",
    "kg", "t", "kg_m3", "t_m3",
    "s", "minute", "h", "day",
    "rad", "deg",
    "g",
]

m = 1.0
cm = 1e-2
mm = 1e-3
um = 1e-6
km = 1e3

m2 = 1.0
cm2 = 1e-4
mm2 = 1e-6
m3 = 1.0
cm3 = 1e-6
m4 = 1.0
cm4 = 1e-8
mm4 = 1e-12

N = 1.0
kN = 1e3
MN = 1e6

N_m = 1.0
kN_m = 1e3
MN_m = 1e6

Nm = 1.0
kNm = 1e3
MNm = 1e6

Pa = 1.0
kPa = 1e3
MPa = 1e6
GPa = 1e9
N_mm2 = 1e6
kN_m2 = 1e3
kN_m3 = 1e3

kg = 1.0
t = 1e3
kg_m3 = 1.0
t_m3 = 1e3

s = 1.0
minute = 60.0
h = 3600.0
day = 86400.0

rad = 1.0
deg = 3.141592653589793 / 180.0

g = 9.80665
