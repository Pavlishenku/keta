"""Guards of the 2.0 API: unit plausibility, unknown keywords, numbers.

* :func:`check_units` warns (``keta.UnitWarning``) on a strength, a modulus or
  a density implausible in SI units, naming the likely correction;
* :func:`suggest` names the closest known word of a misspelt one;
* :func:`keywords` wraps a callable so that an unknown keyword argument raises
  a ``TypeError`` naming the closest parameter (``'Fz'``: did you mean ``'fz'``?).
"""

from __future__ import annotations

import difflib
import functools
import inspect
import math
import warnings
from collections.abc import Callable, Iterable
from typing import Any, TypeVar

from keta.errors import ModelError, UnitWarning

F = TypeVar("F", bound=Callable[..., Any])

STRENGTH, MODULUS, DENSITY = "strength", "modulus", "density"
_FLOOR = {STRENGTH: 1e5, MODULUS: 1e6}

def unit_message(where: str, name: str, value: Any, quantity: str) -> str | None:
    """The warning text for an implausible SI value, None when plausible."""
    if not isinstance(value, (int, float)) or isinstance(value, bool) or not math.isfinite(value) or value == 0:
        return None
    a = abs(value)
    if quantity in _FLOOR and a < _FLOOR[quantity]:
        hint = f"{value:g}e9 ({value:g} GPa)" if quantity == MODULUS and a < 1e3 else f"{value:g}e6 ({value:g} MPa)"
        what = "an elastic modulus" if quantity == MODULUS else "a strength or a stress"
        return (f"{where}: {name} = {value:g} Pa is implausible for {what}; keta works in SI (Pa): "
                f"did you mean {hint}? (keta.units.MPa, keta.units.GPa)")
    if quantity == DENSITY and (a < 10 or a > 2.3e4):
        hint = f"{value * 1e3:g} ({value:g} t/m^3)" if a < 10 else f"{value / 9.80665:.0f} ({value:g} N/m^3 / g)"
        return (f"{where}: {name} = {value:g} kg/m^3 is implausible for a density; keta works in SI "
                f"(kg/m^3): did you mean {hint}?")
    return None

def check_units(where: str, rules: dict[str, str], values: dict[str, Any], stacklevel: int = 3) -> None:
    """Warn for each value of ``values`` implausible for its quantity in ``rules``."""
    for name, quantity in rules.items():
        msg = unit_message(where, name, values.get(name), quantity)
        if msg:
            warnings.warn(msg, UnitWarning, stacklevel=stacklevel)

def suggest(word: str, known: Iterable[str]) -> str:
    """``: did you mean 'x'?`` for the closest known word, else ``""``."""
    known = list(known)
    for k in known:
        if k.lower() == word.lower():
            return f": did you mean '{k}'?"
    close = difflib.get_close_matches(word, known, n=1, cutoff=0.6)
    return f": did you mean '{close[0]}'?" if close else ""

def keywords(fn: F) -> F:
    """Name the closest parameter when ``fn`` is called with an unknown keyword."""
    sig = inspect.signature(fn)
    names = [p.name for p in sig.parameters.values()
             if p.kind in (p.POSITIONAL_OR_KEYWORD, p.KEYWORD_ONLY) and p.name != "self"]
    takes_kwargs = any(p.kind is p.VAR_KEYWORD for p in sig.parameters.values())

    @functools.wraps(fn)
    def wrapper(*args: Any, **kwargs: Any) -> Any:
        if not takes_kwargs:
            for k in kwargs:
                if k not in names:
                    raise TypeError(f"{fn.__qualname__}() got an unexpected keyword argument '{k}'"
                                    f"{suggest(k, names)}")
        return fn(*args, **kwargs)

    return wrapper  # type: ignore[return-value]

def checked_class(cls: type) -> type:
    """Apply :func:`keywords` to every public method of a class."""
    for name, value in list(vars(cls).items()):
        if name.startswith("_") and name != "__init__":
            continue
        if inspect.isfunction(value):
            setattr(cls, name, keywords(value))
    return cls

def number(where: str, name: str, value: Any) -> float:
    """``value`` as a float; a bool, a string or a non-finite value is refused."""
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        try:
            import numpy as np

            if isinstance(value, np.generic) and np.issubdtype(type(value), np.number):
                value = float(value)
            else:
                raise TypeError
        except TypeError:
            raise ModelError(f"{where}: {name} must be a number, got {value!r}") from None
    v = float(value)
    if not math.isfinite(v):
        raise ModelError(f"{where}: {name} must be finite, got {v!r}")
    return v

def triple(where: str, name: str, value: Any) -> tuple[float, float, float]:
    """``value`` as three floats (a point or a vector)."""
    try:
        x, y, z = value
    except (TypeError, ValueError):
        raise ModelError(f"{where}: {name} must be three numbers (x, y, z), got {value!r}") from None
    return number(where, name, x), number(where, name, y), number(where, name, z)
