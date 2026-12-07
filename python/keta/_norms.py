"""Helpers of the domain submodules: call the extension, translate its errors, build the records."""

from __future__ import annotations

import dataclasses
from collections.abc import Callable, Mapping
from typing import Any, TypeVar

from keta import _keta
from keta._guard import check_units
from keta.errors import KetaError
from keta.errors import _from_extension as translate

__all__ = ["call", "check_units", "record", "frozen", "wrap"]

T = TypeVar("T")

def call(name: str, *args: Any, **kwargs: Any) -> Any:
    """The extension's function ``name`` called with the arguments, its errors as keta's."""
    return wrap(getattr(_keta, name), *args, **kwargs)

def wrap(fn: Callable[..., Any], *args: Any, **kwargs: Any) -> Any:
    """``fn`` called with the arguments, the extension's errors as keta's."""
    try:
        return fn(*args, **kwargs)
    except (KeyError, ValueError, RuntimeError) as e:
        raise translate(e) from None

def frozen(v: Any) -> Any:
    """A raw value with its lists as tuples (recursively), its numbers as floats or ints."""
    if isinstance(v, (list, tuple)):
        return tuple(frozen(x) for x in v)
    if isinstance(v, bool) or isinstance(v, int):
        return v
    if isinstance(v, float):
        return float(v)
    return v

def record(cls: type[T], d: Mapping[str, Any], *, rename: Mapping[str, str] | None = None,
           convert: Mapping[str, Callable[[Any], Any]] | None = None) -> T:
    """The frozen dataclass ``cls`` of the raw dict ``d``: each key is a field (renamed by
    ``rename``), so a key the kernel adds or drops surfaces here instead of being lost."""
    rename = rename or {}
    convert = convert or {}
    names = {f.name for f in dataclasses.fields(cls)}  # type: ignore[arg-type]
    kw: dict[str, Any] = {}
    for key, v in d.items():
        name = rename.get(key, key)
        if name not in names:
            raise KetaError(f"internal: {cls.__name__} has no field for the kernel's {key!r}")
        kw[name] = convert[name](v) if name in convert else frozen(v)
    return cls(**kw)
