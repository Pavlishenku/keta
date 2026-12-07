"""keta (桁) 2.0: bar-structure and bridge analysis, scriptable from Python.

A calculation is written like a design note: named objects instead of
integers, one indexing convention (everything keta numbers starts at 1),
named and tabular results, codes grouped by domain, errors that say where
and what to correct. SI units throughout (``keta.units`` writes them
readably); global Z up::

    import keta
    from keta.units import kN_m

    m = keta.Model()
    line = m.bars.line((0, 0, 0), (70, 0, 0), n=70,
                       section=m.sections.catalog("HEB600"), material=m.materials.steel())
    m.supports.add(line.nodes.at(x=0), block="dx dy dz rx rz")
    for x in (20, 50, 70):
        m.supports.roller(line.nodes.at(x=x), free="dx ry")
    G = m.cases.add("G", kind="permanent"); G.self_weight()
    Q = m.cases.add("Q", kind="variable");  Q.udl(line.bars, wz=-20 * kN_m)

The compiled extension ``keta._keta`` is private and raw: this package is
the only public surface.
"""

from __future__ import annotations

import importlib
from typing import Any

try:
    from keta import _keta
except ImportError as exc:  # pragma: no cover
    raise ImportError(
        "the compiled keta._keta extension is missing: build the CMake target `keta_python` "
        "and put <build>/python on PYTHONPATH"
    ) from exc

from keta import errors, files, kinds, params, units
from keta._model import Model
from keta._options import options
from keta.errors import ConvergenceError, KetaError, MechanismError, ModelError, NotFoundError, UnitWarning

__version__: str = _keta.__version__

_LAZY = ("results", "ec2", "ec3", "ec4", "ec8", "road", "rail", "footbridge", "soil", "fire", "wind", "prestress",
         "sections", "rc", "dynamics")
_AVAILABLE: tuple[str, ...] = ("results", "ec2", "ec3", "ec4", "ec8", "road", "rail", "footbridge", "soil", "fire", "wind", "rc", "prestress", "sections", "dynamics")

__all__: list[str] = [
    "Model", "options", "__version__",
    "KetaError", "ModelError", "MechanismError", "ConvergenceError", "NotFoundError", "UnitWarning",
    "units", "kinds", "params", "files", "errors",
    *_AVAILABLE,
]

def __getattr__(name: str) -> Any:
    if name in _AVAILABLE:
        mod = importlib.import_module(f"keta.{name}")
        globals()[name] = mod
        return mod
    raise AttributeError(f"module 'keta' has no attribute {name!r}")

def __dir__() -> list[str]:
    return sorted(__all__)
