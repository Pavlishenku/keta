"""Options of a call, scoped by ``with keta.options(threads=4):`` (no process-wide state).

The value given to an analysis call (``threads=``) wins over the scope's;
without either, the factorization is sequential. The results are
bit-identical whatever the thread count.
"""

from __future__ import annotations

import contextlib
import contextvars
from collections.abc import Iterator
from typing import Any

from keta import _keta
from keta.errors import ModelError

_THREADS: contextvars.ContextVar[int | None] = contextvars.ContextVar("keta_threads", default=None)

def _check_threads(n: Any) -> int:
    if isinstance(n, bool) or not isinstance(n, int) or n < 0:
        raise ModelError(f"threads must be an int >= 0 (0: every core), got {n!r}")
    return n

class Options:
    """``keta.options``: ``with keta.options(threads=4): ...`` scopes the options of the calls
    inside it; ``keta.options.threads`` reads the current value (None: sequential)."""

    @contextlib.contextmanager
    def __call__(self, *, threads: int | None = None) -> Iterator[None]:
        token = _THREADS.set(None if threads is None else _check_threads(threads))
        try:
            yield
        finally:
            _THREADS.reset(token)

    @property
    def threads(self) -> int | None:
        """The thread count of the current scope (None: sequential)."""
        return _THREADS.get()

    def __repr__(self) -> str:
        return f"<keta.options: threads={self.threads}>"

options = Options()

@contextlib.contextmanager
def solver_threads(threads: int | None) -> Iterator[None]:
    """The extension's thread count for one call: the call's value, else the scope's, else 1."""
    n = _check_threads(threads) if threads is not None else (_THREADS.get() or 1)
    before = _keta.solver_threads()
    if n == before:
        yield
        return
    _keta.set_solver_threads(n)
    try:
        yield
    finally:
        _keta.set_solver_threads(before)
