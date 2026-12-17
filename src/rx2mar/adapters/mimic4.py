"""Deprecated v1 MIMIC-IV adapter stub (retired in rx2mar v2.1.3).

The legacy v1 adapter targeted obsolete `DrugOntology` v1 APIs and unqualified
temporary table names. Use `rx2mar.connect_mimic4()` / `rx2mar.Rx2MarEngine`
for all MIMIC-IV PostgreSQL extraction, or `scripts/v2_10a_build_mimic4.py`
to inspect the frozen analytical warehouse builder.
"""
from __future__ import annotations

import warnings
from ..engine import connect_mimic4

__all__ = ["Mimic4Extractor", "connect_mimic4"]


class Mimic4Extractor:
    """Retired v1 extractor; raises RuntimeError directing callers to `rx2mar.connect_mimic4()`."""

    def __init__(self, *args, **kwargs) -> None:
        warnings.warn(
            "rx2mar.adapters.mimic4.Mimic4Extractor was retired in v2.1.3; "
            "use rx2mar.connect_mimic4() / Rx2MarEngine instead.",
            DeprecationWarning,
            stacklevel=2,
        )
        raise RuntimeError(
            "Legacy v1 Mimic4Extractor has been retired. "
            "Use `db = rx2mar.connect_mimic4(dsn)` and `db.extract_events(...)` instead."
        )
