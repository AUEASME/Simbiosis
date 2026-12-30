"""Experiment-scoped strain lineage identifier counter."""

from __future__ import annotations


# Stable lineage IDs let the JSON diagnostics follow strains through
# co-infection, mutation, CI loss and lateral transfer.  The counter is reset
# at the start of every experiment so seeded runs stay reproducible.
_STRAIN_ID_COUNTER = 0


def _reset_strain_ids() -> None:
    global _STRAIN_ID_COUNTER
    _STRAIN_ID_COUNTER = 0


def _next_strain_id() -> int:
    global _STRAIN_ID_COUNTER
    _STRAIN_ID_COUNTER += 1
    return _STRAIN_ID_COUNTER


def _note_strain_id(strain_id: int) -> None:
    """Advance the lineage counter past an externally assigned strain id."""
    global _STRAIN_ID_COUNTER
    if strain_id > _STRAIN_ID_COUNTER:
        _STRAIN_ID_COUNTER = strain_id
