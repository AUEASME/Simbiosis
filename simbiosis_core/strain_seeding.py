"""Declarative specifications for targeted multi-strain experiments.

The standard Simbiosis founder logic gives every initially infected host all
founder strains.  Targeted drivers for replacement, horizontal transfer and
co-infection experiments instead need to seed a named strain into an
independent subset of hosts, optionally on a later day.  ``StrainSeed`` is the
small, explicit description consumed by ``SimulationEngine.add_strain_seed``.
"""

from __future__ import annotations

from dataclasses import dataclass, field


@dataclass(frozen=True)
class StrainSeed:
    """One named strain introduction into a simulated population.

    Parameters
    ----------
    name:
        Human-readable label recorded in introduction events and lineage
        metadata.
    day:
        Simulated day on which the introduction happens.  Day 0 means the
        initial population before the first activity pass.
    count / fraction:
        Exactly one of ``count`` (number of hosts) or ``fraction`` (fraction
        of eligible hosts) should be supplied.  Fractions are rounded to the
        nearest integer and clipped to the candidate pool.
    sex:
        ``"both"``, ``"male"`` or ``"female"`` selects the eligible hosts.
    target:
        ``"uninfected"`` only infects currently uninfected hosts, which is the
        usual competition/replacement setup.  ``"any"`` allows introduction
        into already infected hosts to create co-infection.
    overrides:
        Optional attribute overrides applied to a shallow copy of the
        experiment parameters before constructing the founder strain.  This
        permits distinct CI traits, module counts/types and specificities for
        the introduced strain without changing the resident strain.
    """

    name: str
    day: int = 0
    count: int | None = None
    fraction: float | None = None
    sex: str = "both"
    target: str = "uninfected"
    overrides: dict[str, object] = field(default_factory=dict)
