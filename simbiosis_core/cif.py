"""Lock-and-key CI module representation."""

from __future__ import annotations

from .constants import CIF_TYPES, _CIF_TYPE_MECHANISMS
from .helpers import _clamp


class CifModule:
    """One toxin-antitoxin tandem (a ``cifB``/``cifA``-like pair) in a repertoire.

    The 2024 study "Intra-lineage microevolution of Wolbachia leads to the
    emergence of new cytoplasmic incompatibility patterns" found that cidA
    and cidB variants are *always located within tandems* and that a strain's
    full set of variants (its "cid repertoire") determines which males it can
    rescue.  A ``CifModule`` is one such tandem, so a strain carries a list of
    them instead of a single flat pair:

    ``toxin`` / ``antitoxin``
        Lock-and-key specificity bit vectors (the lock-and-key abstraction of
        the TA model; "From Wolbachia genomics to phenotype ... multiplicity of
        compatibility types", 2022; "Crystal Structures of Wolbachia CidA and
        CidB ...", 2022).  They start cognate, then diverge by recombination.

    ``toxin_state`` / ``antitoxin_state``
        ``"functional"``, ``"degraded"`` or ``"absent"`` for each locus
        independently, because toxins degrade first and an antitoxin can only
        be lost afterwards (2024 Discussion).

    ``copies``
        Amplification of the tandem.  Extra copies raise toxin dosage (the 2024
        paper reports cidB copy-number differences between lines); antitoxin
        copy number did not correlate with hatch rate there, so it does not
        change rescue.

    ``family``
        ``"cid"`` (amplified, polymorphic) or ``"cin"`` (always monomorphic in
        wPip, 2024); cin modules never mutate, recombine or amplify.

    ``cif_type``
        Phylogenetic Type I-V of the tandem (Martinez et al. 2020, "Life and
        Death of Selfish Genes", MBE 38:2-15).  Type I is the cid-like
        deubiquitinase clade, Types II-IV are the conserved cin-like
        PD-(D/E)XK nuclease clade, and Type V is a divergent assemblage with
        diverse accessory domains.  Recombination is restricted to modules of
        the same Type because the paper found 82/83 recombination events
        within a Type and none between Types.

    ``activity``
        Per-module catalytic efficiency, default 1.0.  A single hypomorphic
        mutation in the toxin catalytic domain multiplies this by
        ``HYPOMORPH_ACTIVITY_FACTOR`` (~1/2.4), calibrated to the CidB V875L
        DUB-domain mutation that reduced deubiquitylation efficiency ~2.4-fold
        and transgenic CI strength ~2.6-fold (Beckmann et al. 2021, PNAS
        118:e2113271118).  Unlike a degraded/truncated toxin, a hypomorph can
        be partly compensated by higher copy number or density; rescue via its
        antitoxin is unaffected.
    """

    __slots__ = (
        "toxin",
        "antitoxin",
        "toxin_state",
        "antitoxin_state",
        "copies",
        "family",
        "cif_type",
        "activity",
    )

    def __init__(
        self,
        toxin: list[int] | None = None,
        antitoxin: list[int] | None = None,
        toxin_state: str = "functional",
        antitoxin_state: str = "functional",
        copies: int = 1,
        family: str = "cid",
        cif_type: str = "I",
        activity: float = 1.0,
    ) -> None:
        if cif_type not in CIF_TYPES:
            raise ValueError(f"cif_type must be one of {', '.join(CIF_TYPES)}.")
        self.toxin = [] if toxin is None else toxin
        self.antitoxin = [] if antitoxin is None else antitoxin
        self.toxin_state = toxin_state
        self.antitoxin_state = antitoxin_state
        self.copies = copies
        self.family = family
        self.cif_type = cif_type
        self.activity = _clamp(float(activity), 0.0, 1.0)

    @property
    def mechanism(self) -> str:
        """Catalytic mechanism inferred from the cif Type (Martinez 2020)."""
        return _CIF_TYPE_MECHANISMS.get(self.cif_type, "diverse")

    def copy(self) -> "CifModule":
        clone = CifModule.__new__(CifModule)
        clone.toxin = self.toxin.copy()
        clone.antitoxin = self.antitoxin.copy()
        clone.toxin_state = self.toxin_state
        clone.antitoxin_state = self.antitoxin_state
        clone.copies = self.copies
        clone.family = self.family
        clone.cif_type = self.cif_type
        clone.activity = self.activity
        return clone

    def describe(self) -> dict:
        """JSON-friendly module description for ``strainMetadata``."""
        return {
            "toxin": list(self.toxin),
            "antitoxin": list(self.antitoxin),
            "toxinState": self.toxin_state,
            "antitoxinState": self.antitoxin_state,
            "copies": self.copies,
            "family": self.family,
            "type": self.cif_type,
            "mechanism": self.mechanism,
            "activity": self.activity,
        }
