# src/chd_atlas/validate/candidates.py
"""CND001-CND003: each nomination in `curation/candidate_genes.yaml` against the registries."""

from __future__ import annotations

from collections.abc import Collection, Iterable
from pathlib import Path

from chd_atlas.genes import GeneRegistry
from chd_atlas.issues import Severity, ValidationIssue
from chd_atlas.models.candidates import CandidateEntry


def validate_candidates(
    entries: Iterable[CandidateEntry],
    *,
    location: Path,
    symbols: GeneRegistry | None,
    known_publications: Collection[str] | None,
    published: Collection[str],
) -> list[ValidationIssue]:
    """CND001 the approved symbol, CND002 a registered study, CND003 already published.

    `symbols` or `known_publications` as None skips the check that needs it; the
    runner passes None for a registry that did not load, which has its own error
    (TBL008, CUR003). A gene `mirrors/genes.tsv` lacks is GEN006's, because a
    nominated gene is in the derived registry: CND001 says nothing about it.

    CND003 is a warning. The gate can admit a candidate through a ClinGen or
    GenCC refresh, and that refresh must not be refused for it.
    """
    issues: list[ValidationIssue] = []
    for entry in entries:
        here = f"{location}:{entry.gene}"
        approved = None if symbols is None else symbols.approved_symbol(entry.gene)
        if approved is not None and approved != entry.symbol:
            issues.append(
                ValidationIssue(
                    "CND001",
                    Severity.ERROR,
                    here,
                    f"symbol {entry.symbol!r} is not the approved symbol of {entry.gene}, "
                    f"which is {approved!r}",
                )
            )
        if known_publications is not None and entry.nominated_by not in known_publications:
            issues.append(
                ValidationIssue(
                    "CND002",
                    Severity.ERROR,
                    here,
                    f"{entry.nominated_by} nominates {entry.symbol} and is not in "
                    "curation/publications.yaml",
                )
            )
        if entry.gene in published:
            issues.append(
                ValidationIssue(
                    "CND003",
                    Severity.WARNING,
                    here,
                    f"{entry.symbol} is now admitted by the publication gate and is published "
                    "as a gene, not as a candidate; remove its nomination",
                )
            )
    return issues
