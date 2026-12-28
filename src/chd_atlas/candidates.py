# src/chd_atlas/candidates.py
"""Which genes are candidates. The build, validation and the literature commands all ask here."""

from __future__ import annotations

from collections.abc import Collection, Iterable

from chd_atlas.models.candidates import CandidateEntry


def candidate_genes(
    nominated: Iterable[CandidateEntry], published: Collection[str]
) -> frozenset[str]:
    """The nominated genes the publication gate has not admitted.

    `published` is `build.validity.published_genes`' return. A gene the gate
    admits is a published gene and nothing else, from that same build on, so no
    gene is ever in both sections; validation then asks for the nomination to be
    removed (CND003).
    """
    return frozenset(str(entry.gene) for entry in nominated) - frozenset(published)
