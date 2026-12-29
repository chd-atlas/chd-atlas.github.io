# src/chd_atlas/build/candidates.py
"""The candidate section: genes a study nominates that no expert panel has established.

Everything here is written under `candidates/`, never under `genes/`, and no
published count, list or index includes a candidate (owner, 2026-12-28: "a
separated page looks logical"). The evidence is what a gene page shows, from the
same functions; what is missing is any classification, because the atlas makes
none (D12) and no authority has made one for congenital heart disease.
"""

from __future__ import annotations

from collections.abc import Collection, Iterable, Mapping, Sequence
from dataclasses import dataclass
from typing import Final

import polars as pl

from chd_atlas.build.bundles import _validity, evidence_payload
from chd_atlas.build.burden import BurdenRow, CombinedRow
from chd_atlas.build.cell_types import CellTypeExpression
from chd_atlas.build.emit import Emitter, Json
from chd_atlas.build.gene_literature import EMPTY_GENE_LITERATURE, GeneLiterature
from chd_atlas.build.identity import EMPTY_IDENTITY, GeneIdentity, identity_payload
from chd_atlas.build.paths import CANDIDATE_INDEX, candidate_bundle_path
from chd_atlas.build.profiles import ExpressionProfile
from chd_atlas.build.validity import GeneValidity, gene_validity, uncurated
from chd_atlas.identifiers import HgncId
from chd_atlas.models.candidates import CandidateEntry
from chd_atlas.models.literature import Publication

# Also printed on the candidate's register page, which collects no evidence.
NOT_ESTABLISHED: Final = (
    "Candidate gene. No expert panel has established this gene for congenital heart disease."
)
NOTICE: Final = (
    f"{NOT_ESTABLISHED} This page collects evidence for and against; it is not a classification."
)
# The same statement over the list, on its page and in its JSON.
INDEX_NOTICE: Final = (
    "No expert panel has established these genes for congenital heart disease. Each page "
    "collects evidence for and against; none is a classification."
)


@dataclass(frozen=True)
class Candidate:
    """One candidate as both its bundle and its page state it, derived once."""

    gene: str
    symbol: str
    entry: CandidateEntry
    by_atlas_author: bool
    # In-scope assessments, usually none; and those for every other disease.
    validity: GeneValidity
    other_validity: GeneValidity
    findings: int
    # Of `findings`, those from a study with no atlas author.
    independent_findings: int
    burden_rows: int

    @property
    def scope_assessments(self) -> list[tuple[str, str]]:
        """(source, classification term) of each in-scope record, once each.

        On the list as well as the page: a panel that disputed the gene is the
        strongest thing to say against it, and a reader may stop at the list.
        """
        return sorted({(r.source.value, r.classification_term) for r in self.validity.records})

    @property
    def other_diseases(self) -> list[str]:
        return sorted({record.disease_label for record in self.other_validity.records})


def other_disease_validity(
    clingen: pl.DataFrame,
    gencc: pl.DataFrame,
    *,
    scope: Collection[str],
    genes: Collection[str],
) -> dict[str, GeneValidity]:
    """What ClinGen and GenCC say about `genes` for every disease outside `scope`.

    The complement of what `build_site` passes `gene_validity`, so an assessment
    is in exactly one of the two. The frames are the mirrors as `read_table`
    returns them.
    """
    named = sorted(genes)
    clingen = clingen.filter(pl.col("gene").is_in(named))
    gencc = gencc.filter(pl.col("gene").is_in(named))
    diseases = {str(d) for frame in (clingen, gencc) for d in frame["disease"].to_list()}
    return gene_validity(clingen, gencc, in_scope=diseases - set(scope))


def describe_candidates(
    nominated: Iterable[CandidateEntry],
    candidates: Collection[str],
    *,
    symbols: Mapping[str, str],
    validity: Mapping[str, GeneValidity],
    other_validity: Mapping[str, GeneValidity],
    burden: Mapping[str, Sequence[BurdenRow]],
    literature: Mapping[str, GeneLiterature],
    publications: Mapping[str, Publication],
) -> tuple[Candidate, ...]:
    """`candidates` with what each page and the list say of it, in symbol order.

    Symbol order, never an order of evidence: a list that put the strongest
    first would be a ranking this atlas does not make.
    """
    described = []
    for entry in nominated:
        gene = str(entry.gene)
        if gene not in candidates:
            continue
        findings = literature.get(gene, EMPTY_GENE_LITERATURE)["findings"]
        described.append(
            Candidate(
                gene=gene,
                symbol=symbols.get(gene, gene),
                entry=entry,
                by_atlas_author=publications[entry.nominated_by].own_lab,
                validity=validity.get(gene, uncurated()),
                other_validity=other_validity.get(gene, uncurated()),
                findings=len(findings),
                independent_findings=sum(
                    not publications[finding["publication"]].own_lab for finding in findings
                ),
                burden_rows=len(burden.get(gene, ())),
            )
        )
    return tuple(sorted(described, key=lambda c: (c.symbol, c.gene)))


def build_candidates(
    described: Sequence[Candidate],
    emitter: Emitter,
    *,
    identities: Mapping[str, GeneIdentity],
    burden: Mapping[str, Sequence[BurdenRow]],
    combined: Mapping[str, Sequence[CombinedRow]],
    profiles: Mapping[str, ExpressionProfile],
    cell_types: Mapping[str, CellTypeExpression],
    concordance: Mapping[str, Json],
    literature: Mapping[str, GeneLiterature],
) -> None:
    """Emit `candidates/index.json` and one bundle per candidate.

    The index is written with no candidate too, as `genes/index.json` is, so a
    consumer never has to read a 404 as "none".
    """
    rows: list[Json] = []
    for candidate in described:
        gene, entry = candidate.gene, candidate.entry
        bundle = candidate_bundle_path(HgncId(gene))
        rows.append(
            {
                "gene": gene,
                "symbol": candidate.symbol,
                "nominated_by": str(entry.nominated_by),
                "by_atlas_author": candidate.by_atlas_author,
                "finding_count": candidate.findings,
                "finding_count_without_atlas_author": candidate.independent_findings,
                "burden_row_count": candidate.burden_rows,
                "scope_assessments": [
                    {"source": source, "classification_term": term}
                    for source, term in candidate.scope_assessments
                ],
                "other_diseases": list(candidate.other_diseases),
                "bundle": bundle,
            }
        )
        emitter.write_json(
            bundle,
            {
                "gene": gene,
                "symbol": candidate.symbol,
                "status": "candidate",
                "notice": NOTICE,
                "nomination": {
                    "nominated_by": str(entry.nominated_by),
                    "by_atlas_author": candidate.by_atlas_author,
                    "reason": entry.reason,
                    "nominated_on": entry.nominated_on.isoformat(),
                },
                "identity": identity_payload(identities.get(gene, EMPTY_IDENTITY)),
                "validity": _validity(candidate.validity),
                "other_validity": _validity(candidate.other_validity),
                **evidence_payload(
                    gene,
                    burden=burden,
                    combined=combined,
                    profiles=profiles,
                    cell_types=cell_types,
                    concordance=concordance,
                    literature=literature,
                ),
            },
        )
    emitter.write_json(CANDIDATE_INDEX, {"notice": INDEX_NOTICE, "candidates": rows})
