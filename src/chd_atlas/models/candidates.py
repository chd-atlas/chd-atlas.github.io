# src/chd_atlas/models/candidates.py
"""A gene a study nominates for congenital heart disease, before any panel has said so.

The publication gate admits a gene on an external authority's assessment and on
nothing else (D21, D37). A gene nominated here does not pass that gate: it is
shown in the candidate section, apart from the published genes, with the
curated evidence for and against it and no classification. Only an expert panel
can say whether the association holds.

No field names a person, for the reason `models/scope.py` gives: a nomination
is a study's, not this atlas's judgement of the gene.
"""

from __future__ import annotations

from datetime import date
from typing import Annotated, Final

from pydantic import BaseModel, ConfigDict, StringConstraints, model_validator

from chd_atlas.duplicates import duplicates
from chd_atlas.identifiers import HgncId, Pmid

_NonBlankStr = Annotated[str, StringConstraints(strip_whitespace=True, min_length=1)]

# The studies whose genes may be nominated (owner, 2026-12-28: "from now only my
# study suggest candidates. In the future we may extend that"). Extending it is
# a line here. It is by an atlas author, which every candidate page states.
NOMINATING_STUDIES: Final = frozenset({"PMID:42230622"})


class CandidateEntry(BaseModel):
    """One nomination: the gene, the study that suggests it, and what that study says."""

    model_config = ConfigDict(extra="forbid")

    gene: HgncId
    # Checked against `mirrors/genes.tsv` (CND001), so a mistyped id cannot
    # nominate a different gene from the one the curator named.
    symbol: _NonBlankStr
    nominated_by: Pmid
    # What the study reports for the gene, transcribed. Published on its page.
    reason: _NonBlankStr
    nominated_on: date

    @model_validator(mode="after")
    def the_study_may_nominate(self) -> CandidateEntry:
        if self.nominated_by not in NOMINATING_STUDIES:
            raise ValueError(
                f"{self.gene}: {self.nominated_by} may not nominate a candidate; "
                f"allowed: {', '.join(sorted(NOMINATING_STUDIES))}"
            )
        return self


class CandidateFile(BaseModel):
    """Top level of ``curation/candidate_genes.yaml``. Empty once every candidate has left."""

    model_config = ConfigDict(extra="forbid")

    candidates: list[CandidateEntry]

    @model_validator(mode="after")
    def genes_are_unique(self) -> CandidateFile:
        found = duplicates(entry.gene for entry in self.candidates)
        if found:
            raise ValueError(f"genes nominated more than once: {found}")
        return self
