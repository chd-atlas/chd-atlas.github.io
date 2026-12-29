# tests/unit/test_candidates.py
"""Candidate genes: who may nominate one, which genes are one, and what is refused."""

from __future__ import annotations

import re
from datetime import date
from pathlib import Path
from typing import Any

import pytest
from pydantic import ValidationError
from ruamel.yaml import YAML

from chd_atlas.candidates import candidate_genes
from chd_atlas.genes import GeneRegistry
from chd_atlas.issues import Severity
from chd_atlas.models.candidates import NOMINATING_STUDIES, CandidateEntry, CandidateFile
from chd_atlas.validate.candidates import validate_candidates

STUDY = "PMID:42230622"


def _entry(gene: str = "HGNC:8632", symbol: str = "PBX1", **changes: Any) -> dict[str, Any]:
    return {
        "gene": gene,
        "symbol": symbol,
        "nominated_by": STUDY,
        "reason": "Table 1: known CHD gene, no.",
        "nominated_on": date(2026, 12, 28),
        **changes,
    }


def test_one_study_nominates_today() -> None:
    """Owner, 2026-12-28: "from now only my study suggest candidates"."""
    assert frozenset({"PMID:42230622"}) == NOMINATING_STUDIES


def test_each_nomination_states_both_of_the_studys_corrections_and_what_they_show() -> None:
    """Table 1 of PMID:42230622 corrects twice. The first version quoted the FDR alone, the
    kinder of the two, and did not say that QRICH1 misses both thresholds."""
    path = Path(__file__).parents[2] / "curation" / "candidate_genes.yaml"
    entries = CandidateFile.model_validate(YAML(typ="safe").load(path.read_text())).candidates
    assert len(entries) == 4
    for entry in entries:
        found = re.search(
            r"FDR-adjusted P = (\S+), Bonferroni-adjusted P = (\S+), over 32,702 tests",
            entry.reason,
        )
        assert found is not None, entry.symbol
        fdr, bonferroni = (float(value) < 0.05 for value in found.groups())
        assert fdr or not bonferroni
        verdict = {
            (True, True): "It passes the study's genome-wide threshold (Bonferroni, 5%).",
            (True, False): "It passes the study's 5% FDR threshold, not its genome-wide one "
            "(Bonferroni, 5%).",
            (False, False): "It passes neither the study's 5% FDR threshold nor its genome-wide "
            "one (Bonferroni, 5%).",
        }[fdr, bonferroni]
        assert verdict in entry.reason, entry.symbol


@pytest.mark.parametrize(
    ("entries", "said"),
    [
        ([_entry(nominated_by="PMID:1")], "PMID:42230622"),
        ([_entry(), _entry()], "HGNC:8632"),
        ([_entry(curator="A. Person")], "curator"),
        ([_entry(reason="  ")], "reason"),
    ],
)
def test_a_nomination_the_rules_do_not_allow_is_refused(
    entries: list[dict[str, Any]], said: str
) -> None:
    with pytest.raises(ValidationError) as refused:
        CandidateFile.model_validate({"candidates": entries})
    assert said in str(refused.value)


def test_a_file_whose_last_candidate_left_still_loads() -> None:
    assert CandidateFile.model_validate({"candidates": []}).candidates == []


def test_a_candidate_is_nominated_and_not_published() -> None:
    nominated = [
        CandidateEntry.model_validate(_entry()),
        CandidateEntry.model_validate(_entry("HGNC:24713", "QRICH1")),
    ]
    assert candidate_genes(nominated, {"HGNC:24713", "HGNC:11604"}) == {"HGNC:8632"}


def _issues(
    entry: dict[str, Any],
    *,
    publications: set[str] | None = None,
    published: set[str] | None = None,
) -> list[tuple[str, Severity]]:
    symbols = GeneRegistry(
        [{"hgnc_id": "HGNC:8632", "symbol": "PBX1", "aliases": None, "prev_symbols": "PRL"}]
    )
    issues = validate_candidates(
        [CandidateEntry.model_validate(entry)],
        location=Path("candidate_genes.yaml"),
        symbols=symbols,
        known_publications={STUDY} if publications is None else publications,
        published=published or set(),
    )
    return [(issue.code, issue.severity) for issue in issues]


def test_a_sound_nomination_reports_nothing() -> None:
    assert _issues(_entry()) == []


@pytest.mark.parametrize("symbol", ["PRL", "PBX2"])
def test_only_the_approved_symbol_names_a_candidate(symbol: str) -> None:
    assert _issues(_entry(symbol=symbol)) == [("CND001", Severity.ERROR)]


def test_a_gene_the_registry_lacks_is_left_to_gen006() -> None:
    """One cause, one report: GEN006 names a derived gene `genes.tsv` lacks."""
    assert _issues(_entry(gene="HGNC:999999")) == []


def test_the_nominating_study_must_be_registered() -> None:
    assert _issues(_entry(), publications={"PMID:1"}) == [("CND002", Severity.ERROR)]


def test_a_nominated_gene_the_gate_admits_is_a_warning_not_a_refusal() -> None:
    """A ClinGen or GenCC refresh must not be refused because it admitted a candidate."""
    assert _issues(_entry(), published={"HGNC:8632"}) == [("CND003", Severity.WARNING)]
