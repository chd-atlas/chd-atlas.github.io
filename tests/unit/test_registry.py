"""`chd_atlas.registry`: the gene registry the atlas derives from its scope and mirrors."""

from __future__ import annotations

from pathlib import Path

import polars as pl
import pytest

from chd_atlas.registry import RegistryUnavailable, derive_registry, derive_registry_from_root
from chd_atlas.tables import TABLE_SCHEMAS, read_table

REPO_ROOT = Path(__file__).parent.parent.parent


def test_the_derived_registry_is_the_committed_one() -> None:
    """The derivation reproduces `mirrors/genes.tsv`'s 191 genes exactly.

    Measured 2026-12-28 on the committed corpus (105 scope terms, 4 nominations): 191 genes,
    187 of them named by a mirror. The
    ClinGen mirror names 137 of them against an in-scope disease and the GenCC
    mirror all 187, so 50 come from GenCC alone and none from ClinGen alone: on
    this corpus a derivation that ignored ClinGen would still pass here, which is
    why the synthetic test below keeps a ClinGen-only gene. (2026-11-10, 105
    terms: 185, 134 and 51, equal then to the registry the former
    `scripts/convert_hgnc.py` wrote.)
    """
    genes, _ = read_table(REPO_ROOT / "mirrors" / "genes.tsv", TABLE_SCHEMAS["genes"])
    assert genes is not None
    committed = frozenset(genes["hgnc_id"].to_list())

    derived = derive_registry_from_root(REPO_ROOT)

    assert len(committed) == 191
    assert derived == committed


def _validity(rows: list[tuple[str | None, str]]) -> pl.DataFrame:
    return pl.DataFrame(
        {"gene": [gene for gene, _ in rows], "disease": [disease for _, disease in rows]},
        schema={"gene": pl.String, "disease": pl.String},
    )


def test_the_registry_counts_only_in_scope_diseases_from_both_mirrors() -> None:
    """A is ClinGen in scope, B is GenCC in scope, C is named in both, never in scope.

    A row with no gene names nothing, and the scope is read once from an iterator.
    N is named by neither mirror and is in the registry because it is nominated.
    """
    in_scope, out_of_scope = "MONDO:0007732", "MONDO:0012033"
    clingen = _validity([("HGNC:A", in_scope), ("HGNC:C", out_of_scope), (None, in_scope)])
    gencc = _validity([("HGNC:B", in_scope), ("HGNC:C", out_of_scope)])

    derived = derive_registry(
        iter([in_scope, "MONDO:0000001"]), clingen, gencc, nominated=iter(["HGNC:N", "HGNC:A"])
    )

    assert derived == frozenset({"HGNC:A", "HGNC:B", "HGNC:N"})
    assert isinstance(derived, frozenset)


def test_an_unreadable_nomination_file_refuses_rather_than_dropping_the_candidates(
    tmp_path: Path,
) -> None:
    """An ingest filtered to a registry without them would delete their rows."""
    (tmp_path / "curation").mkdir()
    (tmp_path / "curation" / "chd_scope.yaml").write_text(
        (REPO_ROOT / "curation" / "chd_scope.yaml").read_text()
    )
    (tmp_path / "curation" / "candidate_genes.yaml").write_text("candidates: none\n")
    with pytest.raises(RegistryUnavailable, match="candidate_genes.yaml"):
        derive_registry_from_root(tmp_path)
