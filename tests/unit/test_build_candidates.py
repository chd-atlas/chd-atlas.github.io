# tests/unit/test_build_candidates.py
"""The candidate section, read off two real builds.

`before` is the committed corpus with no nomination. `after` is the same corpus
with six, each there for one reason:

- PBX1: an approved finding by an atlas author and one by others, one of them an
  open question, an approved synthesis, and an unapproved third finding whose paper
  nothing else cites.
- SHOX2: an approved finding by an atlas author only, and a ClinGen record that found
  no relationship with a disease in scope.
- HCAR1: an unapproved finding only.
- QRICH1: no literature file, and a ClinGen dispute for a disease in scope.
- TBX1: published in `before`; its rows are cut from both validity mirrors, so it
  is a candidate in `after` with the same evidence. It has rows in every layer.
- TBX5: nominated and admitted by the gate, so it is a gene and no candidate.
"""

from __future__ import annotations

import gzip
import html
import json
import re
import shutil
from dataclasses import dataclass
from html.parser import HTMLParser
from pathlib import Path
from typing import Any

import pytest
from ruamel.yaml import YAML

from chd_atlas.build.pages import _MATRIX_LEAD_NOTE
from chd_atlas.build.runner import build_site
from chd_atlas.models.gene_literature import GeneLiteratureFile, synthesis_digest
from tests.unit._stamp import stamped_yaml

REPO = Path(__file__).parents[2]
PBX1, SHOX2, HCAR1, QRICH1 = "HGNC:8632", "HGNC:10854", "HGNC:4532", "HGNC:24713"
TBX1, TBX5 = "HGNC:11592", "HGNC:11604"
CANDIDATES = {PBX1, SHOX2, HCAR1, QRICH1, TBX1}
OWN, OTHER, WITHHELD = "PMID:42230622", "PMID:8988165", "PMID:98765401"
SECRET = "This summary was never approved."
DISPUTE = (
    f"{QRICH1}\tQRICH1\tMONDO:0005453\tcongenital heart disease\tAD\tSOP11\tDisputed\t"
    "2025-03-25T16:00:00.000Z\tCongenital Heart Disease Gene Curation Expert Panel\t"
    "https://search.clinicalgenome.org/kb/gene-validity/test\n"
)
NONE_FOUND = DISPUTE.replace(f"{QRICH1}\tQRICH1", f"{SHOX2}\tSHOX2").replace(
    "Disputed", "No Known Disease Relationship"
)
IN_SHORT = "PBX1 variants were found in <septal> defects."


def _finding(number: int, paper: str, *, approved: bool, extra: str = "") -> str:
    summary = f"Summary {number}." if approved else SECRET
    who = "    approved_by: A. Curator\n    approved_on: 2026-11-05\n" if approved else ""
    return f"""\
  - id: CHDA:LIT:{number:07d}
    publication: {paper}
    design: cohort_screen
    methods: [exome]
    count_unit: probands
    screened: 70
    carriers: {{de_novo: 2, inherited: 1, origin_unknown: 4}}
    variant_classes: [snv_indel]
    phenotypes: [HP:0001631]
    lesion_groups: [septal]
    syndromic: both
    shares_probands_with: unknown
    locators: [{{kind: in_text, element: Table 2}}]
    summary: {summary}
    extracted_by: agent:extract/test
{extra}{who}"""


def _literature(repo: Path, symbol: str, gene: str, papers: list[str], findings: str) -> None:
    triage = "".join(f"  - {{pmid: {p}, search: 1, decision: included}}\n" for p in papers)
    n = len(papers)
    text = (
        f"gene: {gene}\nsearches:\n"
        f"  - {{id: 1, source: pubmed, query: q, run_on: 2026-11-02, hits: {n}, new_hits: {n}}}\n"
        f"triage:\n{triage}findings:\n{findings}"
    )
    folder = repo / "curation" / "literature"
    folder.mkdir(exist_ok=True)
    (folder / f"{symbol}.yaml").write_text(stamped_yaml(text))


def _synthesis(path: Path, cites: str) -> None:
    """Add an approved one-sentence "In short", its digest taken from the file as it parses."""
    draft = (
        f"synthesis:\n  sentences:\n    - text: {IN_SHORT}\n      cites: [{cites}]\n"
        "  drafted_by: agent:gene-synthesis/test\n"
    )
    text = path.read_text() + draft
    file = GeneLiteratureFile.model_validate(YAML(typ="safe").load(text))
    assert file.synthesis is not None
    digest = synthesis_digest(file.synthesis, file.findings, [])
    path.write_text(
        f"{text}  approved_by: B. Person\n  approved_on: 2026-11-12\n  approved_digest: {digest}\n"
    )


def _nominations(*genes: tuple[str, str]) -> str:
    return "candidates:\n" + "".join(
        f"  - gene: {gene}\n    symbol: {symbol}\n    nominated_by: {OWN}\n"
        f"    reason: Reason for {symbol} & <why>.\n    nominated_on: 2026-12-28\n"
        for gene, symbol in genes
    )


def _corpus(target: Path) -> Path:
    target.mkdir()
    for name in ("curation", "mirrors"):
        shutil.copytree(REPO / name, target / name)
    shutil.rmtree(target / "curation" / "literature", ignore_errors=True)
    (target / "ontologies").symlink_to(REPO / "ontologies")
    return target


@dataclass(frozen=True)
class Site:
    out: Path

    def json(self, path: str) -> Any:
        return json.loads((self.out / path).read_text(encoding="utf-8"))

    def html(self, path: str) -> str:
        return (self.out / path).read_text(encoding="utf-8")

    def candidate(self, gene: str) -> Any:
        return self.json(f"candidates/{gene.replace(':', '_')}.json")

    def page(self, gene: str) -> str:
        return self.html(f"candidates/{gene.replace(':', '_')}.html")


@pytest.fixture(scope="module")
def before(tmp_path_factory: pytest.TempPathFactory) -> Site:
    root = tmp_path_factory.mktemp("before")
    repo = _corpus(root / "repo")
    (repo / "curation" / "candidate_genes.yaml").write_text("candidates: []\n")
    build_site(repo, root / "out")
    return Site(root / "out")


@pytest.fixture(scope="module")
def after(tmp_path_factory: pytest.TempPathFactory) -> Site:
    root = tmp_path_factory.mktemp("after")
    repo = _corpus(root / "repo")
    (repo / "curation" / "candidate_genes.yaml").write_text(
        _nominations(
            (PBX1, "PBX1"),
            (SHOX2, "SHOX2"),
            (HCAR1, "HCAR1"),
            (QRICH1, "QRICH1"),
            (TBX1, "TBX1"),
            (TBX5, "TBX5"),
        )
    )
    for name in ("clingen_gene_validity.tsv", "gencc_submissions.tsv"):
        path = repo / "mirrors" / name
        kept = [
            line
            for line in path.read_text(encoding="utf-8").splitlines(keepends=True)
            if f"{TBX1}\t" not in line
        ]
        path.write_text("".join(kept), encoding="utf-8")
    clingen = repo / "mirrors" / "clingen_gene_validity.tsv"
    header, *rows = clingen.read_text(encoding="utf-8").splitlines(keepends=True)
    # The mirror's own order, which SORT001 holds it to: gene, disease, inheritance, panel.
    rows = sorted(
        [*rows, DISPUTE, NONE_FOUND], key=lambda r: [r.split("\t")[i] for i in (0, 2, 4, 8)]
    )
    clingen.write_text("".join([header, *rows]), encoding="utf-8")
    with (repo / "curation" / "publications.yaml").open("a", encoding="utf-8") as handle:
        handle.write(
            f"  - id: {WITHHELD}\n    title: A paper only an unapproved finding cites.\n"
            "    journal: Test Journal\n    year: 2024\n    authors:\n      - Nobody A\n"
            "    study_type: case_control\n    own_lab: false\n"
        )
    question = "    review_status: not_accessible\n    review_note: Only the abstract was read.\n"
    _literature(
        repo,
        "PBX1",
        PBX1,
        [OWN, OTHER, WITHHELD],
        _finding(1, OWN, approved=True)
        + _finding(2, OTHER, approved=True, extra=question)
        + _finding(3, WITHHELD, approved=False),
    )
    _synthesis(repo / "curation" / "literature" / "PBX1.yaml", "CHDA:LIT:0000002")
    _literature(repo, "SHOX2", SHOX2, [OWN], _finding(4, OWN, approved=True))
    _literature(repo, "HCAR1", HCAR1, [WITHHELD], _finding(5, WITHHELD, approved=False))
    build_site(repo, root / "out")
    return Site(root / "out")


def test_a_candidate_has_one_bundle_and_no_place_among_the_genes(after: Site) -> None:
    """TBX5 is nominated and admitted: it is a gene, once, and no candidate."""
    written = {p.stem.replace("_", ":") for p in (after.out / "candidates").glob("HGNC_*.json")}
    assert written == CANDIDATES
    listed = {row["gene"] for row in after.json("genes/index.json")["genes"]}
    assert not listed & CANDIDATES
    assert not {p.stem.replace("_", ":") for p in (after.out / "genes").glob("*")} & CANDIDATES
    assert TBX5 in listed


def test_the_bundle_says_what_it_is_and_grades_nothing(after: Site) -> None:
    bundle = after.candidate(PBX1)
    assert set(bundle) == {
        "gene",
        "symbol",
        "status",
        "notice",
        "nomination",
        "identity",
        "validity",
        "other_validity",
        "burden",
        "burden_combined",
        "independent_datasets",
        "expression_profile",
        "cell_type_expression",
        "literature",
    }
    assert bundle["status"] == "candidate"
    assert bundle["nomination"] == {
        "nominated_by": OWN,
        "by_atlas_author": True,
        "reason": "Reason for PBX1 & <why>.",
        "nominated_on": "2026-12-28",
    }
    assert bundle["identity"]["ensembl_gene"].startswith("ENSG")


def test_a_gene_that_becomes_a_candidate_keeps_its_evidence_unchanged(
    before: Site, after: Site
) -> None:
    """TBX1 has rows in every layer, so a mapping the build forgot to pass shows here."""
    gene = before.json("genes/HGNC_11592.json")
    candidate = after.candidate(TBX1)
    for layer in ("burden", "burden_combined"):
        assert gene[layer]
    for layer in ("expression_profile", "cell_type_expression"):
        assert gene[layer]["datasets"]
    for layer in (
        "identity",
        "burden",
        "burden_combined",
        "independent_datasets",
        "expression_profile",
        "cell_type_expression",
        "literature",
    ):
        assert candidate[layer] == gene[layer], layer


def test_assessments_are_split_by_whether_the_disease_is_in_scope(after: Site) -> None:
    """PBX1's panel grade is for a kidney syndrome; QRICH1's added dispute is in scope."""
    scope = {term["id"] for term in after.json("scope.json")["terms"]}
    pbx1, qrich1 = after.candidate(PBX1), after.candidate(QRICH1)
    assert pbx1["validity"]["records"] == []
    assert "Definitive" in {r["classification_term"] for r in pbx1["other_validity"]["records"]}
    assert [r["classification_term"] for r in qrich1["validity"]["records"]] == ["Disputed"]
    for bundle in (pbx1, qrich1):
        assert not {r["disease"] for r in bundle["other_validity"]["records"]} & scope


def test_no_count_that_existed_changes_and_two_are_added(before: Site, after: Site) -> None:
    """TBX1 left the genes and TBX5's count is untouched; the candidates reach two counts only."""
    old, new = before.json("manifest.json")["counts"], after.json("manifest.json")["counts"]
    assert (old["candidate_genes"], old["candidate_findings"]) == (0, 0)
    assert (new["candidate_genes"], new["candidate_findings"]) == (5, 3)
    assert new["genes"] == old["genes"] - 1
    assert new["literature_findings"] == old["literature_findings"] == 0
    tbx1 = before.json("genes/HGNC_11592.json")
    assert new["burden_rows"] == old["burden_rows"] - len(tbx1["burden"])
    assert new["profile_genes"] == old["profile_genes"] - 1


def test_the_index_lists_the_candidates_by_symbol_and_counts_what_they_hold(after: Site) -> None:
    index = after.json("candidates/index.json")
    assert set(index) == {"notice", "candidates"}
    assert index["notice"] == INDEX_NOTICE
    rows = {row["symbol"]: row for row in index["candidates"]}
    assert list(rows) == ["HCAR1", "PBX1", "QRICH1", "SHOX2", "TBX1"]
    counted = {
        symbol: (row["finding_count"], row["finding_count_without_atlas_author"])
        for symbol, row in rows.items()
    }
    assert counted == {
        "TBX1": (0, 0),
        "HCAR1": (0, 0),
        "PBX1": (2, 1),
        "QRICH1": (0, 0),
        "SHOX2": (1, 0),
    }
    for row in rows.values():
        bundle = after.json(row["bundle"])
        assert row["burden_row_count"] == len(bundle["burden"])
        assert row["gene"] == bundle["gene"]
    # What an authority said about congenital heart disease is on the list too: a reader
    # who opens no page must not miss that a panel disputed the gene.
    assert {symbol: row["scope_assessments"] for symbol, row in rows.items()} == {
        "HCAR1": [],
        "PBX1": [],
        "QRICH1": [{"source": "clingen", "classification_term": "Disputed"}],
        "SHOX2": [{"source": "clingen", "classification_term": "No Known Disease Relationship"}],
        "TBX1": [],
    }
    assert rows["PBX1"]["other_diseases"] == sorted(
        {r["disease_label"] for r in after.candidate(PBX1)["other_validity"]["records"]}
    )


def test_an_unapproved_finding_reaches_no_byte(after: Site) -> None:
    for path in after.out.rglob("*"):
        if path.is_file():
            raw = path.read_bytes()
            text = (gzip.decompress(raw) if path.suffix == ".gz" else raw).decode("utf-8")
            assert SECRET not in text, path
            assert WITHHELD.removeprefix("PMID:") not in text, path
    assert after.candidate(HCAR1)["literature"]["pending_approval"] == 1


def test_search_finds_a_candidate_under_its_own_kind(after: Site) -> None:
    records = json.loads(gzip.decompress((after.out / "search/index.json.gz").read_bytes()))
    found = {r["id"]: r for r in records["records"] if r["kind"] == "candidate_gene"}
    assert set(found) == CANDIDATES
    assert not {r["id"] for r in records["records"] if r["kind"] == "gene"} & CANDIDATES
    assert "PBX1" in found[PBX1]["terms"]
    for record in found.values():
        assert (after.out / record["path"]).is_file()


NOTICE = (
    "Candidate gene. No expert panel has established this gene for congenital heart disease. "
    "This page collects evidence for and against; it is not a classification."
)
INDEX_NOTICE = (
    "No expert panel has established these genes for congenital heart disease. Each page "
    "collects evidence for and against; none is a classification."
)
NO_INDEPENDENT = "No approved finding from a study without an atlas author"


def _text(markup: str) -> str:
    """What a reader sees, in document order."""
    return " ".join(html.unescape(re.sub(r"<[^>]+>", " ", markup)).split())


def _headings(markup: str) -> list[str]:
    return [_text(h) for h in re.findall(r"<h2[^>]*>(.*?)</h2>", markup, re.S)]


def test_every_candidate_page_opens_with_what_it_is_not(after: Site) -> None:
    for gene in CANDIDATES:
        page = after.page(gene)
        assert _text(page).count(NOTICE) == 1, gene
        assert _text(page[: page.index("<h2")]).count(NOTICE) == 1, gene
    index = after.html("candidates/index.html")
    assert "No expert panel has established these genes for congenital heart disease" in _text(
        index[: index.index("<table")]
    )


class _Around(HTMLParser):
    """The classes of every element open around the first text that starts with `needle`."""

    def __init__(self, needle: str) -> None:
        super().__init__()
        self.needle, self.found = needle, None
        self._open: list[tuple[str, str]] = []

    def handle_starttag(self, tag: str, attrs: list[tuple[str, str | None]]) -> None:
        self._open.append((tag, dict(attrs).get("class") or ""))

    def handle_endtag(self, tag: str) -> None:
        while self._open and self._open.pop()[0] != tag:
            pass

    def handle_data(self, data: str) -> None:
        if self.found is None and data.strip().startswith(self.needle):
            self.found = {name for _, classes in self._open for name in classes.split()}


def test_the_notice_is_displayed_and_not_only_written(after: Site) -> None:
    """The stylesheet once hid `.notice`: the first version of these pages used it, and the
    one sentence that says what a candidate is was in the file and on nobody's screen."""
    pages = [(after.page(gene), "Candidate gene. No expert panel") for gene in CANDIDATES]
    pages.append((after.html("candidates/index.html"), "No expert panel has established these"))
    for page, notice in pages:
        around = _Around(notice)
        around.feed(page)
        hidden = set(re.findall(r"\.([\w-]+)\s*\{[^}]*display:\s*none", page))
        assert "scope-rule" in hidden  # a class that is hidden on purpose: the search works
        assert around.found and not around.found & hidden


def test_a_candidate_page_puts_the_assessments_before_the_evidence(after: Site) -> None:
    assert _headings(after.page(PBX1)) == [
        "Nomination",
        "Assessments for congenital heart disease",
        "Assessments for other diseases",
        "Literature",
        "Rare-variant association",
        "Developmental expression",
    ]


def test_the_nomination_names_the_study_and_its_atlas_author(after: Site) -> None:
    text = _text(after.page(PBX1))
    assert "Audain E et al. 2026 · study by an atlas author" in text
    assert "Reason for PBX1 & <why>." in text
    assert "2026-12-28" in text


def test_a_page_says_when_nobody_else_has_found_anything(after: Site) -> None:
    """PBX1 has one finding by others. SHOX2 has only an author's; HCAR1 and QRICH1 have none."""
    assert NO_INDEPENDENT not in _text(after.page(PBX1))
    for gene in (SHOX2, HCAR1, QRICH1):
        assert _text(after.page(gene)).count(NO_INDEPENDENT) == 1, gene


def test_a_clingen_dispute_is_stated_above_the_evidence(after: Site) -> None:
    text = _text(after.page(QRICH1))
    dispute = (
        "ClinGen's Congenital Heart Disease Gene Curation Expert Panel classifies QRICH1 as "
        "Disputed for congenital heart disease."
    )
    assert text.count(dispute) == 1
    assert text.index(dispute) < text.index("Assessments for other diseases")
    assert "No ClinGen panel or Gene Curation Coalition submitter has assessed PBX1" in _text(
        after.page(PBX1)
    )
    none_found = (
        "ClinGen's Congenital Heart Disease Gene Curation Expert Panel classifies SHOX2 as "
        "No Known Disease Relationship for congenital heart disease."
    )
    assert _text(after.page(SHOX2)).count(none_found) == 1
    # The stylesheet makes a small grey aside of any paragraph right after a heading,
    # whatever its class, so neither sentence may be one.
    for gene in (QRICH1, SHOX2):
        page = after.page(gene)
        assert ".layout h2 + p {" in page
        around = _Around("ClinGen's Congenital Heart Disease")
        around.feed(page)
        assert around.found and "notice-inline" in around.found, gene
        assert (
            re.search(r"</h2>\s*<p[^>]*>\s*(<strong>)?(ClinGen&#x27;s|These class)", page) is None
        )
        assert "These classifications are for" in page


def test_a_grade_for_another_disease_is_introduced_as_one(after: Site) -> None:
    """PBX1 is Definitive for a kidney syndrome; read alone, the word would mislead."""
    page = after.page(PBX1)
    section = page[page.index('id="other-diseases"') : page.index("<h2>Literature")]
    assert "Definitive" in section
    # Not "these are not about congenital heart disease": a syndrome outside the scope can
    # include a heart defect.
    assert (
        "These classifications are for diseases outside this atlas's scope, and each is for the "
        "disease it names. Such a disease can include a heart defect, but its classification "
        "does not establish the gene for congenital heart disease."
    ) in _text(section)
    assert "Definitive" not in page[: page.index('id="other-diseases"')]


def test_no_candidate_page_points_at_a_card_it_does_not_have(before: Site, after: Site) -> None:
    """TBX1's gene page compares the evidence matrix with its card; a candidate has no card."""
    assert "the card lists a study's surviving rows" in _text(before.html("genes/HGNC_11592.html"))
    for gene in CANDIDATES:
        assert "the card" not in _text(after.page(gene)), gene


def test_the_list_is_in_symbol_order_and_says_the_order_means_nothing(after: Site) -> None:
    page = after.html("candidates/index.html")
    links = re.findall(r'<a href="(HGNC_\d+\.html)">([^<]+)</a>', page)
    assert [symbol for _, symbol in links] == ["HCAR1", "PBX1", "QRICH1", "SHOX2", "TBX1"]
    assert "In symbol order. Neither the order nor a count says how strong the evidence is." in (
        _text(page)
    )
    row = _text(page[page.index(">PBX1<") : page.index(">QRICH1<")])
    # Two findings, one of them independent, and seven burden rows: six of the
    # nominating study and one of PMID:34324492.
    assert "Audain E et al. 2026 · study by an atlas author 2 1 7 none congenital" in row
    row = _text(page[page.index(">QRICH1<") : page.index(">SHOX2<")])
    assert " ClinGen: Disputed " in row


def test_an_approved_synthesis_reaches_the_candidate_page(after: Site) -> None:
    """The gene page prints it in its card. A candidate has no card, and the first version
    published the text in the JSON alone."""
    page = after.page(PBX1)
    assert after.candidate(PBX1)["literature"]["synthesis"]["approved_by"] == "B. Person"
    literature = _text(page[page.index("<h2>Literature") : page.index('id="rare-variants"')])
    assert literature.count("In short. PBX1 variants were found in <septal> defects (") == 1
    assert "approved by B. Person on 2026-11-12" in literature
    assert "In short." not in _text(after.page(SHOX2))


def _section(page: str, start: str, end: str) -> str:
    """A section's markup, without the wrappers that close after the page's last one."""
    return re.sub(r"(\s*</div>)*\s*$", "", page[page.index(start) : page.index(end)])


def test_a_candidate_page_draws_the_evidence_a_gene_page_draws(before: Site, after: Site) -> None:
    """TBX1 has rows in every layer, on its gene page and then on its candidate page: a layer
    the build forgot to pass to the candidate page would read as "no data" there."""
    gene, candidate = before.html("genes/HGNC_11592.html"), after.page(TBX1)
    expression = "<h2>Developmental expression"
    assert "cell type" in _text(gene[gene.index(expression) :])
    assert _section(candidate, expression, "</main>") == _section(gene, expression, "</main>")
    burden = '<h2 id="rare-variants">'
    assert _MATRIX_LEAD_NOTE in gene
    assert _section(candidate, burden, expression) == _section(
        gene.replace(_MATRIX_LEAD_NOTE, ""), burden, expression
    )


def test_a_page_says_when_the_nominating_studys_correction_is_not_mirrored(after: Site) -> None:
    """The nomination quotes corrected values, and the results below it are uncorrected."""
    said = (
        "The rare-variant results below are this study's before correction for multiple testing: "
        "the atlas does not mirror its corrected values."
    )
    for gene in CANDIDATES:
        rows = [r for r in after.candidate(gene)["burden"] if r["study"] == OWN]
        assert rows and all(r["pvalue_adjusted"] is None for r in rows)
        assert _text(after.page(gene)).count(said) == 1, gene


def test_a_candidates_register_links_back_to_its_candidate_page(after: Site) -> None:
    """PBX1's open question gets a register; a link to a gene page would be dead."""
    register = after.html("register/HGNC_8632.html")
    assert 'href="../candidates/HGNC_8632.html"' in register
    assert "No expert panel has established this gene for congenital heart disease." in _text(
        register
    )
    assert "the gene's page marks each one" in _text(register)
    assert "genes/HGNC_8632.html" not in register


def test_every_link_in_the_section_lands(before: Site, after: Site) -> None:
    """With candidates and with none: every page's menu links the list either way."""
    for site in (before, after):
        pages = [*sorted((site.out / "candidates").glob("*.html")), site.out / "index.html"]
        pages += sorted((site.out / "register").glob("*.html"))
        assert len(pages) >= 2
        for page in pages:
            text = page.read_text(encoding="utf-8")
            for href in re.findall(r'href="([^"]+)"', text):
                if href.startswith(("http://", "https://", "mailto:")):
                    continue
                path, _, fragment = html.unescape(href).partition("#")
                target = (page.parent / path).resolve() if path else page
                assert target.is_file(), (page.name, href)
                if fragment and target.suffix == ".html":
                    assert f'id="{fragment}"' in target.read_text(encoding="utf-8"), href
    assert "No gene is nominated at present." in _text(before.html("candidates/index.html"))


def test_the_menu_names_the_section_on_every_page(after: Site) -> None:
    menu = "CHD Atlas · Genes · Candidate genes · How to read this atlas"
    pages = list(after.out.rglob("*.html"))
    assert len(pages) > 100
    for page in pages:
        nav = re.search(r"<nav>(.*?)</nav>", page.read_text(encoding="utf-8"), re.S)
        assert nav is not None and _text(nav.group(1)) == menu, page.name


def test_the_front_page_counts_candidates_apart_from_the_genes(before: Site, after: Site) -> None:
    text = _text(after.html("index.html"))
    genes = after.json("manifest.json")["counts"]["genes"]
    assert f"{genes} genes published" in text
    assert (
        "Listed apart from these: 5 candidate genes that a study suggests and no expert panel "
        "has established." in text
    )
    assert "candidate genes that a study suggests" not in _text(before.html("index.html"))
