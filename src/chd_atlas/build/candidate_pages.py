# src/chd_atlas/build/candidate_pages.py
"""The HTML of the candidate section: one page per candidate, and their list.

The evidence sections are the gene page's own functions, imported. What this
module adds is everything a reader needs before the evidence: that no panel has
established the gene, which study suggests it and whose study that is, and what
ClinGen and GenCC have said, for congenital heart disease and for anything else.
"""

from __future__ import annotations

import html
from collections.abc import Mapping, Sequence
from typing import Final

from chd_atlas.build.burden import BurdenRow, CombinedRow
from chd_atlas.build.candidates import INDEX_NOTICE, NOTICE, Candidate
from chd_atlas.build.cell_types import EMPTY_CELL_TYPE_EXPRESSION, CellTypeExpression
from chd_atlas.build.emit import Emitter
from chd_atlas.build.gene_literature import EMPTY_GENE_LITERATURE, GeneLiterature
from chd_atlas.build.identity import EMPTY_IDENTITY, GeneIdentity
from chd_atlas.build.pages import (
    _OWN_LAB_MARK,
    _VALIDITY_HEADERS,
    _burden_section,
    _card_synthesis,
    _expression_section,
    _identity_block,
    _listed_records,
    _literature_section,
    _paper_link,
    _validity_row,
)
from chd_atlas.build.paths import (
    CANDIDATE_INDEX_PAGE,
    candidate_bundle_path,
    candidate_page_path,
    register_page_path,
)
from chd_atlas.build.profiles import EMPTY_EXPRESSION_PROFILE, ExpressionProfile
from chd_atlas.build.render import Markup, Row, chip, data_table, document
from chd_atlas.build.validity import GeneValidity
from chd_atlas.identifiers import HgncId
from chd_atlas.models.cohort import Cohort
from chd_atlas.models.dataset import Dataset
from chd_atlas.models.literature import Publication
from chd_atlas.models.phases import CardiacPhaseFile
from chd_atlas.vocab import CONTESTED, Classification, ValiditySource

_NO_INDEPENDENT_FINDING: Final = "<p>No approved finding from a study without an atlas author.</p>"
_SOURCE_NAMES: Final = {
    ValiditySource.CLINGEN.value: "ClinGen",
    ValiditySource.GENCC.value: "GenCC",
}
_NOT_MIRRORED: Final = (
    "<p>The rare-variant results below are this study&#x27;s before correction for multiple "
    "testing: the atlas does not mirror its corrected values.</p>"
)
# A `div`: right after a heading the stylesheet mutes any `p` (`.layout h2 + p`), whatever
# its class. The same goes for an objection in `_assessments`.
_OTHER_DISEASES: Final = (
    '<div class="notice-inline">These classifications are for diseases outside this atlas&#x27;s '
    "scope, and each is for the disease it names. Such a disease can include a heart defect, but "
    "its classification does not establish the gene for congenital heart disease.</div>"
)
_INDEX_HEADERS: Final = (
    "gene",
    "suggested by",
    "approved findings",
    "of those, from studies without an atlas author",
    "rare-variant results",
    "assessed for congenital heart disease",
    "assessed for other diseases",
)


def _notice(text: str) -> str:
    """What a candidate is not, first in the page's own content, below the research-use box."""
    return f'<p class="notice-inline" role="note"><strong>{html.escape(text)}</strong></p>'


def _nominated_by(candidate: Candidate, publications: Mapping[str, Publication]) -> str:
    """The nominating study, linked, and marked where an atlas author wrote it."""
    mark = _OWN_LAB_MARK if candidate.by_atlas_author else ""
    return f"{_paper_link(str(candidate.entry.nominated_by), publications).html}{mark}"


def _nomination(
    candidate: Candidate, publications: Mapping[str, Publication], burden: Sequence[BurdenRow]
) -> str:
    """Who suggested the gene, when and why.

    The reason quotes the study's corrected values, so where the rows mirrored from that
    study carry none, a sentence says the results further down are the uncorrected ones.
    """
    entry = candidate.entry
    own = [row for row in burden if row.study == str(entry.nominated_by)]
    uncorrected = bool(own) and all(row.pvalue_adjusted is None for row in own)
    return (
        '<h2 id="nomination">Nomination</h2>'
        f"<p>Suggested by {_nominated_by(candidate, publications)}. "
        f"Listed here on {entry.nominated_on.isoformat()}.</p>"
        f"<p>{html.escape(entry.reason)}</p>"
        + (_NOT_MIRRORED if uncorrected else "")
        + ("" if candidate.independent_findings else _NO_INDEPENDENT_FINDING)
    )


def _table(validity: GeneValidity, symbol: str, table_id: str) -> str:
    panel, listed = _listed_records(validity)
    rows = [_validity_row(record, symbol) for record in (*panel, *listed)]
    return f'<div class="scroll">{data_table(_VALIDITY_HEADERS, rows, table_id=table_id)}</div>'


def _assessments(candidate: Candidate) -> str:
    """What the authorities say: in scope first, any ClinGen objection in words above it.

    A panel that disputed or refuted the gene, or looked and found nothing, is
    the strongest thing this page can say against it, so it is a sentence and
    not only a row.
    """
    symbol = html.escape(candidate.symbol)
    objections = "".join(
        '<div class="notice-inline"><strong>'
        f"ClinGen&#x27;s {html.escape(record.gcep or 'expert panel')} classifies "
        f"{symbol} as {html.escape(record.classification_term)} for "
        f"{html.escape(record.disease_label)}.</strong></div>"
        for record in candidate.validity.records
        if record.source is ValiditySource.CLINGEN
        and (
            record.classification in CONTESTED
            or record.classification is Classification.NO_KNOWN_ASSOCIATION
        )
    )
    in_scope = (
        objections + _table(candidate.validity, candidate.symbol, "scope-validity-table")
        if candidate.validity.records
        else f"<p>No ClinGen panel or Gene Curation Coalition submitter has assessed {symbol} "
        "for a disease in this atlas&#x27;s scope.</p>"
    )
    other = (
        _OTHER_DISEASES + _table(candidate.other_validity, candidate.symbol, "other-validity-table")
        if candidate.other_validity.records
        else "<p>No ClinGen panel or Gene Curation Coalition submitter has assessed "
        f"{symbol} for any other disease.</p>"
    )
    return (
        '<h2 id="scope-diseases">Assessments for congenital heart disease</h2>'
        + in_scope
        + '<h2 id="other-diseases">Assessments for other diseases</h2>'
        + other
    )


def build_candidate_pages(
    described: Sequence[Candidate],
    emitter: Emitter,
    *,
    identities: Mapping[str, GeneIdentity],
    publications: Mapping[str, Publication],
    burden: Mapping[str, Sequence[BurdenRow]],
    combined: Mapping[str, Sequence[CombinedRow]],
    cohorts: Mapping[str, Cohort],
    families: tuple[frozenset[str], ...],
    axes: tuple[tuple[str, str], ...],
    profiles: Mapping[str, ExpressionProfile],
    datasets: Mapping[str, Dataset],
    phases: CardiacPhaseFile | None,
    cell_types: Mapping[str, CellTypeExpression],
    literature: Mapping[str, GeneLiterature],
    phenotype_labels: Mapping[str, str],
) -> None:
    """Emit `candidates/<slug>.html` per candidate, and `candidates/index.html` always.

    The list is written with no candidate too, because the menu on every page
    links it. Every mapping is the one the gene pages are built from.
    """
    for candidate in described:
        gene = candidate.gene
        register = "../" + register_page_path(HgncId(gene))
        record = literature.get(gene, EMPTY_GENE_LITERATURE)
        body = (
            f'<div class="layout"><aside class="rail"><h1>{html.escape(candidate.symbol)}</h1>'
            + _identity_block(gene, identities.get(gene, EMPTY_IDENTITY))
            + f"<p><code>{html.escape(gene)}</code></p><p>{chip('candidate', kind='ungraded')}</p>"
            + '<p><a href="../methods.html#candidates">What a candidate is</a> &middot; '
            + f'<a href="../{html.escape(candidate_bundle_path(HgncId(gene)))}">'
            + "this gene as JSON</a></p></aside>"
            + f"<div>{_notice(NOTICE)}"
            + _nomination(candidate, publications, burden.get(gene, ()))
            + _assessments(candidate)
            + _literature_section(
                record,
                publications,
                phenotype_labels,
                register,
                lead=_card_synthesis(record["synthesis"], record["findings"], publications, ()),
            )
            + _burden_section(
                burden.get(gene, ()),
                publications,
                cohorts,
                families,
                axes,
                combined.get(gene, ()),
                has_card=False,
            )
            + _expression_section(
                profiles.get(gene, EMPTY_EXPRESSION_PROFILE),
                datasets,
                phases,
                cell_types.get(gene, EMPTY_CELL_TYPE_EXPRESSION),
                gene=candidate.symbol,
            )
            + "</div></div>"
        )
        emitter.write_text(
            candidate_page_path(HgncId(gene)),
            document(
                title=f"{candidate.symbol}, candidate gene — CHD Atlas", root="../", body=body
            ),
        )
    _build_index(described, emitter, publications)


def _build_index(
    described: Sequence[Candidate], emitter: Emitter, publications: Mapping[str, Publication]
) -> None:
    rows = [
        Row(
            cells=(
                Markup(
                    f'<a href="{html.escape(candidate_page_path(HgncId(c.gene)).split("/")[-1])}">'
                    f"{html.escape(c.symbol)}</a>"
                ),
                Markup(_nominated_by(c, publications)),
                str(c.findings),
                str(c.independent_findings),
                str(c.burden_rows),
                "; ".join(
                    f"{_SOURCE_NAMES[source]}: {term}" for source, term in c.scope_assessments
                )
                or "none",
                "; ".join(c.other_diseases) or "none",
            )
        )
        for c in described
    ]
    listing = (
        "<p>In symbol order. Neither the order nor a count says how strong the evidence is. "
        "Findings and results are counted whether they support the gene or not.</p>"
        f'<div class="scroll">{data_table(_INDEX_HEADERS, rows, "candidates-table")}</div>'
        if rows
        else "<p>No gene is nominated at present.</p>"
    )
    emitter.write_text(
        CANDIDATE_INDEX_PAGE,
        document(
            title="Candidate genes — CHD Atlas",
            root="../",
            body=(
                "<h1>Candidate genes</h1>"
                f"{_notice(INDEX_NOTICE)}"
                "<p>A study suggested each of these genes. They are not among the atlas&#x27;s "
                'published genes. <a href="../methods.html#candidates">How a gene enters and '
                "leaves this list</a>.</p>" + listing
            ),
        ),
    )
