"""The locus figure draws what the call counts, and a dashed outline means only "search hit, no model".

Plan: docs/superpowers/plans/2026-12-31-review-followups.md, workstream A. The real fixture
`af293_mat1-2_record.yaml` is `matpredict detect --preset v0.9.1 --phylum Ascomycota --genetic-code 1` on the
A. fumigatus Af293 MAT1-2 record's own locus.gbk (db/Ascomycota/Eurotiales/746128_af293_MAT_MAT1-2), commit 47d5931,
run 2026-12-30. Before the change its figure drew 13 genes, the two real MAT genes with a dashed outline.
"""
from __future__ import annotations

import html
import re
from pathlib import Path

import yaml

from MATPredict.report.html import render_genome_report
from MATPredict.report.html import REPORT_FORMAT
from MATPredict.report.svg import (NOT_COUNTED, SET_ASIDE, drawn_genes, figure_keys, hidden_genes, hide_reason,
                                   is_drawn, locus_svg)

FIXTURES = Path(__file__).parent / "fixtures"


def _gene(name, start, end, status="polished_agree", role="core_MAT", **kw):
    return {"gene": name, "role": role, "contig": "c1", "start": start, "end": end, "strand": "+", "identity": 90.0,
            "coverage": 95.0, "reference_record": "rec", "method": "miniprot_refine", "status": status,
            "alternate_model": None, "exons": [{"start": start, "end": end}], "evalue": 1e-50, "bitscore": 300.0, **kw}


def _call(genes, ignored=None, idiomorph="MAT1-2", **kw):
    return {"family": "Ascomycota:MAT", "contig": "c1", "start": 1, "end": 9000, "idiomorph": idiomorph, **kw,
            "confidence": "high", "gene_evidence": genes, "segments": [{"contig": "c1", "start": 1, "end": 9000}],
            **({"confidence_ignored_genes": ignored} if ignored else {})}


def _glyphs(svg: str) -> dict[str, str]:
    """{gene label: 'role status' classes} for each gene group in the SVG."""
    out = {}
    for cls, body in re.findall(r'<g class="gene ([^"]+)">(.*?)</g>', svg, re.S):
        out[re.search(r'class="gene-label"[^>]*>([^<(]+?)(?: \(|<)', body).group(1)] = cls
    return out


ALT = {"contig": "c1", "start": 2900, "end": 3600, "strand": "+", "identity": 88.0, "method": "exonerate_refine",
       "exons": [{"start": 2900, "end": 3600}]}
GENES = [
    _gene("SLA2", 100, 1500, role="flanking_conserved"),
    _gene("MAT1-2-1", 3000, 3600, status="polished_disagree", alternate_model=ALT),
    _gene("MAT1-2-7", 4000, 4100, status="unpolished"),                 # own idiomorph, no model: drawn dashed
    _gene("MAT1-1-3", 3100, 3200, status="unpolished", lost_to="MAT1-2-1"),
    _gene("MAT1-1-1", 6000, 6100, status="unpolished"),                 # other idiomorph, weak, not counted
]
CALL = _call(GENES, ignored=["MAT1-1-1", "MAT1-1-3"])


def test_set_aside_and_not_counted_genes_are_not_drawn():
    assert [g["gene"] for g in drawn_genes(CALL)] == ["SLA2", "MAT1-2-1", "MAT1-2-7"]
    assert hidden_genes(CALL) == ["MAT1-1-3", "MAT1-1-1"]
    assert hidden_genes(CALL, SET_ASIDE) == ["MAT1-1-3"] and hidden_genes(CALL, NOT_COUNTED) == ["MAT1-1-1"]
    assert set(_glyphs(locus_svg(CALL, "c1", "f", "MAT1-2 locus"))) == {"SLA2", "MAT1-2-1", "MAT1-2-7"}


def test_show_all_draws_every_gene_and_mutes_the_left_out_ones():
    glyphs = _glyphs(locus_svg(CALL, "c1", "f", "MAT1-2 locus", show_all=True))
    assert set(glyphs) == {g["gene"] for g in GENES}
    assert glyphs["MAT1-1-1"].endswith("hidden-gene") and glyphs["MAT1-1-3"].endswith("hidden-gene")
    assert not glyphs["MAT1-2-1"].endswith("hidden-gene")


def test_a_gene_with_a_model_is_never_hidden_by_the_ignore_list():
    """Review point 2: the ignore list is a tier rule on identity; a modelled other-idiomorph gene stays drawn."""
    modelled = _gene("MAT1-1-1", 6000, 7000, status="polished_agree")
    call = _call([GENES[1], modelled], ignored=["MAT1-1-1"])
    assert hide_reason(modelled, call) is None


def test_a_set_aside_gene_away_from_its_winner_is_drawn_with_its_reason():
    """Review point 4: `lost_to` is per gene name; a loser 3 kb from its winner did not overlap it."""
    far = _gene("MAT1-1-1", 6000, 6100, status="unpolished", lost_to="MAT1-2-1")
    call = _call([GENES[1], far])
    assert hide_reason(far, call) is None
    assert ">MAT1-1-1 (set aside for MAT1-2-1)</text>" in locus_svg(call, "c1", "f", "x")


def test_nothing_is_set_aside_from_the_figure_of_an_undetermined_call():
    call = _call(GENES, idiomorph="undetermined")
    assert hide_reason(GENES[3], call) is None


def test_a_homothallic_candidate_draws_both_core_genes():
    both = [_gene("MAT1-1-1", 1000, 2000), _gene("MAT1-2-1", 3000, 4000), _gene("SLA2", 5000, 6000, role="flanking_conserved")]
    call = _call(both, idiomorph="undetermined", locus_class="homothallic_candidate")
    assert set(_glyphs(locus_svg(call, "c1", "f", "x"))) == {"MAT1-1-1", "MAT1-2-1", "SLA2"}


def test_each_status_gets_one_glyph_and_only_a_search_hit_is_dashed():
    svg = locus_svg(CALL, "c1", "f", "MAT1-2 locus")
    glyphs = _glyphs(svg)
    assert glyphs == {"SLA2": "r-flank s-model", "MAT1-2-1": "r-core s-disagree", "MAT1-2-7": "r-core s-hit"}
    for cls, body in re.findall(r'<g class="gene ([^"]+)">(.*?)</g>', svg, re.S):
        assert ("stroke-dasharray" in body) == cls.endswith("s-hit"), cls
    assert svg.count('class="alt"') == 1          # the other tool's model, under MAT1-2-1


def test_legend_keys_come_from_the_drawn_genes_only():
    assert figure_keys(drawn_genes(CALL)) == {"r-flank", "r-core", "s-model", "s-disagree", "s-hit", "alt"}
    only_lost = _call([_gene("MAT1-2-1", 3000, 3600), _gene("MAT1-1-3", 3100, 3200, status="unpolished", lost_to="MAT1-2-1")])
    assert "s-hit" not in figure_keys(drawn_genes(only_lost))


def test_af293_record_figure_shows_the_real_genes_solid_and_names_the_hidden_hits():
    doc = yaml.safe_load((FIXTURES / "af293_mat1-2_record.yaml").read_text())
    call = doc["detected"][0]
    assert call["idiomorph"] == "MAT1-2"
    page = render_genome_report(doc, sample="af293")
    assert f'<meta name="matpredict-report-format" content="{REPORT_FORMAT}">' in page
    svg = re.search(r'<svg class="locus-fig".*?</svg>', page, re.S).group(0)
    glyphs = _glyphs(svg)
    assert glyphs["MAT1-2-1"] == glyphs["MAT1-2-4"] == "r-core s-disagree"
    assert not any(n.startswith("MAT1-1-") for n in glyphs)
    assert len(glyphs) == 8                                            # 13 before the change
    note = re.search(r'<p class="fig-note[^>]*>(.*?)</p>', page, re.S).group(1)
    assert html.unescape(note).startswith("Not drawn: search hits with no model to the other idiomorph's genes, which the call does "
                           "not count: MAT1-1-5, MAT1-1-4, MAT1-1-1, MAT1-1-3, MAT1-1-2.")
    assert '<details class="fig-all">' in page
    # Every hidden gene is still in the gene table, marked as not counted.
    table = page[page.index('<table class="genes">'):]
    for name in hidden_genes(call):
        assert f"</span>{name}</th>" in table
    # The result sentence names the genes the figure draws, not the left-out ones.
    sentence = page[page.index("MAT1-2</b>"):][:600]
    assert "MAT1-1-5" not in sentence and "MAT1-2-1" in sentence


def test_the_figure_never_changes_the_report_data():
    doc = yaml.safe_load((FIXTURES / "af293_mat1-2_record.yaml").read_text())
    before = yaml.safe_dump(doc)
    render_genome_report(doc, sample="af293")
    assert yaml.safe_dump(doc) == before


def test_a_contig_holding_only_left_out_genes_keeps_its_figure():
    """Review point 4: a split locus keeps one figure per segment, with its bracket, even with no gene drawn there."""
    genes = [_gene("MAT1-2-1", 3000, 3600), {**_gene("MAT1-1-1", 50, 150, status="unpolished"), "contig": "c2"}]
    call = _call(genes, ignored=["MAT1-1-1"])
    call["segments"] = [{"contig": "c1", "start": 1, "end": 9000}, {"contig": "c2", "start": 1, "end": 400}]
    page = render_genome_report({"detected": [call], "not_detected": [], "families_attempted": []}, sample="s")
    assert page.count('<figure class="fig">') == 2 and "part 2 of 2" in page


def test_an_old_report_without_the_ignore_list_hides_nothing_but_overlapping_losers():
    doc = yaml.safe_load((FIXTURES / "fola_50a_old_format.yaml").read_text())
    for call in doc["detected"]:
        call.pop("confidence_ignored_genes", None)
        assert all(hide_reason(g, call) in (None, SET_ASIDE) for g in call["gene_evidence"])
    render_genome_report(doc, sample="fola")


def test_the_pdf_prints_the_figure_with_the_left_out_hits():
    doc = yaml.safe_load((FIXTURES / "af293_mat1-2_record.yaml").read_text())
    assert '<details class="fig-all" open>' in render_genome_report(doc, sample="af293", print_mode=True)
    assert '<details class="fig-all" open>' not in render_genome_report(doc, sample="af293")
