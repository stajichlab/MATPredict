"""The locus figure draws what the call counts, and a dashed outline means only "search hit, no model".

Plan: docs/superpowers/plans/2026-12-31-review-followups.md, workstream A. The real fixture
`af293_mat1-2_record.yaml` is `matpredict detect --preset v0.9.1 --phylum Ascomycota --genetic-code 1` on the
A. fumigatus Af293 MAT1-2 record's own locus.gbk (db/Ascomycota/Eurotiales/746128_af293_MAT_MAT1-2), commit 47d5931,
run 2026-12-30. Before the change its figure drew 13 genes, the two real MAT genes with a dashed outline.
"""
from __future__ import annotations

import re
from pathlib import Path

import yaml

from MATPredict.report.html import render_genome_report
from MATPredict.report.svg import drawn_genes, figure_keys, hidden_genes, is_drawn, locus_svg

FIXTURES = Path(__file__).parent / "fixtures"


def _gene(name, start, end, status="polished_agree", role="core_MAT", **kw):
    return {"gene": name, "role": role, "contig": "c1", "start": start, "end": end, "strand": "+", "identity": 90.0,
            "coverage": 95.0, "reference_record": "rec", "method": "miniprot_refine", "status": status,
            "alternate_model": None, "exons": [{"start": start, "end": end}], "evalue": 1e-50, "bitscore": 300.0, **kw}


def _call(genes, ignored=None):
    return {"family": "Ascomycota:MAT", "contig": "c1", "start": 1, "end": 9000, "idiomorph": "MAT1-2",
            "confidence": "high", "gene_evidence": genes, "segments": [{"contig": "c1", "start": 1, "end": 9000}],
            **({"confidence_ignored_genes": ignored} if ignored else {})}


def _glyphs(svg: str) -> dict[str, str]:
    """{gene label: 'role status' classes} for each gene group in the SVG."""
    out = {}
    for cls, body in re.findall(r'<g class="gene ([^"]+)">(.*?)</g>', svg, re.S):
        out[re.search(r'class="gene-label"[^>]*>([^<]+)</text>', body).group(1)] = cls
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


def test_lost_and_ignored_genes_are_not_drawn():
    assert [g["gene"] for g in drawn_genes(CALL)] == ["SLA2", "MAT1-2-1", "MAT1-2-7"]
    assert hidden_genes(CALL) == ["MAT1-1-3", "MAT1-1-1"]
    assert set(_glyphs(locus_svg(CALL, "c1", "f", "MAT1-2 locus"))) == {"SLA2", "MAT1-2-1", "MAT1-2-7"}


def test_a_lost_gene_is_hidden_even_when_the_tier_ignores_nothing():
    call = _call(GENES)
    assert not is_drawn(GENES[3], call) and is_drawn(GENES[4], call)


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
    svg = re.search(r'<svg class="locus-fig".*?</svg>', page, re.S).group(0)
    glyphs = _glyphs(svg)
    assert glyphs["MAT1-2-1"] == glyphs["MAT1-2-4"] == "r-core s-disagree"
    assert not any(n.startswith("MAT1-1-") for n in glyphs)
    assert len(glyphs) == 8                                            # 13 before the change
    note = re.search(r'<p class="fig-note[^>]*>(.*?)</p>', page, re.S).group(1)
    assert note.startswith("Not drawn: MAT1-1-5, MAT1-1-4, MAT1-1-1, MAT1-1-3, MAT1-1-2.")
    # Every hidden gene is still in the gene table, marked as not counted.
    table = page[page.index('<table class="genes">'):]
    for name in hidden_genes(call):
        assert f"</span>{name}</th>" in table
    assert table.count('class="ignored"') == len([g for g in call["gene_evidence"] if not is_drawn(g, call)])


def test_the_figure_never_changes_the_report_data():
    doc = yaml.safe_load((FIXTURES / "af293_mat1-2_record.yaml").read_text())
    before = yaml.safe_dump(doc)
    render_genome_report(doc, sample="af293")
    assert yaml.safe_dump(doc) == before


def test_a_contig_holding_only_hidden_genes_gets_no_figure():
    genes = [_gene("MAT1-2-1", 3000, 3600), {**_gene("MAT1-1-1", 50, 150, status="unpolished"), "contig": "c2"}]
    doc = {"detected": [_call(genes, ignored=["MAT1-1-1"])], "not_detected": [], "families_attempted": []}
    page = render_genome_report(doc, sample="s")
    assert page.count('<svg class="locus-fig"') == 1
    assert "part 1 of" not in page
