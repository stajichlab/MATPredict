# Locus figures draw what the call counts (2026-12-31)

Workstream A of `docs/superpowers/plans/2026-12-31-review-followups.md`, revised after the independent review
(`2026-12-31-review-followups.review.md`). Report rendering only: no change to `detection_report.yaml`,
`detected_loci.gff3`, or any call, tier, coordinate or gene set. It does change the default `report.html`
(report format 2).

## The problem

*A. fumigatus* Af293, the MAT1-2 record's own locus (`db/Ascomycota/Eurotiales/746128_af293_MAT_MAT1-2/locus.gbk`),
`matpredict detect --preset v0.9.1 --phylum Ascomycota --genetic-code 1`, commit 47d5931, run 2026-12-30 in a cloud
container. Call: MAT1-2, medium, `mat_locus`. Report YAML: `tests/report/fixtures/af293_mat1-2_record.yaml`.

Before: 13 genes drawn. MAT1-2-1 (100% identity, 536 bits) and MAT1-2-4 (100%, 453 bits) have a **dashed** dark
outline (the two modelling tools disagree on the exons); eight 17–26-bit hits have a **dashed** pale outline, five of
them other-idiomorph hits the call does not count, three labelled "(lost to …)", and two labels overlap.

[![Af293 before](2026-12-31_locus-figure-semantics_files/af293_before.png)](2026-12-31_locus-figure-semantics_files/af293_before.png)

After: 8 genes drawn. The real MAT genes are solid, with the other tool's model as a thin bar under them. The hits
the call does not count are named under the figure, drawn in a closed "Show the figure with these hits" panel (open
in the PDF), and stay in the gene table.

[![Af293 after](2026-12-31_locus-figure-semantics_files/af293_after.png)](2026-12-31_locus-figure-semantics_files/af293_after.png)

The three dashed genes left (MAT1-2-7, CIMG_00407, MAT1-2-10) are optional genes of the *called* idiomorph with no
model. They are drawn dashed because that is what they are: search hits only.

## The rule (`report/svg.py:hide_reason`)

- Left out, "not counted": a search hit **with no model** on the call's `confidence_ignored_genes`. That list is the
  pipeline's own decision (`detect/tiering.py:allele_absent_genes_to_ignore`, curator ruling 2026-09-27: other-allele
  hits under 50% identity and at least 10 points below the called allele's best modelled core gene; all or nothing
  per call; never for `homothallic_candidate` or `undetermined`). It selects on identity only, so a modelled gene can
  be on it: **a gene with a model is never left out.** No new threshold was added.
- Left out, "set aside": a `lost_to` gene that overlaps the gene it lost to, on a call with one idiomorph. `lost_to` is
  per gene name, so a loser elsewhere in the locus is drawn, muted, as "(set aside for X)". Nothing is set aside from
  an `undetermined` call's figure.
- A dashed outline means only "search hit, no gene model".
- Models that differ between exonerate and miniprot: solid fill, dark outline, the other tool's model as a bar.
- The gene-order sentence lists the genes the figure draws. A split locus keeps one figure per segment contig.
- Every gene stays in the gene table and the YAML. The GFF3 already left `lost_to` genes out; ignored genes are in it.

These are self-hits on curated records (100% identity), the best case. The HPCC census and the 20-genome visual
panel in the plan (step 3) come before merge.

## Other local runs (same container, same command)

| Input | Drawn before → after | Not drawn |
|---|---|---|
| Af293 MAT1-2 | 13 → 8 | MAT1-1-5, MAT1-1-4, MAT1-1-1, MAT1-1-3, MAT1-1-2 |
| *C. immitis* RS MAT1-2 | 13 → 8 | MAT1-1-5, MAT1-1-4, MAT1-1-3, MAT1-1-1, MAT1-1-2 |
| *C. immitis* H538.4 MAT1-1 | 13 → 8 | MAT1-2-10, CIMG_00407 (not counted); MAT1-2-1, MAT1-2-7, MAT1-2-4 (set aside) |
| *C. deneoformans* JEC20 a | 8 → 7 | MFalpha (set aside for MFa) |
| *C. deneoformans* JEC21 alpha | 8 → 7 | MFa (set aside for MFalpha) |

## Where it applies

- `src/MATPredict/report/svg.py`, `report/html.py`: the per-genome report. Regenerate an existing report from its
  YAML with `matpredict report genome --run <run folder>`.
- `scripts/build_locus_shards.py` now gives `W`/`L` only for resolutions that agree with the call (the old builder
  could put the called idiomorph's own gene under `L`: 271 loci on the v0.9.0 shards, review point 1), marks
  hit-only not-counted genes `X`, and stamps the shard `"format": 2`. `web/intro/locus-view.js` applies the same two
  rules, **only to a format-2 shard**, and gives models that differ between tools a dark outline. The published shards
  are format 1, so **the site draws exactly as before** until they are rebuilt on the HPCC.
- `web/spike/page/app.mjs` (browser page) draws from the GFF3, which does not carry the flag: not changed.

Tests: `tests/report/test_locus_figure.py`, `tests/test_build_site_data_script.py::test_locus_rows_mark_genes_the_call_does_not_count`,
`web/intro/locus-view.test.mjs` (`node --test`).
