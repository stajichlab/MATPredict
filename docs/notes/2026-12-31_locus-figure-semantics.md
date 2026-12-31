# Locus figures draw what the call counts (2026-12-31)

Workstream A of `docs/superpowers/plans/2026-12-31-review-followups.md`. Report rendering only: no change to
`detection_report.yaml`, `detected_loci.gff3`, or any call, tier, coordinate or gene set.

## The problem

*A. fumigatus* Af293, the MAT1-2 record's own locus (`db/Ascomycota/Eurotiales/746128_af293_MAT_MAT1-2/locus.gbk`),
`matpredict detect --preset v0.9.1 --phylum Ascomycota --genetic-code 1`, commit 47d5931, run 2026-12-30 in a cloud
container. Call: MAT1-2, medium, `mat_locus`. Report YAML: `tests/report/fixtures/af293_mat1-2_record.yaml`.

Before: 13 genes drawn. MAT1-2-1 (100% identity, 536 bits) and MAT1-2-4 (100%, 453 bits) have a **dashed** dark
outline (the two modelling tools disagree on the exons); eight 17–26-bit hits have a **dashed** pale outline, five of
them other-idiomorph hits the call does not count, three labelled "(lost to …)", and two labels overlap.

[![Af293 before](2026-12-31_locus-figure-semantics_files/af293_before.png)](2026-12-31_locus-figure-semantics_files/af293_before.png)

After: 8 genes drawn. The real MAT genes are solid, with the other tool's model as a thin bar under them. The hits
the call does not count are named under the figure and stay in the gene table.

[![Af293 after](2026-12-31_locus-figure-semantics_files/af293_after.png)](2026-12-31_locus-figure-semantics_files/af293_after.png)

The three dashed genes left (MAT1-2-7, CIMG_00407, MAT1-2-10) are optional genes of the *called* idiomorph with no
model. They are drawn dashed because that is what they are: search hits only.

## The rule

- Not drawn: a gene with `lost_to` (the losing half of an overlapping pair) and a gene in the call's
  `confidence_ignored_genes`. The second set is the pipeline's own decision (`detect/tiering.py:
  allele_absent_genes_to_ignore`, curator ruling 2026-09-27): weak, clearly separated hits to the other allele's
  genes, judged per call, never for `homothallic_candidate` or `undetermined` calls, and nothing at all is ignored if
  any other-allele gene is strong or close to the called allele. No new threshold was added.
- A dashed outline means only "search hit, no gene model".
- Models that differ between exonerate and miniprot: solid fill, dark solid outline, and the other tool's model as a
  bar under the gene.

## Other local runs (same container, same command)

| Input | Drawn before → after | Not drawn |
|---|---|---|
| Af293 MAT1-2 | 13 → 8 | MAT1-1-5, MAT1-1-4, MAT1-1-1, MAT1-1-3, MAT1-1-2 |
| *C. posadasii* RS MAT1-2 | 13 → 8 | MAT1-1-5, MAT1-1-4, MAT1-1-3, MAT1-1-1, MAT1-1-2 |
| *C. posadasii* H538.4 MAT1-1 | 13 → 8 | MAT1-2-10, CIMG_00407, MAT1-2-1, MAT1-2-7, MAT1-2-4 |
| *C. deneoformans* JEC20 a | 8 → 7 | MFalpha (lost to MFa) |
| *C. deneoformans* JEC21 alpha | 8 → 7 | MFa (lost to MFalpha) |

## Where it applies

- `src/MATPredict/report/svg.py`, `report/html.py`: the per-genome report. Regenerate an existing report from its
  YAML with `matpredict report genome --run <run folder>`.
- `scripts/build_locus_shards.py` marks not-counted genes (`X`) and every `lost_to` gene (`L`), and
  `web/intro/locus-view.js` leaves them out and names them under the map. **The published shards were not rebuilt**
  (that needs the release tarballs on the HPCC); until they are, the site hides the `L` genes it already has marked
  and still draws the not-counted ones.
- `web/spike/page/app.mjs` (browser page) draws from the GFF3, which does not carry the flag: not changed.

Tests: `tests/report/test_locus_figure.py`, `tests/test_build_site_data_script.py::test_locus_rows_mark_genes_the_call_does_not_count`,
`web/intro/locus-view.test.mjs` (`node --test`).
