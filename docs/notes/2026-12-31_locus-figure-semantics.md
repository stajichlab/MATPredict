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
  per call; the function returns nothing for `homothallic_candidate` or `undetermined`). A call re-classed after the
  tier step (`detect/pipeline.py:_as_homothallic_candidate`) keeps the list of its earlier vote, so the YAML can still
  carry one there: 75 genes in v0.9.0, all MAT1-2-1, all with a model, so all are drawn. `hide_reason` has no guard for
  that case. The list selects on identity only, so a modelled gene can be on it: **a gene with a model is never left out
  by this rule.** No new threshold was added.
- Left out, "set aside": a `lost_to` gene that overlaps the gene it lost to, on a call with one idiomorph, model or
  not (in Mucoromycota the loser is modelled on purpose, so the classifier can score it). `lost_to` is
  per gene name, so a loser elsewhere in the locus is drawn as "(set aside for X)"; only its label is muted, the gene
  keeps its normal colour and outline. Nothing is set aside from
  an `undetermined` call's figure.
- A dashed outline means only "search hit, no gene model" in the main figure. In the opened panel every left-out gene is
  dashed, also one that has a model.
- Models that differ between exonerate and miniprot: solid fill, dark outline, the other tool's model as a bar.
- The gene-order sentence lists the genes the figure draws, **except** `lost_to` genes (`report/html.py:_gene_order`),
  also on `undetermined` calls. So it can omit a drawn, modelled gene: MAT1-2-1 in GCA_022578365.1 (*Pyrenophora
  tritici-repentis*, `homothallic_candidate`). A split locus keeps one figure per segment contig.
- Every gene stays in the gene table and the YAML. The GFF3 already left `lost_to` genes out; ignored genes are in it.

These are self-hits on curated records (100% identity), the best case. The HPCC census is below. The visual check of
real genomes was done on 2026-12-31, after the merge: 33 loci of 28 public genomes, gene content correct in all, five
display or text defects open. The table and the defects are in issue #381. No v0.9.0 call is split across contigs (0 of
27,752 called loci), so only the unit test covers a split locus.

## Census of the v0.9.0 campaigns (measured)

`scripts/locus_figure_census.py` (commit 29ccb0a) over the three v0.9.0 `reports_all.tar.zst`
(`results/2026-11-09_v090_{ascomycota,basidiomycota,mucoromycotina}`), run by the curator on the HPCC on 2026-12-31
(job id not recorded). That first run split each campaign into a row with the phylum and a blank row (reports whose
phylum came from the taxid leave `run.phylum` empty); the rows are summed here, and the script now takes the phylum
from the call's family. Per-gene tables stay on the HPCC (they name local isolates).

| | Ascomycota | Basidiomycota | Mucoromycota |
|---|---:|---:|---:|
| Called loci | 20,844 | 5,994 | 914 |
| Loci with a gene left out of the main figure | 9,206 (44.2%) | 476 (7.9%) | 764 (83.6%) |
| Genes left out: not counted (hit only, ignore list) | 2,184 | 16 | 6 |
| Genes left out: set aside (overlapping loser) | 9,013 | 473 | 758 |
| Genes on the tier's ignore list | 9,253 | 323 | 528 |
| … with a model (stay drawn) | 575 (6.2%) | 6 | 421 (79.7%) |
| … with coverage ≥ 50% | 1,017 | 36 | 55 |
| Genes with `lost_to` | 10,817 | 485 | 779 |
| … drawn with a muted label (do not overlap their winner) | 1,804 (16.7%) | 12 | 21 |
| `lost_to` genes of the called idiomorph (MAT1-1/MAT1-2 calls) | 0 | 0 | 0 |

What it settles:

- **The v0.9.0 reports have call-consistent `lost_to`** (0 genes of the called idiomorph carry it), so the per-genome
  report does not have the shard problem of review point 1. (The test is by name, so it covers MAT1-1/MAT1-2 calls
  only.)
- **The model guard matters.** 575 Ascomycota and 421 Mucoromycota ignore-list genes have a model; the first version
  of this change would have hidden them.
- **The overlap guard matters.** 1,804 Ascomycota `lost_to` genes do not overlap the gene they lost to; they are
  drawn, labelled "set aside for X", instead of disappearing.
- Most of what is left out is the overlapping loser of a resolved pair (9,013 Ascomycota, 758 Mucoromycota), which is
  the original request: when the resolution (in Mucoromycota the HMM classifier) has chosen, the losing allele is not
  drawn. In Mucoromycota these losers are modelled on purpose, so "never hide a modelled gene" applies to the ignore
  list only; `CLAUDE.md` and the CHANGELOG were worded too broadly and are corrected.
- The YAML counts each `lost_to` hit entry; the shard's 3,518 Ascomycota "set aside" glyphs count only the entries the
  builder could match to a resolution by span. The two numbers measure different things (inferred from the code).

**Long hits that are left out** (measured, same run: `ignored_genes.tsv` rows with coverage ≥ 50% and `figure` =
`not_counted`, all three campaigns): **35 genes** (33 Ascomycota, 2 Basidiomycota). 32 are distant: 21–30% identity
MAT1-1-4 (often in lichen metagenome bins), CIMG_00407, MAT1-1-5, and MAT1-1-3/MAT1-2-1 HMG cross-hits at 26–28 bits;
MTLalpha2 in three MTLa calls (30%, 57 bits); MFa/MFalpha pheromone hits at 26–35 bits (short peptides are easy to
cover). Hiding them from the main figure is judged safe.

Three are worth a curator's look, as a detection question, not a figure one: MAT1-1-3 at 35–36% identity, 60%
coverage, 75–76 bits, in MAT1-2 calls of GCA_055944425.1, GCA_023703485.1 and GCA_024586255.1 (all three are
*Diaporthe caulivora*, from `genomes.tsv`; positions and the resolved pairs are in issue #383). If this species is homothallic (not checked), they are both-genes loci the `homothallic_candidate`
gates missed (review point 2's case). The figure still names them and draws them in the "Show the figure with these
hits" panel.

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
