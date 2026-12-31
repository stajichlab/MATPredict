<!-- Saved verbatim from the independent review (a Fable session given the plan and CLAUDE.md, read-only), 2026-12-31.
     The response to each point is at the end of this file. -->

# Review: `docs/superpowers/plans/2026-12-31-review-followups.md`

Reviewer: Fable (independent), 2026-12-31. Repository state: branch `claude/gallant-ptolemy-6t7p72`, `main` at 47d5931. Workstream A was being edited in the working tree while I reviewed (uncommitted changes to `report/svg.py`, `report/html.py`, `scripts/build_locus_shards.py`, `web/intro/locus-view.js`, new tests). I read that work but edited nothing.

## Verdict: approve with changes

- **A, per-genome report part** (`report/svg.py`, `report/html.py`): approve after points 2, 3 and 4.
- **A, site viewer part** (`locus-view.js` hiding `L`): **do not ship on the current shards** (point 1).
- **B**: **revise**. As written it is not well posed, and it would set aside the real MAT1-1-3 in MAT1-1 loci (point 6).
- **C to G**: approve with the corrections in points 9 to 13.

## What I checked, and what I could not

| Plan finding | Result | Evidence |
|---|---|---|
| A1 Af293 figure: 13 genes, MAT1-2-1 536 bits, MAT1-2-4 453 bits, 8 hit-only core genes, 3 `lost_to` | Correct against the saved YAML | `tests/report/fixtures/af293_mat1-2_record.yaml`. I could not rerun `detect`: this container has no BLAST+, miniprot or exonerate |
| A2 dashed outline has three meanings | Correct on `main` | `git show main:src/MATPredict/report/svg.py` lines 212, 214, 216 |
| A3 glyph counts | Correct, recomputed | Asco 37,789 / 18,554 / 3,518; Basidio 8,748 / 2,646 / 235; Mucoro BFD+LCG 1,430 / 280 / 552. JENA is left out (it adds 109 / 19 / 36) |
| A4 other-idiomorph core hits with no model | Correct, recomputed | Asco 12,276 in 9,908 of 20,844 loci (47.5%; the plan rounds to 48%); Basidio 498 in 480; Mucoro 212. Top genes match (5,862 / 2,563 / 918; STE3a1 189, MFa 140) |
| A5 guard never fires for `homothallic_candidate` or `undetermined`, all-or-nothing per call | Correct | `detect/tiering.py:53-60` and `:90-96` |
| A5 "the list is exactly the noise" | Partly wrong | See point 5 |
| A6 three renderers differ | Correct | `web/spike/page/app.mjs:197`; `main:web/intro/locus-view.js:45` |
| A7 no glyph test on `main` | Correct | no `tests/report/test_locus_figure.py` on `main` |
| B: only `Mucoromycota:MAT` has `idiomorph_classifier`; manifest text; `_rank` | Correct | `db/*/order.yml`; `db/Ascomycota/classifiers/MAT_core/manifest.yaml`; `detect/idiomorph.py:310` |
| B: 175 of 182 BFD decisions by `hmm_bitscore`; Ascomycota 3,518 all `first_pass_identity` | Correct, recomputed | shards |
| B: calibration 120–291 and 51–101 bits | Correct | `detect/homothallic.py` CALIBRATION (120.5–291.5; MAT1-1-3 on 4 proteins: 98.0, 100.9, 100.9, 51.2) |
| C4 unmatched winners 1,272 / 13 / 50 | Numbers correct, explanation wrong | See point 1 |
| C1 quadratic `yeast` set | Correct by reading | `tests/test_idiomorph_labels.py:168`. I did not time it or rerun the suite counts |
| E: 86.8%, about 5% lower, 57% missed | Correct | `web/spike/localizer/README.md:22,25` |
| G: 195 records, per-order counts | Correct | Ustilaginales 30, Mucorales 19, Sporidiobolales 18; the five single-record orders; Tremellales 2 |
| G3 "no status on records" | Misleading | See point 12 |
| D figures, issue numbers (#138, #173, #197, #305, #331, #341), G2 JEC20 flip | Not checkable here | no GitHub access used, no search tools installed |

Scratch scripts are in `/tmp/claude-0/s/580570007373/scratchpad/fable/` (`explore.py`, `a4.py`, `c4.py`, `lcall.py`, `hid.py`, `homo.py`, `hmm.py`).

## Points

### 1. Blocking — A (site viewer), C4: a shard `L` is not a report `lost_to`

Hiding `L` on the current shards removes the called idiomorph's own gene in 271 loci.

- `verdicts()` in `scripts/build_locus_shards.py` labels the loser of every entry in `idiomorph_resolutions`. Its test `g.get("lost_to") not in (None, other)` also accepts a gene with no `lost_to`.
- The pipeline writes all events to `idiomorph_resolutions` (`pipeline.py:3510`). It sets `lost_to` only for events that agree with the call (`lost_to_for_call`, `idiomorph.py:246`).
- I ran `locus_row` on a synthetic MAT1-1 locus where MAT1-1-3 has no `lost_to` and one event says MAT1-2-1 beat it. MAT1-1-3 came out `L`.

Measured on the published shards:

- **Ascomycota:** 270 `L` genes belong to the called idiomorph, and each is the only copy of that gene in its locus.
  - 114 MATalpha calls lose MATALPHA2 (set aside for MATA2, for example 100.0% vs 99.5%).
  - 106 MAT1-1 calls lose MAT1-1-3 (for example GCA_000292665.1, a `high` call).
  - 40 MATa calls lose MATA2; the remaining 10 are spread over other pairs.
- **Basidiomycota:** 1 (GCA_056632975.1, an `a` call that loses MFa).
- **The other side of the same events:** 761 of 2,156 Ascomycota `W` genes are genes of the idiomorph that was not called (484 are MAT1-2-1 "winning" inside a MAT1-1 call).

This also explains C4. In all 1,272 + 13 + 50 unmatched winners the other gene is in the locus without a label, and in none of them does the winner's name occur twice. The plan's "second copy of the gene" explanation is not supported. They are events that disagree with the call, or span mismatches.

The plan says "until then the viewer behaves as now except for the `L` genes". That interim state is the harmful one.

Recommended change:
- Make `verdicts()` give `L` only where the gene has `lost_to`, and `W` only where the event agrees with the call. The work in progress adds `L` for unmatched `lost_to` genes but keeps the loose test.
- Move C4 ahead of the viewer change.
- Rebuild the shards on the HPCC and ship shards and viewer in one PR.
- Add a builder test with an event that disagrees with the call.

### 2. Should fix — A change: the ignore list is a tier rule and includes genes that have a model

`allele_absent_genes_to_ignore` selects on identity only (under 50%, and at least 10 points below the called allele's best modelled core gene). It does not look at model status or coverage.

- A polished, full-length other-idiomorph gene at 45% identity is ignored, and under this plan it is not drawn. That is the shape of a both-genes locus in a clade with distant references that missed the `homothallic_candidate` gates (190 aa, 100/110 profile bits, 50% reference coverage).
- The shards hold 6,657 modelled other-idiomorph core genes in single-idiomorph Ascomycota calls (MAT1-2-1 1,271; MAT1-1-1 311; the rest mostly yeast cassettes).
- How many are on an ignore list is **not measured**. The shards carry neither identity nor `confidence_ignored_genes`.

Recommended change:
- Never hide a gene that has a model (`polished_*`). Hide only hit-only genes. This is a category, not a new threshold.
- Before merge, run a census on the HPCC over `reports_all.tar.zst`: ignored genes by status, identity, coverage and bitscore, and the count with a model or with coverage of 50% or more.

### 3. Should fix — A "Open for the curator": keep hidden genes reachable in the figure

Hiding by an all-or-nothing call-level guard makes two isolates of one species draw differently. One shows no cross-hits. The other shows all of them, because one hit crossed 50% identity or came within 10 points.

Recommended change: draw the not-counted genes in a muted group that is off by default, with a "show hits the call does not count" control in the HTML, or use the muted strip the plan lists as the alternative. Either keeps the clean default and makes workstream B's before/after checkable by eye.

On the policy flag: I agree no detector flag is needed, because no YAML or GFF3 changes. But `detect` writes `report.html` by default (`detect/cli.py:411`), so this changes a default output. Record it in the release notes and get the curator's explicit yes. The plan correctly leaves that open.

### 4. Should fix — A: four smaller errors and gaps

- **GFF3 statement is wrong for `lost_to` genes.** The plan and the new `svg.py` docstring say hidden genes stay in the GFF3. `detect/report.py:212-213` already leaves `lost_to` genes out. Only the ignored genes are in the GFF3.
- **Gene-order sentence disagrees with the figure.** `_gene_order` (`html.py:183`) drops ignored genes but keeps `lost_to` genes, in bold. Make it use the same `drawn_genes`.
- **Split loci lose a contig.** The contig list now comes from drawn genes, so a contig holding only hidden genes gets no figure. The new test `test_a_contig_holding_only_hidden_genes_gets_no_figure` fixes that behaviour in place. The call's segment, bracket and contig-edge mark for that contig disappear. Build the list from segments plus drawn genes and draw the empty segment.
- **`lost_to` is per gene name per cluster, not per position.** In the Af293 fixture MAT1-1-1 at 3,374–3,493 is "lost to MAT1-2-4", which sits at 6,462–7,296. On the shards 58 Ascomycota and 8 Basidiomycota `L` genes overlap no drawn gene. The caption "losing half of an overlapping pair" is then untrue. Say "set aside in favour of X" and give the coordinates, or hide only where the spans overlap.

Also on `undetermined` calls: hiding `L` leaves a one-sided picture in 5 Ascomycota loci. In GCA_030571235.1, MATA2 `polished_single` is hidden and only MATALPHA2 is drawn. Do not hide `lost_to` genes when the call is `undetermined`.

Homothallic candidates are safe in the v0.9.0 data. Of 770 loci, the hidden genes are MAT1-2-7 (437), MAT1-1-3 (9) and MTLalpha2 (3). No locus loses MAT1-1-1 or MAT1-2-1. Add a test that keeps it so.

### 5. Should fix — A findings and acceptance: the evidence is three best-case inputs

- **The inputs are self-hits.** All local runs use curated records as their own genome, at 100% identity. No divergent genome was looked at.
- **"Exactly the noise" overstates it.** After the change the Af293 figure still draws three dashed hits that A1 itself lists as noise: MAT1-2-7 (18.9 bits), MAT1-2-10 (21.9 bits, inside APN2) and CIMG_00407 (overlapping MAT1-2-4). The implementation note says so; the plan does not.
- **Wrong species.** The plan calls RS and H538.4 *C. posadasii*. The record paths carry taxid 5501, which is *C. immitis* (`db/Ascomycota/Onygenales/5501_rs_…`, `5501_h538-4_…`).

Add to the acceptance:
- A visual panel of about 20 real genomes from the campaign YAMLs: a MAT1-1 locus with a real MAT1-1-3; a Dothideomycetes both-genes locus not classed homothallic; a yeast with silent cassettes; Wallemia v2; Tremellales; a split locus; an `undetermined` call; *A. fumigatus* A1163 (MAT1-1, which carries a MAT1-2-1 fragment that must stay drawn).
- An old-format YAML with no `confidence_ignored_genes` (`fola_50a_old_format.yaml`).
- The PDF path.

To consider: the remaining dashed noise is below the pipeline's 39-bit noise floor (`sub_floor_genes`). Muting by that existing floor would treat both idiomorphs alike. It is a curator decision.

### 6. Blocking — B change: the rule is not well posed for MAT1-1-3

- **"Own profile" is the wrong profile.** `resolve_idiomorph_by_hmm` compares each gene's score on its own idiomorph's profile (`classifier.own_profile_scores`). MAT1-1-3 belongs to MAT1-1, whose only profile is the alpha box. I scored the curated MAT1-1-3 proteins with pyhmmer: 5.5, 11.6 and −2.5 bits on the alpha-box profile, and 100.9, 100.9 and 98.0 on the HMG profile.
- **Effect in a real MAT1-1 locus.** The real MAT1-1-3 scores about 10. The MAT1-2-1 cross-model on the same HMG box scores about 100. MAT1-2-1 wins by about 90 bits, the 25-bit margin is met, and the wrong gene is set aside. Its hits then re-enter the vote.
- **"Margin" is not defined.** If it means both models on the one HMG profile, the two models cover the same residues and the margin will be near zero, so the rule never fires. If it means an absolute score band, curated MAT1-1-3 tops out at 100.9 and MAT1-2-1 starts at 120.5 leave-one-genus-out (111.3 in-sample by my run). The gap is 19.6 bits, under 25, and rests on 4 MAT1-1-3 proteins.
- **The loader does not fit.** `load_classifier` needs one HMM per idiomorph-specific core gene and stores one per idiomorph (`classifier.py:122-160`). `Ascomycota:MAT` has 11 such genes and 2 profiles. `partial_core.load_core_profiles` says the directory is kept out of `order.yml` on purpose because the profiles identify the gene, not the allele.
- **The loser is not modelled.** "With models for both" needs `model_idiomorph_alternatives`, which only Mucoromycota sets (`pipeline.py:2941`, `:3071`). Turning it on for Ascomycota models every loser. That adds runtime and changes statuses and `any_gene_unpolished`. The plan does not mention it.
- **Fused genes.** 302 + 58 resolved pairs are MAT1-1-1 against MAT1-2-1. Alpha box and HMG box are unrelated domains, so an overlap suggests a fused or adjacent gene (the homothallic note already records 3 fused *Sclerotinia* loci). A pairwise winner throws away half of it.

Recommended change:
- Make a MAT1-1-3 profile a prerequisite, not an open question: curate more than 4 sequences, leave-one-genus-out, and add non-MAT HMG paralog negatives as Mucoromycota has.
- Define the statistic as one protein scored on three profiles (alpha box, MAT1-2-1 HMG, MAT1-1-3 HMG), with a margin between the best two.
- Exclude alpha-against-HMG pairs and report them as possible fusions.
- Give the policy three values, for example `off|report|on`, and run `report` first (scores written to the YAML, no decision changed) on the 510 + 313 panel.
- State the node type with any runtime figure.

The flag name, default off, no preset, options page, plumbing test and panel acceptance all meet `CLAUDE.md`.

### 7. Should fix — Order of work

- **"B depends on A so the effect is visible" is backwards.** B makes more `lost_to` genes and A hides them. B's review needs the toggle or strip from point 3.
- **C4 must come before the site half of A** (point 1).
- **B depends on new curation** (the MAT1-1-3 profile), which belongs with G.

Suggested order:
1. C4 and the builder fix.
2. A for the report.
3. Census and visual panel on the HPCC.
4. Shards and viewer together.
5. MAT1-1-3 profile.
6. B in `report` mode.
7. B `on`.

### 8. Note — A: the renderers still differ after the change

- The site viewer has no cue for `polished_disagree` (37,789 Ascomycota glyphs draw as plain solid).
- In the report the cue is a darker outline plus a bar that exists only when `alternate_model` is on the same contig.
- `app.mjs` is unchanged.

State this as a known gap, or add the status cue to the viewer.

### 9. Note — C

- Sound. C2 says `mafft`/`hmmbuild` checks belong in `test_classifier_build_deterministic.py`; that file is in `tests/detect/` and today skips only on `darwin`.
- `tests/db/test_draw.py:4` does import `pygenomeviz` at module level, as the plan says.
- Add to C4 the three Mucoromycotina shards the plan omits (BFD 15, JENA 9 unmatched winners).

### 10. Note — D

- The truth is a `detect` call, so it moves when `detect` changes (workstream B). Pin the truth to a `detect` version and commit.
- Committed accession lists must be public runs only (the `CLAUDE.md` rule on local isolates).
- Add a few known two-allele and no-MAT controls.
- Downloads go to `$SCRATCH`.

### 11. Note — E and F

- **E.** Step 1 (the notice on the page) is cheap and independent. Do it now.
- **F.** The plan's own evidence says a direct miniprot run fixed 24 of 31 junction-stop models. Test that cheaper fix on the same 50 loci before adding MetaEuk. State how the 50 loci are chosen so the panel is not only the known failures.

### 12. Should fix — G3: record status already exists

Every `metadata.yaml` has a required `validation.status` (`db/_schema/metadata.schema.yaml:167-169`, enum `accepted|needs_review|rejected`).

- 186 are `accepted` and 9 are `needs_review`.
- 8 of the 9 are under `db/candidates/`.
- The other is `db/Ascomycota/Taphrinales/5011_unknown-1_PM_combined`, a live record.

Do not add a second `curation.status`. Extend the existing field if `own_model` is needed, and report when a call rests on a `needs_review` record. The Taphrinales record is the first case to report.

### 13. Note — G2

Leave-one-out over 195 records needs a stated genome set and cost. Use the panel genomes of each record's order, on one node type. The JEC20 result is unverified here.

### 14. Should fix — Missing from the plan

- **Effect size of A at campaign scale.** How many of the 12,276 hits it removes, and how many loci change.
- **Existing artefacts.** Whether per-genome reports already on the site or archived under `datasets/reads/sketch_store/reports/` are regenerated. A way to tell an old figure from a new one, such as a report-format version in the HTML.
- **Text that describes the old figure.** Docs, glossary and legend, and a release-notes entry.
- **A rollback path for A**, and a done-condition, owner and issue number for C to G.
- **Root cause against symptom.** 5,862 of the Ascomycota hits are MAT1-1-3 HMG cross-hits. A hides them and B is meant to remove them. Say which loci A alone still leaves wrong.
- **`CLAUDE.md`.** No change is needed for A to proceed. If the curator accepts the figure rule, one line under Reporting would hold it: "A figure may leave out evidence only if it names what it left out, and a rendering change states whether `report.html` changes for an existing YAML." That is the curator's edit to make.

## Not verified

- I could not see campaign-scale `confidence_ignored_genes`; it is not in the shards.
- I could not confirm that the v0.9.0 reports were written with the current `lost_to_for_call` filter. If they predate it, the per-genome report has the same problem as point 1.
- I did not rerun the test suite, the 67 s timing or any `detect` run.
- The Af293 before and after images were not opened.

---

# Response (2026-12-31, the plan's author)

Every point was checked against the code before it was answered. Changes are on branch `claude/gallant-ptolemy-6t7p72`;
the plan is revised in place.

| # | Accepted? | What was done |
|---|---|---|
| 1 | Yes, blocking | Confirmed by reading `verdicts()`: the `lost_to not in (None, other)` test let a gene with no `lost_to` get `L`. Fixed: an event counts only when a gene named as its loser carries `lost_to` equal to its winner; W never goes to a gene that itself has `lost_to`. Shards are stamped `"format": 2`, and the viewer hides genes only on a format-2 shard, so the published (format 1) shards draw exactly as before until they are rebuilt; shards and viewer therefore ship together in effect. Test: `test_a_resolution_the_call_overruled_labels_no_gene`. C4's "second copy" explanation is withdrawn in the plan. |
| 2 | Yes | The ignore-list rule now hides only a gene with no model (`hide_reason`; builder `X` likewise). Test: `test_a_gene_with_a_model_is_never_hidden_by_the_ignore_list`. The campaign census is step 3 of the plan (HPCC), required before merge. |
| 3 | Yes, the toggle | The note under the figure names each left-out gene by reason, and a closed `<details>` panel draws the full figure with the left-out genes muted and labelled. The default-output change is left to the curator and recorded in the CHANGELOG. |
| 4 | Yes, all five | GFF3 statement corrected (plan finding A7, `svg.py` docstring, note). `_gene_order` uses `drawn_genes`. A split locus keeps a figure per segment contig (the old test was replaced by `test_a_contig_holding_only_left_out_genes_keeps_its_figure`). A `lost_to` gene is hidden only where it overlaps the gene it lost to, otherwise drawn muted as "(set aside for X)"; caption reworded by reason. Nothing is set aside from an `undetermined` call's figure. Homothallic candidate test added. |
| 5 | Yes | Species corrected to *C. immitis* (taxid 5501). "Exactly the noise" withdrawn; the self-hit limitation is stated in the plan header. The 20-genome visual panel, the PDF path and the old-format YAML are in the acceptance (old-format YAML is also a test). The 39-bit floor for the called idiomorph's own hits is listed as a curator decision, not built. |
| 6 | Yes, blocking | Original B withdrawn. B now has a prerequisite (a MAT1-1-3 profile with leave-one-genus-out calibration and paralog negatives), a defined statistic (one protein, three profiles, margin between the best two, threshold from calibration), alpha-vs-HMG pairs excluded and reported as possible fusions, `off|report|on` with `report` run first, and the loser-modelling runtime to be stated with the node type. |
| 7 | Yes | Order of work rewritten: C4, A report, census and panel, shards with viewer, MAT1-1-3 profile, B report, B on. |
| 8 | Partly | The viewer now gives `polished_disagree` a dark outline (no alternate-model bar: the shards do not carry it). `app.mjs` is a stated known gap. |
| 9 | Yes | C2 path corrected; BFD 15 and JENA 9 added to C4. |
| 10 | Yes | D: truth pinned to a `detect` version and commit; public runs only; controls; `$SCRATCH`. |
| 11 | Yes | E1 marked as do-now. F: direct miniprot run first; panel of 25 hard plus 25 random loci, chosen in advance. |
| 12 | Yes | `validation.status` already exists; no second field. G3 now reports calls resting on a `needs_review` record, starting with the Taphrinales record. |
| 13 | Yes | G2: genome set (the order's panel genomes), node type and cost to be stated first; JEC20 marked as a local self-hit result. |
| 14 | Yes | Effect size is part of the HPCC census. Report-format version added (`<meta name="matpredict-report-format" content="2">`). CHANGELOG entry added; old design specs describe the old figure and are left as history. Rollback: revert, no data touched. What A leaves wrong is stated (A hides, B fixes). `CLAUDE.md` rule reworded to match the built rules, including "a figure may leave out evidence only if it names what it left out". |

Not verified here, and carried into the plan as HPCC work: campaign-scale `confidence_ignored_genes`; whether v0.9.0
reports were written with the current `lost_to_for_call` filter.

**Curator, 2026-12-31:** the change to the default `report.html` is accepted (point 3). The census of point 2 and
point 14 is `scripts/locus_figure_census.py`, to be run on the HPCC.
