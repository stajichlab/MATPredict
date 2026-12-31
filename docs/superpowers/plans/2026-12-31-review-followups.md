# Plan: follow-ups from the 2026-12-30 code and project review

Status: **revised after review** (2026-12-31). The independent review (a Fable session given this plan and
`CLAUDE.md`) and a response to each of its points are in `2026-12-31-review-followups.review.md`. Verdict: approve
with changes; two points blocking (1: the shard `L` verdict; 6: B as written). Both are addressed below. The report
part of workstream A and the shard-builder fix are built on branch `claude/gallant-ptolemy-6t7p72`; nothing else
here is built.

Each finding says how it is known: **measured** (a number from a named file or run), **read** (from the code, with a
path), or **inferred** (a judgement, not tested). Numbers from the published shards come from
`web/intro/data/loci_*.json.gz` (the v0.9.0 release data, commit a8e132c). The local runs were made on 2026-12-30 in a
cloud container (not an HPCC node, so no timing is quoted from them) with `--preset v0.9.1 --genetic-code 1`, BLAST+,
miniprot and exonerate from bioconda, on curated `locus.gbk` sequences from `db/` used as input genomes. **These are
self-hits at 100% identity, the best case;** no divergent genome was examined locally (review point 5).

## Order of work (revised; review point 7)

| Step | Work | Changes calls? | Where | Done when |
|---|---|---|---|---|
| 1 | C4: shard-builder verdicts follow the call | no | here | **merged** (PR #380) |
| 2 | A, per-genome report | no (YAML, GFF3 unchanged) | here | **merged** (PR #380, `6724b5e`, 2026-12-31); default-output change accepted by the curator |
| 3 | A, census and visual panel | no | HPCC | census **done 2026-12-31** (note, "Census"); long hit-only ignored genes **reviewed** (35; 3 *Diaporthe* MAT1-1-3 hits flagged for the curator); visual panel **done 2026-12-31** (33 loci, 28 public genomes, #381: gene content correct; five display defects fixed in report format 3, accepted at `4fdbb60`, **merged** PR #386, `9c70390`) |
| 4 | A, shards rebuilt and viewer | no | HPCC + here | shards with `format: 2` published; viewer already waits for them. **Open: #382** (HPCC, from `main` at `9c70390`) |
| 5 | MAT1-1-3 profile (curation; with G) | no | db | profile, leave-one-genus-out, negatives |
| 6 | B in `report` mode | no (scores written only) | HPCC | 510 + 313 scores reviewed |
| 7 | B `on` | yes | HPCC | 510 + 313 before/after approved genome by genome |
| — | C1–C3, D, E1, F, G1–G3 | no | — | independent of the above |

B is the only item that changes calls.

---

## A. Locus-figure semantics (done except the shard rebuild, #382)

### Findings

1. **Measured.** *A. fumigatus* Af293 MAT1-2 record (`db/Ascomycota/Eurotiales/746128_af293_MAT_MAT1-2/locus.gbk`),
   call `MAT1-2`, medium, `mat_locus`. The figure drew 13 genes. The two real MAT genes, MAT1-2-1 (100% identity,
   100% coverage, 536 bits) and MAT1-2-4 (100%, 453 bits), had a **dashed** dark outline because exonerate and
   miniprot disagree on their structure. Eight core genes had a **dashed** pale outline as "search hit only":
   MAT1-1-5 (10% coverage, 17.7 bits), MAT1-1-4 (18.5), MAT1-2-7 (18.9), MAT1-2-10 (21.9), CIMG_00407, and MAT1-1-1,
   MAT1-1-3, MAT1-1-2 labelled "(lost to …)". (Checked by the review against the saved YAML.)
2. **Read.** A dashed outline encoded three unrelated things in `src/MATPredict/report/svg.py` on `main`: a search hit
   with no model, the two tools disagreeing on structure, and the losing half of a resolved pair.
3. **Measured** (shards; recomputed by the review). Gene glyphs: Ascomycota 37,789 "tools disagree", 18,554 "hit
   only", 3,518 "set aside"; Basidiomycota 8,748 / 2,646 / 235; Mucoromycotina BFD + LCG 1,430 / 280 / 552 (JENA,
   left out here, adds 109 / 19 / 36).
4. **Measured** (shards; recomputed). Core genes of the *not*-called idiomorph with no model: Ascomycota 12,276 in
   9,908 of 20,844 loci (47.5%); Basidiomycota 498 in 480 of 5,994; Mucoromycotina 212. Top: MAT1-1-3 5,862,
   MAT1-2-1 2,563, MAT1-2-7 918; STE3a1 189, MFa 140.
5. **Read.** `confidence_ignored_genes` (`detect/tiering.py:allele_absent_genes_to_ignore`, curator ruling
   2026-09-27) lists other-allele hits under 50% identity and at least 10 points below the called allele's best
   modelled core gene; all-or-nothing per call; never for `homothallic_candidate` or `undetermined`. **It selects on
   identity only, not on model status or coverage** (review point 2), so a modelled, full-length other-idiomorph gene
   at 45% can be on it. How many are, at campaign scale, is **not measured** (the shards carry neither identity nor
   the list). On the three local self-hit runs the list was the cross-hit noise (*A. fumigatus* Af293 and
   *C. immitis* RS `MAT1-1-1…MAT1-1-5`; *C. immitis* H538.4 `MAT1-2-1, MAT1-2-4, MAT1-2-7, MAT1-2-10, CIMG_00407`).
   It is not "exactly the noise": MAT1-2-7, MAT1-2-10 and CIMG_00407 in Af293 are below the 39-bit noise floor and
   stay drawn because they belong to the called idiomorph.
6. **Read.** `lost_to` is set per gene *name* for the events that agree with the call (`detect/idiomorph.py:
   lost_to_for_call`), not per position. In Af293, MAT1-1-1 at 3,374–3,493 is "lost to MAT1-2-4" at 6,462–7,296.
   **Measured** (review): 58 Ascomycota and 8 Basidiomycota `L` genes overlap no drawn gene.
7. **Read.** `detect/report.py:212-213` already leaves `lost_to` genes out of the GFF3; the ignored genes are in it.
8. **Read.** Three renderers had drifted: `report/svg.py`, `web/intro/locus-view.js` (no cue for
   `polished_disagree`; set-aside drawn pale), `web/spike/page/app.mjs` (from the GFF3).
9. **Read and measured** (review point 1). The shard builder's `verdicts()` labelled the loser of *every* event in
   `idiomorph_resolutions`, which holds the events the call overruled as well. On the published shards that puts
   the called idiomorph's own gene under `L` in 270 Ascomycota loci (114 MATALPHA2 in MATalpha calls, 106 MAT1-1-3 in
   MAT1-1 calls, 40 MATA2 in MATa calls, 10 others) and 1 Basidiomycota locus, and 761 of 2,156 Ascomycota `W`
   genes belong to the idiomorph not called. Hiding `L` on those shards would remove a real gene.

### Change (built)

The main figure draws what the call counts (`report/svg.py:hide_reason`):

- **Left out, rule 1 (not counted):** a gene on the call's `confidence_ignored_genes` **that has no model**. A modelled
  gene is never left out by this rule (review point 2; a category, not a new threshold).
- **Left out, rule 2 (set aside):** a gene with `lost_to` that **overlaps** the gene it lost to, on a call with one
  idiomorph. A loser elsewhere in the locus is drawn, muted, labelled "(set aside for X)" (point 4). On an
  `undetermined` call nothing is set aside from the figure.
- **Named and reachable** (point 3): the note under the figure names each left-out gene by reason, and a closed panel
  ("Show the figure with these hits") draws every gene, the left-out ones muted and labelled. Every gene stays in the
  gene table and the YAML.
- **Dashed outline means one thing:** a search hit with no gene model.
- **Tools disagree:** solid fill, dark outline, the other tool's model as a bar.
- The gene-order sentence uses the same set as the figure (point 4). A split locus keeps one figure per segment
  contig even when no gene there is drawn (point 4).
- The page carries `<meta name="matpredict-report-format" content="2">`, so a new figure can be told from an old one
  (point 14).
- **Shards** (`scripts/build_locus_shards.py`): `W`/`L` only for events that agree with the call (an event counts only
  when a gene named as its loser carries `lost_to` equal to its winner); `X` only on a hit-only ignored gene; the
  shard is stamped `"format": 2`. **Viewer** (`locus-view.js`): applies the same two rules, but only to a format-2
  shard, so **the published shards draw exactly as before** until they are rebuilt; adds a dark-outline cue for
  models that differ between tools.
- **Browser page** (`app.mjs`): unchanged. The GFF3 does not carry the not-counted flag; adding one is an output
  change for a later step. Known gap.

### Acceptance

- Built and tested: no change to `detection_report.yaml` or `detected_loci.gff3`; tests for each rule
  (`tests/report/test_locus_figure.py`), the builder (`tests/test_build_site_data_script.py`) and the viewer
  (`web/intro/locus-view.test.mjs`), including a homothallic candidate (both core genes drawn), an `undetermined`
  call, a modelled gene on the ignore list, a non-overlapping loser, a split locus, an old-format YAML with no ignore
  list, and an old shard.
- **On the HPCC before merge** (step 3). The census is `scripts/locus_figure_census.py` (tested,
  `tests/test_locus_figure_census_script.py`); it also answers the `lost_to_for_call` question below
  (`lost_to_own_idiomorph.tsv`). The cloud session that built this has no HPCC access.
  - Census over `reports_all.tar.zst`: ignored genes by status, identity, coverage and bitscore; how many have a model
    or ≥ 50% coverage; how many genes and loci the figure change leaves out, per phylum (effect size, point 14).
  - Visual panel of about 20 real genomes from the campaign YAMLs: a MAT1-1 locus with a real MAT1-1-3; a
    Dothideomycetes both-genes locus not classed homothallic; a yeast with silent cassettes; *Wallemia*; Tremellales;
    a split locus; an `undetermined` call; *A. fumigatus* A1163 (MAT1-1, with a MAT1-2-1 fragment that must stay
    drawn). PDF path included.
  - ~~Whether the v0.9.0 reports were written with the current `lost_to_for_call` filter~~ **Measured 2026-12-31:**
    yes; no `lost_to` gene of the called idiomorph in any MAT1-1/MAT1-2 call.
- Release notes: `detect` writes `report.html` by default, so this changes a default output. CHANGELOG entry made.
- Existing reports are not regenerated automatically; `matpredict report genome --run <dir>` regenerates one from its
  YAML. Reports under `datasets/reads/sketch_store/reports/` are markdown with their own figures and are not affected.
- Rollback: revert the commit; no data is touched.

### Open for the curator

- ~~Yes or no to the default-output change~~ **Accepted by the curator, 2026-12-31** (no detector flag: no YAML or
  GFF3 changes; the review agrees).
- ~~Style of `lost_to` genes on `homothallic_candidate` calls~~ **Decided by the curator, 2026-12-31:** full colour,
  no "set aside" label (also on `undetermined` calls), as built in report format 3; the gene table keeps `lost_to`.
  Reason: all 62 *P. tritici-repentis* MAT1-2-1 models carry `lost_to: MAT1-1-3` (#384).
- Whether to mute, by the existing 39-bit noise floor (`sub_floor_genes`), the hit-only genes of the called
  idiomorph too, so both idiomorphs are treated alike. Not built.
- What A alone leaves wrong (point 14): A hides; it does not fix the MAT1-1-3/MAT1-2-1 HMG cross-hit (5,862
  Ascomycota hits). Where the cross-hit has a model, or the call has a strong other-allele gene, it stays drawn; B
  (with the MAT1-1-3 profile) is the root-cause fix.

---

## B. Profile-based pair resolution for Ascomycota (opt-in; revised, review point 6)

### Findings

- **Read.** Only `Mucoromycota:MAT` declares `idiomorph_classifier`. The Ascomycota profiles
  (`db/Ascomycota/classifiers/MAT_core/MAT1-1-1.hmm`, `MAT1-2-1.hmm`) are kept out of `order.yml` on purpose
  (`partial_core.load_core_profiles`: they identify the gene, not the allele). Pairs are decided by `_rank`
  (`detect/idiomorph.py`).
- **Measured** (shards). 175 of 182 BFD decisions are `hmm_bitscore`; all 3,518 Ascomycota are `first_pass_identity`.
- **Read** (`detect/homothallic.py` CALIBRATION). MAT1-2-1 on the HMG profile, leave-one-genus-out: 120.5–291.5 bits.
  MAT1-1-3 (4 proteins): 98.0, 100.9, 100.9, 51.2.
- **Measured** (review, pyhmmer). Curated MAT1-1-3 on the **alpha-box** profile: 5.5, 11.6, −2.5 bits. So the
  original proposal ("each gene on its own idiomorph's profile", `classifier.own_profile_scores`) would score the
  real MAT1-1-3 at about 10 against a MAT1-2-1 cross-model at about 100 and **set aside the real MAT1-1-3 in a
  MAT1-1 locus.** The original proposal is withdrawn.
- **Read.** `load_classifier` needs one HMM per idiomorph-specific core gene (`classifier.py:122-160`);
  `Ascomycota:MAT` has 11 such genes and 2 profiles. Modelling the loser needs `model_idiomorph_alternatives`, set
  only for Mucoromycota (`pipeline.py:2941`, `:3071`); turning it on models every loser (runtime; statuses;
  `any_gene_unpolished`).
- **Measured** (review). 302 + 58 resolved pairs are MAT1-1-1 against MAT1-2-1: unrelated domains overlapping, which
  suggests a fused or adjacent gene (three fused *Sclerotinia* loci are already recorded).

### Is an Ascomycota HMM needed? (measured 2026-12-31, published shards, 20,844 Ascomycota loci)

- **Not for the idiomorph call.** MAT1-1-1 (alpha box) has no MAT1-2 counterpart, and it carries the call: 5,837 of
  6,074 MAT1-1 calls (96%) have a modelled MAT1-1-1; 5,667 of 6,045 MAT1-2 calls (94%) have a modelled MAT1-2-1 and
  no MAT1-1-1 or MAT1-1-3. Calls that rest on the HMG genes alone: about 120 MAT1-1 calls (60 MAT1-1-3 only; 54 with
  a MAT1-2-1 model and no MAT1-1-1) and 6 `undetermined` loci.
- **Yes for naming the HMG gene.** Overlapping MAT1-2-1/MAT1-1-3 pairs are decided by identity with a median gap of 8
  points (420 of 740 under 10). Inside MAT1-1 calls, identity picks MAT1-2-1 over MAT1-1-3 in 484 of 659 pairs (73%);
  the call stays MAT1-1 because the MAT1-1-1 vote overrules it. 1,271 MAT1-1 loci carry a MAT1-2-1 model and 47
  MAT1-2 loci a MAT1-1-3 model: a wrong gene name in the table and the GFF3, and an input to the both-genes rule.
  Some are real both-genes loci; how many is not known without the proteins.
- Yeast MATA2/MATALPHA2 pairs (median gap 2 points) are active against silent cassettes, not a profile question.
- **First measurement (HPCC, before step 5):** score the HMG models of those 1,271 + 47 loci on the existing MAT1-2-1
  HMG profile (calibration: ≥ 120 bits MAT1-2-1, ≤ 101 MAT1-1-3) to count mislabels against real both-genes loci.

### Prerequisite (step 5, curation)

A MAT1-1-3 HMG profile: more than 4 sequences, leave-one-genus-out calibration, non-MAT HMG paralog negatives (as
Mucoromycota has). The MAT1-1-3/MAT1-2-1 HMG gap is today 19.6 bits on 4 proteins (120.5 vs 100.9), under 25.

### Change (not built)

`--core-profile-resolution-policy off|report|on` (default `off`, in no preset; `docs/detect-options.md`; plumbed to
`pipeline_kwargs`; CLI passthrough test).

- The statistic: **one protein scored on three profiles** (alpha box, MAT1-2-1 HMG, MAT1-1-3 HMG); the margin is
  between the best two. A pair is decided only when the margin is at least a threshold set from the leave-one-genus-out
  calibration (not assumed to be 25).
- Alpha-box-against-HMG pairs are not resolved; they are reported as possible fusions.
- `report`: scores written to the YAML, no decision changed. Run on 510 + 313 first.
- `on`: decisions changed; acceptance is the 510 + 313 before/after, each change listed genome by genome. Runtime of
  the extra loser models stated with the node type.

---

## C. Test-suite hygiene

**Measured** 2026-12-31 (cloud container, complete environment): full suite 2,116 passed, 8 skipped.

1. `tests/test_idiomorph_labels.py::test_status_counts_on_the_v070_loci` takes 41–67 s, more than the rest of the
   suite; its `yeast` set is quadratic (`:168`). Replace with a per-genome dict.
2. Skips with a reason for optional tools: `pygenomeviz` (`tests/db/test_draw.py:4`, `test_synteny.py`), `matplotlib`
   in the sketch-store report tests, `mafft`/`hmmbuild` via `shutil.which` in
   `tests/detect/test_classifier_build_deterministic.py` (today it skips only on darwin).
3. Figure-encoding tests: **done** (A).
4. Shard-builder verdicts: **done** (A, step 1). The 1,272 / 13 / 50 (and BFD 15, JENA 9) unmatched winners were
   events that disagree with the call, not second copies of a gene (review point 1; the earlier explanation was
   wrong). Still to add: a count of unmatched events per campaign printed by the builder.

Done when: C1 and C2 merged, suite time under 60 s on one node type, named.

---

## D. Frozen reads regression set

**Read** (issue threads #173, #197; not rechecked by the review): `reads-type` has no frozen panel. Its truth is a
`detect` call on an assembly sharing the BioSample; the HPCC and repository `clone_clusters.py` gave 219 and 197
*B. cinerea* clones on the same pairs.

Change: a committed list of **public** run accessions only (local isolates are counted, never named), with an
assembly truth (about 600 single-allele runs from waves 1 and 2), their expected calls **pinned to a `detect`
version and commit**, the panel versions, a few two-allele and no-MAT controls, and a Slurm driver that downloads to
`$SCRATCH`, types and diffs. Acceptance as for `detect`. #322/#323 stay separate.

---

## E. Browser (WASM) parity

**Read** (`web/spike/localizer/README.md:22,25`, checked by the review): the localizer is MMseqs2 or LOSAT, not
BLAST+. MMseqs2 finds 86.8% of strong tblastn HSPs at best, scores about 5% lower, and misses 57% of 20–50-bit HSPs.
Every gate is calibrated on BLAST+ bitscores.

1. **Now:** a notice on the page that the browser search differs from the published runs and its calls are not
   comparable bit for bit. Independent and cheap.
2. A 20-genome parity run (native vs page), headless, calls compared as sets.
3. Then decide between a BLAST-equivalent localizer and a browser preset calibrated on MMseqs2 bitscores. #199.

---

## F. A third gene-model track on hard loci (measurement only)

**Read.** Both modellers are anchored on one reference protein per window, so they can agree and both be wrong (#305:
31 `polished_agree` *Wallemia* STE3 models with a stop near a junction; a direct miniprot run fixed 24). Models go
short where no close reference exists (#331).

1. First the cheaper fix: the direct miniprot run on the same loci.
2. Then MetaEuk (a third homology model, many proteins per window) and helixer-lite (ab initio) as tracks.

Panel of 50 loci, chosen in advance: 25 known-hard (Tremellales, *Wallemia* STE3, #331 short-model clades,
junction-stop genes) and 25 drawn at random from `medium`/`high` loci across the three phyla, so the panel is not
only failures. Report per gene: structure agreement, ORF completeness, full-length recovery. No call changes.

---

## G. Reference curation tooling

1. **`nearest_reference`** (#200; definition in `docs/notes/2026-11-07_nearest-reference-definition.md`, awaiting the
   curator's ruling).
2. **Leave-one-out value of each record.** **Measured** locally (self-hit, unverified by the review): withholding
   `40410_jec20_MAT_a` flips *C. deneoformans* JEC20 from `a` to `alpha`; STE3 goes from 100%/100% to 37.2%/74.5%.
   Run per record on the panel genomes of its order, on one node type; state the genome set and cost first.
3. **Record status** (corrected, review point 12): every `metadata.yaml` already has a required `validation.status`
   (`db/_schema/metadata.schema.yaml:167-169`; `accepted|needs_review|rejected`); 186 `accepted`, 9 `needs_review`
   (8 under `db/candidates/`, 1 live: `db/Ascomycota/Taphrinales/5011_unknown-1_PM_combined`). No second field.
   Change: report when a call rests on a `needs_review` record (the Taphrinales record is the first case); extend
   the enum only if `own_model` is needed.
4. The MAT1-1-3 profile of B, step 5.

Record counts per order (**measured**): Ustilaginales 30, Mucorales 19, Sporidiobolales 18; one record each for
Diaporthales, Microascales, Lecanorales, Taphrinales and Boletales; Tremellales 2.
