# Plan: follow-ups from the 2026-12-30 code and project review

Status: **draft for review** (independent review requested from Fable, 2026-12-31; the review is recorded in
`2026-12-31-review-followups.review.md` beside this file). Workstream A is built on branch
`claude/gallant-ptolemy-6t7p72`; nothing else here is built.

Each finding says how it is known: **measured** (a number from a named file or run), **read** (from the code, with a
path), or **inferred** (a judgement, not tested). Numbers from the published shards come from
`web/intro/data/loci_*.json.gz` (the v0.9.0 release data, commit a8e132c). The local runs were made on 2026-12-30 in a
cloud container (not an HPCC node, so no timing is quoted from them) with `--preset v0.9.1 --genetic-code 1`, BLAST+,
miniprot and exonerate from bioconda, on curated `locus.gbk` sequences from `db/` used as input genomes.

## Order of work

| # | Workstream | Kind | Changes calls? | Needs the 510 + 313 panel? | Depends on |
|---|---|---|---|---|---|
| A | Locus-figure semantics | report rendering | no | no (calls unchanged by construction) | — |
| B | Ascomycota profile HMMs in pair resolution | detector rule, opt-in | yes, when on | yes | A (so the effect is visible) |
| C | Test-suite hygiene | tests | no | no | — |
| D | Frozen reads regression set | reads | no | no | — |
| E | Browser (WASM) parity | site | no (native) | no | — |
| F | Third gene-model track on hard loci | measurement | no | no (a 50-locus panel) | — |
| G | Reference curation tooling | db + report | no | no | #200 ruling |

A, C and D can start now. B is the only item that changes calls.

---

## A. Locus-figure semantics (building now)

### Findings

1. **Measured.** *A. fumigatus* Af293 MAT1-2 record (`db/Ascomycota/Eurotiales/746128_af293_MAT_MAT1-2/locus.gbk`),
   call `MAT1-2`, medium, `mat_locus`. The figure draws 13 genes. The two real MAT genes, MAT1-2-1 (100% identity,
   100% coverage, 536 bits) and MAT1-2-4 (100%, 453 bits), are drawn with a **dashed** dark outline because exonerate
   and miniprot disagree on their structure. Eight core genes are drawn with a **dashed** pale outline as "search hit
   only": MAT1-1-5 (10% coverage, 17.7 bits), MAT1-1-4 (18.5), MAT1-2-7 (18.9), MAT1-2-10 (21.9), CIMG_00407, and
   MAT1-1-1, MAT1-1-3, MAT1-1-2 labelled "(lost to …)". The two real genes and the noise share one visual cue.
2. **Read.** A dashed outline encodes three unrelated things in `src/MATPredict/report/svg.py`: a search hit with no
   model (`s-hit`), the two modelling tools disagreeing on structure (`s-disagree`), and the losing half of a resolved
   pair (`lost_to`).
3. **Measured** (shards). Gene glyphs in published figures: Ascomycota 37,789 "tools disagree", 18,554 "hit only",
   3,518 "set aside"; Basidiomycota 8,748 / 2,646 / 235; Mucoromycotina (BFD + LCG) 1,430 / 280 / 552. So the
   commonest dashed glyph means "structure uncertain", not "gene uncertain".
4. **Measured** (shards). Core genes of the *not*-called idiomorph with no model, still drawn: Ascomycota 12,276 in
   9,908 of 20,844 loci (48%); Basidiomycota 498 in 480 of 5,994; Mucoromycotina 212. Top genes: MAT1-1-3 (5,862),
   MAT1-2-1 (2,563), MAT1-2-7 (918) in Ascomycota; STE3a1, MFa in Basidiomycota.
5. **Read.** The pipeline already decides which of these are noise: `confidence_ignored_genes`
   (`detect/tiering.py:allele_absent_genes_to_ignore`, curator ruling 2026-09-27) lists weak, clearly separated hits
   to the other allele's genes, applied per call and conservatively (if any other-allele gene is strong or close,
   nothing is ignored; never for `homothallic_candidate` or `undetermined`). `report/html.py` already leaves these
   out of the gene-order sentence and greys them in the gene table ("other idiomorph, not counted"). **Only the
   figure still draws them.** On the local runs the list is exactly the noise: Af293 and *C. posadasii* RS
   `MAT1-1-1…MAT1-1-5`; *C. posadasii* H538.4 `MAT1-2-1, MAT1-2-4, MAT1-2-7, MAT1-2-10, CIMG_00407`.
6. **Read.** Three renderers have drifted: `report/svg.py` (the per-genome report), `web/intro/locus-view.js` (the
   site; draws `polished_disagree` solid and a set-aside gene pale-solid), `web/spike/page/app.mjs` (browser page,
   from the GFF3; no set-aside or not-counted concept).
7. **Read.** No test asserts which glyph a gene gets (`tests/report/` tests the page, not the figure encoding).

### Change

The figure draws what the call counts.

- **Not drawn:** a gene with `lost_to`, and a gene named in the call's `confidence_ignored_genes`. A caption under
  the figure names them ("Not drawn: weak hits to the other idiomorph's genes, not counted: MAT1-1-1, …"), and they
  stay in the gene table, the YAML and (as today) the GFF3. No new threshold: the set is the pipeline's own,
  ruled decision.
- **Dashed outline means one thing:** a search hit with no gene model (weaker evidence).
- **Tools disagree:** solid fill, solid dark outline, and the existing thin bar under the gene for the other tool's
  model. Legend: "structure differs between tools (other tool's model below)".
- **Site viewer** (`locus-view.js`) and the shard builder (`scripts/build_locus_shards.py`): the builder marks a
  not-counted gene (verdict item `["X", …]`); the viewer skips `L` and `X` genes and prints the same caption. The
  shards are rebuilt on the HPCC from the release tarballs (not possible in the cloud container); until then the
  viewer behaves as now except for the `L` genes.
- **Browser page** (`app.mjs`): GFF3 does not carry the not-counted flag. Left for a later step (it needs a GFF3
  attribute, which is an output change).

### Acceptance

- No change to `detection_report.yaml` or `detected_loci.gff3` (calls, coordinates, genes). The change is in
  `report/svg.py`, `report/html.py`, the shard builder and the site viewer only.
- New tests: the glyph class of each gene for a fixture call (model, disagree, hit, lost, ignored); the caption;
  the legend keys; and that an ignored or lost gene is in the gene table but not in the SVG.
- Visual check of the Af293 and *C. posadasii* reports before and after (HTML regenerated from the same YAML).

### Open for the curator

- Hide versus a separate muted strip under the axis for the not-counted genes. This plan hides them and names them
  in the caption (the gene table keeps every number). A strip is easy to add if wanted.
- Whether the figure change needs a policy flag. This plan treats it as presentation (the "behaviour change is
  opt-in" rule covers detector rules), because no output a downstream script reads changes.

---

## B. Use the Ascomycota gene-identity profiles in pair resolution (opt-in)

### Findings

- **Read.** Only `Mucoromycota:MAT` declares `idiomorph_classifier` in `order.yml`. The Ascomycota profiles
  (`db/Ascomycota/classifiers/MAT_core/MAT1-1-1.hmm`, `MAT1-2-1.hmm`; manifest: "not referenced by order.yml") are
  used only to confirm `partial_core` and `homothallic` decisions. Overlapping cross-idiomorph pairs in Ascomycota
  are decided by `_rank` (proteome first, then tblastn identity), `detect/idiomorph.py`.
- **Measured** (shards). In Mucoromycotina, 175 of 182 BFD `lost_to` decisions are `hmm_bitscore`; in Ascomycota all
  3,518 are `first_pass_identity`.
- **Read** (`detect/homothallic.py` CALIBRATION). Leave-one-genus-out on curated records: MAT1-2-1 scores 120–291
  bits on the HMG profile; curated MAT1-1-3 scores 51–101. The MAT1-1-3/MAT1-2-1 HMG cross-match is the largest
  artefact class (finding A4) and is what #138, #341 and the homothallic patch each work around.

### Change

`--core-profile-resolution-policy off|on` (default off, in no preset; listed on `docs/detect-options.md`; plumbed to
`pipeline_kwargs`; CLI passthrough test). When on, an overlapping pair of `MAT1-1-*` / `MAT1-2-*` core genes with
models for both is decided by `resolve_idiomorph_by_hmm` against the alpha-box and HMG-box profiles, as Mucoromycota
is; the HMG profile decides MAT1-1-3 vs MAT1-2-1 only where the profile margin is at least the 25-bit
`PROFILE_MIN_MARGIN` already used by `partial_core`. Otherwise the first-pass verdict stands.

### Acceptance

The full 510 + 313 before/after; every changed idiomorph, tier, coordinate or gene set listed genome by genome for
the curator. Expected (inferred, not measured): few idiomorph changes, more `lost_to` events and fewer drawn
cross-hits.

### Open

Whether MAT1-1-3 (an HMG protein) should get its own profile, so the comparison is three-way.

---

## C. Test-suite hygiene

**Measured** on 2026-12-30 (cloud container, complete environment): `tests/detect` 1,366 passed, 9 skipped;
`tests/db` 242 passed; top level 281 passed. With a partial environment, collection fails rather than skipping.

1. `tests/test_idiomorph_labels.py::test_status_counts_on_the_v070_loci` takes 67 s, more than the rest of the suite.
   Its `yeast` set is quadratic (a scan of all Ascomycota rows per row). Replace with a per-genome dict.
2. `pytest.importorskip` for optional dependencies (`pygenomeviz` in `tests/db/test_draw.py`, `test_synteny.py`;
   `matplotlib` in the sketch-store report tests; `mafft`/`hmmbuild` in `test_classifier_build_deterministic.py`,
   via `shutil.which`), so a partial install reports skips with a reason.
3. Figure-encoding tests (part of A).
4. Shard builder: `verdicts()` in `scripts/build_locus_shards.py` matches a resolution to a gene by name and exact
   span. **Measured:** winners with no labelled loser of that name in the locus: Ascomycota 1,272, Basidiomycota 13,
   Mucoromycotina LCG 50. Some are a second copy of the gene elsewhere in the locus (not an error); the rest are
   unexplained. Add a check in the builder that counts unmatched verdicts per campaign and prints them, and a test
   with a fixture locus.

---

## D. Frozen reads regression set

**Read / measured from the issue threads** (#173, #197): `reads-type` has no frozen panel. Its truth is a `detect`
call on an assembly sharing the BioSample; wave gates are per-species rulings; the HPCC and repository
`clone_clusters.py` gave 219 and 197 *B. cinerea* clones on the same pairs.

Change: a committed list of run accessions with an assembly truth (about 600 single-allele runs from waves 1 and 2),
their expected calls, the panel versions, and a Slurm driver that types them and diffs against the list. Acceptance
rule as for `detect`: no change without a listed, approved difference. #322/#323 (copy number, linked pairs) are the
tests that only reads can make (active vs silent cassette, zygosity) and stay separate.

---

## E. Browser (WASM) parity

**Read** (`web/spike/localizer/README.md`, `web/spike/browser/README.md`): the page runs `detect` end to end in
WebAssembly, but its localizer is MMseqs2 or LOSAT, not BLAST+. MMseqs2 finds 86.8% of strong tblastn HSPs at best,
scores about 5% lower, and misses 57% of 20–50-bit HSPs. Every gate in `detect` is calibrated on BLAST+ bitscores
(39-bit noise floor, 33-bit supported span, 50-bit weak-fragment cap). No genome-scale run has been timed; the 4 GB
wasm32 limit applies.

Change, in order: (1) state on the page that the browser search differs from the published runs and its calls are
not comparable bit for bit; (2) a parity run of 20 genomes (native vs page) in a headless harness, calls compared as
sets; (3) then decide between a BLAST-equivalent localizer and a separate browser preset calibrated on MMseqs2
bitscores. #199 (reads typing in Pyodide) is a better fit for the browser than `detect` and is unstarted.

---

## F. A third gene-model track on hard loci (measurement only)

**Read.** Both modellers are anchored on one reference protein per window (exonerate, miniprot), so they agree with
each other and can both be wrong: #305 (*Wallemia* STE3, 31 `polished_agree` models with a stop within 10 nt of a
junction, 24 fixed by a direct miniprot run) and 157 `polished_agree` models with an internal stop. Models go short
where no close reference exists (#331: 109 loci, median best core coverage 68.8%). Tracks are already supported and
report-only (`detect/tracks.py`, `track_report.py`; helixer-lite and GenBank).

Change: add MetaEuk as a track source (it is homology-based, so it is a third homology model, not an independent
check; its value is many-protein, multi-exon calls across a window with no per-gene reference choice) and run
helixer-lite (ab initio, the independent check) on the same windows. Panel of 50 known-hard loci: Tremellales
(*Cryptococcus*, multigene, 60–75 kb gaps), *Wallemia* STE3, the #331 short-model clades, the 24 junction-stop
genes. Report per gene: agreement of structure, ORF completeness, and whether either track recovers a full-length
model where ours is short. No call changes; whether MetaEuk enters the polish stage is a later decision on these
numbers.

---

## G. Reference curation tooling

1. **Build `nearest_reference`** (#200; definition proposed in `docs/notes/2026-11-07_nearest-reference-definition.md`,
   awaiting the curator's ruling). It turns "this model is short" into "this model is far from its nearest
   reference", and orders the #331 list.
2. **Leave-one-out value of each record.** `--exclude-records` and `detect/holdout.py` already exist. **Measured**
   locally: withholding `40410_jec20_MAT_a` flips the *C. deneoformans* JEC20 locus from `a` to `alpha` and STE3 goes
   from 100% identity / 100% coverage to 37.2% / 74.5%; Tremellales has two records (JEC20, JEC21) for the whole
   order. Run leave-one-out for all 195 records on the HPCC and rank clades by the recall a record buys.
3. **Record status as data.** **Measured:** none of the 195 `metadata.yaml` files has a top-level status or tier (the
   evidence tiers are per field; candidate status is the `db/candidates/` path and issue comments, e.g. the tier-3
   MATss/MATpf/MATbz records in #189). Add a required top-level `curation.status`
   (`accepted|candidate|own_model`), validated in `db/validate.py`, and report when a call rests on a non-`accepted`
   record.

Record counts per order (**measured**): Ustilaginales 30, Mucorales 19, Sporidiobolales 18; one record each for
Diaporthales, Microascales, Lecanorales, Taphrinales and Boletales.

---

## Review

Requested: an independent review by Fable of every finding (is the number right, is the inference sound) and of
each proposed change (does it respect `CLAUDE.md`: opt-in, plumbing, acceptance on 510 + 313, no quiet fixes). The
review and the response to each point are kept in `2026-12-31-review-followups.review.md`.
