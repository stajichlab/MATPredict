# Handoff: PR #380, locus figures draw what the call counts (2026-12-31)

For a Claude Code session (or a person) **on the HPCC**, picking up from a cloud session that had no HPCC access.
Read `CLAUDE.md` first; it applies in full. **PR #380 was merged on 2026-12-31 (squash, `6724b5e` on `main`).** The
branch `claude/gallant-ptolemy-6t7p72` was restarted from that `main` and carries the follow-up commits (census
numbers, long-hit review, this handoff, the HMM measurement); they need a **new PR** when the visual check is done.
The curator merges; do not merge, push to `main` or tag.

## Tracked as issues (use these; comment there rather than adding files)

- #381 visual check of format-2 figures (step 1 below)
- #382 rebuild the site shards as format 2 (step 3)
- #383 possible missed both-genes loci, *Diaporthe* MAT1-1-3 (step 2)
- #384 HMG gene labels and a MAT1-1-3 profile (step 2b; plan workstream B)
- #385 browser page `app.mjs` still on the old encoding

## Get the code

On the **login node** (compute nodes cannot reach GitHub):

```bash
cd /bigdata/stajichlab/jstajich/projects/MATPredict
git fetch origin claude/gallant-ptolemy-6t7p72
git worktree add -b claude/gallant-ptolemy-6t7p72 .claude/worktrees/pr380 FETCH_HEAD
cd .claude/worktrees/pr380 && git branch -u origin/claude/gallant-ptolemy-6t7p72
# later updates: git pull   (on the login node)
```

Commit on that branch and `git push origin claude/gallant-ptolemy-6t7p72`, then open a new PR for it when asked.

## Read these, in this order

1. `docs/superpowers/plans/2026-12-31-review-followups.md`: the plan (workstreams A–G, the order of work table).
   This PR is workstream A plus the shard-builder fix (C4).
2. `docs/superpowers/plans/2026-12-31-review-followups.review.md`: the independent review (14 points) and the
   response to each; the curator's acceptance of the default `report.html` change is at the end.
3. `docs/notes/2026-12-31_locus-figure-semantics.md`: the rule, before/after images, the v0.9.0 census, the 35 long
   hit-only genes.

## What #380 merged (built, tested)

- `src/MATPredict/report/svg.py:hide_reason` decides what the main locus figure leaves out:
  - **not counted**: a gene on the call's `confidence_ignored_genes` **with no model** (a modelled gene is never
    left out for this);
  - **set aside**: a `lost_to` gene that **overlaps** the gene it lost to, on a single-idiomorph call (a loser
    elsewhere is drawn muted, "set aside for X"; nothing is set aside on an `undetermined` call).
- `report/html.py`: a "Not drawn: …" note by reason; a closed "Show the figure with these hits" panel (open in PDF);
  gene-order sentence follows the figure; split loci keep a figure per segment;
  `<meta name="matpredict-report-format" content="2">`.
- Dashed outline = search hit, no model, only. Tools disagree = solid, dark outline, other model as a bar.
- `scripts/build_locus_shards.py`: W/L verdicts only for resolutions that agree with the call; X on hit-only
  not-counted genes; shards stamped `"format": 2`. `web/intro/locus-view.js` hides genes only on a format-2 shard.
- `scripts/locus_figure_census.py`: the census (done; numbers in the note).
- No change to `detection_report.yaml`, `detected_loci.gff3` or any call.
- Tests: `tests/report/test_locus_figure.py`, `tests/test_build_site_data_script.py`,
  `tests/test_locus_figure_census_script.py`, `node --test web/intro/*.test.mjs`. Last full run (cloud container, before the
  census-script tests were added): 2,124 passed, 8 skipped; census tests 3 passed; node 13 passed. Rerun on the HPCC before reporting:

```bash
PYTHONPATH=src <env>/bin/python -m pytest tests -q
```

## Done on the HPCC already (by the curator, 2026-12-31)

Census over `results/2026-11-09_v090_{ascomycota,basidiomycota,mucoromycotina}/reports_all.tar.zst` at commit
29ccb0a. Summary is in the note. Its output folder (per-gene tables, which name local isolates: keep them on the
HPCC) is wherever `--out` pointed, probably `results/2026-12-31_locus_figure_census/`. Job id not recorded.

## To do, in order

### 1. Visual check of about 20 real genomes (was meant to precede the merge; do it now)

The report needs only the YAML. Extract YAMLs from the archives (one streaming pass per campaign; run as a job or
in an interactive session, not on the login node), render, screenshot, look.

```bash
P=/bigdata/stajichlab/jstajich/projects/MATPredict
mkdir -p $P/results/2026-12-31_locus_figure_panel && cd $P/results/2026-12-31_locus_figure_panel
# genomes.txt: one assembly accession per line (see the list below)
for c in ascomycota basidiomycota mucoromycotina; do
  zstd -dc $P/results/2026-11-09_v090_$c/reports_all.tar.zst \
    | tar -xf - --wildcards --no-anchored $(sed 's#.*#*&*/detection_report.yaml#' genomes.txt) 2>/dev/null
done
find . -name detection_report.yaml           # if empty: zstd -dc …/reports_all.tar.zst | tar -tf - | head
for y in $(find . -name detection_report.yaml); do
  PYTHONPATH=$P/.claude/worktrees/pr380/src <env>/bin/python -m MATPredict report genome --run "$y"
done
```

Cases to include (find accessions in `results/2026-11-09_v090_*/loci.tsv`; the panel genomes should be public, so a
table committed from this names only public assemblies):

| Case | Why |
|---|---|
| *A. fumigatus* A1163 (MAT1-1) | carries a MAT1-2-1 fragment that must stay visible |
| a MAT1-1 locus with a real MAT1-1-3 | the gene the old shards could mark set aside |
| a Dothideomycetes both-genes locus not classed homothallic | review point 2's case |
| GCA_055944425.1, GCA_023703485.1, GCA_024586255.1 | MAT1-1-3 at 75–76 bits hidden in MAT1-2 calls; names suggest *Diaporthe* (not checked) |
| a yeast with silent cassettes (MATalpha / MATa) | MATALPHA2 / MATA2 pairs |
| GCA_030557235.1 | MATalpha call with a MATA2 not-counted hit |
| *Wallemia* | v2 STE3 models |
| Tremellales (*Cryptococcus*) | multigene, long locus |
| a split locus (two segments) | a figure per segment |
| an `undetermined` call | nothing set aside |
| a `homothallic_candidate` | both core genes drawn |
| a Mucoromycota BFD call | HMM-resolved sexM/sexP; modelled loser hidden |
| a Basidiomycota `a`/`alpha` call with MFa/MFalpha | pheromone hits |
| *A. fumigatus* Af293 | the before/after case in the note |

For each: the called genes are drawn; nothing with a model is missing from the main figure unless it is an
overlapping loser; the "Not drawn" note matches the gene table; the panel opens to the full figure. Screenshot with
Playwright (`deviceScaleFactor: 2`) if available. Record in the note: a table (genome, call, drawn before → after,
what was left out, verdict), with the job id and commit. Anything that looks wrong is reported to the curator with
genome and gene, not quietly fixed.

### 2. The three *Diaporthe* MAT1-1-3 hits (curator's question, not a figure question)

Check species and the hit position relative to the MAT1-2 locus. If those species are homothallic, these are
both-genes loci the `homothallic_candidate` gates missed: write it up as a finding for workstream B/G, do not
change detection in this PR.

### 2b. HMG-gene labels (#384; measurement only)

Script `scripts/hmg_label_census.py` (tested, `tests/test_hmg_label_census_script.py`). From the worktree, as a job:

```bash
P=/bigdata/stajichlab/jstajich/projects/MATPredict
sbatch -p batch -c 8 --mem 16G -t 8:00:00 -J hmg384 --wrap "PYTHONPATH=src <env>/bin/python scripts/hmg_label_census.py \
  --library /bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/input_clean_genomes --db db --threads 8 \
  --out $P/results/2026-12-31_hmg_labels_384 $P/results/2026-11-09_v090_ascomycota/reports_all.tar.zst"
```

Post `summary.tsv` (counts only) and the length of `missing_genomes.txt` on #384. `hmg_models.tsv` names genomes:
keep it on the HPCC. The library path is `run_clade_panel.slurm`'s default; if many genomes are missing, the v0.9.0
run read them from elsewhere (check its MANIFEST).

### 3. Now that #380 is merged

- Rebuild the site shards with `scripts/build_locus_shards.py` from the release tarballs (they become format 2, and
  the viewer starts hiding). Check the builder's W/L against the 271 loci in review point 1.
- Mark workstream A done in the plan.

## Open for the curator

- Mute the called idiomorph's own hit-only genes below the 39-bit noise floor too? Not built.
- `web/spike/page/app.mjs` (browser page, from GFF3) still uses the old encoding: known gap.

## Pitfalls seen in this work

- `run.phylum` is empty in reports whose phylum came from the taxid; take the phylum from the call's `family`.
- `idiomorph_resolutions` lists every event, including ones the call overruled; only `lost_to` follows the call.
- `lost_to` is per gene name, not per position: always check overlap before treating a gene as the losing half.
- Local (Population_Genomics) isolates: counted, never named, in anything committed.
