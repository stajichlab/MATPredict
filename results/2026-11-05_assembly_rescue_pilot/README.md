# Assembly-rescue pilot (2026-11-05)

**Status: scripts only. The pilot was never run.** No `runs/`, `logs/` or `pilot_runs.tsv` exist for this folder on the HPCC. The work was tracked as issue #275 ("Assembly-rescue pilot: short unpolished MAT1-2-1 hit beat a polished MAT1-1-3 model (T. viride) and other problem runs"). It was closed on 2026-11-07 with the note "addressed with the investigation, can revisit for more information again". The follow-up moved to issue #290, by the curator's decision. The scripts are kept here so the idea can be picked up again.

## Question

For runs where the k-mer typing could not make a call (or called only one mating type, or was held), can reads that match the MATPredict reference proteins be recruited, assembled, and run through `detect`, to recover a MAT locus that the read-level typing missed?

## Files

| File | What it does |
|---|---|
| `select_pilot.py` | Chooses 48 runs from the wave-1 and wave-2 results and writes `pilot_runs.tsv`. Four strata: 16 untyped runs with a truth call, 16 untyped runs from held species, 8 runs called `both`, and 8 controls that agree. Seeded (`20261105`). |
| `prep_pilot.sh` | Builds the DIAMOND database `refs` from the `proteins.faa` files of the reference database, then runs `select_pilot.py`. |
| `recruit_assemble_detect.py` | For one run: DIAMOND `blastx` of the subsampled reads against `refs`, keeps both mates of each hit spot, assembles with SPAdes (`--careful`, 14 GB), copies the assembly, and writes `recruit.json`. Usage: `recruit_assemble_detect.py FASTQ OUTDIR DIAMOND_DB SPADES THREADS`. |
| `run_pilot.slurm` | Slurm array, `--array=1-48%4`, one task per row of `pilot_runs.tsv`. For each run it streams the 2M-spot subsample, runs the recruit/assemble script, runs `python -m MATPredict detect --preset v0.8.1`, then writes `summary.json`. Finished runs are skipped. |

## Inputs the scripts need (missing from this folder)

- `wave1_results_all_final.tsv`, `wave1_gates_final.tsv`, `wave2_results_all_final.tsv`, `wave2_gates_final.tsv`. `select_pilot.py` expects these copied beside it. They come from the wave-1 and wave-2 read-typing runs and are not in the repo.
- `samples.csv` of the BFD, read from `/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD/samples.csv` (taxid per species).
- A reference worktree at `.claude/worktrees/run-50bc950` on the HPCC, with its `db/` and `src/`. `prep_pilot.sh` and `run_pilot.slurm` read `db/*/*/*/proteins.faa`, `src/`, and `datasets/reads/sra_survey/pilot/genotype_mat_one_accession.sh` from it.
- `diamond`, `spades.py` (module `spades/3.15.5`), and the pixi environment at `.pixi/envs/default`.

## How to run (intended, not tested)

Run on the HPCC, not on the laptop. CLAUDE.md requires that.

1. Copy the four wave tables beside `select_pilot.py`.
2. `bash prep_pilot.sh` on a login node. It makes `refs.dmnd` and `pilot_runs.tsv`.
3. Check that `pilot_runs.tsv` has 49 lines (header plus 48 runs).
4. `sbatch run_pilot.slurm`. Results go to `runs/<RUN>/`: `summary.json`, `rad/`, `detect/`, `dl.log`, `rad.log`, `detect.log`.
5. Summarise `summary.json` across runs into a table under a new `results/<date>_<topic>/`, not in this folder.

## Known issues to fix before any rerun

- **Hard-coded HPCC paths.** Every script has `R=/bigdata/stajichlab/jstajich/projects/MATPredict`. Change them only in a worktree, not in this folder.
- **Large temporary files are written to the results folder.** The 2M-spot `sub.fastq` and `recruited.fastq` are created under `runs/<RUN>/`. CLAUDE.md says temporary files go to `$SCRATCH`. `run_pilot.slurm` sets `SCRATCH=${SCRATCH:-/tmp}`, so it falls back to `/tmp` outside a job.
- **Cleanup deletes only some intermediates.** The `rm -rf` at the end removes `sub.fastq`, `rad/spades` and `rad/hits.tsv`, but not `recruited.fastq` or the downloaded `dl/` folder.
- **`--preset v0.8.1` is the old preset.** Rerunning on the current code would need a decision about which preset applies.
- **The reads are not checked against a truth.** The `truth` column comes from the wave tables, so the controls and the untyped-with-truth runs only mean something if those tables are right.
- **The DIAMOND reference is built from `db/*/*/*/proteins.faa`,** which includes every reference record, not only MAT and flank genes. This was probably intended, but the script does not check it.

## Related

- Issue #275 (closed 2026-11-07): the pilot's original proposal and its closing note.
- Issue #290: the follow-up that checks weak mating-type calls against published annotations.
- CLAUDE.md, "Where work happens": the rules that apply to any rerun (HPCC only, `$SCRATCH` for temporary files, results under `results/<date>_<topic>/`).
