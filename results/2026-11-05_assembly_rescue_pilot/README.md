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
4. `cd $P && sbatch run_pilot.slurm`. Results go to `runs/<RUN>/`: `summary.json`, `recruit.json`, `dl/`, `detect/`, and the logs `dl.log`, `rad.log`, `detect.log`. Temporary files go to `$SCRATCH/arp/<RUN>/` and are deleted.
5. Summarise `summary.json` across runs into a table under a new `results/<date>_<topic>/`, not in this folder.

## Known issues: status

Fixed on this branch (scripts changed, not yet run on the HPCC):

- **Hard-coded HPCC paths.** The scripts take `MATPREDICT_ROOT` (repo root on the HPCC), `REF_WORKTREE` (the worktree whose `src/` and `db/` are used, default `run-50bc950`) and, for `select_pilot.py`, `BFD_SAMPLES`. The defaults are the current HPCC paths, so nothing needs setting there.
- **Large temporary files were written under `results/`.** `run_pilot.slurm` now writes the `.sra`, the subsample FASTQ, the SPAdes output and the assembly under `$SCRATCH/arp/<RUN>/` and deletes that folder at the end. It stops with an error if `$SCRATCH` is unset, so it no longer falls back to `/tmp`. `runs/<RUN>/` keeps `summary.json`, `recruit.json`, `dl/` (the small run record and typing table), `detect/`, and the logs.
- **Cleanup missed intermediates.** The whole scratch folder is removed, so `recruited.fastq` and the download folder are no longer left behind.
- **The reference set was not checked.** `prep_pilot.sh` now lists the 187 `proteins.faa` files into `protein_files.txt` and refuses to build if any header lacks a `role=core_MAT`, `flanking_conserved` or `flanking_variable` tag. Checked locally on 2026-12-20: 187 files, 547 proteins, all tagged, so the earlier worry that non-MAT genes were included was wrong.
- **Array rows and the log path.** A missing row in `pilot_runs.tsv` now stops the task instead of running with an empty run id. The Slurm log path is relative (`logs/`), so submit from the pilot folder: `cd $P && sbatch run_pilot.slurm`.
- **Input checks.** `select_pilot.py` names every missing input and exits, and `prep_pilot.sh` stops unless `pilot_runs.tsv` has 48 runs.

Still open (decisions or checks that need data or a person):

- **Preset.** `PRESET` defaults to `v0.8.1`, the preset this pilot was designed for. Whether a rerun should use it or the current preset is a decision for the curator.
- **Truth labels.** The `truth` column comes from the wave tables. Stratum A (untyped with truth) and the controls only mean something if those labels are right. This has not been checked, because the tables are not in the repo.
- **Nothing has been run.** The scripts were checked for syntax and the reference-set check was run locally. DIAMOND and SPAdes are not installed here, and the wave tables are not in the folder, so the full pipeline is untested.

## Related

- Issue #275 (closed 2026-11-07): the pilot's original proposal and its closing note.
- Issue #290: the follow-up that checks weak mating-type calls against published annotations.
- CLAUDE.md, "Where work happens": the rules that apply to any rerun (HPCC only, `$SCRATCH` for temporary files, results under `results/<date>_<topic>/`).
