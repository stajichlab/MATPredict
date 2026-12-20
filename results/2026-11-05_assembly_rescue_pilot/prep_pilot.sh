#!/usr/bin/bash
# Build the DIAMOND reference (refs.dmnd) from every record's proteins.faa, then select the 48 pilot runs.
# Run on a login node from the pilot folder:  cd $P && bash prep_pilot.sh
# Environment (optional): MATPREDICT_ROOT, REF_WORKTREE (as in run_pilot.slurm).
set -euo pipefail
R=${MATPREDICT_ROOT:-/bigdata/stajichlab/jstajich/projects/MATPredict}
P=$R/results/2026-11-05_assembly_rescue_pilot
W=${REF_WORKTREE:-$R/.claude/worktrees/run-50bc950}
export PATH=$R/.pixi/envs/default/bin:$PATH
cd $P; mkdir -p logs runs
[[ -d $W/db ]] || { echo "no reference db at $W/db (set REF_WORKTREE)" >&2; exit 1; }
# Every record's proteins.faa holds only MAT and flank genes (roles core_MAT, flanking_conserved, flanking_variable). Check that before building.
find $W/db -name proteins.faa | sort > protein_files.txt
[[ -s protein_files.txt ]] || { echo "no proteins.faa under $W/db" >&2; exit 1; }
xargs cat < protein_files.txt | sed 's/\*//g' > refs.faa
n=$(grep -c ">" refs.faa); echo "$(wc -l < protein_files.txt) records, $n proteins"
bad=$(grep ">" refs.faa | grep -vc "role=core_MAT\|role=flanking_conserved\|role=flanking_variable" || true)
[[ $bad -eq 0 ]] || { echo "$bad proteins without an expected MAT/flank role; refusing to build" >&2; exit 1; }
diamond makedb --in refs.faa -d refs -p 2 2>&1 | tail -2
python3 select_pilot.py
[[ $(wc -l < pilot_runs.tsv) -eq 49 ]] || { echo "pilot_runs.tsv has $(( $(wc -l < pilot_runs.tsv) - 1 )) runs, not 48; check the wave tables" >&2; exit 1; }
head -3 pilot_runs.tsv; wc -l pilot_runs.tsv
