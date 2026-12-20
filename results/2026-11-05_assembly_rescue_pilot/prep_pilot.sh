#!/usr/bin/bash
set -euo pipefail
R=/bigdata/stajichlab/jstajich/projects/MATPredict; P=$R/results/2026-11-05_assembly_rescue_pilot; W=$R/.claude/worktrees/run-50bc950
export PATH=$R/.pixi/envs/default/bin:$PATH
cd $P; mkdir -p logs runs
cat $W/db/*/*/*/proteins.faa | sed 's/\*//g' > refs.faa; grep -c ">" refs.faa
diamond makedb --in refs.faa -d refs -p 2 2>&1 | tail -2
python3 select_pilot.py
head -3 pilot_runs.tsv; wc -l pilot_runs.tsv
