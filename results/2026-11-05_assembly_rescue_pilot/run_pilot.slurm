#!/usr/bin/bash
#SBATCH -p short -t 2:00:00 --cpus-per-task=2 --mem=16gb -J arp --array=1-48%4
#SBATCH -o logs/%x_%A_%a.log
# One pilot run: stream the 2M-spot subsample, recruit reads with diamond against the MATPredict reference proteins, assemble them with SPAdes, run detect on the assembly.
# Submit from the pilot folder so the log path above resolves:  cd $P && sbatch run_pilot.slurm
# Environment (optional): MATPREDICT_ROOT (repo root on the HPCC), REF_WORKTREE (worktree whose src/ and db/ are used), PRESET (detect preset, default v0.8.1).
# Temporary files (the .sra, the subsample FASTQ, SPAdes output, the assembly) go to $SCRATCH and are deleted at the end. Only small results stay in runs/<RUN>/.
set -uo pipefail
R=${MATPREDICT_ROOT:-/bigdata/stajichlab/jstajich/projects/MATPredict}
P=$R/results/2026-11-05_assembly_rescue_pilot
W=${REF_WORKTREE:-$R/.claude/worktrees/run-50bc950}
PRESET=${PRESET:-v0.8.1}
: "${SCRATCH:?SCRATCH is unset; run this as a Slurm job, which sets it to node-local scratch}"
export PATH=$R/.pixi/envs/default/bin:$PATH
module load spades/3.15.5 2>/dev/null || module load spades 2>/dev/null || true
line=$(sed -n "$((SLURM_ARRAY_TASK_ID+1))p" $P/pilot_runs.tsv); IFS=$'\t' read -r RUN GROUP TAXID SPOTS LAYOUT CALL TRUTH STRATUM <<< "$line"
[[ -n "${RUN:-}" ]] || { echo "no row $SLURM_ARRAY_TASK_ID in pilot_runs.tsv" >&2; exit 1; }
OUT=$P/runs/$RUN; mkdir -p $OUT; [[ -s $OUT/summary.json ]] && exit 0
T=$SCRATCH/arp/$RUN; rm -rf $T; mkdir -p $T
export PYTHONPATH=$W/src MATPREDICT_DB_ROOT=$W/db MATPREDICT_CACHE_DIR=$R/.matpredict_cache
t0=$(date +%s)
SCRATCH=$T FASTQ_OUT=$T/sub.fastq SKIP_TYPE=1 bash $W/datasets/reads/sra_survey/pilot/genotype_mat_one_accession.sh "$RUN" "$SPOTS" . x "$T/dl" "$GROUP" "$LAYOUT" > $OUT/dl.log 2>&1
[[ -d $T/dl ]] && cp -r $T/dl $OUT/dl
if [[ -s $T/sub.fastq ]]; then
  python3 $P/recruit_assemble_detect.py $T/sub.fastq $T/rad $P/refs 'spades.py' 2 > $OUT/rad.log 2>&1
  [[ -s $T/rad/recruit.json ]] && cp $T/rad/recruit.json $OUT/recruit.json
  if [[ -s $T/rad/assembly.fasta ]]; then
    python -m MATPredict detect --genome $T/rad/assembly.fasta --taxid "$TAXID" --preset "$PRESET" --out-dir $OUT/detect > $OUT/detect.log 2>&1
  fi
fi
rm -rf $T
python3 - "$OUT" "$RUN" "$GROUP" "$TAXID" "$CALL" "$TRUTH" "$STRATUM" "$(( $(date +%s) - t0 ))" <<'PY'
import json, os, sys, glob, yaml
out, run, group, taxid, call, truth, stratum, secs = sys.argv[1:9]
s = dict(run=run, group=group, taxid=taxid, kmer_call=call, truth=truth, stratum=stratum, secs=int(secs))
try: s.update(json.load(open(out + "/recruit.json")))
except Exception as e: s["recruit_error"] = str(e)[:80]
rep = out + "/detect/detection_report.yaml"
if os.path.exists(rep):
    d = yaml.safe_load(open(rep))
    s["detected"] = [dict(family=l["family"], idiomorph=l["idiomorph"], confidence=l["confidence"], genes=sorted({g["gene"] for g in l["gene_evidence"] if not g.get("lost_to")}), contig=l["contig"], start=l["start"], end=l["end"]) for l in d["detected"]]
else: s["detected"] = None
json.dump(s, open(out + "/summary.json", "w"))
PY
