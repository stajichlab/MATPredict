"""Stratified pilot selection (run on the HPCC): runs the k-mer typing could not call, with and without a truth, runs called `both`, and controls.
Inputs: wave1/wave2 results_all_final.tsv and gates_final.tsv (copied beside this script as wave1_*.tsv, wave2_*.tsv); samples.csv of the BFD for a taxid per species.
Output: pilot_runs.tsv (run, group, taxid, spots, layout, call, truth, stratum)."""
import csv, os, random, sys
SAMPLES = os.environ.get("BFD_SAMPLES", "/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD/samples.csv")
WAVE_FILES = [f"{w}_{k}.tsv" for w in ("wave1", "wave2") for k in ("results_all_final", "gates_final")]
missing = [f for f in [SAMPLES] + WAVE_FILES if not os.path.exists(f)]
if missing:
    sys.exit("missing inputs (copy the wave tables beside this script; BFD_SAMPLES overrides samples.csv): " + ", ".join(missing))
random.seed(20261105)
tax = {}
for r in csv.DictReader(open(SAMPLES)):
    k = (r.get("SPECIES_IN") or "").strip().lower().replace(" ", "_")
    if k and r.get("NCBI_TAXONID", "").strip(): tax.setdefault(k, r["NCBI_TAXONID"].strip())
rows, gate = [], {}
for w in ("wave1", "wave2"):
    for r in csv.DictReader(open(f"{w}_results_all_final.tsv"), delimiter="\t"): rows.append(r)
    for r in csv.DictReader(open(f"{w}_gates_final.tsv"), delimiter="\t"): gate[r["slug"]] = r["decision"].split(":")[0]
def ok(r): return r["group"] in tax and r["state"] == "done" and r.get("spots", "").isdigit() and int(r["spots"]) >= 1_000_000
def take(cands, n, per_species=2, tag=""):
    random.shuffle(cands); out, cnt = [], {}
    for r in cands:
        if cnt.get(r["group"], 0) >= per_species: continue
        cnt[r["group"]] = cnt.get(r["group"], 0) + 1; out.append((r, tag))
        if len(out) == n: break
    return out
untyped = [r for r in rows if ok(r) and r["call"] in ("none", "low_depth")]
A = take([r for r in untyped if r["truth"] not in ("", "NA", "-") and gate.get(r["group"]) != "HOLD"], 16, tag="untyped_with_truth")
B = take([r for r in untyped if gate.get(r["group"]) == "HOLD"], 16, tag="untyped_held_species")
C = take([r for r in rows if ok(r) and r["call"] in ("both", "a+alpha") and gate.get(r["group"]) not in ("PROVISIONAL_HOMOTHALLIC", "HOLD") and r["call"] == "both"], 8, tag="both_call")
D = take([r for r in rows if ok(r) and r["verdict"] == "agree" and gate.get(r["group"]) == "PASS"], 8, per_species=1, tag="control_agree")
with open("pilot_runs.tsv", "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n"); w.writerow(["run", "group", "taxid", "spots", "layout", "call", "truth", "stratum"])
    for r, tag in A + B + C + D: w.writerow([r["run"], r["group"], tax[r["group"]], r["spots"], r["layout"], r["call"], r["truth"], tag])
print({t: sum(1 for _, x in A + B + C + D if x == t) for t in ("untyped_with_truth", "untyped_held_species", "both_call", "control_agree")})
