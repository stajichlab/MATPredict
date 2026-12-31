#!/usr/bin/env python3
"""HMG-box gene labels in Ascomycota MAT calls: is a "MAT1-2-1" model in a MAT1-1 locus really MAT1-2-1? (#384)

    python scripts/hmg_label_census.py --library $LIBRARY --db db --out results/<date>_hmg_labels_384 \\
        --threads 8 results/2026-11-09_v090_ascomycota/reports_all.tar.zst

Background (plan `docs/superpowers/plans/2026-12-31-review-followups.md`, workstream B): overlapping MAT1-2-1 /
MAT1-1-3 hits are resolved by tblastn identity, and inside MAT1-1 calls identity picks MAT1-2-1 in 73% of pairs; 1,271
MAT1-1 loci of the v0.9.0 shards carry a MAT1-2-1 model and 47 MAT1-2 loci a MAT1-1-3 model. This measures what those
models are, by the gene-identity profiles the homothallic rule already uses
(`db/Ascomycota/classifiers/MAT_core/{MAT1-1-1,MAT1-2-1}.hmm`).

Pass 1 streams the reports and keeps every modelled (`polished_*`, with exons) MAT1-2-1 and MAT1-1-3 gene of an
`Ascomycota:*` MAT1-1 or MAT1-2 call:

* **target**: MAT1-2-1 in a MAT1-1 call, MAT1-1-3 in a MAT1-2 call (all of them);
* **control**: MAT1-2-1 in a MAT1-2 call, MAT1-1-3 in a MAT1-1 call (a random sample of `--controls` genomes per
  class, seed `--seed`), to show where real genes of each label score on these genomes.

Pass 2 reads only the needed contigs of each genome (`<library>/<run folder>.fa.gz`, else
`<library>/<genome file stem>.fa.gz`), translates each model from its stored exons with the run's genetic code
(`detect/two_idiomorphs.translate_exons`), and scores it on the HMG and alpha-box profiles (hmmsearch Z=1, as
`detect/classifier.py`). Bands on the HMG profile follow `detect/homothallic.py` CALIBRATION: curated MAT1-1-3 score
51-101 bits, curated MAT1-2-1 (leave-one-genus-out) 120.5-291.5, and the homothallic rule's floor is 110.

Writes to `--out`:

* `hmg_models.tsv`: one row per model (genome, call, label, group, status, lost_to, coordinates, protein length,
  longest stop-free stretch, HMG and alpha bits, band, whether it overlaps a modelled HMG gene of the other label,
  whether the locus has a modelled MAT1-1-1). Names genomes, local isolates included: keep it on the HPCC.
* `summary.tsv`: counts per (group, call, label, overlaps other HMG model) and HMG band, with the median HMG bits.
  Counts only: fit to commit.
* `missing_genomes.txt`: genomes whose FASTA was not found.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import os
import random
import statistics
import subprocess
import sys
import tarfile
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from MATPredict.detect.two_idiomorphs import translate_exons  # noqa: E402

_LOAD = getattr(yaml, "CSafeLoader", yaml.SafeLoader)
HMG_GENES = {"MAT1-2-1": "MAT1-2", "MAT1-1-3": "MAT1-1"}
#: Bands on the HMG profile (bits), from detect/homothallic.py CALIBRATION.
CURATED_MAT113_MAX = 101.0
CURATED_MAT121_MIN = 120.5
HOMOTHALLIC_HMG_FLOOR = 110.0
BANDS = ("no_HMG(<30)", "MAT1-1-3_range(30-101)", "between(101-120.5)", "MAT1-2-1_range(>=120.5)")


def band(bits: float) -> str:
    if bits < 30:
        return BANDS[0]
    if bits <= CURATED_MAT113_MAX:
        return BANDS[1]
    if bits < CURATED_MAT121_MIN:
        return BANDS[2]
    return BANDS[3]


def iter_reports(source: str):
    """Yield (run folder name, parsed report) from a .tar.zst or a folder."""
    if os.path.isdir(source):
        for f in sorted(Path(source).rglob("detection_report.yaml")):
            yield f.parent.name, yaml.load(f.read_bytes(), Loader=_LOAD) or {}
        return
    proc = subprocess.Popen(["zstd", "-dc", source], stdout=subprocess.PIPE)
    with tarfile.open(fileobj=proc.stdout, mode="r|") as tf:
        for m in tf:
            if m.isfile() and m.name.endswith("/detection_report.yaml"):
                data = tf.extractfile(m).read()
                if data:
                    yield os.path.basename(os.path.dirname(m.name)), yaml.load(data, Loader=_LOAD) or {}
    if proc.wait():
        raise RuntimeError(f"zstd failed on {source}")


def _modelled(g: dict) -> bool:
    return str(g.get("status") or "").startswith("polished") and bool(g.get("exons"))


def _overlap(a: dict, b: dict) -> bool:
    return a.get("contig") == b.get("contig") and min(a["end"], b["end"]) >= max(a["start"], b["start"])


def collect(sources: list[str]) -> dict[str, dict]:
    """Pass 1: {run folder: {"genome_file", "code", "models": [row dicts]}} for every genome with a modelled HMG gene
    in an Ascomycota MAT1-1 / MAT1-2 call."""
    out: dict[str, dict] = {}
    for src in sources:
        for folder, doc in iter_reports(src):
            run = doc.get("run") or {}
            code = ((run.get("parameters") or {}).get("genetic_code")) or 1
            for call in doc.get("detected") or []:
                idio = call.get("idiomorph")
                if not str(call.get("family") or "").startswith("Ascomycota:") or idio not in ("MAT1-1", "MAT1-2"):
                    continue
                genes = call.get("gene_evidence") or []
                hmg = [g for g in genes if g.get("gene") in HMG_GENES and g.get("role") == "core_MAT" and _modelled(g)]
                has_alpha = any(g.get("gene") == "MAT1-1-1" and _modelled(g) for g in genes)
                for g in hmg:
                    other = [o for o in hmg if o.get("gene") != g["gene"] and _overlap(g, o)]
                    target = HMG_GENES[g["gene"]] != idio
                    rec = out.setdefault(folder, {"genome_file": (run.get("genome") or {}).get("file"), "code": code,
                                                  "models": []})
                    rec["models"].append({
                        "genome": folder, "call": idio, "locus_class": call.get("locus_class") or "",
                        "label": g["gene"], "group": "target" if target else "control", "status": g.get("status"),
                        "lost_to": g.get("lost_to") or "", "contig": g["contig"], "start": g["start"], "end": g["end"],
                        "strand": g.get("strand"), "exons": [(e["start"], e["end"]) for e in g["exons"]],
                        "identity": g.get("identity"), "coverage": g.get("coverage"),
                        "overlaps_other_hmg": bool(other), "locus_has_mat111": has_alpha})
    return out


def choose(genomes: dict[str, dict], controls: int, seed: int) -> list[str]:
    """Every genome with a target model, plus `controls` random genomes per control class."""
    chosen = {f for f, r in genomes.items() if any(m["group"] == "target" for m in r["models"])}
    rng = random.Random(seed)
    for call, label in (("MAT1-2", "MAT1-2-1"), ("MAT1-1", "MAT1-1-3")):
        pool = sorted(f for f, r in genomes.items() if f not in chosen and any(
            m["group"] == "control" and m["call"] == call and m["label"] == label for m in r["models"]))
        chosen.update(rng.sample(pool, min(controls, len(pool))))
    return sorted(chosen)


def genome_path(library: Path, folder: str, genome_file: str | None) -> Path | None:
    names = [folder]
    if genome_file:
        names.append(Path(genome_file).name.split(".fa")[0].removesuffix(".fna"))
    for n in names:
        for ext in (".fa.gz", ".fna.gz", ".fasta.gz", ".fa", ".fna", ".fasta"):
            if (library / f"{n}{ext}").exists():
                return library / f"{n}{ext}"
    return None


def read_contigs(path: Path, wanted: set[str]) -> dict[str, str]:
    """Sequences of the `wanted` contigs (first word of the header), reading the FASTA once."""
    opener = gzip.open if path.suffix == ".gz" else open
    seqs: dict[str, list[str]] = {}
    keep = None
    with opener(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                name = line[1:].split()[0] if line[1:].strip() else ""
                keep = seqs.setdefault(name, []) if name in wanted else None
            elif keep is not None:
                keep.append(line.strip())
    return {k: "".join(v).upper() for k, v in seqs.items()}


def load_profiles(db_root: Path) -> dict:
    import pyhmmer
    d = Path(db_root) / "Ascomycota" / "classifiers" / "MAT_core"
    out = {}
    for name, f in (("HMG", "MAT1-2-1.hmm"), ("alpha", "MAT1-1-1.hmm")):
        with pyhmmer.plan7.HMMFile(str(d / f)) as h:
            out[name] = h.read()
    return out


def score(hmms: dict, proteins: list[str]) -> list[dict[str, float]]:
    """Best full-sequence bits of each protein on each profile (Z=1, permissive, as detect/classifier.py)."""
    import pyhmmer
    alphabet = pyhmmer.easel.Alphabet.amino()
    res = [{k: 0.0 for k in hmms} for _ in proteins]
    seqs = [pyhmmer.easel.TextSequence(name=str(i).encode(), sequence=p).digitize(alphabet)
            for i, p in enumerate(proteins) if p]
    if not seqs:
        return res
    block = pyhmmer.easel.DigitalSequenceBlock(alphabet, seqs)
    for k, hmm in hmms.items():
        pipe = pyhmmer.plan7.Pipeline(alphabet, Z=1, E=1e9, domE=1e9, bias_filter=False, F1=1.0, F2=1.0, F3=1.0)
        for hit in pipe.search_hmm(hmm, block):
            name = hit.name.decode() if isinstance(hit.name, bytes) else hit.name
            i = int(name)
            res[i][k] = max(res[i][k], float(hit.score))
    return res


def _longest_orf(protein: str) -> int:
    return max((len(p) for p in protein.split("*")), default=0)


def measure_genome(args) -> tuple[str, list[dict] | None]:
    folder, rec, library, db_root = args
    path = genome_path(Path(library), folder, rec["genome_file"])
    if path is None:
        return folder, None
    contigs = read_contigs(path, {m["contig"] for m in rec["models"]})
    proteins = []
    for m in rec["models"]:
        seq = contigs.get(m["contig"])
        proteins.append(translate_exons(seq, m["exons"], m["strand"], rec["code"]) if seq else "")
    scores = score(load_profiles(db_root), [p.replace("*", "") for p in proteins])
    rows = []
    for m, p, s in zip(rec["models"], proteins, scores):
        rows.append({**{k: v for k, v in m.items() if k != "exons"}, "protein_aa": len(p.replace("*", "")),
                     "longest_orf_aa": _longest_orf(p), "hmg_bits": round(s["HMG"], 1),
                     "alpha_bits": round(s["alpha"], 1), "hmg_band": band(s["HMG"]) if p else "no_sequence"})
    return folder, rows


COLUMNS = ["genome", "call", "locus_class", "label", "group", "status", "lost_to", "contig", "start", "end", "strand",
           "identity", "coverage", "overlaps_other_hmg", "locus_has_mat111", "protein_aa", "longest_orf_aa",
           "hmg_bits", "alpha_bits", "hmg_band"]


def summarize(rows: list[dict]) -> list[list]:
    groups: dict[tuple, list[dict]] = defaultdict(list)
    for r in rows:
        groups[(r["group"], r["call"], r["label"], r["overlaps_other_hmg"])].append(r)
    out = [["group", "call", "label", "overlaps_other_hmg", "models", "median_hmg_bits",
            *BANDS, "no_sequence", "passes_homothallic_floor(>=110)"]]
    for key in sorted(groups, key=lambda k: (k[0] != "target", k[1], k[2], k[3])):
        rs = groups[key]
        c = Counter(r["hmg_band"] for r in rs)
        scored = [r["hmg_bits"] for r in rs if r["hmg_band"] != "no_sequence"]
        out.append([*key, len(rs), round(statistics.median(scored), 1) if scored else "",
                    *(c[b] for b in BANDS), c["no_sequence"],
                    sum(r["hmg_bits"] >= HOMOTHALLIC_HMG_FLOOR for r in rs if r["hmg_band"] != "no_sequence")])
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("sources", nargs="+", help="reports_all.tar.zst files or run folders")
    ap.add_argument("--library", required=True, help="folder of genome FASTA (<run folder>.fa.gz)")
    ap.add_argument("--db", default="db", help="MATPredict db root (for the MAT_core profiles)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--controls", type=int, default=200, help="random control genomes per control class")
    ap.add_argument("--seed", type=int, default=384)
    ap.add_argument("--threads", type=int, default=1)
    a = ap.parse_args(argv)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    genomes = collect(a.sources)
    chosen = choose(genomes, a.controls, a.seed)
    jobs = [(f, {**genomes[f], "models": [m for m in genomes[f]["models"]]}, a.library, a.db) for f in chosen]
    rows, missing = [], []
    if a.threads > 1:
        with ProcessPoolExecutor(a.threads) as ex:
            results = list(ex.map(measure_genome, jobs, chunksize=4))
    else:
        results = [measure_genome(j) for j in jobs]
    for folder, rs in results:
        if rs is None:
            missing.append(folder)
        else:
            rows.extend(rs)
    with open(out / "hmg_models.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, COLUMNS, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    summary = summarize(rows)
    with open(out / "summary.tsv", "w", newline="") as fh:
        csv.writer(fh, delimiter="\t", lineterminator="\n").writerows(summary)
    (out / "missing_genomes.txt").write_text("".join(f"{m}\n" for m in missing))
    for r in summary:
        print("\t".join(map(str, r)))
    print(f"genomes chosen {len(chosen)}, measured {len(chosen) - len(missing)}, missing {len(missing)}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
