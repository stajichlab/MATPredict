#!/usr/bin/env python3
"""Census for workstream A of docs/superpowers/plans/2026-12-31-review-followups.md (step 3): what the report-format-2
locus figure leaves out, measured over whole campaigns.

    python scripts/locus_figure_census.py --out results/2026-12-31_locus_figure_census \\
        results/<campaign>/reports_all.tar.zst [more .tar.zst or run folders ...]

Reads each `detection_report.yaml` (streamed from a .tar.zst with `zstd -dc`, or found under a folder) and applies the
figure's own rule, `MATPredict.report.svg.hide_reason`, to every called locus. Writes:

* `summary.tsv`: per input and phylum: loci, loci with a gene left out, genes left out by reason; genes on the
  tier's ignore list, and of those how many have a model (never hidden) or coverage >= 50%; `lost_to` genes, and how
  many are drawn because they do not overlap the gene they lost to.
* `ignored_genes.tsv`: one row per gene on an ignore list (status, identity, coverage, bitscore, left out or drawn).
* `lost_to_own_idiomorph.tsv`: `lost_to` genes whose name says they belong to the called idiomorph (`MAT1-1-*` in a
  MAT1-1 call, `MAT1-2-*` in a MAT1-2 call). Any row here means the report predates the call-consistent `lost_to`
  filter (`detect/idiomorph.py:lost_to_for_call`), which the plan asks to check.

The two per-gene tables name genomes as they are in the archive, local isolates included: keep them on the HPCC; only
`summary.tsv` (counts) is fit to commit.
"""
from __future__ import annotations

import argparse
import csv
import os
import subprocess
import sys
import tarfile
from collections import Counter, defaultdict
from pathlib import Path

import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from MATPredict.report.svg import NOT_COUNTED, SET_ASIDE, hide_reason  # noqa: E402

_LOAD = getattr(yaml, "CSafeLoader", yaml.SafeLoader)


def iter_reports(source: str):
    """Yield (genome name, parsed report) from a .tar.zst or a folder."""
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
    return str(g.get("status") or "").startswith("polished")


def census(sources: list[str]):
    """(summary rows, ignored-gene rows, own-idiomorph lost_to rows)."""
    summary: dict[tuple[str, str], Counter] = defaultdict(Counter)
    ignored_rows, own_rows = [], []
    for src in sources:
        label = Path(src).parent.name if src.endswith(".tar.zst") else Path(src).name
        for genome, doc in iter_reports(src):
            for call in doc.get("detected") or []:
                # The call's family names its phylum ("Ascomycota:MAT"); `run.phylum` is empty when the phylum came
                # from the taxid, which split the first census (2026-12-31) into a named and a blank row.
                phylum = str(call.get("family") or "").split(":")[0] or (doc.get("run") or {}).get("phylum") or ""
                c = summary[(label, phylum)]
                c["loci"] += 1
                reasons = [hide_reason(g, call) for g in call.get("gene_evidence") or []]
                c["loci_with_gene_left_out"] += any(reasons)
                c["left_out_not_counted"] += reasons.count(NOT_COUNTED)
                c["left_out_set_aside"] += reasons.count(SET_ASIDE)
                ign = set(call.get("confidence_ignored_genes") or [])
                idio = str(call.get("idiomorph") or "")
                for g, why in zip(call.get("gene_evidence") or [], reasons):
                    if g.get("gene") in ign:
                        c["ignored"] += 1
                        c["ignored_with_model"] += _modelled(g)
                        c["ignored_coverage_ge50"] += (g.get("coverage") or 0) >= 50
                        ignored_rows.append([label, genome, call.get("contig"), call.get("start"), idio, g.get("gene"),
                                             g.get("status"), g.get("identity"), g.get("coverage"), g.get("bitscore"),
                                             why or "drawn"])
                    if g.get("lost_to"):
                        c["lost_to"] += 1
                        c["lost_to_drawn"] += why != SET_ASIDE
                        if idio in ("MAT1-1", "MAT1-2") and str(g.get("gene")).startswith(idio + "-"):
                            c["lost_to_own_idiomorph"] += 1
                            own_rows.append([label, genome, call.get("contig"), call.get("start"), idio, g.get("gene"),
                                             g.get("lost_to"), g.get("status")])
    cols = ["loci", "loci_with_gene_left_out", "left_out_not_counted", "left_out_set_aside", "ignored",
            "ignored_with_model", "ignored_coverage_ge50", "lost_to", "lost_to_drawn", "lost_to_own_idiomorph"]
    rows = [["input", "phylum", *cols]] + [[lab, ph, *(c[k] for k in cols)] for (lab, ph), c in sorted(summary.items())]
    return rows, ignored_rows, own_rows


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("sources", nargs="+", help="reports_all.tar.zst files or run folders")
    ap.add_argument("--out", required=True, help="output folder")
    a = ap.parse_args(argv)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    rows, ignored, own = census(a.sources)
    for name, header, body in (
            ("summary.tsv", None, rows),
            ("ignored_genes.tsv", ["input", "genome", "contig", "start", "idiomorph", "gene", "status", "identity",
                                   "coverage", "bitscore", "figure"], ignored),
            ("lost_to_own_idiomorph.tsv", ["input", "genome", "contig", "start", "idiomorph", "gene", "lost_to",
                                           "status"], own)):
        with open(out / name, "w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t", lineterminator="\n")
            if header:
                w.writerow(header)
            w.writerows(body)
    for r in rows:
        print("\t".join(map(str, r)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
