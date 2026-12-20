"""Recruit, assemble and call one run (the pilot's unit of work). Usage: recruit_assemble_detect.py FASTQ OUTDIR DIAMOND_DB SPADES THREADS
FASTQ is the 2M-spot subsample kept by the typing worker (interleaved records of one spot are adjacent). Steps: diamond blastx of the reads against the
MATPredict reference proteins (MAT and flank genes of every record), keep both mates of every hit spot, assemble them with SPAdes, write recruit.json."""
import json, re, subprocess, sys, time, os
fq, out, db, spades, threads = sys.argv[1:6]
os.makedirs(out, exist_ok=True); t0 = time.time(); info = {}
subprocess.run(["diamond", "blastx", "-d", db, "-q", fq, "-o", f"{out}/hits.tsv", "--outfmt", "6", "qseqid", "bitscore", "-e", "1e-3", "-k", "1", "-p", threads, "--query-gencode", "1", "--more-sensitive"],
               check=True, capture_output=True)
hit = {}
for l in open(f"{out}/hits.tsv"):
    q, b = l.split("\t"); hit[q] = max(float(b), hit.get(q, 0))
spot_of = lambda name: name        # fastq-dump --split-spot gives both mates of a spot the same name (SRR.12 for spot 12), so the name is the spot
spots = {spot_of(q) for q in hit}
n_spots = n_kept = 0
with open(fq) as fh, open(f"{out}/recruited.fastq", "w") as o:
    while True:
        rec = [fh.readline() for _ in range(4)]
        if not rec[0]: break
        n_spots += 1
        if spot_of(rec[0].split()[0][1:]) in spots: o.write("".join(rec)); n_kept += 1
info.update(reads_total=n_spots, hit_reads=len(hit), hit_spots=len(spots), recruited_reads=n_kept, secs_recruit=round(time.time() - t0))
t1 = time.time()
if n_kept >= 200:
    r = subprocess.run([spades, "--12", f"{out}/recruited.fastq", "-o", f"{out}/spades", "-t", threads, "-m", "14", "--careful"], capture_output=True, text=True)
    fa = f"{out}/spades/scaffolds.fasta" if os.path.exists(f"{out}/spades/scaffolds.fasta") else f"{out}/spades/contigs.fasta"
    if os.path.exists(fa):
        lens = []; cur = 0
        for l in open(fa):
            if l[0] == ">":
                if cur: lens.append(cur); cur = 0
            else: cur += len(l.strip())
        if cur: lens.append(cur)
        lens.sort(reverse=True); tot = sum(lens); acc = 0; n50 = 0
        for x in lens:
            acc += x
            if acc >= tot / 2: n50 = x; break
        subprocess.run(["cp", fa, f"{out}/assembly.fasta"]); info.update(contigs=len(lens), assembly_bp=tot, n50=n50, longest=lens[0] if lens else 0)
    else: info["spades_error"] = r.stderr[-200:]
else: info["assembly_skipped"] = "fewer than 200 recruited reads"
info["secs_assemble"] = round(time.time() - t1)
json.dump(info, open(f"{out}/recruit.json", "w"))
print(json.dumps(info))
