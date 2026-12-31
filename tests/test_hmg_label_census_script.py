"""scripts/hmg_label_census.py (#384): HMG-box gene labels scored on the MAT_core profiles."""
import csv
import gzip
import importlib.util
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

pytest.importorskip("pyhmmer")
ROOT = Path(__file__).resolve().parents[1]
FIXTURE = ROOT / "tests/report/fixtures/af293_mat1-2_record.yaml"
RECORD = ROOT / "db/Ascomycota/Eurotiales/746128_af293_MAT_MAT1-2/locus.gbk"
SCRIPT = ROOT / "scripts/hmg_label_census.py"


def _mod():
    spec = importlib.util.spec_from_file_location("hmg_label_census", SCRIPT)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def _setup(tmp_path):
    """Two runs on the Af293 record: its own MAT1-2 call (control) and the same report relabelled MAT1-1 (target)."""
    from Bio import SeqIO
    lib = tmp_path / "lib"
    lib.mkdir()
    rec = next(SeqIO.parse(RECORD, "genbank"))
    doc = yaml.safe_load(FIXTURE.read_text())
    contig = doc["detected"][0]["contig"]
    for name in ("af293_ctrl", "af293_tgt"):
        with gzip.open(lib / f"{name}.fa.gz", "wt") as fh:
            fh.write(f">{contig} test\n{str(rec.seq)}\n")
    runs = tmp_path / "runs"
    (runs / "af293_ctrl").mkdir(parents=True)
    (runs / "af293_ctrl" / "detection_report.yaml").write_text(yaml.safe_dump(doc))
    doc["detected"][0]["idiomorph"] = "MAT1-1"
    (runs / "af293_tgt").mkdir()
    (runs / "af293_tgt" / "detection_report.yaml").write_text(yaml.safe_dump(doc))
    return lib, runs


def test_bands_follow_the_homothallic_calibration():
    m = _mod()
    assert m.band(10) == m.BANDS[0] and m.band(100.9) == m.BANDS[1]
    assert m.band(110) == m.BANDS[2] and m.band(120.5) == m.BANDS[3]


def test_a_real_mat121_scores_in_the_mat121_range_as_target_and_control(tmp_path):
    lib, runs = _setup(tmp_path)
    out = tmp_path / "out"
    subprocess.run([sys.executable, str(SCRIPT), "--library", str(lib), "--db", str(ROOT / "db"), "--out", str(out),
                    "--controls", "5", str(runs)], check=True, capture_output=True)
    rows = list(csv.DictReader(open(out / "hmg_models.tsv"), delimiter="\t"))
    # Only the modelled HMG gene is measured: MAT1-2-1 (MAT1-1-3 here is a search hit with no model).
    assert sorted((r["genome"], r["group"], r["label"]) for r in rows) == [
        ("af293_ctrl", "control", "MAT1-2-1"), ("af293_tgt", "target", "MAT1-2-1")]
    for r in rows:
        assert float(r["hmg_bits"]) >= 120.5 and r["hmg_band"].startswith("MAT1-2-1_range")
        assert float(r["alpha_bits"]) < 30 and int(r["protein_aa"]) > 190
    summary = list(csv.reader(open(out / "summary.tsv"), delimiter="\t"))
    assert summary[1][:5] == ["target", "MAT1-1", "MAT1-2-1", "False", "1"]
    assert (out / "missing_genomes.txt").read_text() == ""


def test_a_genome_with_no_fasta_is_listed_missing(tmp_path):
    lib, runs = _setup(tmp_path)
    (lib / "af293_tgt.fa.gz").unlink()
    out = tmp_path / "out"
    subprocess.run([sys.executable, str(SCRIPT), "--library", str(lib), "--db", str(ROOT / "db"), "--out", str(out),
                    str(runs)], check=True, capture_output=True)
    assert (out / "missing_genomes.txt").read_text() == "af293_tgt\n"
