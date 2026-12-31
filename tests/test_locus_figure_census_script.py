"""scripts/locus_figure_census.py: the HPCC census for the report-format-2 locus figure (plan 2026-12-31, step 3)."""
import csv
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
FIXTURE = ROOT / "tests/report/fixtures/af293_mat1-2_record.yaml"


def _run(tmp_path, source):
    out = tmp_path / "out"
    subprocess.run([sys.executable, str(ROOT / "scripts/locus_figure_census.py"), "--out", str(out), str(source)],
                   check=True, capture_output=True)
    rows = {name: list(csv.reader(open(out / name), delimiter="\t"))
            for name in ("summary.tsv", "ignored_genes.tsv", "lost_to_own_idiomorph.tsv")}
    return rows


def _check(rows):
    head, body = rows["summary.tsv"][0], rows["summary.tsv"][1]
    s = dict(zip(head, body))
    assert s["phylum"] == "Ascomycota" and s["loci"] == "1" and s["loci_with_gene_left_out"] == "1"
    assert s["left_out_not_counted"] == "5" and s["left_out_set_aside"] == "0"
    assert s["ignored"] == "5" and s["ignored_with_model"] == "0"
    assert s["lost_to"] == "3" and s["lost_to_drawn"] == "3" and s["lost_to_own_idiomorph"] == "0"
    assert len(rows["ignored_genes.tsv"]) == 6 and {r[-1] for r in rows["ignored_genes.tsv"][1:]} == {"not_counted"}
    assert rows["lost_to_own_idiomorph.tsv"][1:] == []


def test_census_of_a_run_folder(tmp_path):
    run = tmp_path / "runs" / "af293"
    run.mkdir(parents=True)
    shutil.copy(FIXTURE, run / "detection_report.yaml")
    _check(_run(tmp_path, tmp_path / "runs"))


@pytest.mark.skipif(shutil.which("zstd") is None, reason="zstd not installed")
def test_census_of_a_tar_zst(tmp_path):
    run = tmp_path / "c" / "af293"
    run.mkdir(parents=True)
    shutil.copy(FIXTURE, run / "detection_report.yaml")
    tar = tmp_path / "camp" / "reports_all.tar.zst"
    tar.parent.mkdir()
    subprocess.run(f"tar -C {tmp_path / 'c'} -cf - af293 | zstd -q -o {tar}", shell=True, check=True)
    _check(_run(tmp_path, tar))


def test_the_phylum_comes_from_the_call_family_when_the_run_names_none(tmp_path):
    import yaml
    doc = yaml.safe_load(FIXTURE.read_text())
    doc["run"]["phylum"] = None
    run = tmp_path / "runs" / "af293"
    run.mkdir(parents=True)
    (run / "detection_report.yaml").write_text(yaml.safe_dump(doc))
    assert _run(tmp_path, tmp_path / "runs")["summary.tsv"][1][1] == "Ascomycota"
