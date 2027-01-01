"""`--alpha-box-vote-policy require` (#392): a complete MAT1-2-1 and no alpha box is not MAT1-1. Rule tests, then synthetic loci on both strands
with the real shipped profiles; off by default and passed through by the command line."""
import argparse
import inspect
from pathlib import Path
from types import SimpleNamespace

import pytest

from MATPredict.detect import alpha_box_vote as av
from MATPredict.detect import cli as detect_cli
from MATPredict.detect.homothallic import CoreModel
from MATPredict.detect.pipeline import _contig_sequence, _translate_model, run_pipeline
from tests.detect.test_homothallic_both_genes import _COMP, _dna, _evidence, _family_and_profiles, _protein


def _m(gene="MAT1-2-1", hmg=170.0, alpha=4.0, aa=300, cds=300):
    return CoreModel(gene, "c1", 3000, 4100, aa, cds, {"alpha_box": alpha, "HMG_box": hmg}, None)


def test_defaults_are_off_and_no_preset_sets_it():
    assert av.DEFAULT_ALPHA_BOX_VOTE_POLICY == "off"
    assert inspect.signature(run_pipeline).parameters["alpha_box_vote_policy"].default == "off"
    assert detect_cli._alpha_box_vote_policy_from_args(argparse.Namespace()) == "off"
    assert not [n for n, v in detect_cli.PRESETS.items() if "alpha_box_vote_policy" in v]


def test_unknown_policy_is_an_error():
    with pytest.raises(ValueError):
        av.check_policy("on")


@pytest.mark.parametrize("model", [
    _m(hmg=119.0),              # under the floor (curated MAT1-1-3 reaches 100.9)
    _m(aa=150, cds=150),        # short
    _m(aa=150, cds=366),        # a stop inside
    _m(hmg=130.0, alpha=110.0),  # the two profiles do not separate it
])
def test_an_incomplete_or_unconfirmed_hmg_gene_does_not_count(model):
    assert av.best_complete_hmg([model]) is None


def test_any_look_that_finds_an_alpha_box_keeps_the_vote():
    none = {"gene_models": 11.0, "open_reading_frames": 5.0, "direct_miniprot": 0.0}
    note = av.decide("MAT1-1", _m(), "MAT1-2", none)
    assert note["idiomorph"] == "MAT1-2" and note["vote_idiomorph"] == "MAT1-1" and note["best_alpha_bits"] == none
    for look in none:
        assert av.decide("MAT1-1", _m(), "MAT1-2", {**none, look: av.MIN_ALPHA_BITS}) is None


def test_orfs_come_from_both_strands_and_all_frames():
    protein = "MKLVWERTYH" * 5
    dna = _dna(protein)
    for shift in range(3):
        for strand_dna in (dna, dna.translate(_COMP)[::-1]):
            assert any(protein in p for p in av.orf_proteins("TAA"[:shift] + strand_dna, 1))


def _locus(db_root, tmp_path, strand, parts, called="MAT1-1", direct=None):
    """Run the rule on `parts` [(gene or None, protein)], placed 800 bp apart; a None gene is in the genome but not in the evidence."""
    family, clf = _family_and_profiles(db_root)
    genome, evidence = "GATTACA" * 50, []
    for gene, protein in parts:
        dna = _dna(protein)
        start = len(genome) + 1
        genome += dna if strand == "+" else dna.translate(_COMP)[::-1]
        if gene:
            evidence.append(_evidence(gene, "c1", start, len(genome), strand))
        genome += "ACGTTGCA" * 100
    fasta = tmp_path / "g.fa"
    fasta.write_text(">c1\n" + genome + "\n")
    cache, asked = {}, []

    def direct_model(gene, window):
        asked.append((gene, window))
        return direct

    note = av.note_for_evidence(
        called, evidence, family, clf, genetic_code=1, translate=lambda s: _translate_model(fasta, s, 1, cache),
        contig_sequence=lambda c: _contig_sequence(fasta, c, cache), direct_model=direct_model)
    return note, asked


@pytest.mark.parametrize("strand", ["+", "-"])
def test_synthetic_loci(real_db_root, tmp_path, strand):
    alpha = _protein(real_db_root, "1047171_ipo323_MAT_MAT1-1", "MAT1-1-1")
    hmg = _protein(real_db_root, "1047171_ipo94269_MAT_MAT1-2", "MAT1-2-1")
    accessory = "MKTLLDEQRSNPVAGHIKFYWCE" * 12

    note, asked = _locus(real_db_root, tmp_path, strand, [("MAT1-1-4", accessory), ("MAT1-2-1", hmg)])
    assert note["idiomorph"] == "MAT1-2" and note["hmg_box_gene"]["gene"] == "MAT1-2-1"
    assert asked and asked[0][0] == "MAT1-1-1"
    # an alpha box in the sequence that no gene model covers still keeps the call, without needing miniprot
    note, asked = _locus(real_db_root, tmp_path, strand, [("MAT1-1-4", accessory), ("MAT1-2-1", hmg), (None, alpha)])
    assert note is None and asked == []
    # no HMG gene: a missing alpha-box model alone changes nothing
    assert _locus(real_db_root, tmp_path, strand, [("MAT1-1-4", accessory)])[0] is None
    # only a MAT1-1 call is read
    assert _locus(real_db_root, tmp_path, strand, [("MAT1-2-1", hmg)], called="MAT1-2")[0] is None


def test_an_alpha_box_only_miniprot_finds_keeps_the_vote(real_db_root, tmp_path, monkeypatch):
    hmg = _protein(real_db_root, "1047171_ipo94269_MAT_MAT1-2", "MAT1-2-1")
    alpha = _protein(real_db_root, "1047171_ipo323_MAT_MAT1-1", "MAT1-1-1")
    monkeypatch.setattr(av, "orf_proteins", lambda *a, **k: [])   # an intron-split box, for example
    genome_model = SimpleNamespace(contig="c1", start=1, end=1, strand="+", exons=[], frameshifts=0)
    family, clf = _family_and_profiles(real_db_root)
    evidence = [_evidence("MAT1-2-1", "c1", 1, len(_dna(hmg)), "+")]
    note = av.note_for_evidence(
        "MAT1-1", evidence, family, clf, genetic_code=1, translate=lambda s: alpha if s is genome_model else hmg,
        contig_sequence=lambda c: _dna(hmg), direct_model=lambda gene, window: genome_model)
    assert note is None


def test_an_unreadable_contig_keeps_the_vote(real_db_root):
    hmg = _protein(real_db_root, "1047171_ipo94269_MAT_MAT1-2", "MAT1-2-1")
    family, clf = _family_and_profiles(real_db_root)
    assert av.note_for_evidence(
        "MAT1-1", [_evidence("MAT1-2-1", "c1", 1, len(_dna(hmg)), "+")], family, clf, genetic_code=1, translate=lambda s: hmg,
        contig_sequence=lambda c: None, direct_model=lambda g, w: None) is None


def test_cli_passthrough(monkeypatch, tmp_path):
    from MATPredict.detect.pipeline import DetectionOutcome

    monkeypatch.setattr(detect_cli, "MatpredictConfig", SimpleNamespace(from_env=lambda repo_root: SimpleNamespace(db_root=Path("db"))))
    seen: list = []
    monkeypatch.setattr(detect_cli, "build_reference_fasta", lambda db_root, out, family_keys=None, **kw: out)
    monkeypatch.setattr(detect_cli, "run_pipeline",
                        lambda **kw: seen.append(kw.get("alpha_box_vote_policy", "MISSING")) or DetectionOutcome(results=[]))
    monkeypatch.setattr(detect_cli, "write_detection_gff3", lambda *a, **k: None)
    monkeypatch.setattr(detect_cli, "write_detection_report", lambda outcome, path, run=None: None)
    base = dict(genome="g.fa", proteins=None, taxid=None, out_dir=str(tmp_path / "out"), evidence_diagnostics=None, min_hits=1,
                min_identity=None, require_core_role=False, exclude_records="", emit_cds_fasta=False, phylum="Mucoromycota")
    assert detect_cli._cmd_detect(SimpleNamespace(**base)) == 0
    assert detect_cli._cmd_detect(SimpleNamespace(**base, alpha_box_vote_policy="require")) == 0
    assert seen == ["off", "require"]
