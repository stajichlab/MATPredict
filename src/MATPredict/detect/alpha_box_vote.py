"""A locus with a complete MAT1-2-1 gene and no alpha box is not MAT1-1 (`--alpha-box-vote-policy require`, #392).

Behind `--alpha-box-vote-policy {off,require}` (default `off`: nothing here runs and the reports are unchanged).

The idiomorph is the winner of a bit-score vote over every idiomorph-restricted gene. An accessory gene (MAT1-1-2, MAT1-1-4) or an
alpha-less MAT1-1-1 fragment can win it over a complete MAT1-2-1, because a longer alignment scores more bits. But the alpha-box gene is what
defines MAT1-1 (Martin et al. 2010, doi 10.1371/journal.pone.0015199), and those other genes also occur in MAT1-2 strains: MAT1-1-4 in
dermatophytes (doi 10.1007/s11046-019-00390-3), MAT1-1-2 in Cytospora (doi 10.1534/g3.116.037853) and Diaporthe (doi
10.1007/s00294-007-0132-3), a truncated MAT1-1-1 without the alpha box in Ophiostomatales (doi 10.1534/g3.112.004986).

The rule reads only loci the vote called for the alpha-box idiomorph. The call becomes the HMG-box idiomorph when BOTH hold:
  * a modelled core gene is a COMPLETE HMG-box protein (`homothallic.confirmed_class`) scoring at least MIN_HMG_BITS;
  * no alpha box is found, by any of three looks: the locus's own core gene models; a direct miniprot search of the locus and FLANK_BP each side
    with the curated alpha-box proteins; and every stop-to-stop ORF of that window in six frames. One score of MIN_ALPHA_BITS or more on the
    alpha-box profile, from any of them, keeps the vote's call.
A locus with no complete HMG gene is never touched: a missing alpha-box MODEL alone is common in true MAT1-1 loci. A search that cannot run
(no sequence, no profiles) also keeps the vote's call. The class, the coordinates and the genes are not changed; the tier is capped at `medium`
because the call overrides the vote. `idiomorph_vote_note` records the vote's winner, the HMG gene and the best alpha score of each look.
"""
from __future__ import annotations

from MATPredict.detect import homothallic

POLICY_OFF = "off"
POLICY_REQUIRE = "require"
ALPHA_BOX_VOTE_POLICIES = (POLICY_OFF, POLICY_REQUIRE)
DEFAULT_ALPHA_BOX_VOTE_POLICY = POLICY_OFF
DECISION = "alpha_box_absent"

#: Floor on the HMG profile (bits): the lowest curated MAT1-2-1, leave-one-genus-out, is 120.5; the highest curated MAT1-1-3 is 100.9.
MIN_HMG_BITS = 120.0
#: An alpha-box profile score at or above this, from any look, counts as an alpha box. Deliberately low: it can only keep the vote's call.
MIN_ALPHA_BITS = 25.0
#: Searched on each side of the locus (bp).
FLANK_BP = 5000
#: Shortest stop-to-stop ORF scored (aa); the alpha box itself is about 60 residues, and an intron can split it.
MIN_ORF_AA = 30


def check_policy(policy: str) -> str:
    if policy not in ALPHA_BOX_VOTE_POLICIES:
        raise ValueError(f"unknown alpha-box-vote policy {policy!r}; expected one of {ALPHA_BOX_VOTE_POLICIES}")
    return policy


def class_idiomorphs(family, clf) -> dict[str, str]:
    """`{gene_class: idiomorph}` of the profiled genes, e.g. `{"alpha_box": "MAT1-1", "HMG_box": "MAT1-2"}`."""
    classes = {g["name"]: g.get("gene_class") for g in family.genes}
    return {classes[gene]: idiomorph for idiomorph, (gene, _hmm) in clf.models.items() if classes.get(gene)}


def best_complete_hmg(models: list[homothallic.CoreModel]) -> homothallic.CoreModel | None:
    """The highest-scoring complete HMG-box model at or above MIN_HMG_BITS, else None."""
    ok = [m for m in models
          if homothallic.confirmed_class(m) == "HMG_box" and m.scores["HMG_box"] >= MIN_HMG_BITS]
    return max(ok, key=lambda m: m.scores["HMG_box"], default=None)


def orf_proteins(window: str, genetic_code: int, min_aa: int = MIN_ORF_AA) -> list[str]:
    """Every stop-to-stop stretch of `min_aa` residues or more in the six frames of `window`."""
    from Bio.Seq import Seq

    out = []
    forward = Seq(str(window))
    for strand in (forward, forward.reverse_complement()):
        for frame in range(3):
            sub = strand[frame:len(strand) - (len(strand) - frame) % 3]
            out += [p for p in str(sub.translate(table=genetic_code)).split("*") if len(p) >= min_aa]
    return out


def decide(vote_idiomorph: str, hmg: homothallic.CoreModel, hmg_idiomorph: str, alpha_bits: dict[str, float]) -> dict | None:
    """The `idiomorph_vote_note` of a changed call, or None when any look found an alpha box. `alpha_bits`: best score by look."""
    if max(alpha_bits.values(), default=0.0) >= MIN_ALPHA_BITS:
        return None
    return {
        "rule": "alpha_box_vote", "decision": DECISION, "vote_idiomorph": vote_idiomorph, "idiomorph": hmg_idiomorph,
        "hmg_box_gene": {"gene": hmg.gene, "protein_aa": hmg.protein_aa, "hmg_bits": round(hmg.scores["HMG_box"], 1),
                         "contig": hmg.contig, "start": hmg.start, "end": hmg.end},
        "best_alpha_bits": {k: round(v, 1) for k, v in alpha_bits.items()}, "min_alpha_bits": MIN_ALPHA_BITS, "searched_flank_bp": FLANK_BP,
        "reason": (f"complete {hmg.gene} ({hmg.protein_aa} aa, {hmg.scores['HMG_box']:.0f} bits) and no alpha box in the gene models, "
                   f"a direct miniprot search or the open reading frames of the locus; {vote_idiomorph} needs the alpha-box gene"),
    }


def note_for_evidence(called: str, evidence, family, clf, *, genetic_code: int, translate, contig_sequence, direct_model) -> dict | None:
    """The three looks at one locus, then `decide`.

    `evidence` are the call's `GeneEvidence`, `clf` the gene-identity profiles (`partial_core.load_core_profiles`). The genome access is passed in:
    `translate(model)` gives a model's protein, `contig_sequence(contig)` the sequence or None, and `direct_model(gene, (contig, start, end))` the
    miniprot model of `gene` in a window or None."""
    from MATPredict.detect.classifier import score_proteins

    idiomorphs = class_idiomorphs(family, clf)
    if set(idiomorphs) != {"alpha_box", "HMG_box"} or called != idiomorphs["alpha_box"]:
        return None
    models = homothallic.core_models(evidence, family, clf, translate)
    hmg = best_complete_hmg(models)
    if hmg is None:
        return None
    sequence = contig_sequence(hmg.contig)
    if sequence is None:
        return None

    def alpha_score(proteins):
        return score_proteins(clf, proteins).get(idiomorphs["alpha_box"], 0.0)

    here = [e for e in evidence if e.contig == hmg.contig]
    start = max(1, min(e.start for e in here) - FLANK_BP)
    end = min(len(sequence), max(e.end for e in here) + FLANK_BP)
    bits = {"gene_models": max(m.scores.get("alpha_box", 0.0) for m in models),
            "open_reading_frames": alpha_score(orf_proteins(sequence[start - 1:end], genetic_code))}
    if max(bits.values()) < MIN_ALPHA_BITS:  # miniprot last: it only runs where it can still keep the vote's call
        model = direct_model(clf.models[idiomorphs["alpha_box"]][0], (hmg.contig, start, end))
        bits["direct_miniprot"] = alpha_score([translate(model)]) if model is not None else 0.0
    return decide(called, hmg, idiomorphs["HMG_box"], bits)
