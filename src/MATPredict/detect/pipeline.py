"""Orchestrates routing -> search -> clustering -> polishing -> scoring -> tiering -> idiomorph assignment.

Search is a two-stage *localize-then-polish* flow (see
docs/superpowers/specs/2026-09-17-mat-detection-search-localization-design.md):

* **Genome-only path** (no predicted proteome): one batched genome-wide
  `tblastn` localization (`search_localize`) over every routed family's
  reference proteins, clustered once by `cluster_hits`. Every gene that
  `tblastn` localized in a cluster is then polished.
* **Fast-path windowed rescue** (a proteome was supplied): `search_fast_path`
  runs as before; a cluster/family that has a foothold but is still missing one
  of its own `core_MAT` genes polishes that one gene directly against a window
  padded around the *existing* cluster's span -- a rough location already
  exists.
* **Fast-path localization rescue** (a proteome was supplied): ONE batched
  `search_localize` (`tblastn`) call, never one per family, covering both
  * every routed family with NO fast-path hit at all (no foothold, so no window
    to polish against), for its whole gene set, and
  * every family with a PARTIAL foothold, restricted to the specific `core_MAT`
    genes the proteome did not place in some *individual* fast-path cluster of
    that family (see `_localization_rescue_targets`). Eligibility is keyed per
    `(family, gene, cluster)`, never per `(family, gene)`: a family can have
    more than one real, independent locus in one genome (tetrapolar species
    with unlinked loci; homothallic/heterothallic switching-cassette species),
    so a gene found in cluster A is no evidence that cluster B has it.
  This is the blind spot the whole pipeline exists to close: a short
  pheromone-precursor gene that a supplied genome annotation simply does not
  contain cannot be found by searching that annotation, and it need not sit
  inside the narrow window around whatever else of its family WAS annotated.
  The rescued `tblastn` hits are clustered together with the fast-path hits and
  are polished exactly like any other localized cluster. Both rescues run: the
  windowed one refines the neighbourhood already known, the localization one
  looks genome-wide.

Polish eligibility is therefore decided per (cluster, family, gene), never by a
single global "am I in genome-only mode" flag: a gene is polished when it was
localized by `tblastn` (whichever path produced that localization) or when it is
one of its family's own `core_MAT` genes still missing from that cluster -- but
never when that same cluster already holds a non-localized (annotated) hit for
that gene, which contains the guard/chaining mismatch described on
`_RescueScope.accepts` and in the polish loop below.

Polishing runs BOTH `exonerate --refine region` and `miniprot` against the same
padded window and classifies the pair (`polish.classify`) into one of
`polished_agree` / `polished_disagree` / `polished_single` / `unpolished`.
Only `unpolished` (neither tool produced a model, but the raw localization hit
stands) affects confidence tiering, capping the family at Medium -- exactly the
effect the retired "relaxed exonerate second pass" used to have. Tool agreement
itself is reported but never consulted by `tiering.assign_tier`.

Fragmented assemblies (spec section 6) are handled, OPT-IN only, to the extent
described in `_fragmented_family_segments`: a family whose expected `core_MAT`
genes are split across clusters on *different contigs*, with no single cluster
carrying them all, can be reported as one multi-segment call with
`fragmented=True` (which downgrades its confidence tier by one, per
`tiering.assign_tier`) -- but only when the caller passes
`allow_cross_contig_fragments=True`. `contig_edge_distance` is populated per
segment when the genome FASTA can be read; it is left as None otherwise. What
is deliberately NOT attempted here is reconstructing locus order or the
intervening sequence across segments -- a multi-segment call reports the
segments it found, nothing more.

The DEFAULT is `allow_cross_contig_fragments=False`: cross-contig merging is
OFF. Curator's ruling, 2026-09-20, after Basidiomycota order testing found a
real Cryptococcus deneoformans MAT locus (both genes at 100% identity)
reported as one merged call whose top-level contig/start/end named a
chromosome holding almost none of its own evidence, giving
`idiomorph:undetermined` and `confidence: low` for a strain whose mating type
was not in doubt. With the merge disabled, each contig's own partial evidence
is still reported -- by the ordinary per-cluster loop, not this function --
as separate, honest, correctly-coordinated calls.
"""
from __future__ import annotations

import dataclasses
import types
import json
import logging
import uuid
from dataclasses import dataclass, field, replace
from pathlib import Path
from typing import Callable

from MATPredict.detect.assembly_gap import AssemblyGapAtLocus, find_gaps_at_locus
from MATPredict.detect.receptor_arrays import attach_array_support, build_receptor_arrays
from MATPredict.detect.caax import (
    CAAX_METHOD, STATUS_CAAX_ORF, admitted_only_through_scan, caax_precursor_hits, scan_config,
)
from MATPredict.detect.clustering import GeneCluster, cluster_hits
from MATPredict.detect.supported_span import DEFAULT_SUPPORTED_MIN_BITSCORE, supported_span
from MATPredict.detect.split_locus import evaluate_split_locus
from MATPredict.detect.mat_gene_gate import (
    WITHHELD_MAT_GENE_GATE, WITHHELD_PARALOG_CLASS, apply_mat_gene_gate, gate_min_score,
)
from MATPredict.detect.flank_carried import (
    WITHHELD_FLANK_CARRIED, apply_flank_carried_rule,
)
from MATPredict.detect.shared_flank import shared_flank_check
from MATPredict.detect.family_registry import (
    Family,
    FamilyKey,
    RoutingDecision,
    derive_max_cluster_gap,
    load_all_families,
    load_record_families,
    route,
)
from MATPredict.detect import alpha_box_vote, confidence_cap, family_status, homothallic, margin_basis, partial_core, scope_label, single_region_cap, thin_vote, weak_coverage_noise, weak_flank_cap, weak_fragment_cap
from MATPredict.detect import strong_single_gene as ssg
from MATPredict.detect.idiomorph import (
    LOCUS_CLASS_MAT,
    LOCUS_CLASS_HOMOTHALLIC,
    LOCUS_CLASS_IDIOMORPH_ONLY,
    LOCUS_CLASS_PARTIAL,
    apply_partial_locus,
    idiomorph_candidates,
    idiomorph_margin_from_vote,
    is_partial_strength,
    lost_to_for_call,
    DEFAULT_MIN_OVERLAP_FRACTION,
    IdiomorphResolution,
    assign_idiomorph,
    classify_locus,
    evidenced_idiomorphs,
    resolve_idiomorph_by_hmm,
    resolve_idiomorph_by_models,
    resolve_idiomorph_overlaps,
)
from MATPredict.detect.polish import (
    STATUS_AGREE,
    STATUS_DISAGREE,
    STATUS_SINGLE,
    STATUS_NOT_POLISH_CANDIDATE,
    STATUS_UNPOLISHED,
    PolishModel,
    PolishOutcome,
    classify,
)
from MATPredict.db.taxonomy import (
    default_genetic_code, default_lineage_phylum_name, default_lineage_taxids,
)
from MATPredict.detect.reference_fasta import searchable_genes_by_family
from MATPredict.detect.scoring import FamilyScore, is_ambiguous, score_cluster
from MATPredict.detect.search import (
    SearchHit,
    drop_below_gene_min_identity,
    drop_low_quality_hits,
    polish_with_exonerate,
    polish_with_miniprot,
    search_fast_path,
    search_localize,
)
from MATPredict.detect.tiering import allele_absent_genes_to_ignore, assign_tier, cap_at_medium
from MATPredict.detect.locus_merge import merge_overlapping
from MATPredict.detect.verification import (
    OVERRIDE_ROUTES, label_caax_unverified, label_verification,
)
from MATPredict.detect.classifier import (
    UNDETERMINED as CLASSIFIER_UNDETERMINED,
    ClassifierVerdict,
    classifier_genes,
    classify as classify_idiomorph,
    combine_verdicts,
    load_classifier,
    own_profile_scores,
)
from MATPredict.detect.zygosity import genome_zygosity, load_zygosity_rules

logger = logging.getLogger(__name__)

#: out_path strings already warned about by `_write_evidence_diagnostics` in
#: this process, so a bad path (typo, missing directory) logs one warning per
#: run instead of spamming one per cluster/family row.
_DIAGNOSTICS_WRITE_FAILURES_LOGGED: set[str] = set()


@dataclass(frozen=True)
class GeneEvidence:
    """Per-gene detail behind a detection, kept so the report/GFF3 writers can
    emit identity, coverage, coordinates, role and the curated record matched
    (spec section 8) rather than just a gene name."""

    gene_name: str
    role: str
    contig: str
    start: int
    end: int
    strand: str
    identity: float
    coverage: float | None
    reference_record_id: str
    method: str
    status: str = "polished_agree"  # one of polish.STATUS_* -- default only
    # for backward-compatible construction in existing tests that predate
    # this field; real pipeline code below always passes a real, computed
    # status, never this default.
    alternate_model: dict | None = None  # the OTHER tool's model
    #: Frameshifts in the canonical exonerate model (0 = none); reported only
    #: when > 0, so reports of frameshift-free genes are unchanged.
    frameshifts: int = 0
    #: Internal stop codons in the polished model's CDS, read in its best frame
    #: (0 = none). Counted only for a frameshift-free model, whose exons read
    #: through; a frameshifted model is already defective. Reported only when
    #: > 0. With `frameshifts` it marks a defective gene (issue #151).
    internal_stops: int = 0
    #: Set on the LOSING half of a resolved sexM/sexP-style pair: the winning
    #: gene's name. The loser stays in the record, marked, so the decision is
    #: auditable; the locus figure and gene table show only the winner.
    lost_to: str | None = None
    # (contig/start/end/strand/exons/identity/method), populated only when
    # status == polish.STATUS_DISAGREE, else None.
    exons: tuple[tuple[int, int], ...] | None = None
    # The canonical polished model's own real exon structure (1-based,
    # fully-closed genomic spans), populated only when this evidence came
    # from a polished `PolishModel` with a non-empty `exons` list. **Order
    # is ASCENDING GENOMIC COORDINATE, regardless of strand** -- this
    # matches how `search.py`'s `polish_with_exonerate`/`polish_with_miniprot`
    # actually build `PolishModel.exons` (`sorted(..., key=lambda e:
    # int(e[3]))`, i.e. by genomic start, for both strands), which is NOT
    # the same convention as `db/ncbi_client.py`'s `CdsStructure` (already
    # in transcript order, descending for minus strand). A caller that
    # needs a spliced transcript (e.g.
    # `detect.benchmark._extract_translated_gene`) must reverse this list
    # itself for a minus-strand gene before concatenating. A raw, unpolished
    # `SearchHit` genuinely has no exon structure to offer (its
    # `identity`/`coverage` come from one ungapped or splice-naive
    # alignment), so this stays `None` for that fallback path -- callers
    # that need a protein sequence for a `None`-exons gene fall back to
    # naive single-span translation for that gene, which is inherently
    # approximate for a real multi-exon gene reported this way.
    evalue: float | None = None
    bitscore: float | None = None
    #: A `caax_scan` precursor only (`detect.caax`): the ORF length in aa, its
    #: CAAX motif, and how many distinct scan ORFs this cluster holds for the
    #: gene. None for every homology-derived gene.
    orf_length_aa: int | None = None
    caax_motif: str | None = None
    orf_count: int | None = None
    # The BEST (lowest) search e-value among this cluster's own hits of this
    # gene -- not only the hit shown above, which is chosen by method and
    # identity. None when no hit carried one. Read by the flank-carried rule
    # (`flank_carried`), which judges a call on its strongest core hit; the
    # Ascomycota audit measured it the same way. `bitscore` is likewise the
    # BEST (highest) search bitscore among this cluster's hits of the gene;
    # the flank-carried rule has judged on it since 2026-09-27 (bitscore
    # floor replacing the genome-size-dependent e-value floor).

    @property
    def defective(self) -> bool:
        """A polished model with a frameshift or an internal stop codon: a
        defective (pseudogenised) gene, reported as a result, not a failure.
        Does not change the tier or `polished_genes` (issue #151)."""
        return bool(self.frameshifts) or bool(self.internal_stops)


@dataclass(frozen=True)
class LocusSegment:
    contig: str
    start: int
    end: int
    contig_edge_distance: int | None = None



def _thin_vote_margin_caps_tier(
    margin: float | None, is_resolution_gap: bool, minimum: float, tier: str
) -> bool:
    """True when a `high` call's idiomorph margin is under the family's minimum, so the tier drops to `medium`.

    Not for a margin that fell back to a resolution's identity gap (#137): that gap is between two different genes on
    one HMG box (a MAT1-2-1 hit against a MAT1-1-3 hit), not a vote against the call, so it is reported but never
    lowers the tier.
    """
    return margin is not None and not is_resolution_gap and margin < minimum and tier == "high"

def idiomorph_class_for(family, idiomorph: str | None) -> str | None:
    """The cross-lineage class of one idiomorph label (B9, 2026-10-01).

    None when the family has no `idiomorph_class` map (Basidiomycota,
    Mucoromycota) or the label is not a single declared idiomorph
    (`undetermined`, empty); "unassigned" when the family has a map but not
    this label (S. pombe P, Yarrowia A/B)."""
    mapping = getattr(family, "idiomorph_classes", None) or {}
    if not mapping or not idiomorph or idiomorph == "undetermined":
        return None
    return mapping.get(idiomorph, "unassigned")


def _as_homothallic_candidate(r, note):
    """`r` re-classed `homothallic_candidate`: the locus holds a complete alpha-box gene and a complete HMG-box gene, so it
    has no single idiomorph. The idiomorph the vote chose is an artefact of which gene out-scored the other (92 of the 99
    candidates in the 3,181-genome test set said MAT1-1, e.g. a spurious 96 bp MAT1-1-3 fragment beat the real MAT1-2-1 in
    *Pyrenophora tritici-repentis*), so the call reports `undetermined` and the vote's winner moves into the note
    (curator ruling 2026-10-22). The previous locus class is kept there too, so a run with the policy on shows the legacy label."""
    note["previous_locus_class"] = r.locus_class
    note["vote_idiomorph"] = r.idiomorph
    return replace(r, locus_class=LOCUS_CLASS_HOMOTHALLIC, idiomorph="undetermined", homothallic_note=note)


def _with_idiomorph_class(results, families):
    by_key = {f.key: f for f in families}
    return [replace(r, idiomorph_class=idiomorph_class_for(by_key.get(r.family_key), r.idiomorph))
            for r in results]


@dataclass(frozen=True)
class DetectionResult:
    family_key: FamilyKey
    contig: str
    start: int
    end: int
    confidence: str
    idiomorph: str
    ambiguous_with: list[FamilyKey]
    genes_found: list[str]
    genes_missing: list[str]
    fragmented: bool
    genes_not_searchable: list[str] = field(default_factory=list)
    segments: list[LocusSegment] = field(default_factory=list)
    gene_evidence: list[GeneEvidence] = field(default_factory=list)
    reference_records: list[str] = field(default_factory=list)
    locus_class: str = "mat_locus"
    """WHAT was found: `mat_locus`, `homothallic_candidate`,
    `idiomorph_gene_only` or `flanking_gene_only`. Orthogonal to
    `detection_pass`, which says HOW it was admitted. See
    `idiomorph.classify_locus`; `idiomorph_gene_only` and `flanking_gene_only`
    are kept deliberately as leads, not discarded."""
    span_exceeds_plausible_bound: bool = False
    """Is this call wider than its family's `max_plausible_locus_span_bp`?

    A flag, never a filter -- the curator ruled on 2026-09-20 that wide loci
    are real and must still be reported. Present on EVERY result, so a reader
    can tell "not flagged" from "this build predates the field". See
    `span_exceeds_plausible_bound` (the function) and
    `family_registry.DEFAULT_MAX_PLAUSIBLE_LOCUS_SPAN_BP`.
    """
    detection_pass: str = "strict"
    """Which pass admitted this locus: `strict` or `relaxed`.

    Present on EVERY result, not only relaxed ones, so a reader can tell
    "this was a strict call" from "this build predates the field". A relaxed
    call cleared only the evidence floor (>=2 distinct genes, >=1 core_MAT)
    and not the fraction floor, so its tier is capped and anyone who wants
    strict-only output can filter on this field.
    """
    #: Every idiomorph this cluster has evidence for, best score first. Emitted
    #: alongside the scalar `idiomorph` so an exact tie, or a narrow win, is
    #: visible rather than collapsed. Curator's ruling 2026-09-21: on a tie
    #: "report both instead of worrying about getting it right".
    idiomorph_candidates: list[dict] = field(default_factory=list)
    #: Cross-lineage class of `idiomorph` (curator ruling 2026-10-01, B9):
    #: MAT1-1 (alpha-box idiomorph) or MAT1-2 (HMG idiomorph), from the
    #: family's `idiomorph_class` map; "unassigned" where the family declares
    #: a map without this label; None for families with no map. Report only.
    idiomorph_class: str | None = None
    idiomorph_margin: float | None = None
    """Identity points separating the winning idiomorph gene from the loser.

    `None` when no idiomorph resolution was needed for this locus, which is
    the ordinary case for a family whose genes are not mutually exclusive.
    When several resolutions contributed, this is the NARROWEST of them --
    the call is only as trustworthy as its weakest step. Below the locus's
    `min_idiomorph_margin` the confidence tier is capped; the number is
    reported either way so a close call is never mistaken for a clean one.
    """
    idiomorph_identity_gap: float | None = None
    """Set only under `--idiomorph-margin-policy separate` (#145): the identity-point gap that `idiomorph_margin` would have reported for
    a locus with a single idiomorph candidate (the fallback margin). `idiomorph_margin` is then `None`."""
    supported_span: dict | None = None
    """Report only: extent of this locus's modelled genes and its own hits at or above a bitscore floor
    (`supported_span.py`), with `beyond_supported_bp`, how much of start-end lies outside it. None when unset."""
    polished_genes: int = 0
    """How many of this locus's genes produced a real polished gene model.

    A gene counted here was modelled by `exonerate --refine` or `miniprot`
    (`polished_agree`, `polished_disagree` or `polished_single`). A raw tblastn
    HSP that no tool could turn into a gene (`unpolished`) does NOT count, and
    neither does a gene evidenced directly from an annotation
    (`not_polish_candidate`) -- the question this answers is "did a gene model
    survive here", and an annotated gene was never asked.

    This is the sharpest single discriminator measured on the 2026-09-22
    Pezizomycotina panels (46,647 lineage-routed loci):

        polished genes    loci        high   mean identity
                     0  39,838 (85%)     0           32.8%
                     1   1,161 ( 2%)     0             --
                    2+   5,648 (12%)  2,957           61.9%

    EVERY high-confidence call has two or more; not one of the 41,000 loci
    below that bar is high-confidence, and their mean identity sits in the
    twilight zone where alignment stops implying homology. They are not a
    weaker tail of the real signal, they are scattered HMG-box and alpha-box
    paralogs -- 150-350 bp HSPs at 8-28% query coverage.
    """
    idiomorph_resolutions: list[IdiomorphResolution] = field(default_factory=list)
    """Every overlapping idiomorph pair collapsed for this locus.

    Kept in full because a novel or hybrid locus is exactly what a low margin
    might indicate, and the curator asked that the ambiguity be reported
    rather than silently resolved away. Also the observations a future
    recalibration of the overlap threshold needs.
    """
    idiomorph_unmodelled: bool = False
    """True when the call is flank-carried: no core_MAT gene was modelled, so
    its idiomorph rests on unmodelled hits. Such a call is kept only when the
    core hits lie inside the flank span, and is then capped at `low` and
    classed `partial_locus`. See `flank_carried`."""
    homothallic_note: dict | None = None
    """Set only when `--homothallic-policy both_genes` re-classed this locus as a
    `homothallic_candidate`: the complete alpha-box and HMG-box genes, their profile
    scores, the separation and the reason. A candidate, never an assertion."""
    idiomorph_vote_note: dict | None = None
    """Set only when the partial-coverage rule (`partial_core`, `--partial-core-policy`)
    triggered or was stopped by its contig-edge guard: the winning and the other
    idiomorph's core genes with their reference coverage, the profile scores, the
    decision (`flipped`, `undetermined`, `kept_edge_artefact`) and the reasons."""
    single_region_cap: dict | None = None
    """Set only when `--single-region-cap-policy` lowered this call from `high` to `medium` (#167): its core genes, the number of distinct
    core regions and that it had no polished flank gene. The idiomorph label is never changed. Absent when the policy is off or did nothing."""
    weak_flank_cap: dict | None = None
    """Set only when `--weak-flank-cap-policy` lowered this call from `high` to `medium` (#129): the weak flank genes (status, identity,
    coverage) that were its only flank support. The idiomorph label is never changed. Absent when the policy is off or did nothing."""
    weak_fragment_cap: dict | None = None
    """Set only when `--weak-fragment-cap-policy` lowered this call to `low` (#275): the strongest core gene, its polish status and
    bitscore, and the threshold. The idiomorph label is never changed. Absent when the policy is off or did nothing."""
    confidence_cap: dict | None = None
    """Set only when `--confidence-cap-policy` lowered this call from `high` to
    `medium` (`confidence_cap`): which criterion fired (`partial_edge`,
    `weak_identity`), the best core gene and its coverage / identity / edge
    distance, and the thresholds. Absent when the policy is off or did nothing."""
    idiomorph_classifier: dict | None = None
    """The profile-HMM classifier's verdict on this locus's modelled core
    proteins (`classifier.ClassifierVerdict.as_report`), or None when the
    family has no classifier or nothing was modelled. When set, it decided
    `idiomorph`. Curator's ruling 2026-09-26."""
    confidence_ignored_genes: list[str] = field(default_factory=list)
    """Genes of the OTHER allele that the confidence tier did not count
    against this call: weak (< 50%) cross-hits at least 10 points below the
    called allele's best modelled core gene (curator's ruling 2026-09-27;
    `tiering.allele_absent_genes_to_ignore`). Empty when none applied."""
    family_status: dict | None = None
    """`--cross-family-policy on` only: `family_unconfirmed` or `family_confirmed` for a call from a
    family searched outside its scope (`family_status`). Separate from `confidence`, which it never
    changes. None otherwise."""
    cassette: dict | None = None
    """`--cross-family-policy on` only: this call is one of two cassettes (MATa and MATalpha) of a family that
    declares `cassette_report`; which one is expressed is not determined (`family_status`). None otherwise."""
    family_ambiguous: dict | None = None
    """`--cross-family-policy on` only: this locus was called by two families and neither is scoped to the genome; the family was
    decided once for the genome by the higher mean best core-gene identity. Holds the identities of both families, their gap and
    the genome means. None otherwise."""
    cross_call: list = field(default_factory=list)
    """`--cross-family-policy on` only: the overlapping calls of other families folded into this one."""
    verification: dict | None = None
    """`{status: unverified, reason, family_phylum, genome_phylum, evidence}`
    when the family was searched outside the genome's phylum by an override
    route; None otherwise. Curator's ruling 2026-09-26. Never changes the
    call's confidence. See `verification`."""
    withheld_reason: str | None = None
    """Why a withheld locus (`DetectionOutcome.suppressed_loci`) was withheld:
    `MODELLED_GENE_BAR` or `flank_carried.WITHHELD_FLANK_CARRIED`. None on a
    reported call."""
    split_locus: dict | None = None
    """Set when the call was made by the split-locus rule (`split_locus`;
    curator's ruling 2026-09-27): one modelled core gene >= 95% near a contig
    end, the family's flanks on other contigs. Carries the core gene, its
    contig and edge distance, the flanks and all contigs involved. Such a call
    is `partial_locus` at `low`. None otherwise."""
    strong_single_gene: dict | None = None
    """Set when the call was made by the strong-single-gene rule (`strong_single_gene`,
    `--strong-single-gene-policy on`; curator's decision 2026-10-17): one modelled,
    near-full-length core gene at >= 85% identity, nothing else in its cluster, in a
    family with no other report. Such a call is `idiomorph_gene_only` at `low`. None
    otherwise."""
    merged_from: list[dict] = field(default_factory=list)
    """When several families of one roster `merge_group` called the same
    locus, the members folded into this call: each member's family,
    idiomorph, confidence, span and genes (`locus_merge`; curator's ruling
    2026-09-27, the Schizophyllum B locus reported by PR, Balpha and Bbeta).
    Empty for an unmerged call."""
    withheld_detail: dict | None = None
    """For a withheld locus, the numbers behind the reason; set for
    `BELOW_FRACTION_FLOOR` (`fraction_found`, `floor`, `best_identity`)."""
    subloci: list[dict] = field(default_factory=list)
    """For a merged A or B call, each contributing family as a sublocus:
    label (the family's locus name, e.g. Aalpha/Abeta/Balpha/Bbeta), generic
    or not, idiomorph, coordinates, genes, genes missing and completeness
    (`locus_merge`; curator's ruling 2026-09-28, option a). Empty otherwise."""
    caax_dependent: bool = False
    """True when the call reaches the admission bar (>= 2 distinct genes, or
    the modelled-gene bar) only by counting a strict-CAAX scan precursor
    (`detect.caax`). Read by the CAAX unverified label
    (`verification.label_caax_unverified`)."""
    receptor_array: dict | None = None
    """PR calls only: the receptor array this call sits in (`receptor_arrays`):
    `receptor_array_id`, `receptor_array_size`, `receptor_array_members`, `receptor_array_support` and its
    reasons, and the descriptive `receptor_cassette_*` fields. A report-only flag, set after every call decision; None for any
    other family. Never read by a rule."""


@dataclass(frozen=True)
class NotDetectedFamily:
    """An attempted family that produced no reported locus, and why.

    The spec requires a sub-floor outcome to be reported as "not detected",
    explicitly listing which families were attempted and why each fell short,
    never silently omitted.
    """

    family_key: FamilyKey
    reason: str
    best_fraction_found: float
    genes_found: list[str] = field(default_factory=list)
    genes_missing: list[str] = field(default_factory=list)
    genes_not_searchable: list[str] = field(default_factory=list)


@dataclass(frozen=True)
class DetectionOutcome:
    """Everything one `matpredict detect` run concluded: the loci it called,
    the attempted families it could not call, and the full attempted set."""

    results: list[DetectionResult]
    not_detected: list[NotDetectedFamily] = field(default_factory=list)
    families_attempted: list[FamilyKey] = field(default_factory=list)
    suppressed_unpolished: int = 0
    """How many built loci were withheld for having fewer than
    MIN_POLISHED_GENES polished genes.

    Reported as a number so the suppression is visible rather than silent: a
    genome that drops from 7 loci to 1 says so. The per-candidate detail is
    already on disk in the evidence-diagnostics stream, so nothing withheld
    here is lost.
    """
    suppressed_loci: list[DetectionResult] = field(default_factory=list)
    """The withheld loci themselves, so a bar loss can be audited against a
    known locus. Without their coordinates a withheld call at the right place
    looks exactly like no call at all."""
    # Which `family_registry.route` rule chose `families_attempted` (see
    # `RoutingDecision`). Carried all the way into the detection report because
    # it is what tells a reader whether this run's not-detected entries are
    # evidence of absence or just the exhaustive fallback searching phyla the
    # query could not belong to. None when the outcome was built without
    # routing information (a direct `run_pipeline` call in a test).
    routing_mode: str | None = None
    #: A taxonomy lookup that failed and so widened the routing; None when
    #: every lookup succeeded. See `RoutingDecision.routing_error`.
    routing_error: str | None = None
    #: Set when the routed family reported nothing because every hit was withheld, and the phylum-fallback families were searched as
    #: well (`--fallback-after-withheld-policy on`, #228): `{families, routing_mode, calls}`. None otherwise.
    fallback_search: dict | None = None
    #: The translation table this run used, and why it fell back to table 1
    #: when the lookup failed (None when it did not fail).
    genetic_code: int | None = None
    genetic_code_error: str | None = None
    #: Why the genome was not searched, on a `not_searched` route; else None.
    not_searched_reason: str | None = None
    #: How many flank-carried calls were withheld because a core hit lay
    #: outside the flank span (see `flank_carried`). They are in
    #: `suppressed_loci` too, with their `withheld_reason`.
    suppressed_flank_carried: int = 0
    #: calls withheld by the MAT-gene gate (`mat_gene_gate`).
    suppressed_mat_gene_gate: int = 0
    #: calls whose classified core protein is a known non-MAT paralog class
    #: (`mat_gene_gate.WITHHELD_PARALOG_CLASS`; R4, 2026-09-29).
    suppressed_paralog_class: int = 0
    #: N blocks at a flank-anchored position of a family with no call
    #: (curator's ruling 2026-09-26; see `assembly_gap`). A report, not a call.
    assembly_gaps_at_locus: list[AssemblyGapAtLocus] = field(default_factory=list)
    #: Genome-level zygosity statement, or None when no rule applies
    #: (curator's ruling 2026-09-26; see `zygosity`). Never alters a call.
    zygosity: dict | None = None
    #: Genome-level statements for families that called both idiomorphs
    #: (`two_idiomorphs`; curator's ruling 2026-09-29). Never alters a call.
    two_idiomorphs: list[dict] = field(default_factory=list)
    #: Every pheromone-receptor array of the genome (`receptor_arrays`), one
    #: record per array, with the number of reported calls in it. Report only.
    receptor_arrays: list = field(default_factory=list)
    #: Contig lengths of the genome, for the report's `resolution_flags`; empty when unknown.
    contig_lengths: dict = field(default_factory=dict)


def _missing_core_genes(cluster: GeneCluster, family: Family) -> set[str]:
    """A single family's own core_MAT genes not yet found among that same
    family's own hits in this cluster -- never checked against another
    family's hits or expected genes (see Task 6's cross-family pooling bug)."""
    core_genes = {g["name"] for g in family.genes if g["role"] == "core_MAT"}
    # A `pheromone_precursor_scan` gene has no curated protein to polish with;
    # it is found by the CAAX scan (`detect.caax`) or not at all.
    scan = scan_config(getattr(family, "pheromone_precursor_scan", None))
    if scan is not None:
        core_genes.discard(scan["gene"])
    found_genes = {h.gene_name for h in cluster.hits if h.family_key == family.key}
    return core_genes - found_genes


#: A polished model must cover at least this fraction of the reference protein
#: it was built from to count toward a `homothallic_candidate` of two unrelated
#: genes. Measured 2026-09-25: at 0.5 the rule fires on 0 of 113 would-be loci
#: in heterothallic-rich panels and keeps both Hydnotrya loci; at 0.6 it also
#: loses those. PROVISIONAL, like the other curator-tunable thresholds.
HOMOTHALLIC_MIN_MODEL_COVERAGE = 0.5


def full_length_models(
    polish_by: dict,
    cluster_ids: set[int],
    family_key: FamilyKey,
    record_lengths: dict[tuple[str, str], int],
    cross_matched: set[str],
    min_coverage: float = HOMOTHALLIC_MIN_MODEL_COVERAGE,
) -> frozenset[str]:
    """Genes of this family, in these clusters, that are full-length models.

    A gene qualifies when a polishing tool modelled it (agree, disagree or
    single), the canonical model covers >= `min_coverage` of the reference
    protein it was built from (`record_lengths[(record_id, gene)]`, in aa),
    and the gene took no part in an idiomorph cross-match resolution here
    (`cross_matched`: every winner and loser). Used only by the relaxed
    homothallic rule: a truncated remnant, or an HMG gene that beat another
    HMG gene at one position, is not evidence of a second idiomorph.
    """
    out = set()
    for (cluster_id, key, gene_name), outcome in polish_by.items():
        if key != family_key or cluster_id not in cluster_ids or gene_name in cross_matched:
            continue
        if outcome.status not in (STATUS_AGREE, STATUS_DISAGREE, STATUS_SINGLE):
            continue
        model = outcome.canonical
        reference = record_lengths.get((model.reference_record_id, gene_name))
        if not reference:
            continue
        aa = sum(e.end - e.start + 1 for e in model.exons) // 3
        if aa >= min_coverage * reference:
            out.add(gene_name)
    return frozenset(out)


def model_reference_coverage(model, reference_aa: int | None) -> float | None:
    """Percent of its reference protein a polished model covers: translated
    model length (sum of exon lengths / 3) over the reference protein length
    (`model.reference_record_id`'s protein for this gene), capped at 100.

    This is a LENGTH ratio, the same one `full_length_models` applies, not the
    aligned query span: exonerate and miniprot model only what aligned, so a
    5'-truncated remnant gives a short model, but a model with an internal
    insertion would read slightly high. None when the reference length or the
    exons are unknown.
    """
    if not reference_aa or not getattr(model, "exons", None):
        return None
    aa = sum(e.end - e.start + 1 for e in model.exons) // 3
    return round(min(100.0, 100.0 * aa / reference_aa), 1)


def _curated_protein_lengths(
    db_root: Path,
    families: list[Family],
    record_families: dict[str, FamilyKey],
    exclude_record_ids: frozenset[str] = frozenset(),
    by_record: dict[tuple[str, str], int] | None = None,
) -> dict[tuple[FamilyKey, str], int]:
    """`(family_key, gene_name)` -> the LONGEST curated reference protein, in aa.

    When `by_record` is given it is also filled with `(record_id, gene_name)`
    -> that record's protein length, for `full_length_models`.

    Keyed per `(phylum, locus_name)` family, never by bare gene name: gene names
    are reused across families (`sla2` is both `Ascomycota:MATsc`'s and
    `Ascomycota:MATyl`'s), so one family's entry must never answer for another's.
    See `_short_orf_genes` for why the MAXIMUM is the right summary.

    Reads db/**/proteins.faa (matching gff_export.write_proteins_fasta's header
    form `>{record_id}|gene_index={n}|name={name}|role={role}`, the same raw
    per-record files reference_fasta.py concatenates -- not its rewritten output).
    """
    expected_by_family = {f.key: {g["name"] for g in f.genes} for f in families}
    # Curated records carry the gene name their publication deposited; the
    # roster may have collapsed several of those onto one canonical name (see
    # `Family.gene_aliases`). Resolve through it so a collapsed gene's length
    # is found rather than silently skipped by the `expected_by_family` test.
    aliases_by_family = {f.key: f.gene_aliases for f in families}
    longest: dict[tuple[FamilyKey, str], int] = {}

    for faa in db_root.glob("*/*/*/proteins.faa"):
        if faa.relative_to(db_root).parts[0] == "candidates":
            continue
        for chunk in faa.read_text().split(">")[1:]:
            header, _, seq = chunk.partition("\n")
            head_fields = header.split("|")
            record_id = head_fields[0]
            # A withheld record must not reach ANY db-derived quantity, not
            # just the query set. Its protein length sets the polish window's
            # padding and its length decides the short-ORF/unsearchable split,
            # so leaving it in would let a held-out answer shape the run that
            # is supposed to be blind to it.
            if record_id in exclude_record_ids:
                continue
            family_key = record_families.get(record_id)
            if family_key is None or family_key not in expected_by_family:
                continue
            parts = dict(p.split("=", 1) for p in head_fields[1:] if "=" in p)
            name = aliases_by_family.get(family_key, {}).get(
                parts.get("name"), parts.get("name")
            )
            if name not in expected_by_family[family_key]:
                continue
            length = len(seq.strip().replace("\n", ""))
            key = (family_key, name)
            longest[key] = max(longest.get(key, 0), length)
            if by_record is not None:
                by_record[(record_id, name)] = max(by_record.get((record_id, name), 0), length)
    return longest


def _short_orf_genes(
    db_root: Path,
    families: list[Family],
    record_families: dict[str, FamilyKey],
    floor_aa: int,
    exclude_record_ids: frozenset[str] = frozenset(),
) -> dict[FamilyKey, set[str]]:
    """Per-family gene names whose BEST curated reference protein is shorter than floor_aa.

    Scoped per `(phylum, locus_name)` family and keyed on the MAXIMUM curated
    length seen for that gene *within that family*, for two reasons:

    * Global scoping is wrong because gene names are reused across families
      (`sla2` is both `Ascomycota:MATsc`'s flanking gene and `Ascomycota:MATyl`'s),
      so one family's short entry must not condemn another family's gene.
    * The minimum (or first-seen) length is wrong because the curated database
      legitimately contains fragments: `Ascomycota:MATsc` holds a 22-aa `cha1`
      fragment alongside normal-length curated proteins, and taking the shortest
      made the pipeline report the perfectly searchable `cha1` gene as "not
      searchable by this method" -- the exact false claim this feature exists to
      prevent. Maximum is chosen over median because the question being asked is
      "is there ANY curated protein long enough to search with?", and a single
      full-length example is enough to make the gene searchable.

    The per-family/per-gene length scan itself lives in
    `_curated_protein_lengths`, shared with the polish-window padding helper.
    """
    longest = _curated_protein_lengths(
        db_root, families, record_families, exclude_record_ids)

    short_by_family: dict[FamilyKey, set[str]] = {}
    for (family_key, name), length in longest.items():
        if length < floor_aa:
            short_by_family.setdefault(family_key, set()).add(name)
    return short_by_family


@dataclass(frozen=True)
class EvidenceFloor:
    """Minimum evidence a family must clear in a cluster before it is admitted
    to the (expensive, per-gene, two-subprocess-per-tool) Stage 2 polish loop.

    The defaults are the CURATOR'S RULING: a family needs **>=2 distinct genes
    in the cluster, at least one of them with role `core_MAT`**. A flanking
    partner is deliberately NOT required. Requiring one would systematically
    miss fragmented assemblies, where the MAT locus is real but its flank sits
    on another contig -- exactly the genomes this tool is most needed for. In
    the curator's words: "polish trigger could be another gene not necessarily
    flank - at least at start until we have a bigger collection of examples of
    fragments."

    `min_identity` stays `None` on purpose. The ruling was about gene count and
    role, not identity, and no identity cutoff has been measured against real
    divergent MAT proteins. An unmeasured identity floor would silently drop
    true positives.

    These defaults previously reproduced the retired `_families_with_a_foothold`
    behavior (any single hit, any role, any identity), with tuning deferred
    until routing was narrowed. That deferral is RESOLVED: phylum-aware routing
    now sends a query to its own phylum's families instead of the exhaustive
    fallback that produced the noisy calibration example, so the floor no longer
    has to absorb cross-phylum noise on its own.

    Note that a default of `min_hits=1, require_core_role=False` is still what
    the evidence diagnostics enumerate with (`_DIAGNOSTICS_CANDIDATE_FLOOR`):
    the diagnostics record every candidate, admitted or not, and remain the
    dataset for any future tightening (e.g. of `min_identity`).
    """

    #: Minimum number of DISTINCT genes (by `SearchHit.gene_name`), never raw
    #: hit/HSP objects. `search.py`'s tblastn loop appends one `SearchHit` per
    #: HSP line with no per-gene deduplication, so one real gene matched by N
    #: curated reference records (routine as a locus's own curated database
    #: grows) produces N hits -- counting raw hits here would make this floor's
    #: effective strictness silently drift with curation density rather than
    #: with actual evidence. See `_families_meeting_evidence_floor`.
    min_hits: int = 2
    min_identity: float | None = None
    require_core_role: bool = True


#: How many polished gene models a cluster must carry to be REPORTED as a locus.
#: Curator's ruling, 2026-09-22, having been shown that loci with exactly one
#: polished gene produce zero high-confidence calls: "yes require more than 1".
#: Measured cost of the bar on the 2026-09-22 Pezizomycotina panels: 46,647
#: reported loci fall to 5,648 (12.1%) and ALL 2,957 high-confidence calls
#: survive. At >=1 the figure would be 6,809 and the same 2,957 -- so the
#: stricter bar removes a further 1,161 loci for nothing.
MIN_POLISHED_GENES = 2

#: `DetectionResult.withheld_reason` for a locus withheld by the bar above.
MODELLED_GENE_BAR = "modelled_gene_bar"

#: `DetectionResult.withheld_reason` for an admitted cluster with at least one
#: modelled gene that fell below the fraction floor (`ambiguity_floor`). Review
#: finding F2 (2026-09-28, results/2026-09-28_fable_review/): the curated
#: Syncephalastrum racemosum NRRL 2496 record's own locus (sexP + rnhA, 100%)
#: scored 2/5 = 0.4 and was dropped by a bare `continue`, invisible in the
#: report. Listed in `suppressed_loci` only; it never changes `not_detected`.
BELOW_FRACTION_FLOOR = "below_fraction_floor"

#: Polish at most this many admitted clusters per family per genome. Curator's
#: ruling 2026-09-26, after a real run over 561 genomes (docs/notes/2026-09-26_
#: polish-cap-measured-and-serinales-scan.md): cap 6 cut compute 135.3 -> 74.6
#: h, removed all 6 timeouts, and lost 4 of 613 calls, all phylum-fallback
#: Saccharomycopsis. Ranked genes-first over all distinct genes, superseded
#: cross-hits included (`_polish_rank`, curator's ruling 2026-09-26); the
#: identity-first rank was tested out of sample and lost 2 Mucoromycota Minus
#: calls, and the mixed rank lost calls either single rank kept.
DEFAULT_MAX_POLISHED_CLUSTERS_PER_FAMILY = 6

#: Every admitted cluster whose best identity (any of the family's hits, superseded
#: cross-hits included, as in `_polish_rank`) is at or above this percentage is
#: polished, even past the cap; the remaining slots up to the cap are filled from the
#: rest in the usual rank. None turns the tier off (the plain cap). Why: the rank above
#: puts breadth before strength, so a region that hits three genes at 35-45% outranks a
#: true locus that hits two genes at ~100%. After the Dothideomycete records were added
#: (more admitted clusters: median 33 per genome) the true locus ranked 7th to 12th in
#: 15 genomes and was never polished, 10 of them Zymoseptoria including the IPO323
#: reference (analysis/2026-10-05_dothideomycetes-full-run.md). Measured by replay over
#: 2,722 Dothideomycete genomes and 2,582 true loci: this rule loses 0 true loci at the
#: same polishing work as the plain cap (16,284 against 16,281 clusters); the plain cap
#: loses 17, a cap of 15 needs 2.5x the work. Genomes have 0-8 clusters at or above 50%
#: (2 of 2,722 above 6), so the tier rarely exceeds the cap. Calibrated on
#: Dothideomycetes only; true loci below 50% (21 of 2,582, mostly Botryosphaeria
#: dothidea at 44.5%) are kept by the top-up. The cap's "never more than N per family"
#: no longer holds: a genome with more than N strong clusters polishes all of them.
DEFAULT_POLISH_STRONG_IDENTITY = 50.0

#: Every admitted cluster that carries two distinct live REQUIRED core_MAT genes of ONE idiomorph
#: (two non-optional genes whose `present_in_idiomorphs` is that single idiomorph, e.g. MTLA1 +
#: MTLA2 or MATA1 + MATA2; never the optional accessory genes MAT1-1-2, MAT1-1-3 ... of `MAT`) is polished whatever its rank, ON TOP of the cap's selection (it takes no slot, so nothing the
#: plain cap polishes is dropped; the first, slot-taking version lost two real MTL alpha calls in a
#: 1,505-genome sample). Why: the rank counts distinct genes of ANY role and ranks identity second, so a
#: small real cluster is outranked by whatever else a genome admits, and how many others are
#: admitted depends on how many families are searched (seven Komagataella genomes with a real
#: two-gene MTL cluster on a 2.1-2.3 kb contig lost it once nine families were searched: 18-24
#: MTL clusters were admitted instead of 15-18, analysis/2026-10-17_polish-cap-fix.md). The
#: property is the cluster's own, so no other family's clusters can push it out. Pass
#: `polish_core_pair=False` (`--no-polish-core-pair`) for the earlier behaviour.
DEFAULT_POLISH_CORE_PAIR = True

#: The permissive floor the evidence diagnostics enumerate candidates with:
#: every family with >=1 own hit in the cluster, of any gene, any role, any
#: identity. This is the retired `_families_with_a_foothold` behavior, and it
#: is spelled out here rather than as `EvidenceFloor()` because `EvidenceFloor`'s
#: own defaults are now the strict curator-ruled floor -- writing `EvidenceFloor()`
#: for the diagnostics would shrink the calibration dataset to just the rows
#: that were admitted anyway, which is precisely the information it must not lose.
_DIAGNOSTICS_CANDIDATE_FLOOR = EvidenceFloor(
    min_hits=1, min_identity=None, require_core_role=False
)


def _own_profile_scores_for(family, models, genome_fasta, genetic_code, cache):
    """Each pair gene's best bitscore against its own idiomorph's profile, over
    the proteins of its modelled genes. None when the family has no classifier."""
    if not family.idiomorph_classifier:
        return None
    clf = load_classifier(family.idiomorph_classifier, family)
    if clf is None:
        return None
    gene_idiomorph = classifier_genes(family)
    proteins = {
        gene: [_translate_model(genome_fasta, m, genetic_code or 1, cache)
               for m in per_tool.values() if m is not None]
        for gene, per_tool in models.items() if gene in gene_idiomorph
    }
    return own_profile_scores(clf, gene_idiomorph, proteins)


#: A pair decided only by first-pass identity sets the loser's model aside only when the
#: winner's modelled protein is at least this fraction of the loser's (`_pair_losers_set_aside`).
_FIRST_PASS_WINNER_MIN_LENGTH_FRACTION = 0.8
#: The idiomorph-resolution bases that decide a pair on the models themselves (a profile or an
#: alignment score), so the winner's score is authoritative whatever the length of its model.
#: Any other basis (`first_pass_identity`, or one added later and not listed here) is held to
#: the length guard above, so an unknown basis fails toward keeping the loser's model.
_MODEL_LEVEL_BASES = frozenset({
    "hmm_bitscore", "hmm_classifier", "model_score_miniprot", "model_score_exonerate",
})


def _pair_losers_set_aside(entries, events) -> set[int]:
    """Indices of classifier `entries` to set aside as the LOSING half of a resolved pair.

    `entries` are `(gene, (contig, start, end), protein)` for the modelled proteins the
    locus verdict scores; `events` are the cluster's `IdiomorphResolution`s.

    Curator's ruling 2026-10-22, narrowing 0d216c4 ("the verdict scores the winners of
    resolved pairs only"), which set aside every gene that lost ANYWHERE in the cluster,
    by name. That discarded both polished models where sexM and sexP each lost at a
    different position (R. pusillus JY54, Radiomyces spectabilis: calls withheld), let a
    48-aa first-pass sexP fragment set aside the polished sexM model it sat inside
    (M. irregularis B50: Minus/high became undetermined), and left proteome loci, whose
    winner is an annotated protein the classifier never scores, with nothing to score
    (Zygo23 Cunninghamella scaffolds: high became medium). An entry is now set aside
    only when ALL of these hold:

    * its gene lost a pair to a winner, and that loss was AT this entry (the event's
      span overlaps it, where the event records one);
    * a SCORED entry of that winner overlaps it -- the winner has a modelled protein
      here. A first-pass tblastn fragment that was never modelled, or an annotated
      proteome protein (never classifier input), is not a scored entry and so can never
      displace a polished model, and the loser's protein stays in the verdict;
    * that winner entry is not itself set aside by the same test, so the two genes of a
      pair are never both discarded: a pair that lost to each other at the same place
      keeps both, as before 0d216c4. "Is itself set aside" is judged WITHOUT the length
      guard below, so the guard only ever removes a set-aside and never adds one: the
      result is always a subset of the unguarded rule's (Fable review of the guard);
    * the pair was decided on the MODELS (`_MODEL_LEVEL_BASES`: the profile or alignment
      score is authoritative, however short the winner's model), or, where only the
      first-pass identity decided it (no tool modelled both genes, so the HMM pass
      recorded no event; an unlisted basis is treated the same way), the winner entry's
      protein is at least
      `_FIRST_PASS_WINNER_MIN_LENGTH_FRACTION` of the loser entry's. A short modelled
      first-pass winner therefore never displaces a full-length loser model, and the
      verdict does not rest on the short protein alone (Fable review of #140, finding 3).

    The HSP fallback sets nothing aside: with no model, every first-pass winner is itself
    an unmodelled fragment.
    """

    def overlaps(a, b):
        return a[0] == b[0] and min(a[2], b[2]) >= max(a[1], b[1])

    def lost_here(i):
        """Winners entry i lost to at its own position, with the bases of those events."""
        gene, span, _ = entries[i]
        winners: dict[str, set[str]] = {}
        for e in events:
            if e.loser != gene:
                continue
            where = [s for s in (e.loser_span, e.winner_span) if s is not None]
            if not where or any(overlaps(span, (e.contig, *s)) for s in where):
                winners.setdefault(e.winner, set()).add(e.basis)
        return winners

    def displaces(j, i, bases):
        if any(b in _MODEL_LEVEL_BASES for b in bases):
            return True
        return len(entries[j][2]) >= _FIRST_PASS_WINNER_MIN_LENGTH_FRACTION * len(entries[i][2])

    def winner_entries(i, guarded):
        winners = lost_here(i)
        return [j for j, (g, sp, _) in enumerate(entries)
                if j != i and g in winners and g != entries[i][0] and overlaps(entries[i][1], sp)
                and (not guarded or displaces(j, i, winners[g]))]

    # Which entries lost to a scored overlapping winner at all, length guard or not: a winner
    # that is itself such an entry lost its own pair here, so it never sets another aside.
    lost = {i for i in range(len(entries)) if winner_entries(i, False)}
    return {i for i in range(len(entries)) if any(j not in lost for j in winner_entries(i, True))}


def _contig_sequence(genome_fasta: Path, contig: str, cache: dict):
    """One contig's sequence, or None when the genome has no such contig.
    Every contig is read once per run into `cache`."""
    from Bio import SeqIO

    if contig not in cache:
        with open(genome_fasta) as handle:
            for record in SeqIO.parse(handle, "fasta"):
                cache.setdefault(record.id, record.seq)
        cache.setdefault(contig, None)
    return cache.get(contig)


def count_internal_stops(seq, exons, strand: str, genetic_code: int) -> int:
    """Internal stop codons in the CDS spliced from `exons` (1-based closed
    spans, any order), read in the frame that has the fewest.

    The frame is not assumed (a polished model's first exon need not start on
    a codon boundary), and taking the minimum over the three frames means a
    correct model, whose true frame has no stop, can never be counted as
    defective. One trailing stop codon is the gene's own stop and is not
    counted. 0 for an empty CDS.

    A lower bound: a short model with a real stop can read as clean when another
    frame happens to be open (simulated on random sense CDS with one internal
    stop: missed 43% at 30 codons, 10% at 60, 2% at 100). A model that reads on
    past the target's true stop because the reference is C-terminally longer
    counts that stop, and one that ends at a premature stop counts none."""
    from Bio.Seq import Seq

    ordered = sorted(exons)
    if strand == "-":
        ordered = list(reversed(ordered))
    cds = "".join(
        str(seq[start - 1:end].reverse_complement() if strand == "-" else seq[start - 1:end])
        for start, end in ordered
    )
    best = None
    for frame in range(3):
        sub = cds[frame:]
        sub = sub[: len(sub) - len(sub) % 3]
        if not sub:
            continue
        protein = str(Seq(sub).translate(table=genetic_code))
        stops = protein[:-1].count("*") if protein.endswith("*") else protein.count("*")
        best = stops if best is None else min(best, stops)
    return best or 0


def _flag_internal_stops(evidence: list, genome_fasta: Path, genetic_code: int, cache: dict) -> list:
    """Set `internal_stops` on each polished, frameshift-free gene model whose
    CDS holds an internal stop codon (issue #151). Every other entry is returned
    unchanged, so a gene without a defect reports exactly as before."""
    out = []
    for e in evidence:
        if e.exons and not e.frameshifts and str(e.status).startswith("polished"):
            try:
                seq = _contig_sequence(genome_fasta, e.contig, cache)
            except OSError:
                seq = None  # report-only flag: an unreadable genome must not stop a run
            if seq is not None:
                stops = count_internal_stops(seq, e.exons, e.strand, genetic_code)
                if stops:
                    e = dataclasses.replace(e, internal_stops=stops)
        out.append(e)
    return out


def _translate_model(genome_fasta: Path, model, genetic_code: int, cache: dict) -> str:
    """The protein a polished model encodes, spliced from its exons and
    translated with the genome's genetic code, stopping at the first stop.
    Contig sequences are read once per run into `cache`."""
    from Bio.Seq import Seq

    seq = _contig_sequence(genome_fasta, model.contig, cache)
    if seq is None:
        return ""
    # A model with frameshifts (exonerate) is translated from its aligned
    # blocks, which leave the frameshift bases out (curator ruling 2026-10-04,
    # notable finding 026): the exon CDS no longer reads through, and the
    # longest stop-free stretch below would be a fragment. Used only when the
    # corrected sequence translates without an internal stop.
    blocks = getattr(model, "cds_blocks", ())
    if getattr(model, "frameshifts", 0) and blocks:
        cds = "".join(
            str(seq[a - 1:b].reverse_complement() if model.strand == "-" else seq[a - 1:b])
            for a, b in blocks)
        cds = cds[: len(cds) - len(cds) % 3]
        corrected = str(Seq(cds).translate(table=genetic_code)).rstrip("*")
        if corrected and "*" not in corrected:
            return corrected
    exons = sorted((e.start, e.end) for e in model.exons) or [(model.start, model.end)]
    ordered = list(reversed(exons)) if model.strand == "-" else exons
    parts = []
    for start, end in ordered:
        span = seq[start - 1:end]
        parts.append(str(span.reverse_complement() if model.strand == "-" else span))
    cds = "".join(parts)
    # Frame-robust: a polished model's first exon does not always start on a
    # codon boundary (never assume frame 1 -- see the genetic-code memory), so
    # translate all three frames and keep the longest stop-free stretch.
    # Measured on the first 293-genome run: three Mucor circinelloides sexM
    # models (60.8% identity, 761 bp single exon) translated from base 1 gave
    # proteins that scored 0.0-0.3 bits against both HMMs.
    best = ""
    for frame in range(3):
        sub = cds[frame:]
        sub = sub[: len(sub) - len(sub) % 3]
        for piece in str(Seq(sub).translate(table=genetic_code)).split("*"):
            if len(piece) > len(best):
                best = piece
    return best


def _polish_rank(cluster: GeneCluster, family_key: FamilyKey) -> tuple:
    """Sort key ranking a family's admitted clusters BEFORE polishing: more
    distinct genes first, then higher best identity, then more hits. Used by
    the per-family polish cap.

    Counts ALL of the family's hits, superseded cross-hits included. Curator's
    ruling 2026-09-26 (results/2026-09-26_polish_cap/MIXED_RANK_NOTE.md): a
    real MAT locus usually draws a cross-hit from the other idiomorph's
    reference, which the first resolution supersedes, so ranking on LIVE genes
    alone demoted true loci -- Zymoseptoria brevis's MAT1-1-1 at 95.6% ranked
    below six 3-gene noise clusters at 33-43% and was never polished. Measured
    by replay: 7 calls lost across the cap panels against 14 for the live rank;
    the one call it loses that the live rank kept (GCA_029290875.1) is an
    unpolished 29% MAT1-1-3 fragment beside SLA2/APN2 in a phylum-fallback
    yeast. These keys are exactly the evidence-diagnostics row's `gene_count`,
    `best_identity` and `hit_count`, so a replay over existing runs reproduces
    the rank."""
    own = [h for h in cluster.hits if h.family_key == family_key]
    return (-len({h.gene_name for h in own}), -max((h.identity for h in own), default=0.0), -len(own))


def strong_fragment_scores(by_family, families, *, genome_fasta, genetic_code,
                           load_fn=None, gate_fn=None, translate_fn=None, classify_fn=None):
    """`{(id(cluster), family_key): best score}` for admitted clusters whose
    unmodelled tblastn HSP fragments already score at or above the family
    classifier's gate threshold, and which no paralog class claims.

    Used only to RANK clusters inside the polish cap (V3, curator's ruling
    2026-09-30, results/2026-09-30_cap_protection/NOTE.md). Families without
    an `idiomorph_classifier` contribute nothing, so their rank is unchanged.
    Only the family's own classifier-gene hits found by tblastn on the genome
    are translated -- the same fragments the classifier scores when nothing
    is modelled (`classifier_input: hsp_fragment`). The callables are
    injectable for tests.
    """
    load_fn = load_fn or load_classifier
    gate_fn = gate_fn or gate_min_score
    translate_fn = translate_fn or _translate_model
    classify_fn = classify_fn or classify_idiomorph
    by_key = {f.key: f for f in families}
    cache: dict = {}
    strong: dict[tuple[int, FamilyKey], float] = {}
    for key, members in by_family.items():
        family = by_key.get(key)
        if family is None or not family.idiomorph_classifier:
            continue
        clf = load_fn(family.idiomorph_classifier, family)
        if clf is None:
            continue
        threshold, _source = gate_fn(family.idiomorph_classifier)
        genes = classifier_genes(family)
        for cluster in members:
            proteins = []
            for h in cluster.hits:
                if h.family_key != key or h.gene_name not in genes or h.method != "tblastn_genome":
                    continue
                span = types.SimpleNamespace(contig=h.contig, start=h.start, end=h.end,
                                             strand=h.strand, exons=())
                protein = translate_fn(genome_fasta, span, genetic_code or 1, cache)
                if protein:
                    proteins.append(protein)
            if not proteins:
                continue
            verdict = classify_fn(clf, proteins, classifier_input="hsp_fragment")
            if verdict is None or verdict.paralog_class is not None:
                continue
            best = max(verdict.scores.values())
            if best >= threshold:
                strong[(id(cluster), key)] = best
    return strong


def rank_for_polish(members, family_key, strong) -> list:
    """`members` in polish order: strong-fragment clusters first (V3), then the
    plain `_polish_rank` order within each group."""
    return sorted(members, key=lambda c: (0 if (id(c), family_key) in strong else 1,)
                  + _polish_rank(c, family_key))


def _best_identity(cluster, family_key) -> float:
    """The best identity among this family's hits in `cluster`, superseded
    cross-hits included (the same hits `_polish_rank` counts)."""
    return max((h.identity for h in cluster.hits if h.family_key == family_key), default=0.0)


def core_idiomorph_genes(families) -> dict[FamilyKey, dict[str, str]]:
    """`{family key: {core_MAT gene name: its single idiomorph}}`, the genes
    `has_core_pair` counts. Only a REQUIRED core gene counts: an `optional: true` one
    (the accessory MAT1-1-2, MAT1-1-3, MAT1-2-10 ... of the Pezizomycotina `MAT` family)
    is left out, as is a gene that names no idiomorph or several. So only a family whose
    roster requires two or more core genes of one idiomorph (MTL A, MATsc, MATyl, ...)
    can have a pair at all; where one gene defines the idiomorph (`MAT`), none."""
    out: dict[FamilyKey, dict[str, str]] = {}
    for family in families:
        genes = {}
        for g in family.genes:
            if not isinstance(g, dict) or g.get("role") != "core_MAT" or g.get("optional"):
                continue
            idioms = g.get("present_in_idiomorphs") or []
            if len(idioms) == 1:
                genes[g["name"]] = idioms[0]
        if genes:
            out[family.key] = genes
    return out


def has_core_pair(cluster, family_key, core_genes) -> bool:
    """True when `cluster` has at least two distinct live (non-superseded) core_MAT
    genes of this family that belong to the same single idiomorph. A property of
    the cluster alone: it does not depend on any other cluster or family."""
    genes = core_genes.get(family_key)
    if not genes:
        return False
    seen: dict[str, set[str]] = {}
    for h in cluster.hits:
        if h.family_key != family_key or h.superseded_by is not None or h.role != "core_MAT":
            continue
        idiom = genes.get(h.gene_name)
        if idiom is not None:
            seen.setdefault(idiom, set()).add(h.gene_name)
    return any(len(v) >= 2 for v in seen.values())


def select_polish_clusters(by_family, cap: int, strong,
                           strong_identity: float | None = None,
                           core_genes: dict | None = None) -> set[tuple[int, FamilyKey]]:
    """The (cluster, family) pairs allowed to be polished.

    Without `strong_identity` (None): the top `cap` of each family in
    `rank_for_polish` order, never more than `cap` per family.

    With `strong_identity` (a percentage): every cluster whose best identity is at
    or above it, then the remaining slots up to `cap` from the rest in
    `rank_for_polish` order. A family with more strong clusters than `cap` polishes
    all of them; one with fewer polishes exactly `cap` (or all, if it has fewer
    admitted). The strong tier is ordered by the same rank, and the top-up keeps
    the strong-fragment (V3) preference, so with no strong cluster this is the
    plain cap.

    With `core_genes` (from `core_idiomorph_genes`): a cluster with two distinct live
    required core genes of one idiomorph (`has_core_pair`) is polished whatever its rank
    or identity, IN ADDITION to the selection above: it takes no slot, so nothing the
    plain cap would polish is dropped. The cap is exceeded only by such clusters."""
    chosen = set()
    for key, members in by_family.items():
        ranked = rank_for_polish(members, key, strong)
        if strong_identity is None:
            picked = ranked[:cap]
        else:
            tier = [c for c in ranked if _best_identity(c, key) >= strong_identity]
            tier_ids = {id(c) for c in tier}
            rest = [c for c in ranked if id(c) not in tier_ids]
            picked = tier + rest[:max(0, cap - len(tier))]
        if core_genes:
            # Added on top, never in place of: a pair cluster takes no slot, so no cluster
            # the plain cap polishes is dropped for it (the first version took slots and
            # lost two real MTL alpha calls in 1,505 genomes).
            picked = picked + [c for c in ranked if has_core_pair(c, key, core_genes)
                               and not any(c is q for q in picked)]
        chosen.update((id(c), key) for c in picked)
    return chosen


def _own_live_hits(cluster, family_key):
    """This family's non-superseded hits in `cluster`.

    Used for the idiomorph vote, which ranks evidence rather than testing
    presence. A superseded hit is the losing half of a resolved cross-match and
    must not vote for its own idiomorph.
    """
    return [
        h for h in cluster.hits
        if h.family_key == family_key and h.superseded_by is None
    ]


def _families_meeting_evidence_floor(
    cluster: GeneCluster, families: list[Family], floor: EvidenceFloor
) -> list[Family]:
    """Families whose OWN hits in this cluster clear `floor` -- generalizes
    the retired `_families_with_a_foothold` (which was exactly
    `_families_meeting_evidence_floor(cluster, families,
    _DIAGNOSTICS_CANDIDATE_FLOOR)`)."""
    admitted = []
    for family in families:
        # Superseded hits are excluded before anything is counted. Such a hit
        # and its winner hit the SAME locus gene under two mutually exclusive
        # idiomorph names, so counting it would let a cluster whose only
        # evidence is one HMG gene clear a bar that asks for two distinct
        # genes -- and, with `require_core_role`, let a gene that is not
        # really there satisfy the core requirement.
        own_hits = [
            h for h in cluster.hits
            if h.family_key == family.key and h.superseded_by is None
        ]
        distinct_genes = {h.gene_name for h in own_hits}
        if len(distinct_genes) < floor.min_hits:
            continue
        if floor.require_core_role:
            # SearchHit.role already carries "core_MAT | flanking_conserved |
            # flanking_variable" directly (search.py) -- filter on the HIT's
            # own role, not on whether the gene NAME happens to be one the
            # family defines as core_MAT, which would not actually test
            # anything (a hit's gene_name is only ever one the family
            # declares in the first place).
            own_hits = [h for h in own_hits if h.role == "core_MAT"]
            if not own_hits:
                continue
        if floor.min_identity is not None and max(h.identity for h in own_hits) < floor.min_identity:
            continue
        admitted.append(family)
    return admitted


def _append_diagnostics_row(out_path: Path, row: dict) -> None:
    """Append one JSON line, never raising.

    Diagnostics are best-effort: losing the corpus is bad, losing a detection
    run because a log path was wrong is worse. The file is opened in APPEND
    mode and never truncated, which is what a batch writing many genomes to
    one file needs -- and why every row carries a `run_id`, so an accidental
    second run into the same file is detectable and de-duplicable instead of
    silently doubling the corpus.
    """
    try:
        with out_path.open("a") as f:
            f.write(json.dumps(row) + "\n")
    except OSError as exc:
        key = str(out_path)
        if key not in _DIAGNOSTICS_WRITE_FAILURES_LOGGED:
            _DIAGNOSTICS_WRITE_FAILURES_LOGGED.add(key)
            logger.warning("could not write evidence diagnostics to %s: %s", out_path, exc)


def sub_floor_genes(hits, family_key: FamilyKey, floor: float) -> set[str]:
    """This family's genes whose EVERY hit in `hits` scores below `floor` bits.

    Review finding F6, curator's ruling 2026-09-28: such a gene is noise, not a
    gene "that failed to model", so it must not cap a call at medium (e.g.
    gzUmbRama1, an rnhA HSP at 34.7 bits 28 kb from the locus). A gene with any
    hit at or above the floor, or any hit with no bitscore recorded, is kept.
    """
    best: dict[str, float | None] = {}
    for h in hits:
        if h.family_key != family_key:
            continue
        bits = h.bitscore
        if bits is None:
            best[h.gene_name] = None
        elif h.gene_name not in best:
            best[h.gene_name] = float(bits)
        elif best[h.gene_name] is not None:
            best[h.gene_name] = max(best[h.gene_name], float(bits))
    return {g for g, b in best.items() if b is not None and b < floor}


def _modelled_gene_names(
    member_clusters: list[GeneCluster],
    family_key: FamilyKey,
    polish_by: dict[tuple[int, FamilyKey, str], PolishOutcome],
    model_losers: frozenset[tuple[int, FamilyKey, str]] | set = frozenset(),
) -> frozenset[str]:
    """How many DISTINCT genes of this family, in these exact clusters, rest
    on a real gene model rather than on a bare alignment.

    A gene counts when either:

    * a polishing tool modelled it (`polished_agree`, `polished_disagree`
      or `polished_single`), or
    * it came from the annotated fast path, i.e. it has a
      `diamond_proteome` hit here -- a gene model somebody already called,
      which was never put to the tools precisely BECAUSE it needs no
      refining.

    Counting the fast path is not a loosening, it is the whole reason this
    is not called `polished_gene_count`. Gating on polish alone would score
    every gene of a fully annotated genome as unmodelled and withhold its
    real MAT locus -- the annotated ZygoLife and BFD-proteome workflows
    would report nothing at all. The measurement behind the bar came from
    genome-only runs, where no diamond hit exists and the two definitions
    coincide, so it does not speak to that case either way.

    What never counts is `STATUS_UNPOLISHED`: a localized HSP that BOTH
    tools were given a window for and neither could turn into a gene. That
    is the population the bar exists to remove.

    Nor does a gene whose every hit here is superseded. A RESCUED model is
    recorded as modelled before the post-polish idiomorph pass runs, and
    that pass can then find it is the losing half of a sexM/sexP-style
    pair -- the same physical gene as the winner. Counting it let one gene
    clear a bar of two (25 of 3,101 Saccharomyces loci were over-counted).

    Counted per distinct gene NAME, not per hit: a cluster routinely holds
    many HSPs of one gene, and three fragments of one alpha-box must not
    add up to the bar on their own. Scoped by (cluster, family) exactly as
    `_any_gene_unpolished` is, and for the same reasons.
    """
    cluster_ids = {id(c) for c in member_clusters}
    live = [
        h for c in member_clusters for h in c.hits
        if h.family_key == family_key and h.superseded_by is None
    ]
    # `model_losers`: a gene whose model LOST a model-based idiomorph decision
    # (`model_idiomorph_alternatives`) is the same physical gene as the winner.
    # Its name can stay live through a separate weak hit elsewhere in the
    # cluster, so the live-name test alone would count that losing model --
    # found in Umbelopsis vinacea GCA_016758895.1, where it let one gene clear
    # a bar of two.
    modelled = {
        gene_name
        for (cluster_id, key, gene_name), outcome in polish_by.items()
        if key == family_key and cluster_id in cluster_ids
        and outcome.status in (STATUS_AGREE, STATUS_DISAGREE, STATUS_SINGLE)
        and (cluster_id, key, gene_name) not in model_losers
    } & {h.gene_name for h in live}
    modelled |= {h.gene_name for h in live if h.method == "diamond_proteome"}
    # A strict-CAAX scan precursor (`detect.caax`) is an ORF with a start, a
    # stop and a motif -- a gene model, not a bare alignment -- so it counts.
    # Curator's ruling 2026-09-27. It cannot by itself make a call `high`
    # (see `_build`).
    modelled |= {h.gene_name for h in live if h.method == CAAX_METHOD}
    return frozenset(modelled)


def _relaxed_results(
    clusters: list[GeneCluster],
    families: list[Family],
    searchable_genes: dict[FamilyKey, set[str]],
    evidence_floor: EvidenceFloor,
    ambiguity_floor: float = 0.5,
    polish_by: dict[tuple[int, FamilyKey, str], PolishOutcome] | None = None,
    contig_lengths: dict[str, int] | None = None,
    on_relaxed_call: Callable[[DetectionResult, GeneCluster, FamilyScore], None] | None = None,
    model_losers: frozenset[tuple[int, FamilyKey, str]] | set = frozenset(),
    classifier_verdicts: dict[tuple[int, FamilyKey], ClassifierVerdict] | None = None,
    supported_min_bitscore: float = DEFAULT_SUPPORTED_MIN_BITSCORE,
    record_lengths: dict[tuple[str, str], int] | None = None,
    partial_core_decide: Callable | None = None,
    alpha_box_decide: Callable | None = None,
    genome_fasta: Path | None = None,
    genetic_code: int | None = None,
    contig_seq_cache: dict | None = None,
) -> list[DetectionResult]:
    """Sub-floor clusters admitted on gene COUNT rather than gene fraction.

    The curator's relaxed second pass. A genuinely fragmented locus -- one
    split by a contig break, so its flanking genes sit on other contigs --
    can fall below the fraction floor through no fault of its own, while
    still showing a core gene and a real partner at high identity. The bar is
    "a core gene plus another gene, not necessarily a flank", which is
    exactly `EvidenceFloor(min_hits=2, require_core_role=True)`: one
    curator-ruled bar serving both polish admission and relaxed reporting, so
    there is a single number to defend rather than a second magic constant.

    Because it is a COUNT and not a fraction, a lone gene never passes however
    good it looks -- which is what keeps out the 22 sweep genera whose only
    evidence was a single HMG gene matched by both `sexM` and `sexP`.

    The caller runs this ONLY when the strict pass produced nothing
    genome-wide, so a genome with any confident call is untouched. Clusters
    that would clear the fraction floor are skipped anyway, since reporting
    one here would duplicate a strict result.

    Scope, measured: for Mucoromycota this admits nothing new. With
    searchable-only denominators (Plus 4, Minus 3) a core gene plus one other
    already scores 0.50 or 0.667 and clears the strict floor. It earns its
    place in phyla with richer rosters, where a real core+flank pair scores
    2/8 = 0.25 and is rejected today.
    """
    results: list[DetectionResult] = []
    families_by_key = {f.key: f for f in families}
    for cluster in clusters:
        admitted = _families_meeting_evidence_floor(cluster, families, evidence_floor)
        if not admitted:
            continue
        scores = score_cluster(cluster, families, searchable_genes=searchable_genes)
        admitted_keys = {f.key for f in admitted}
        for score in scores:
            if score.family_key not in admitted_keys:
                continue
            if score.fraction_found >= ambiguity_floor:
                continue  # the strict pass's own business, not this one's
            family = families_by_key[score.family_key]
            # Per-gene evidence is NOT optional. A locus reported with only a
            # list of gene names cannot be checked by anyone: in the 44-genus
            # sweep, 81 relaxed calls listed sexP and sexM with no coordinates
            # behind them, which made a genuine homothallic locus -- both
            # idiomorphs present, as documented for Syzygites -- impossible to
            # tell from two unrelated spurious HMG hits tens of kb apart.
            evidence = _gene_evidence([cluster], score.family_key, polish_by or {}, record_lengths=record_lengths)
            if genome_fasta is not None:  # defective-gene flag (issue #151), as in the strict pass
                evidence = _flag_internal_stops(
                    evidence, genome_fasta, genetic_code or 1, contig_seq_cache if contig_seq_cache is not None else {})
            segments = _segments_for([cluster], contig_lengths or {}, evidence)
            verdict = (classifier_verdicts or {}).get((id(cluster), score.family_key))
            called = (verdict.idiomorph if verdict is not None else
                      assign_idiomorph(family, score.genes_found, _own_live_hits(cluster, family.key)))
            cands = (
                [{"idiomorph": k, "score": round(v, 1), "basis": "hmm_classifier"}
                 for k, v in sorted(verdict.scores.items(), key=lambda kv: (-kv[1], kv[0]))]
                if verdict is not None else
                idiomorph_candidates(family, score.genes_found, _own_live_hits(cluster, family.key))
            )
            # Partial-coverage rule (`partial_core`), as in the strict path.
            vote_note = None
            if partial_core_decide is not None and verdict is None and called != "undetermined":
                decision = partial_core_decide(family, [cluster], evidence, cands)
                if decision is not None:
                    vote_note = decision.note
                    if decision.decision == partial_core.DECISION_FLIPPED:
                        called = decision.idiomorph
                    elif decision.decision == partial_core.DECISION_UNDETERMINED:
                        called = "undetermined"
            if alpha_box_decide is not None and verdict is None and called != "undetermined":  # `alpha_box_vote`, as in the strict path
                note = alpha_box_decide(family, called, evidence)
                if note is not None:
                    if vote_note is not None:
                        note["earlier_note"] = vote_note
                    vote_note, called = note, note["idiomorph"]
            results.append(DetectionResult(
                family_key=score.family_key,
                contig=segments[0].contig,
                start=segments[0].start,
                end=segments[0].end,
                supported_span=supported_span([cluster], score.family_key, segments[0].contig, evidence,
                                              segments[0].start, segments[0].end, supported_min_bitscore),
                # Capped, never high: this call failed the fraction floor. Not
                # forced to low either -- a core gene plus a conserved flank at
                # high identity next to a contig break is real evidence, and
                # flattening it to low would conflate weak evidence with a
                # fragmented assembly.
                confidence="medium",
                # The HMM classifier decides where it ran on this cluster, as
                # in the strict path; before 2026-09-28 relaxed calls ignored
                # it (found measuring review finding F1).
                idiomorph=called,
                idiomorph_candidates=cands,
                idiomorph_vote_note=vote_note,
                idiomorph_margin=round(verdict.margin, 6) if verdict is not None else None,
                idiomorph_classifier=verdict.as_report() if verdict is not None else None,
                ambiguous_with=[],
                genes_found=score.genes_found,
                genes_missing=score.genes_missing,
                fragmented=False,
                genes_not_searchable=score.genes_not_searchable,
                detection_pass="relaxed",
                # A relaxed call never claims `mat_locus` -- curator's ruling,
                # 2026-09-21. `detection_pass` above still records the route,
                # so the two populations stay distinguishable.
                locus_class=apply_partial_locus(
                    classify_locus(cluster, family),
                    fraction_found=score.fraction_found,
                    ambiguity_floor=ambiguity_floor,
                    relaxed=True,
                ),
                span_exceeds_plausible_bound=span_exceeds_plausible_bound(
                    segments[0].start, segments[0].end, family
                ),
                segments=segments,
                gene_evidence=evidence,
                reference_records=sorted({e.reference_record_id for e in evidence}),
                # Same rule as the strict path. Before 2026-09-26 this was never
                # set, so it stayed 0 and the modelled-gene bar -- applied after
                # this pass -- withheld every relaxed call.
                polished_genes=len(
                    _modelled_gene_names([cluster], score.family_key, polish_by or {}, model_losers)
                ),
                caax_dependent=admitted_only_through_scan(
                    set(score.genes_found),
                    {h.gene_name for h in cluster.hits
                     if h.family_key == score.family_key and h.method == CAAX_METHOD},
                    len(_modelled_gene_names([cluster], score.family_key, polish_by or {}, model_losers)
                        - {h.gene_name for h in cluster.hits
                           if h.family_key == score.family_key and h.method == CAAX_METHOD}),
                    MIN_POLISHED_GENES,
                ),
            ))
            if on_relaxed_call is not None:
                on_relaxed_call(results[-1], cluster, score)
    return results


def _rescue_genes_in_idiomorph_scope(
    cluster: GeneCluster, family: Family, rescue_genes: set[str]
) -> tuple[set[str], set[str]]:
    """Split `rescue_genes` into (keep, skip) by the idiomorph this cluster
    already evidences. Returns `(rescue_genes, set())` whenever it cannot
    narrow safely.

    Rescue polish is the dominant cost in a genome-only run: for every
    (cluster, admitted family) the loop windows-polishes EVERY core_MAT gene
    still missing, with both exonerate and miniprot, at ~0.9 s a pair. On a
    two-idiomorph roster roughly half of those genes belong to the idiomorph
    this cluster is not. A MAT1-1 cluster cannot also hold MAT1-2-1, so
    polishing for it is guaranteed-futile work.

    Narrowing happens ONLY when the cluster's live, informative hits evidence
    exactly ONE idiomorph. Zero (nothing informative yet, or flanking-only
    evidence -- the localize-by-flanks case this project relies on) and two or
    more (a real homothallic both-idiomorphs locus, normal in curated records)
    both fall through unchanged. Genes carrying no `present_in_idiomorphs` are
    idiomorph-agnostic and are never skipped.

    NOT loss-free in principle, and the exposure is specific: the cluster's
    evidenced idiomorph could itself be wrong. The known way that happens is
    the shared-HMG cross-match (MAT1-1-3 vs MAT1-2-1, opposite idiomorphs,
    E 2.5e-17 to each other), where a single mis-attributed hit would then
    suppress the rescue that could have corrected it. Superseded hits are
    already excluded, which removes the cases the overlap resolver has
    caught; a cross-match that never overlapped is not covered. Skips are
    therefore recorded to the evidence-diagnostics stream so the real rate,
    and any call that changes because of them, can be measured rather than
    assumed.
    """
    evidenced = evidenced_idiomorphs(family, _own_live_hits(cluster, family.key))
    if len(evidenced) != 1:
        return rescue_genes, set()
    idiomorph = next(iter(evidenced))
    keep, skip = set(), set()
    for gene in family.genes:
        if gene["name"] not in rescue_genes:
            continue
        declared = gene.get("present_in_idiomorphs") or ()
        if declared and idiomorph not in declared:
            skip.add(gene["name"])
        else:
            keep.add(gene["name"])
    # A rescue gene the roster does not define cannot happen (`_missing_core_genes`
    # reads the roster), but keep the set total rather than silently shrinking.
    keep |= rescue_genes - keep - skip
    return keep, skip


def _write_polish_scope_diagnostics(
    out_path: Path,
    cluster: GeneCluster,
    family: Family,
    idiomorph: str,
    skipped: set[str],
    attempted: int,
    run_id: str,
    genome_id: str,
) -> None:
    """One JSON line per (cluster, family) whose rescue set was narrowed.

    `attempted` is the number of polish pairs actually run for this
    (cluster, family) after narrowing, so saved/attempted is computable per
    genome without re-deriving it from wall-clock time.
    """
    _append_diagnostics_row(out_path, {
        "kind": "polish_scope",
        "run_id": run_id,
        "genome_id": genome_id,
        "family": f"{family.key.phylum}:{family.key.locus_name}",
        "contig": cluster.contig, "cluster_start": cluster.start, "cluster_end": cluster.end,
        "evidenced_idiomorph": idiomorph,
        "rescues_skipped": sorted(skipped),
        "polish_pairs_attempted": attempted,
    })


def _write_evidence_diagnostics(
    out_path: Path,
    cluster: GeneCluster,
    family: Family,
    admitted: bool,
    run_id: str,
    genome_id: str,
    polish_capped: bool = False,
) -> None:
    """Append one JSON line describing this (cluster, family) admission decision.

    `polish_capped` marks an admitted cluster that the per-family polish cap
    (`max_polished_clusters_per_family`) left unpolished.

    The real calibration dataset `EvidenceFloor`'s docstring refers to. It
    could not actually serve that purpose before carrying `genome_id`: a row
    named the family, contig and cluster span but not the organism, so
    concatenating a batch's rows left no way to compute any per-genome
    statistic from them.
    """
    own_hits = [h for h in cluster.hits if h.family_key == family.key]
    _append_diagnostics_row(out_path, {
        "kind": "evidence",
        "run_id": run_id,
        "genome_id": genome_id,
        "family": f"{family.key.phylum}:{family.key.locus_name}",
        "contig": cluster.contig, "cluster_start": cluster.start, "cluster_end": cluster.end,
        "gene_count": len({h.gene_name for h in own_hits}),
        "hit_count": len(own_hits),
        "roles": sorted({h.role for h in own_hits}),
        "best_identity": max((h.identity for h in own_hits), default=None),
        "admitted": admitted,
        "polish_capped": polish_capped,
    })


def _write_idiomorph_diagnostics(
    out_path: Path,
    resolution: IdiomorphResolution,
    family: Family,
    run_id: str,
    genome_id: str,
) -> None:
    """Append one JSON line per collapsed idiomorph pair.

    These rows are what the provisional overlap threshold
    (`idiomorph.DEFAULT_MIN_OVERLAP_FRACTION`, 0.5) and the provisional margin
    (`family_registry.DEFAULT_MIN_IDIOMORPH_MARGIN`, 5.0) are meant to be
    revised from, so both members' identity AND coverage are recorded, not
    just the verdict. Coverage in particular is the open question: the
    artifact being resolved is a shared protein domain, so a cross-hit should
    cover only part of its reference while the true gene covers all of it,
    which makes coverage the biologically motivated discriminator and identity
    a proxy that happened to score 23/23. It cannot be the rule today because
    it is `None` on the tblastn and exonerate paths -- which is itself
    something this corpus will show the rate of.
    """
    _append_diagnostics_row(out_path, {
        "kind": "idiomorph_resolution",
        "run_id": run_id,
        "genome_id": genome_id,
        "family": f"{family.key.phylum}:{family.key.locus_name}",
        "contig": resolution.contig,
        "winner": resolution.winner,
        "loser": resolution.loser,
        "winner_identity": resolution.winner_identity,
        "loser_identity": resolution.loser_identity,
        "margin": resolution.margin,
        "overlap_fraction": resolution.overlap_fraction,
        "winner_coverage": resolution.winner_coverage,
        "loser_coverage": resolution.loser_coverage,
        "basis": resolution.basis,
        "winner_model_score": resolution.winner_model_score,
        "winner_hmm_score": resolution.winner_hmm_score,
        "loser_hmm_score": resolution.loser_hmm_score,
        "loser_model_score": resolution.loser_model_score,
    })


@dataclass(frozen=True)
class _RescueScope:
    """Which families the one batched genome-wide `tblastn` rescue runs for, and
    which of the hits it returns may be kept.

    The `tblastn` call itself always queries a family's FULL expected gene set,
    so this object only decides post-hoc which returned hits are folded back in.
    """

    #: The families passed to `search_localize` (one batched call for all).
    families: list[Family]
    #: family -> genes this rescue may contribute for that family. `None` means
    #: "no gene restriction": the family had no fast-path cluster at all, so its
    #: whole expected gene set is in scope.
    genes_by_family: dict[FamilyKey, set[str] | None]
    #: family -> [(fast-path cluster, that cluster's own found gene names for
    #: THIS family)], used to keep a rescue hit from being grafted onto a
    #: cluster that already has that gene.
    clusters_by_family: dict[FamilyKey, list[tuple[GeneCluster, set[str]]]]

    def accepts(self, hit: SearchHit, max_gap: int) -> bool:
        """True when a batched-rescue hit is one this rescue was actually run for.

        Three independent conditions, all defence in depth against the batched
        call returning more than any one family asked for:

        1. the hit's family must be one the rescue ran for at all;
        2. its gene must be one that family was missing SOMEWHERE (the whole
           gene set when the family had no cluster);
        3. it must not land on/next to a fast-path cluster of that family that
           ALREADY has that gene. Condition 2 is now per-cluster, so gene X can
           be in scope purely because cluster B lacks it; without condition 3 a
           genome-wide hit for X sitting on cluster A -- which already found X
           -- would be merged into cluster A, making A's already-annotated gene
           a polish candidate and letting a failed polish there cap A's tier.
           Proximity is judged with the same `max_gap` `cluster_hits` uses, so
           the test is "would this hit merge into that cluster".

        KNOWN LIMITATION (contained elsewhere, not fixed here): condition 3 is
        a DIRECT-overlap test against the cluster's span as it stands now,
        while `cluster_hits` merges by CHAINING. Two rescue hits that each pass
        this test independently can, together, chain a hit into a cluster it
        does not directly overlap. Making this test chain-aware would require
        running it AFTER the definitive clustering pass, which is a larger
        restructuring. The damaging consequences are instead contained in the
        polish loop, which refuses to treat a gene the cluster already has an
        annotated hit for as a polish candidate. The residual is that a
        chained-in spurious HSP still joins the cluster's hit list and so
        widens its span and any polish window computed from it.
        """
        if hit.family_key not in self.genes_by_family:
            return False
        allowed = self.genes_by_family[hit.family_key]
        if allowed is not None and hit.gene_name not in allowed:
            return False
        for cluster, found in self.clusters_by_family.get(hit.family_key, ()):
            if hit.gene_name not in found or hit.contig != cluster.contig:
                continue
            if hit.start <= cluster.end + max_gap and hit.end >= cluster.start - max_gap:
                return False
        return True


def _localization_rescue_targets(
    fast_path_clusters: list[GeneCluster], families: list[Family]
) -> _RescueScope:
    """Which families need the batched genome-wide `tblastn` rescue, and for
    which of their genes.

    Two shapes qualify, and they are served by the SAME batched
    `search_localize` call (one `makeblastdb` + one `tblastn` per run, never
    one per family):

    * **Zero fast-path hits** -- no foothold at all, so there is no window to
      polish against. The whole family's gene set is in scope, recorded as
      `None` ("no gene restriction").
    * **Partial foothold** -- the proteome placed some of the family's genes
      but not all of its `core_MAT` ones. Only those specific missing genes
      are in scope. Without this, a family with PARTIAL annotation coverage
      would get LESS search than a family with NONE: the only thing looked at
      for its missing gene would be a narrow `+-(6*aa + 2000) bp` window
      around its existing cluster (~+-3kb for a 100-aa reference protein).
      That is exactly this project's own motivating case -- a pheromone
      receptor correctly annotated while the short pheromone precursor beside
      it is absent from the same genome's own annotation -- and the missing
      gene is not guaranteed to sit inside that narrow window.

    "Missing" is asked per CLUSTER, not per family: a family's genes are
    collected per fast-path cluster (`_missing_core_genes`) and the family's
    rescue gene set is the UNION of what each of its own clusters lacks. A
    family legitimately has more than one independent locus in one genome
    (tetrapolar unlinked loci; homothallic/heterothallic switching cassettes),
    so gene X being present in cluster A says nothing about cluster B, and the
    family-wide question "is X missing anywhere?" would have answered "no" and
    denied cluster B the genome-wide look. Which cluster a kept hit ends up in
    is then decided spatially by `cluster_hits`, not by which cluster made the
    gene eligible.

    The narrow windowed rescue around the existing cluster still runs as
    before (see `_missing_core_genes` in the polish loop); this adds a
    genome-wide look for the same gene, whose hits flow into the ordinary
    clustering/polish machinery like any other localized hit.

    Gene scope is computed per family from that family's OWN fast-path hits,
    never pooled across families -- gene names are reused across families, so
    one family's found gene must never mask another's absence.
    """
    clusters_by_family: dict[FamilyKey, list[tuple[GeneCluster, set[str]]]] = {}
    for cluster in fast_path_clusters:
        for family in families:
            found = {h.gene_name for h in cluster.hits if h.family_key == family.key}
            if found:
                clusters_by_family.setdefault(family.key, []).append((cluster, found))

    rescue_families: list[Family] = []
    genes_by_family: dict[FamilyKey, set[str] | None] = {}
    for family in families:
        own = clusters_by_family.get(family.key)
        if not own:
            rescue_families.append(family)
            genes_by_family[family.key] = None  # no foothold: the whole family
            continue
        missing_core: set[str] = set()
        for cluster, _found in own:
            missing_core |= _missing_core_genes(cluster, family)
        if missing_core:
            rescue_families.append(family)
            genes_by_family[family.key] = missing_core
    return _RescueScope(rescue_families, genes_by_family, clusters_by_family)


def _contig_lengths(genome_fasta: Path) -> dict[str, int]:
    """Contig name -> length, or {} when the genome FASTA cannot be read.

    Used only to populate `contig_edge_distance` on fragmented multi-segment
    calls; an unreadable or absent FASTA degrades that field to None rather
    than failing the run.
    """
    try:
        from Bio import SeqIO

        return {record.id: len(record.seq) for record in SeqIO.parse(str(genome_fasta), "fasta")}
    except Exception:
        return {}


def span_exceeds_plausible_bound(start: int, end: int, family: Family) -> bool:
    """Is this locus wider than the family says a locus of its kind gets?

    A FLAG, not a filter, and public on purpose so a caller can ask the
    question without re-deriving the arithmetic. The curator ruled on
    2026-09-20 that wide loci are real and must still be found, so nothing in
    this pipeline may drop a call on this basis -- see
    `DEFAULT_MAX_PLAUSIBLE_LOCUS_SPAN_BP` for the measurements and for why the
    bound is 200 kb rather than the 120 kb first discussed.

    The comparison is strict (`>`): a locus exactly at the bound is within
    what the curator called acceptable.
    """
    return (end - start) > family.max_plausible_locus_span_bp


def _fragmented_family_segments(
    clusters: list[GeneCluster], family: Family
) -> list[GeneCluster] | None:
    """Clusters that together make one fragmented multi-contig locus, or None.

    A family is treated as fragmented across contigs only when all of:
      1. it has hits in clusters on more than one contig;
      2. NO single cluster contains all of its expected `core_MAT` genes
         (if one does, the other clusters are a second real locus copy --
         gene duplication and multi-allele co-occurrence are normal at MAT
         loci and must not be mislabelled as assembly fragmentation);
      3. the union of the chosen clusters DOES contain all of them, with each
         chosen cluster contributing at least one core gene the others lack.

    Condition 3 is a CONTRIBUTION test, not a disjointness test: the greedy
    cover below admits a cluster for contributing >=1 not-yet-covered core gene
    and never rejects it for ALSO holding a gene an already-chosen cluster has.
    Two chosen clusters can therefore each hold a real hit for the same gene
    name -- which is expected rather than exotic at MAT loci, where gene
    duplication and multi-allele co-occurrence are normal. That overlap is not
    an error here (each segment is a distinct genomic location and each hit is
    real), so `_gene_evidence` reports evidence per `(cluster, gene_name)`
    rather than collapsing the segments by gene name; see its docstring.
    """
    core_genes = {g["name"] for g in family.genes if g["role"] == "core_MAT"}
    if len(core_genes) < 2:
        return None

    own = [c for c in clusters if any(h.family_key == family.key for h in c.hits)]
    if len({c.contig for c in own}) < 2:
        return None

    found_in = {
        id(c): {h.gene_name for h in c.hits if h.family_key == family.key} & core_genes
        for c in own
    }
    if any(found == core_genes for found in found_in.values()):
        return None  # a complete single-contig call exists; this is not fragmentation

    chosen: list[GeneCluster] = []
    covered: set[str] = set()
    for cluster in sorted(own, key=lambda c: -len(found_in[id(c)])):
        new = found_in[id(cluster)] - covered
        if not new:
            continue
        chosen.append(cluster)
        covered |= new

    if covered != core_genes or len({c.contig for c in chosen}) < 2:
        return None
    return chosen


#: Default multiple of a curated reference protein's own nucleotide-equivalent
#: length (aa * 3) used as polish-window padding on each side of a cluster.
#: 2.0 is chosen so a gene up to three times its reference's coding length still
#: fits inside the window: `tblastn` frequently anchors on only a short conserved
#: domain of a divergent MAT protein (an HMG box or homeodomain), so a window
#: sized to the HSP alone would truncate the real gene.
DEFAULT_WINDOW_PROTEIN_LENGTH_MULTIPLE = 2.0
#: Default additive allowance for intronic sequence the reference protein's
#: length cannot account for. 2000 bp is generous for fungi, where the great
#: majority of introns are well under 500 bp; it also serves as the whole padding
#: when no curated length is known for a gene.
DEFAULT_WINDOW_MAX_INTRON_BP = 2_000


def _window_padding(
    protein_aa: int | None,
    protein_length_multiple: float = DEFAULT_WINDOW_PROTEIN_LENGTH_MULTIPLE,
    max_intron_bp: int = DEFAULT_WINDOW_MAX_INTRON_BP,
) -> int:
    """Padding, in bp, to add on each side of a cluster before polishing one gene.

    Derived from that gene's OWN curated reference protein length rather than a
    single hardcoded constant, per the spec: `protein_aa * 3 *
    protein_length_multiple + max_intron_bp`. Both knobs are named and
    overridable (see `run_pipeline`'s `window_*` parameters). `protein_aa` is
    None when the curated database carries no protein for that
    `(family, gene)`; the padding then degrades to `max_intron_bp` alone rather
    than to zero, so an unknown length never produces a window too tight to
    align in.
    """
    return int((protein_aa or 0) * 3 * protein_length_multiple) + max_intron_bp


_POLISH_POOL = None


class _InlineExecutor:
    """Runs each submitted call at once, in the caller's thread, and returns a finished Future.

    Used when there is one worker: Pyodide (the browser build) cannot start a thread, so a
    ThreadPoolExecutor would fail on its first submit. Results and exceptions come back through
    Future.result() exactly as with a pool, so the callers do not change."""

    def submit(self, fn, /, *args, **kwargs):
        import concurrent.futures
        future = concurrent.futures.Future()
        try:
            future.set_result(fn(*args, **kwargs))
        except BaseException as exc:  # noqa: BLE001 - re-raised by future.result(), as a pool would
            future.set_exception(exc)
        return future


def _polish_executor():
    """The shared pool for the polishing calls. Workers default to min(4, CPUs);
    MATPREDICT_POLISH_WORKERS overrides (1 runs the calls inline, in the serial order)."""
    global _POLISH_POOL
    if _POLISH_POOL is None:
        import concurrent.futures
        import os
        import sys
        # Pyodide (the browser build) is single-threaded and runs subprocess waits through run_sync.
        default = 1 if sys.platform == "emscripten" else min(4, os.cpu_count() or 1)
        workers = int(os.environ.get("MATPREDICT_POLISH_WORKERS", "0")) or default
        _POLISH_POOL = (_InlineExecutor() if workers == 1 else
                        concurrent.futures.ThreadPoolExecutor(max_workers=workers, thread_name_prefix="polish"))
    return _POLISH_POOL


def _padded_window(
    cluster: GeneCluster, padding: int, contig_lengths: dict[str, int]
) -> tuple[str, int, int]:
    """(contig, start, end) 1-based inclusive, clamped to the contig when its
    length is known (an unreadable genome FASTA leaves `contig_lengths` empty,
    in which case the un-clamped end is passed through -- `_extract_window`'s
    slice tolerates an end past the contig)."""
    start = max(1, cluster.start - padding)
    end = cluster.end + padding
    length = contig_lengths.get(cluster.contig)
    if length:
        end = min(end, length)
    return (cluster.contig, start, end)


def _own_model(
    model: PolishModel | None, family_key: FamilyKey, gene_name: str, contig: str
) -> PolishModel | None:
    """A polished model, or None when it is not this family's own named gene on
    the contig the polish window was opened on.

    Both polishing wrappers already drop a model whose gene name or curated
    record does not match what was asked for, so this is defence in depth --
    kept because the retired windowed second pass carried the same filter, and
    because a model silently attributed to the wrong family is precisely the
    cross-family bug class this file has shipped before. The `contig` check
    closes the same hole in the spatial dimension: a model whose coordinates
    name a different contig than the window it was asked for cannot belong to
    this cluster, and accepting it would write coordinates from somewhere else
    in the genome into this cluster's evidence. Dropping a model degrades the
    gene to `unpolished` (its raw localization hit still stands) rather than
    writing another family's or another contig's coordinates into this family's
    evidence.
    """
    if model is None:
        return None
    if model.family_key != family_key or model.gene_name != gene_name:
        return None
    if model.contig != contig:
        return None
    return model


def _hit_from_model(model: PolishModel) -> SearchHit:
    """A polished gene model re-expressed as a SearchHit, so a fast-path rescue's
    newly found gene can be fed back into its own cluster's hit list and counted
    by the existing `score_cluster` / fragmentation logic unchanged."""
    return SearchHit(
        family_key=model.family_key, gene_name=model.gene_name, role=model.role,
        contig=model.contig, start=model.start, end=model.end, strand=model.strand,
        identity=model.identity, reference_record_id=model.reference_record_id,
        method=model.method, coverage=None,
    )


def _model_dict(model: PolishModel) -> dict:
    """A `PolishModel` re-expressed as a plain, YAML/GFF3-attribute-friendly
    dict -- used only to carry the non-canonical tool's model on a
    `polished_disagree` `GeneEvidence` so a human reviewer can inspect the
    disagreement, never for the canonical fields (those stay as
    `GeneEvidence`'s own top-level attributes)."""
    return {
        "contig": model.contig,
        "start": model.start,
        "end": model.end,
        "strand": model.strand,
        "exons": [{"start": e.start, "end": e.end} for e in model.exons],
        "identity": model.identity,
        "method": model.method,
    }


#: Preference order for RAW (unpolished) hits of the same gene, most preferred
#: first. `diamond_proteome` is a protein-vs-protein match against a real
#: annotated gene model; `tblastn_genome` is a deliberately approximate,
#: localization-only alignment with no splice awareness. This is a named
#: method preference, NOT a score comparison: their identity numbers come from
#: different searches and are not on a common scale.
_RAW_METHOD_PREFERENCE = ("diamond_proteome", "tblastn_genome")


def _raw_method_rank(method: str) -> int:
    try:
        return _RAW_METHOD_PREFERENCE.index(method)
    except ValueError:
        return len(_RAW_METHOD_PREFERENCE)


def _live_hits_for_evidence(hits: list[SearchHit]) -> list[SearchHit]:
    """Drop superseded hits, unless that would leave a gene with no evidence.

    A gene counts as found because of a LIVE hit, so the evidence reported for
    it must be that hit. Measured on Syzygites sp. MES_3091 scaffold_11: sexP
    counted as found because of a hit at 148,515, but the report displayed the
    superseded overlapping hit at 143,389 instead -- the very hit that had been
    ruled out. The displayed evidence contradicted the scoring that admitted it.

    Per gene, not globally: a gene whose hits are ALL superseded keeps them, so
    the ambiguity stays visible in the report rather than vanishing. That gene
    is not in `genes_found` anyway, so this only affects what a reader sees.
    """
    by_gene: dict[str, list[SearchHit]] = {}
    for hit in hits:
        by_gene.setdefault(hit.gene_name, []).append(hit)
    kept: list[SearchHit] = []
    for gene_hits in by_gene.values():
        live = [h for h in gene_hits if h.superseded_by is None]
        kept.extend(live or gene_hits)
    return kept


def _gene_evidence(
    member_clusters: list[GeneCluster],
    family_key: FamilyKey,
    polish_by: dict[tuple[int, FamilyKey, str], PolishOutcome],
    lost_to: dict[tuple[int, str], str] | None = None,
    record_lengths: dict[tuple[str, str], int] | None = None,
) -> list[GeneEvidence]:
    """Report-ready per-gene evidence for ONE family across its own clusters.

    `record_lengths` ((record_id, gene) -> reference aa) fills `coverage` for a
    polished model (`model_reference_coverage`); without it, or for a raw hit
    that keeps its own search coverage, nothing changes.

    `lost_to` maps (id(cluster), gene_name) to the winning gene's name for each
    losing half of a resolved pair; those entries are marked, not dropped.

    Per gene, the canonical `PolishOutcome.canonical` model wins when that gene
    was polished in that cluster; a `STATUS_UNPOLISHED` gene (canonical is None)
    and any gene that was never a polish candidate at all -- e.g. a gene the
    diamond fast path already found -- fall back to that gene's best raw
    `SearchHit` (chosen by `_RAW_METHOD_PREFERENCE`, with identity breaking
    ties only within one method). That fallback is the only path by which
    a `GeneEvidence` is built from a `SearchHit` rather than a `PolishModel`.
    The two situations are reported with DIFFERENT statuses so a curator can
    tell them apart: `STATUS_UNPOLISHED` when a `PolishOutcome` exists for the
    gene (it WAS localized and sent through both polish tools, but neither
    confirmed it -- genuinely uncertain, caps the family's tier), versus
    `STATUS_NOT_POLISH_CANDIDATE` when no `PolishOutcome` was ever computed for
    it (it never entered the localize/polish pipeline at all -- solid, no
    uncertainty implied). This distinction is purely for the human-readable
    report: `_any_gene_unpolished` (tiering) reads `PolishOutcome.status`
    directly, never `GeneEvidence.status`, and is completely unaffected by it.

    `polish_by` is keyed `(id(cluster), family_key, gene_name)` and is read here
    ONLY for this family's own genes in these exact clusters, so a polish result
    from another family, or from an unrelated cluster of this same family, can
    never be attributed to this call.

    Selection is likewise per `(cluster, gene_name)`, NEVER per bare
    `gene_name`. `member_clusters` holds more than one cluster only for a
    fragmented multi-segment call, and those clusters are by construction
    distinct genomic locations. `_fragmented_family_segments`' greedy cover is a
    CONTRIBUTION test, not a disjointness test (a cluster is admitted for
    contributing >=1 not-yet-covered core gene; nothing rejects it for also
    sharing a gene name with an already-chosen cluster), and gene duplication /
    multi-allele co-occurrence is normal at MAT loci -- so two segments of one
    fragmented call can each hold a real, correct hit for the same gene name.
    Collapsing those into one entry by gene name silently discarded one
    segment's real gene model from the curation-facing report and left that
    segment's reported span wider than any gene listed for it. Each cluster
    therefore contributes its own evidence, built from its OWN hits and its OWN
    `PolishOutcome`s -- exactly as the single-cluster case has always done --
    and the per-segment dictionaries are concatenated, with no cross-cluster
    identity or polished-vs-raw comparison at any point. This covers every gene
    the fragmentation cover assigned to a segment (it is that segment's own hit
    that is reported) and additionally keeps a gene the cover did not assign to
    that segment, including non-core genes, which the cover never considers at
    all. Within ONE cluster the ordering is unchanged: a polished
    `PolishOutcome.canonical` wins outright over that cluster's raw hits, and
    two raw hits are ranked by `_RAW_METHOD_PREFERENCE` with identity breaking
    ties only inside one method, so identity is still never compared across
    tools.
    """
    best: dict[tuple[int, str], GeneEvidence] = {}
    for cluster in member_clusters:
        raw_by_gene: dict[str, SearchHit] = {}
        best_evalue: dict[str, float] = {}
        best_bitscore: dict[str, float] = {}
        caax_orfs: dict[str, set[tuple[str, int, int, str]]] = {}
        for hit in _live_hits_for_evidence(cluster.hits):
            if hit.family_key != family_key:
                continue
            if hit.method == CAAX_METHOD:
                caax_orfs.setdefault(hit.gene_name, set()).add(
                    (hit.contig, hit.start, hit.end, hit.strand))
            if hit.evalue is not None and hit.evalue < best_evalue.get(hit.gene_name, float("inf")):
                best_evalue[hit.gene_name] = hit.evalue
            if (hit.bitscore is not None
                    and hit.bitscore > best_bitscore.get(hit.gene_name, float("-inf"))):
                best_bitscore[hit.gene_name] = hit.bitscore
            current = raw_by_gene.get(hit.gene_name)
            # Ranking among THIS cluster's own raw SearchHits for one gene: the
            # named method preference decides first, and identity only breaks a tie
            # between two hits from the SAME method. A diamond `pident` and a
            # tblastn `pident` describe different alignments and must not be
            # ranked against each other as if they were one scale.
            if current is None:
                raw_by_gene[hit.gene_name] = hit
                continue
            hit_rank = _raw_method_rank(hit.method)
            current_rank = _raw_method_rank(current.method)
            if hit_rank != current_rank:
                if hit_rank < current_rank:
                    raw_by_gene[hit.gene_name] = hit
            elif hit.method == current.method and hit.identity > current.identity:
                raw_by_gene[hit.gene_name] = hit

        outcomes = {
            gene_name: outcome
            for (cluster_id, key, gene_name), outcome in polish_by.items()
            if cluster_id == id(cluster) and key == family_key
        }

        for gene_name in set(raw_by_gene) | set(outcomes):
            outcome = outcomes.get(gene_name)
            if outcome is not None and outcome.canonical is not None:
                model = outcome.canonical
                # The non-canonical tool's model is surfaced only when the two
                # tools actually disagreed -- a `polished_agree` pair's second
                # model is redundant (within tolerance of the canonical one)
                # and `polished_single` has no second model to show.
                alternate = None
                if outcome.status == STATUS_DISAGREE:
                    other = (
                        outcome.miniprot_model
                        if outcome.canonical is outcome.exonerate_model
                        else outcome.exonerate_model
                    )
                    alternate = _model_dict(other) if other is not None else None
                evidence = GeneEvidence(
                    gene_name=model.gene_name, role=model.role, contig=model.contig,
                    start=model.start, end=model.end, strand=model.strand,
                    identity=model.identity,
                    coverage=model_reference_coverage(
                        model, (record_lengths or {}).get((model.reference_record_id, model.gene_name))),
                    reference_record_id=model.reference_record_id, method=model.method,
                    status=outcome.status, alternate_model=alternate,
                    frameshifts=getattr(model, "frameshifts", 0),
                    exons=tuple((e.start, e.end) for e in model.exons) if model.exons else None,
                    evalue=best_evalue.get(gene_name),
                    bitscore=best_bitscore.get(gene_name),
                )
            else:
                hit = raw_by_gene.get(gene_name)
                if hit is None:
                    continue  # unpolished with nothing localized: no evidence to report
                # `outcome` is None exactly when this gene never entered the
                # localize/polish pipeline at all (e.g. found only via the
                # fast-path diamond hit, or an already-present core gene) --
                # a solid result with no implied uncertainty, tagged
                # STATUS_NOT_POLISH_CANDIDATE. `outcome is not None` here
                # means it WAS a polish candidate (localized/rescued and sent
                # through both tools) but neither tool produced a model
                # (outcome.canonical is None) -- genuinely uncertain, tagged
                # STATUS_UNPOLISHED, exactly what caps the family's tier via
                # `_any_gene_unpolished` (which reads PolishOutcome.status
                # directly and is unaffected by this GeneEvidence.status
                # split). In both cases the raw SearchHit stands as this
                # gene's evidence with no polished model behind it.
                status = STATUS_UNPOLISHED if outcome is not None else STATUS_NOT_POLISH_CANDIDATE
                is_caax = hit.method == CAAX_METHOD
                evidence = GeneEvidence(
                    gene_name=hit.gene_name, role=hit.role, contig=hit.contig,
                    start=hit.start, end=hit.end, strand=hit.strand,
                    identity=hit.identity, coverage=hit.coverage,
                    reference_record_id=hit.reference_record_id, method=hit.method,
                    # A CAAX-scan precursor is its own evidence type
                    # (`detect.caax`), never "unpolished" or a homology hit.
                    status=STATUS_CAAX_ORF if is_caax else status, alternate_model=None,
                    evalue=best_evalue.get(gene_name),
                    bitscore=best_bitscore.get(gene_name),
                    orf_length_aa=hit.align_length_aa if is_caax else None,
                    caax_motif=hit.reference_record_id.split(":", 1)[-1] if is_caax else None,
                    orf_count=len(caax_orfs.get(gene_name, ())) if is_caax else None,
                )
            # Keyed per (cluster, gene): a cluster visits each of its own gene
            # names exactly once, so this never overwrites and no evidence from
            # another segment can displace this one.
            best[(id(cluster), gene_name)] = evidence
    # `gene_name` is part of the sort key so two entries that happen to share a
    # contig and a start coordinate still order deterministically.
    for key, winner in (lost_to or {}).items():
        if key in best:
            best[key] = replace(best[key], lost_to=winner)
    return sorted(best.values(), key=lambda e: (e.contig, e.start, e.end, e.gene_name))


def _segments_for(
    clusters: list[GeneCluster],
    contig_lengths: dict[str, int],
    evidence: list[GeneEvidence],
) -> list[LocusSegment]:
    """One `LocusSegment` per member cluster, each spanning the UNION of that
    cluster's own frozen span and every gene this same result reports on that
    cluster's contig.

    A `GeneCluster`'s span is frozen at `cluster_hits` time from the raw
    localization HSPs, but `_gene_evidence` reports polished/rescued coordinates
    that can extend past it -- a rescued gene at 150-260 inside a cluster whose
    frozen span is 300-400. Reporting the frozen span alone produces an invalid
    GFF3: a child `gene` feature outside its parent `MAT_locus` feature's
    declared range and outside the `##sequence-region` pragma. The spec requires
    the reported window to cover the union of all its genes' canonical
    coordinates rather than be silently truncated.

    Widening is done per contig, not per cluster: when one result reports two
    clusters on the SAME contig (possible for a fragmented call whose chosen
    clusters span >=2 contigs but include two on one of them) both are widened
    by the same contig's genes and can overlap. That is deliberate -- an
    over-wide reported span still contains every gene it claims, whereas a
    per-cluster nearest-gene assignment would have to guess which cluster a
    polished coordinate belongs to.
    """
    segments = []
    for cluster in sorted(clusters, key=lambda c: (c.contig, c.start)):
        on_contig = [e for e in evidence if e.contig == cluster.contig]
        start = min([cluster.start] + [e.start for e in on_contig])
        end = max([cluster.end] + [e.end for e in on_contig])
        length = contig_lengths.get(cluster.contig)
        edge = min(start - 1, length - end) if length else None
        segments.append(LocusSegment(cluster.contig, start, end, edge))
    return segments


def _split_locus_calls(results, clusters, families, build, *, searchable_genes,
                       contig_lengths, skip=frozenset()) -> list[DetectionResult]:
    """The split-locus calls for families with no reported call (`split_locus`).

    For each such family, every cluster holding one of its core hits is built
    exactly as a normal call would be (`build` is `_build`, so the idiomorph
    comes from the classifier on the modelled core protein) and tested; the
    candidate with the strongest core gene wins. Nothing already reported is
    changed, and a flank inside any reported locus does not count."""
    reported_keys = {r.family_key for r in results}
    reported_spans = [
        (seg.contig, seg.start, seg.end)
        for r in results for seg in (r.segments or [LocusSegment(r.contig, r.start, r.end)])
    ]
    calls = []
    for family in families:
        if family.key in reported_keys or not family.split_locus.enabled:
            continue
        genome_hits = [h for c in clusters for h in _own_live_hits(c, family.key)]
        if not any(h.role == "core_MAT" for h in genome_hits):
            continue
        roles = {g["name"]: g["role"] for g in family.genes}
        best = None
        for cluster in clusters:
            if (id(cluster), family.key) in skip:
                continue
            if not any(h.role == "core_MAT" for h in _own_live_hits(cluster, family.key)):
                continue
            scores = score_cluster(cluster, families, searchable_genes=searchable_genes)
            score = next((s for s in scores if s.family_key == family.key), None)
            if score is None:
                continue
            candidate = build(score, [cluster], scores, False)
            info = evaluate_split_locus(
                candidate, genome_hits, family_roles=roles,
                contig_lengths=contig_lengths, reported_spans=reported_spans,
                params=family.split_locus,
            )
            if info is not None and (best is None or info["core_identity"] > best[1]["core_identity"]):
                best = (candidate, info)
        if best is not None:
            candidate, info = best
            calls.append(replace(
                candidate, confidence="low", locus_class=LOCUS_CLASS_PARTIAL,
                split_locus=info, withheld_reason=None,
            ))
    return calls


def _strong_single_admits(cluster, families, params) -> list[Family]:
    """Families with a lone core hit at or above the strong-single identity gate in
    this cluster: admitted to polish only (`strong_single_gene`), never counted by
    the floor, the relaxed pass or the diagnostics."""
    out = []
    for family in families:
        if any(h.role == "core_MAT" and h.identity is not None
               and h.identity >= params.min_core_identity
               for h in _own_live_hits(cluster, family.key)):
            out.append(family)
    return out


def _strong_single_gene_calls(results, clusters, families, build, *, searchable_genes,
                              params, only) -> list[DetectionResult]:
    """The strong-single-gene calls for families with no reported call.

    Every cluster with a live core hit of an unreported family is built exactly as a
    normal call would be (`build` is `_build`, so the idiomorph comes from the
    classifier on the modelled core protein) and tested; the best qualifying
    candidate PER IDIOMORPH is kept, so two opposite loci are both reported. A
    cluster inside a locus already reported (any family) is skipped."""
    reported_keys = {r.family_key for r in results}
    reported_spans = [
        (seg.contig, seg.start, seg.end)
        for r in results for seg in (r.segments or [LocusSegment(r.contig, r.start, r.end)])
    ]
    calls = []
    for family in families:
        if family.key in reported_keys:
            continue
        best: dict[str, tuple[DetectionResult, dict]] = {}
        for cluster in clusters:
            if (id(cluster), family.key) not in only:
                continue
            live = _own_live_hits(cluster, family.key)
            if not any(h.role == "core_MAT" for h in live):
                continue
            if any(c == cluster.contig and cluster.start <= e and cluster.end >= s
                   for c, s, e in reported_spans):
                continue
            scores = score_cluster(cluster, families, searchable_genes=searchable_genes)
            score = next((s for s in scores if s.family_key == family.key), None)
            if score is None:
                continue
            candidate = build(score, [cluster], scores, False)
            info = ssg.evaluate_strong_single_gene(candidate, params=params)
            if info is None:
                continue
            info["cluster_identity"] = round(max(
                (h.identity for h in cluster.hits
                 if h.family_key == family.key and h.identity is not None), default=0.0), 3)
            kept = best.get(candidate.idiomorph)
            if kept is None or info["core_identity"] > kept[1]["core_identity"]:
                best[candidate.idiomorph] = (candidate, info)
        for candidate, info in best.values():
            calls.append(replace(
                candidate, confidence="low", locus_class=LOCUS_CLASS_IDIOMORPH_ONLY,
                strong_single_gene=info, withheld_reason=None,
            ))
    return calls


def _apply_single_region_cap(results: list, policy: str) -> list:
    """`single_region_cap` over the final results: a `high` Basidiomycota call the rule caps becomes `medium` and carries the note."""
    if policy == single_region_cap.POLICY_OFF:
        return results
    out = []
    for r in results:
        note = single_region_cap.evaluate(
            r.confidence, r.family_key.phylum,
            [single_region_cap.GeneStat(e.gene_name, e.role, e.status, e.contig, e.start, e.end) for e in r.gene_evidence if not e.lost_to],
            policy=policy,
        )
        out.append(replace(r, confidence="medium", single_region_cap=note) if note is not None else r)
    return out


def _apply_weak_flank_cap(results: list, policy: str) -> list:
    """`weak_flank_cap` over the final results: a `high` call the rule caps becomes `medium` and carries the note; others are returned as they are."""
    if policy == weak_flank_cap.POLICY_OFF:
        return results
    out = []
    for r in results:
        note = weak_flank_cap.evaluate(
            r.confidence, r.idiomorph, (r.family_key.phylum, r.family_key.locus_name),
            [weak_flank_cap.FlankStat(e.gene_name, e.role, e.status, e.identity, e.coverage) for e in r.gene_evidence if not e.lost_to],
            policy=policy,
        )
        out.append(replace(r, confidence="medium", weak_flank_cap=note) if note is not None else r)
    return out


def _apply_weak_fragment_cap(results: list, policy: str) -> list:
    """`weak_fragment_cap` over the final results: a call the rule caps becomes `low` and carries the note; others are returned as they are."""
    if policy == weak_fragment_cap.POLICY_OFF:
        return results
    out = []
    for r in results:
        decision = weak_fragment_cap.evaluate(
            r.confidence, r.idiomorph, (r.family_key.phylum, r.family_key.locus_name),
            [weak_fragment_cap.CoreStat(e.gene_name, e.status, e.bitscore) for e in r.gene_evidence if not e.lost_to],
            policy=policy,
        )
        out.append(replace(r, confidence="low", weak_fragment_cap=decision.note) if decision is not None else r)
    return out


def run_pipeline(
    genome_fasta: Path,
    proteome_fasta: Path | None,
    taxid: int | None,
    db_root: Path,
    reference_fasta: Path,
    search_fast_path: Callable = search_fast_path,
    search_localize: Callable = search_localize,
    polish_with_exonerate: Callable = polish_with_exonerate,
    polish_with_miniprot: Callable = polish_with_miniprot,
    max_gap: int | None = None,
    ambiguity_floor: float = 0.5,
    short_orf_aa_floor: int = 60,
    idiomorph_overlap_fraction: float = DEFAULT_MIN_OVERLAP_FRACTION,
    relaxed_second_pass: bool = True,
    window_protein_length_multiple: float = DEFAULT_WINDOW_PROTEIN_LENGTH_MULTIPLE,
    window_max_intron_bp: int = DEFAULT_WINDOW_MAX_INTRON_BP,
    polish_tolerance_bp: int = 10,
    evidence_floor: EvidenceFloor = EvidenceFloor(),
    evidence_diagnostics_path: Path | None = None,
    routing: RoutingDecision | None = None,
    allow_cross_contig_fragments: bool = False,
    #: How many of a locus's genes must rest on a real gene model for it to be
    #: reported. See `MIN_POLISHED_GENES` for the measurement behind the
    #: default and `_modelled_gene_count` for what counts. 0 disables the bar,
    #: which is what the tests written before it use to keep asserting the
    #: behaviour they were written for.
    min_polished_genes: int = MIN_POLISHED_GENES,
    #: Bitscore floor for `supported_span` (report only); see `supported_span.py`.
    supported_min_bitscore: float = DEFAULT_SUPPORTED_MIN_BITSCORE,
    #: Polish at most this many admitted clusters PER FAMILY, the best-ranked
    #: by what is known before polishing (see `_polish_rank`); the rest are
    #: left unpolished and so cannot clear the modelled-gene bar. None = no cap.
    #: See `DEFAULT_MAX_POLISHED_CLUSTERS_PER_FAMILY` for the measured default.
    max_polished_clusters_per_family: int | None = DEFAULT_MAX_POLISHED_CLUSTERS_PER_FAMILY,
    #: With the cap on, also polish every admitted cluster whose best identity is
    #: at or above this percentage, even past the cap (the tier above the cap).
    #: None = the plain cap. See `DEFAULT_POLISH_STRONG_IDENTITY`.
    polish_strong_identity: float | None = DEFAULT_POLISH_STRONG_IDENTITY,
    polish_core_pair: bool = DEFAULT_POLISH_CORE_PAIR,
    #: `off` (default) or `coverage_profile`: a PARTIAL-coverage core hit does not beat a
    #: full-length core gene of the other idiomorph unless the profiles disagree
    #: (`partial_core`). Independent of `idiomorph_policy`.
    partial_core_policy: str = partial_core.DEFAULT_PARTIAL_CORE_POLICY,
    #: `off` (default) or `both_genes`: a locus holding a COMPLETE, profile-confirmed alpha-box gene and a
    #: COMPLETE, profile-confirmed HMG-box gene is reported as `homothallic_candidate` (`homothallic`).
    homothallic_policy: str = homothallic.DEFAULT_HOMOTHALLIC_POLICY,
    #: `off` (default), `partial_weak` or `weak_only`: cap `high` at `medium` for a call whose best
    #: core hit is a contig-edge partial or a weak-identity hit with no flank gene
    #: (`confidence_cap`). Changes confidence only, never the locus or the idiomorph.
    confidence_cap_policy: str = confidence_cap.DEFAULT_CONFIDENCE_CAP_POLICY,
    #: `--weak-fragment-cap-policy` (`weak_fragment_cap`, #275). Lowers the tier only, never the idiomorph.
    weak_fragment_cap_policy: str = weak_fragment_cap.DEFAULT_WEAK_FRAGMENT_CAP_POLICY,
    weak_coverage_noise_policy: str = weak_coverage_noise.DEFAULT_WEAK_COVERAGE_NOISE_POLICY,
    out_of_scope_label_policy: str = scope_label.DEFAULT_OUT_OF_SCOPE_LABEL_POLICY,
    short_fragment_vote_policy: str = thin_vote.DEFAULT_SHORT_FRAGMENT_VOTE_POLICY,
    #: `off` (default) or `require`: a locus with a complete HMG-box gene and no alpha box anywhere near it is not called for the
    #: alpha-box idiomorph (`alpha_box_vote`, #392).
    alpha_box_vote_policy: str = alpha_box_vote.DEFAULT_ALPHA_BOX_VOTE_POLICY,
    weak_flank_cap_policy: str = weak_flank_cap.DEFAULT_WEAK_FLANK_CAP_POLICY,
    single_region_cap_policy: str = single_region_cap.DEFAULT_SINGLE_REGION_CAP_POLICY,
    idiomorph_margin_policy: str = margin_basis.DEFAULT_IDIOMORPH_MARGIN_POLICY,
    #: `off` (default) or `on`: overlapping calls of two families become one (the family scoped to the genome
    #: keeps it) and an out-of-scope MTL call is flagged `family_unconfirmed` / `family_confirmed`
    #: (`family_status`). Independent of the policies above.
    cross_family_policy: str = family_status.DEFAULT_CROSS_FAMILY_POLICY,
    #: `off` (default) or `on`: a lone modelled core gene at >= 85% identity, near
    #: full length, in a family with no other report is a low-confidence
    #: `idiomorph_gene_only` locus (`strong_single_gene`). Independent of the two
    #: policies above.
    strong_single_gene_policy: str = ssg.DEFAULT_STRONG_SINGLE_GENE_POLICY,
    strong_single_gene_params: ssg.StrongSingleGeneParams = ssg.DEFAULT_STRONG_SINGLE_GENE,
    #: Curated records withheld from THIS run, for leave-one-out recall. The
    #: caller must build `reference_fasta` with the same set (see
    #: `reference_fasta.build_reference_fasta`); this parameter additionally
    #: keeps them out of every db-derived quantity -- polish-window padding and
    #: the short-ORF/unsearchable split -- so a held-out answer cannot shape a
    #: run that is meant to be blind to it. `detect.holdout` chooses the set,
    #: and its RADIUS is what makes the resulting number meaningful.
    exclude_record_ids: frozenset[str] = frozenset(),
    #: NCBI translation table for THIS genome. None means "derive from the
    #: taxid"; an explicit value wins, exactly as `--phylum` overrides taxid
    #: routing. Falls back to 1 when the taxonomy lookup cannot answer -- never
    #: guessed. The CUG-Ser1 clade (Serinales) is table 12 and reads CTG as
    #: serine; translating those genomes with table 1 is systematically wrong.
    genetic_code: int | None = None,
    genetic_code_resolver: Callable[[int], int | None] = default_genetic_code,
    #: Ancestor-taxid lookup for the zygosity rule (`zygosity`). Called only
    #: when a genome has a single-idiomorph call and its own taxid is not a
    #: listed taxon; the router's cached efetch document answers it.
    zygosity_lineage_resolver: Callable[[int], list[int]] = default_lineage_taxids,
    #: The genome's phylum name, for the unverified label (`verification`).
    #: Called only on an override route (`--phylum`, `--exhaustive`) with a
    #: taxid and at least one call; the router's cached efetch answers it.
    phylum_name_resolver: Callable[[int], str | None] = default_lineage_phylum_name,
) -> DetectionOutcome:
    # `routing` lets the caller route ONCE and reuse the decision, which the
    # CLI must do: it has to know the routed families BEFORE this call, so it
    # can restrict `build_reference_fasta`'s query set to them. Routing here as
    # well would repeat the taxonomy lookup and, worse, could disagree with the
    # reference FASTA the caller already built. When it is omitted the old
    # self-routing behaviour is unchanged.
    #
    # Self-routing with no taxid searches every family (`exhaustive=True`):
    # that is the direct library call, the shape the unit tests use. Every
    # production entry point -- the CLI and `batch_runner` -- routes with a
    # real taxid, where the curator's `not_searched` default applies.
    if routing is None:
        routing = route(taxid, load_all_families(db_root), exhaustive=taxid is None)
    if routing.routing_mode == "not_searched":
        # No search, no polish, no taxonomy lookup: the report says why, so it
        # can never read as "searched and found nothing".
        return DetectionOutcome(
            results=[], routing_mode=routing.routing_mode,
            routing_error=routing.routing_error,
            not_searched_reason=not_searched_reason(routing),
        )
    families = routing.families
    # The clustering gap is per-locus CURATION data (`order.yml`
    # `max_cluster_gap_bp`), not a code constant: how spread out a MAT locus is
    # differs by clade, and the curator ruled on 2026-09-20 that 25 kb fits
    # Ascomycota but is too tight for Mucoromycota. The run's gap is the
    # MAXIMUM over the routed families because the two errors are not
    # symmetric: too LARGE a gap under-splits, which is recoverable -- the
    # evidence floor and polishing still discriminate gene by gene inside an
    # over-large cluster -- whereas too SMALL a gap over-splits, silently
    # destroying a real locus by cutting it in two, and nothing downstream can
    # rejoin the halves. An explicit `max_gap` from the caller still wins; None
    # means derive.
    #
    # The routing mode qualifies the maximum: on `phylum_fallback` and
    # `exhaustive` the default stands instead, because a failed route gives no
    # basis for inheriting the widest locus's gap. See
    # `derive_max_cluster_gap`'s docstring for the measured reason (the 120 kb
    # Tremellales MAT locus would otherwise cluster every unrouted
    # Basidiomycota genome at 120 kb).
    if max_gap is None:
        max_gap = derive_max_cluster_gap(families, routing_mode=routing.routing_mode)
    # Derived from the taxid when not supplied, out of the SAME cached efetch
    # document the router just read, so this costs no extra network call. A
    # failed lookup degrades to the standard table rather than raising.
    genetic_code_error = None
    if genetic_code is None and taxid is not None:
        try:
            genetic_code = genetic_code_resolver(taxid)
        except Exception as exc:
            genetic_code = None
            # Recorded, not just absorbed: a CTG-clade yeast (table 12)
            # translated with table 1 is a different search.
            genetic_code_error = f"{type(exc).__name__}: {str(exc)[:160]}; used table 1"
    if genetic_code is None:
        genetic_code = 1
    record_families = load_record_families(db_root)
    #: (family, gene) -> the roster's `polish` setting; absent means both tools.
    polish_mode = {(f.key, g["name"]): g.get("polish") for f in families for g in f.genes}
    record_protein_lengths: dict[tuple[str, str], int] = {}
    protein_lengths = _curated_protein_lengths(
        db_root, families, record_families, exclude_record_ids,
        by_record=record_protein_lengths)
    short_orf_by_family = _short_orf_genes(
        db_root, families, record_families, short_orf_aa_floor, exclude_record_ids
    )
    families_by_key = {f.key: f for f in families}

    # Stage 0/1 -- at most two searches per run, each batched over many families.
    # The genome-only path localizes with a single batched genome-wide tblastn
    # call covering every routed family. The fast path uses the supplied
    # proteome, then falls back to ONE batched tblastn localization covering
    # both every family the proteome produced no hit for at all (no cluster, so
    # no window to polish against) and every partially-annotated family's own
    # specific missing core_MAT genes. Without the latter, a family with PARTIAL
    # annotation coverage would get LESS search than one with none -- see
    # `_localization_rescue_targets`. Either way this is the blind spot (a gene
    # absent from a genome's own annotation) this pipeline exists to close.
    hits: list[SearchHit] = []
    # id() of every hit that came from tblastn localization (either path). Used
    # to decide, per cluster and family, which genes need their approximate HSP
    # coordinates refined. Keying on identity rather than on the hit's `method`
    # string means an injected/stubbed search cannot accidentally be classified
    # by what it happened to name its method. `hits` (and, after clustering,
    # `cluster.hits`) holds every one of these objects alive for the whole
    # function, so no id can be recycled.
    localized_hit_ids: set[int] = set()
    if proteome_fasta is not None:
        hits.extend(search_fast_path(proteome_fasta, families, reference_fasta, record_families))
        # Cluster the fast-path hits FIRST, purely to answer "which genes is
        # each individual existing locus of this family missing?". This is a
        # pure in-memory grouping (`cluster_hits`), not another search, and it
        # is what makes rescue eligibility per (family, gene, cluster) instead
        # of per (family, gene): a family with an unlinked second locus must
        # get a genome-wide look for a gene its OTHER locus already has. The
        # definitive clustering still happens once below, over the fast-path
        # and rescued hits together, so a rescued hit that lands inside an
        # existing cluster joins it and one that lands elsewhere seeds a new
        # cluster -- exactly as before this change.
        rescue_scope = _localization_rescue_targets(
            cluster_hits(hits, max_gap=max_gap), families
        )
        if rescue_scope.families:
            rescued = [
                h
                for h in search_localize(
                    genome_fasta, rescue_scope.families, reference_fasta,
                    record_families, genetic_code=genetic_code,
                )
                # Defence in depth: only the families this rescue was actually
                # run for may gain hits from it, only for the genes some cluster
                # of theirs was missing, and never on top of a cluster that
                # already has that gene (see `_RescueScope.accepts`).
                if rescue_scope.accepts(h, max_gap)
            ]
            localized_hit_ids.update(id(h) for h in rescued)
            hits.extend(rescued)
    else:
        localized = search_localize(
            genome_fasta, families, reference_fasta, record_families,
            genetic_code=genetic_code,
        )
        localized_hit_ids.update(id(h) for h in localized)
        hits.extend(localized)

    # Drop alignments too short to carry information BEFORE clustering, so a
    # fragment can never contribute a gene name to a cluster or inflate the
    # evidence floor's gene count. Measured need: a 27 bp "sexM" (nine codons)
    # and a 48/51 bp sexM/sexP pair were each being reported as loci.
    hits = drop_low_quality_hits(hits)
    # A roster gene's own identity floor (`min_identity`; none declares one outside the
    # Pleosporaceae-scoped GAP1/BGL1 flanks, so every other run is unchanged).
    hits = drop_below_gene_min_identity(hits, families)
    # Strict-CAAX pheromone precursors beside receptor hits, for the families
    # that ask for it (curator's ruling 2026-09-27, `detect.caax`). Added after
    # the length filter -- a 25 aa precursor is 78 bp, under it, and is found
    # by its motif, not by an alignment -- and before clustering, so a found
    # precursor joins its receptor's cluster and counts as a distinct gene.
    hits.extend(caax_precursor_hits(genome_fasta, families, hits, genetic_code=genetic_code))

    clusters = cluster_hits(hits, max_gap=max_gap)

    # Resolve overlapping mutually-exclusive idiomorph genes HERE, before
    # anything counts distinct genes. sexM and sexP share an HMG box, so one
    # real locus gene draws both references; left unresolved it inflates the
    # evidence floor's gene count, stops `expected_genes_for_idiomorph`
    # narrowing the roster, and leaves the idiomorph uncallable. Deferring
    # this to scoring would fix the last two and leave the first.
    #
    # Per cluster and per family: two hits only describe the same gene if
    # they are in the same cluster, and gene names are only mutually
    # exclusive within the family that declares their idiomorphs.
    idiomorph_events_by_cluster: dict[int, list[IdiomorphResolution]] = {}
    #: (family, event) for every resolution in the run, for the diagnostics
    #: corpus. Paired at resolution time rather than re-derived afterwards:
    #: a cluster routinely mixes families, and gene names are not unique
    #: across them, so recovering the family from the event alone is guesswork.
    resolutions_with_family: list[tuple[Family, IdiomorphResolution]] = []
    resolved_clusters: list[GeneCluster] = []
    for cluster in clusters:
        cluster_hits_out = list(cluster.hits)
        events: list[IdiomorphResolution] = []
        for family in families:
            own = [h for h in cluster_hits_out if h.family_key == family.key]
            if len(own) < 2:
                continue
            resolved_own, own_events = resolve_idiomorph_overlaps(
                own, family, min_overlap_fraction=idiomorph_overlap_fraction
            )
            if not own_events:
                continue
            by_id = dict(zip((id(h) for h in own), resolved_own))
            # A superseded hit is a NEW object (dataclasses.replace); keep its
            # "came from tblastn localization" standing, which is keyed by id.
            localized_hit_ids.update(
                id(new) for old_id, new in by_id.items() if old_id in localized_hit_ids
            )
            cluster_hits_out = [by_id.get(id(h), h) for h in cluster_hits_out]
            events.extend(own_events)
            resolutions_with_family.extend((family, e) for e in own_events)
        new_cluster = GeneCluster(
            cluster.contig, cluster.start, cluster.end, cluster_hits_out
        )
        if events:
            idiomorph_events_by_cluster[id(new_cluster)] = events
        resolved_clusters.append(new_cluster)
    clusters = resolved_clusters

    # One id per run, so a second run appending into the same diagnostics file
    # is detectable rather than silently doubling the corpus, and one per
    # genome, so a batch's rows can be told apart at all.
    run_id = uuid.uuid4().hex[:12]
    genome_id = genome_fasta.stem
    if evidence_diagnostics_path is not None:
        for family, event in resolutions_with_family:
            _write_idiomorph_diagnostics(
                evidence_diagnostics_path, event, family,
                run_id=run_id, genome_id=genome_id,
            )

    # What this run could have found, read back from the FASTA it searched
    # with. Composed with the short-ORF exclusion because a gene that cannot
    # be found is a gene that cannot be found, whichever reason applies: both
    # must leave the denominator, or `fraction_found`'s ceiling tracks gaps in
    # the curated database instead of the biology.
    searchable_genes = {
        key: genes - short_orf_by_family.get(key, set())
        for key, genes in searchable_genes_by_family(
            reference_fasta, record_families
        ).items()
    }

    # Read contig lengths unconditionally so contig_edge_distance is populated
    # (or left None on an unreadable FASTA) consistently for every segment of
    # every result, independent of whether some OTHER family in this same run
    # happened to be fragmented. Gating this on `fragmented_segments` used to
    # make two otherwise-identical single-contig runs disagree on
    # contig_edge_distance purely because of an unrelated family elsewhere in
    # the genome. It is read before polishing because the polish window is
    # clamped to the contig's real end.
    confidence_cap.check_policy(confidence_cap_policy)
    weak_fragment_cap.check_policy(weak_fragment_cap_policy)
    weak_coverage_noise.check_policy(weak_coverage_noise_policy)
    scope_label.check_policy(out_of_scope_label_policy)
    thin_vote.check_policy(short_fragment_vote_policy)
    alpha_box_vote.check_policy(alpha_box_vote_policy)
    weak_flank_cap.check_policy(weak_flank_cap_policy)
    single_region_cap.check_policy(single_region_cap_policy)
    margin_basis.check_policy(idiomorph_margin_policy)
    family_status.check_policy(cross_family_policy)
    contig_lengths = _contig_lengths(genome_fasta)

    # Stage 2/3 -- polish. `polish_by` is keyed by
    # (id(cluster), family.key, gene_name), NOT by family.key or gene name
    # alone. The same family can have several independent spatial clusters in
    # one genome (gene duplication / multi-allele co-occurrence is normal at MAT
    # loci) and the same gene name is reused across families, so a result must
    # be attributable to exactly one cluster, one family and one gene. This is
    # the same scoping the retired second-pass tracking set used, now carrying a
    # per-gene outcome instead of a per-family boolean.
    polish_by: dict[tuple[int, FamilyKey, str], PolishOutcome] = {}

    # Strong-single-gene admissions (policy `on`): (cluster, family) pairs the evidence
    # floor does not admit, that the strict loop would drop without building (fraction
    # found below the floor and not ambiguous), and whose core hit reaches the identity
    # gate. They are polished on their localized genes only (no rescue, so the cluster's
    # hits do not change) and then kept out of every other pass, so a genome's other
    # results are exactly those of `off`; only `_strong_single_gene_calls` reads them.
    ssg_only: set[tuple[int, FamilyKey]] = set()
    if strong_single_gene_policy == ssg.POLICY_ON:
        for cluster in clusters:
            floor_keys = {f.key for f in _families_meeting_evidence_floor(cluster, families, evidence_floor)}
            extra = [f for f in _strong_single_admits(cluster, families, strong_single_gene_params)
                     if f.key not in floor_keys]
            if not extra:
                continue
            scores = score_cluster(cluster, families, searchable_genes=searchable_genes)
            if is_ambiguous(scores, floor=ambiguity_floor):
                continue
            for f in extra:
                sc = next((x for x in scores if x.family_key == f.key), None)
                if sc is not None and sc.fraction_found < ambiguity_floor:
                    ssg_only.add((id(cluster), f.key))

    def _admitted_for_polish(cluster):
        """The evidence floor's families, plus the strong-single-gene pairs."""
        admitted = _families_meeting_evidence_floor(cluster, families, evidence_floor)
        return admitted + [f for f in families if (id(cluster), f.key) in ssg_only]

    # Per-family polish cap: decide up front which (cluster, family) pairs
    # may be polished, ranking each family's admitted clusters before any
    # polishing. Everything else stays admitted (diagnostics say so) but is
    # not polished.
    polish_allowed: set[tuple[int, FamilyKey]] | None = None
    if max_polished_clusters_per_family is not None:
        by_family: dict[FamilyKey, list[GeneCluster]] = {}
        for cluster in clusters:
            for family in _families_meeting_evidence_floor(cluster, families, evidence_floor):
                by_family.setdefault(family.key, []).append(cluster)
        # V3 (curator's ruling 2026-09-30): clusters whose unmodelled fragment
        # already scores at or above the classifier gate rank first, inside
        # the same cap. Families without a classifier keep the plain rank.
        strong = strong_fragment_scores(by_family, families, genome_fasta=genome_fasta,
                                        genetic_code=genetic_code)
        polish_allowed = select_polish_clusters(
            by_family, max_polished_clusters_per_family, strong, polish_strong_identity,
            core_idiomorph_genes(families) if polish_core_pair else None)
        polish_allowed |= ssg_only  # never competes for, nor consumes, the cap
    for cluster in clusters:
        admitted_families = _admitted_for_polish(cluster)
        capped_keys = set()
        if polish_allowed is not None:
            capped_keys = {f.key for f in admitted_families if (id(cluster), f.key) not in polish_allowed}
            admitted_families = [f for f in admitted_families if f.key not in capped_keys]
        if evidence_diagnostics_path is not None:
            # Diagnostics cover every family the OLD unconditional-admit set
            # would have considered (i.e. every family with >=1 own hit in
            # this cluster), not just the ones the real `evidence_floor`
            # actually admits -- so both admitted and would-have-been-rejected
            # cases are captured for later threshold analysis.
            admitted_keys = {f.key for f in admitted_families} | capped_keys
            for family in _families_meeting_evidence_floor(
                cluster, families, _DIAGNOSTICS_CANDIDATE_FLOOR
            ):
                _write_evidence_diagnostics(
                    evidence_diagnostics_path, cluster, family,
                    admitted=family.key in admitted_keys,
                    run_id=run_id, genome_id=genome_id,
                    polish_capped=family.key in capped_keys,
                )
        for family in admitted_families:
            # Eligibility is decided per (cluster, family), NOT from a single
            # global "is this a genome-only run" flag. Since the fast path can
            # now also carry tblastn-localized clusters (the zero-hit rescue
            # above), a global flag would leave a rescued cluster's genes
            # unpolished and would stop an unpolished gene there from ever
            # capping its family's tier.
            #
            # Genes this family ALREADY has in THIS cluster from a real,
            # non-localized hit (a fast-path diamond match against an annotated
            # gene model). Such a gene needs no refining here: its coordinates
            # come from an annotated model, not from an approximate HSP.
            #
            # Excluding them is the containment for the guard/chaining mismatch
            # in `_RescueScope.accepts`. `accepts` tests a rescued hit against a
            # cluster's ORIGINAL span (+-max_gap), but `cluster_hits` merges by
            # CHAINING: hit1-hit2 and hit2-hit3 each within max_gap puts hit1
            # and hit3 in one cluster even when they are much further apart. So
            # a spurious rescue hit for gene X, correctly judged by `accepts` as
            # NOT sitting on cluster A, can still be chained into cluster A by a
            # second, separately-accepted rescue hit that bridges the gap -- and
            # X was only in the family's rescue scope because some OTHER cluster
            # of the family lacked it. Treating that chained-in HSP as a
            # localized gene of A made it a polish candidate there; a failed
            # polish then capped A's tier via `_any_gene_unpolished`, and a
            # successful one would have overridden A's real annotated
            # coordinates in `_gene_evidence`, which ranks a cluster's polished
            # model above that same cluster's raw hits for the gene (a
            # WITHIN-cluster rule; across the segments of a fragmented call
            # evidence is no longer collapsed at all). Dropping such genes makes both effects
            # impossible for a gene the cluster already genuinely has.
            #
            # This never suppresses a real rescue: a gene genuinely missing from
            # this cluster has no non-localized hit here, so it is not in this
            # set, and the zero-hit and partial-foothold rescue paths are
            # untouched (on a genome-only run nothing is non-localized, so the
            # set is empty). `rescue_genes` below is likewise unaffected, since
            # a gene present in the cluster is by definition not missing from it.
            already_annotated_genes = {
                h.gene_name
                for h in cluster.hits
                if h.family_key == family.key and id(h) not in localized_hit_ids
            }
            # Localized genes: this family's own genes that tblastn placed in
            # THIS cluster, whose approximate HSP coordinates need refining.
            #
            # The losing half of a resolved idiomorph pair (superseded) is
            # polished only where the family sets `model_idiomorph_alternatives`
            # (curator's ruling 2026-09-26, Mucoromycota sexM/sexP): there both
            # genes get a model and the models decide the pair, below.
            localized_genes = {
                h.gene_name
                for h in cluster.hits
                if h.family_key == family.key and id(h) in localized_hit_ids
                and (h.superseded_by is None or family.model_idiomorph_alternatives)
            } - already_annotated_genes
            # Rescue genes: this family's own core_MAT genes still missing from
            # this cluster, checked strictly against this family's own hits in
            # this cluster (see _missing_core_genes), so one family's presence
            # never masks another family's absence. Nothing localized these, so
            # a failed rescue leaves the gene genuinely missing rather than
            # "unpolished" (see below).
            rescue_genes = _missing_core_genes(cluster, family) - localized_genes
            if (id(cluster), family.key) in ssg_only:
                rescue_genes = set()
            # Cut 1 of the polish-cost work: a rescue for a gene belonging to
            # the idiomorph this cluster is NOT cannot succeed, so do not pay
            # 0.9 s to find that out. Narrows only on unambiguous evidence;
            # see `_rescue_genes_in_idiomorph_scope` for the exposure.
            rescue_genes, skipped_rescues = _rescue_genes_in_idiomorph_scope(
                cluster, family, rescue_genes
            )

            if skipped_rescues and evidence_diagnostics_path is not None:
                _write_polish_scope_diagnostics(
                    evidence_diagnostics_path, cluster, family,
                    idiomorph=next(iter(
                        evidenced_idiomorphs(family, _own_live_hits(cluster, family.key))
                    )),
                    skipped=skipped_rescues,
                    attempted=len(localized_genes | rescue_genes),
                    run_id=run_id, genome_id=genome_id,
                )

            # The external calls are independent (each has its own gene, window and temp
            # directory), so they run concurrently. The windows depend only on the cluster's
            # span, so they are fixed before any call. Classification and bookkeeping below
            # stay in gene order, exactly as the serial loop did.
            pool = _polish_executor()
            tasks = []
            for gene_name in sorted(localized_genes | rescue_genes):
                padding = _window_padding(
                    protein_lengths.get((family.key, gene_name)),
                    protein_length_multiple=window_protein_length_multiple,
                    max_intron_bp=window_max_intron_bp,
                )
                window = _padded_window(cluster, padding, contig_lengths)
                # Both tools get the SAME window and the same gene, so their
                # models are directly comparable.
                # A roster gene marked `polish: miniprot` skips exonerate:
                # curator's ruling, 2026-09-26, for the long PAP1/OBP1/PIK1
                # flanks, where exonerate was ~90% of runtime and a 60-genome
                # ablation gave identical genotypes on miniprot alone.
                # `classify` then records a `polished_single` model.
                exo_future = None
                if polish_mode.get((family.key, gene_name)) != "miniprot":
                    exo_future = pool.submit(
                        polish_with_exonerate,
                        genome_fasta=genome_fasta, family=family, gene_name=gene_name,
                        reference_fasta=reference_fasta, record_families=record_families,
                        window=window, genetic_code=genetic_code,
                    )
                mini_future = pool.submit(
                    polish_with_miniprot,
                    genome_fasta=genome_fasta, family=family, gene_name=gene_name,
                    reference_fasta=reference_fasta, record_families=record_families,
                    window=window, genetic_code=genetic_code,
                )
                tasks.append((gene_name, window, exo_future, mini_future))
            for gene_name, window, exo_future, mini_future in tasks:
                rescue = gene_name not in localized_genes
                exonerate_model = exo_future.result() if exo_future is not None else None
                miniprot_model = mini_future.result()
                outcome = classify(
                    _own_model(exonerate_model, family.key, gene_name, window[0]),
                    _own_model(miniprot_model, family.key, gene_name, window[0]),
                    polish_tolerance_bp,
                )
                if rescue:
                    if outcome.canonical is None:
                        # A rescue that found nothing is not an "unpolished"
                        # gene: nothing localized it, so there is no rough hit
                        # to fall back on and the gene stays genuinely missing.
                        # Recording it as unpolished would wrongly cap the tier
                        # of a family whose gene was never evidenced at all.
                        continue
                    cluster.hits.append(_hit_from_model(outcome.canonical))
                polish_by[(id(cluster), family.key, gene_name)] = outcome

    # Resolve overlapping idiomorph pairs AGAIN, now that polishing has run.
    # The first pass (before polishing) is what keeps the evidence floor
    # honest, but polishing MOVES coordinates: exonerate/miniprot replace an
    # approximate tblastn span with a refined gene model, and a pair that did
    # not overlap beforehand can overlap afterwards. Measured on Syzygites sp.
    # MES_3091, three of five reported loci had post-polish sexM/sexP overlaps
    # of 100%, 32 bp and 47 bp that the pre-polish pass never saw, so each was
    # reported as two genes and left idiomorph=undetermined.
    #
    # Re-running is safe and idempotent: a hit already marked superseded stays
    # superseded, and a pair that still does not overlap is still left alone.
    for cluster in clusters:
        for family in families:
            own = [h for h in cluster.hits if h.family_key == family.key]
            if len(own) < 2:
                continue
            resolved_own, own_events = resolve_idiomorph_overlaps(
                own, family, min_overlap_fraction=idiomorph_overlap_fraction
            )
            # A pair the first pass already resolved comes back unchanged.
            # Recording it again reported every such event twice.
            already = idiomorph_events_by_cluster.get(id(cluster), [])
            own_events = [e for e in own_events if e not in already]
            if not own_events:
                continue
            by_id = dict(zip((id(h) for h in own), resolved_own))
            cluster.hits[:] = [by_id.get(id(h), h) for h in cluster.hits]
            idiomorph_events_by_cluster.setdefault(id(cluster), []).extend(own_events)
            resolutions_with_family.extend((family, e) for e in own_events)
            if evidence_diagnostics_path is not None:
                for event in own_events:
                    _write_idiomorph_diagnostics(
                        evidence_diagnostics_path, event, family,
                        run_id=run_id, genome_id=genome_id,
                    )

    #: (cluster, family, gene) whose polished model LOST a model-based decision.
    model_losers: set[tuple[int, FamilyKey, str]] = set()
    pair_seq_cache: dict[str, object] = {}
    # Decide each sexM/sexP-style pair on its two MODELS, for the families that
    # ask for it. Runs after the post-polish pass so the tblastn-identity rule
    # cannot overwrite the model verdict. The first-pass event for the same
    # pair is replaced, so each real gene still carries ONE verdict.
    for cluster in clusters:
        for family in families:
            if not family.model_idiomorph_alternatives:
                continue
            own = [h for h in cluster.hits if h.family_key == family.key]
            if len(own) < 2:
                continue
            models = {
                gene: {"miniprot": outcome.miniprot_model, "exonerate": outcome.exonerate_model}
                for (cluster_id, key, gene), outcome in polish_by.items()
                if cluster_id == id(cluster) and key == family.key
            }
            hmm_scores = _own_profile_scores_for(family, models, genome_fasta, genetic_code, pair_seq_cache)
            if hmm_scores is not None:
                resolved_own, own_events = resolve_idiomorph_by_hmm(
                    own, family, models, hmm_scores, min_overlap_fraction=idiomorph_overlap_fraction
                )
            else:
                resolved_own, own_events = resolve_idiomorph_by_models(
                    own, family, models, min_overlap_fraction=idiomorph_overlap_fraction
                )
            if not own_events:
                continue
            model_losers.update((id(cluster), family.key, e.loser) for e in own_events)
            by_id = dict(zip((id(h) for h in own), resolved_own))
            cluster.hits[:] = [by_id.get(id(h), h) for h in cluster.hits]
            decided = {frozenset((e.winner, e.loser)) for e in own_events}
            kept = [
                e for e in idiomorph_events_by_cluster.get(id(cluster), [])
                if frozenset((e.winner, e.loser)) not in decided
            ]
            idiomorph_events_by_cluster[id(cluster)] = kept + own_events
            resolutions_with_family.extend((family, e) for e in own_events)
            if evidence_diagnostics_path is not None:
                for event in own_events:
                    _write_idiomorph_diagnostics(
                        evidence_diagnostics_path, event, family,
                        run_id=run_id, genome_id=genome_id,
                    )

    # Decide the idiomorph on the MODELLED proteins with the family's profile-HMM
    # classifier, where the roster names one (curator's ruling 2026-09-26;
    # `detect.classifier`). Runs after the model-pair decision so it has the
    # final models of both halves of a pair. A decisive verdict also makes the
    # pair's live/superseded state agree with it; an `undetermined` verdict
    # changes no hit and is reported as such.
    classifier_verdicts: dict[tuple[int, FamilyKey], ClassifierVerdict] = {}
    contig_seq_cache: dict[str, object] = {}
    for cluster in clusters:
        for family in families:
            if not family.idiomorph_classifier:
                continue
            clf = load_classifier(family.idiomorph_classifier, family)
            gene_idiomorph = classifier_genes(family)
            # The verdict sets aside the LOSER of a resolved pair only where it
            # overlaps a scored protein of its winner (`_pair_losers_set_aside`;
            # curator's ruling 2026-10-22, narrowing 0d216c4).
            pair_events = idiomorph_events_by_cluster.get(id(cluster), ())
            # One entry per scored model: (gene, span, protein, frameshifts). The last
            # field only sets `frameshift_corrected`; it is dropped before the entries
            # reach `_pair_losers_set_aside` and the verdict.
            scored_models = []
            for (cluster_id, key, gene), outcome in polish_by.items():
                if cluster_id != id(cluster) or key != family.key or gene not in gene_idiomorph:
                    continue
                for model in (outcome.miniprot_model, outcome.exonerate_model):
                    if model is None:
                        continue
                    protein = _translate_model(
                        genome_fasta, model, genetic_code or 1, contig_seq_cache
                    )
                    if protein:
                        scored_models.append((gene, (model.contig, model.start, model.end), protein,
                                              bool(getattr(model, "frameshifts", 0))))
            set_aside = _pair_losers_set_aside([m[:3] for m in scored_models], pair_events)
            frameshift_corrected = any(m[3] for i, m in enumerate(scored_models) if i not in set_aside)
            scored_models = [m[:3] for i, m in enumerate(scored_models) if i not in set_aside]
            classifier_input = "model"
            if not scored_models:
                # No core protein was modelled: score the tblastn HSP
                # translations instead (curator's ruling 2026-09-27), rather
                # than letting an identity comparison of short hits decide.
                # Superseded hits are scored too, as before 0d216c4: a first-pass
                # winner here is itself an unmodelled fragment, which must not
                # displace anything (curator's ruling 2026-10-22). `min_margin` still applies.
                for h in cluster.hits:
                    if (h.family_key != family.key or h.gene_name not in gene_idiomorph
                            or h.method != "tblastn_genome"):
                        continue
                    span = types.SimpleNamespace(
                        contig=h.contig, start=h.start, end=h.end, strand=h.strand, exons=())
                    protein = _translate_model(
                        genome_fasta, span, genetic_code or 1, contig_seq_cache
                    )
                    if protein:
                        scored_models.append((h.gene_name, (h.contig, h.start, h.end), protein))
                classifier_input = "hsp_fragment"
            # The LOCUS verdict pools every scored protein (best score per
            # idiomorph) and names `idiomorph`.
            verdict = classify_idiomorph(
                clf, [p for _, _, p in scored_models], [g for g, _, _ in scored_models],
                classifier_input=classifier_input,
            )
            if verdict is None:
                continue
            if frameshift_corrected:
                verdict = dataclasses.replace(verdict, frameshift_corrected=True)
            classifier_verdicts[(id(cluster), family.key)] = verdict
            # Hits change PER GENE POSITION, on that position's own proteins,
            # and only at that position (as in `resolve_idiomorph_by_models`).
            # Measured on the 293-genome runs: flipping every loser hit in the
            # cluster dropped 11 real calls below the fraction floor, and
            # applying the pooled verdict to a second, separate HMG gene
            # dropped 2 more. A position whose own verdict is undetermined, or
            # whose winner has no hit there to make live, is left as it is.
            own = [h for h in cluster.hits if h.family_key == family.key]
            groups: list[list] = []
            for entry in scored_models:
                c, b, e = entry[1]
                for grp in groups:
                    if any(c == c2 and min(e, e2) >= max(b, b2) for _, (c2, b2, e2), _ in grp):
                        grp.append(entry)
                        break
                else:
                    groups.append([entry])
            flipped, events = {}, []
            for grp in groups:
                pos = classify_idiomorph(clf, [p for _, _, p in grp], [g for g, _, _ in grp],
                                         classifier_input=classifier_input)
                if pos is None or pos.idiomorph == CLASSIFIER_UNDETERMINED:
                    continue
                winner = next(g for g, i in gene_idiomorph.items() if i == pos.idiomorph)
                spans = [sp for _, sp, _ in grp]

                def here(h, spans=spans):
                    return any(h.contig == c and min(h.end, e) >= max(h.start, b) for c, b, e in spans)

                at = [h for h in own if here(h)]
                if not any(h.gene_name == winner for h in at):
                    continue
                grp_losers = set()
                for h in at:
                    if h.gene_name != winner and h.gene_name in gene_idiomorph and h.superseded_by is None:
                        flipped[id(h)] = dataclasses.replace(h, superseded_by=winner)
                        grp_losers.add(h.gene_name)
                    elif h.gene_name == winner and h.superseded_by in gene_idiomorph:
                        flipped[id(h)] = dataclasses.replace(h, superseded_by=None)
                        grp_losers.add(h.superseded_by)
                for loser in sorted(grp_losers):
                    events.append(IdiomorphResolution(
                        contig=cluster.contig, winner=winner, loser=loser,
                        winner_identity=max((h.identity for h in at if h.gene_name == winner), default=0.0),
                        loser_identity=max((h.identity for h in at if h.gene_name == loser), default=0.0),
                        overlap_fraction=1.0, basis="hmm_classifier",
                        winner_model_score=pos.scores[gene_idiomorph[winner]],
                        loser_model_score=pos.scores[gene_idiomorph[loser]],
                        winner_span=(min(h.start for h in at), max(h.end for h in at)),
                        loser_span=(min(h.start for h in at), max(h.end for h in at)),
                    ))
                    model_losers.discard((id(cluster), family.key, winner))
                    model_losers.add((id(cluster), family.key, loser))
            if not flipped:
                continue  # every position already agrees with its own verdict
            cluster.hits[:] = [flipped.get(id(h), h) for h in cluster.hits]
            decided = {frozenset((e.winner, e.loser)) for e in events}
            kept = [
                e for e in idiomorph_events_by_cluster.get(id(cluster), [])
                if frozenset((e.winner, e.loser)) not in decided
            ]
            idiomorph_events_by_cluster[id(cluster)] = kept + events
            resolutions_with_family.extend((family, e) for e in events)
            if evidence_diagnostics_path is not None:
                for event in events:
                    _write_idiomorph_diagnostics(
                        evidence_diagnostics_path, event, family,
                        run_id=run_id, genome_id=genome_id,
                    )

    # Cross-contig fragment merging is OFF by default. Curator's ruling,
    # 2026-09-20, after Basidiomycota order testing found a real Cryptococcus
    # deneoformans MAT locus -- both genes matching at 100% identity --
    # reported as one merged `fragmented` call whose top-level contig/start/end
    # named a chromosome holding almost none of its own evidence (a 3-segment
    # merge over 2 chromosomes, one span 849 kb), giving idiomorph:undetermined
    # and confidence: low for a strain whose mating type was not in doubt.
    #
    # Disabled, a genuinely fragmented locus is not lost: each contig's own
    # partial evidence is still reported by the normal per-cluster loop below,
    # just as separate, honest, correctly-coordinated calls rather than one
    # call that can misname itself. The merge machinery itself is unchanged
    # and still exercised by its own tests; only the default flipped.
    fragmented_segments: dict[FamilyKey, list[GeneCluster]] = {}
    if allow_cross_contig_fragments:
        for family in families:
            segments = _fragmented_family_segments(clusters, family)
            if segments:
                fragmented_segments[family.key] = segments

    def _any_gene_unpolished(
        cluster_ids: set[int], family_key: FamilyKey,
        exclude: frozenset[str] = frozenset(),
        weak_coverage_applies: bool = True,
    ) -> bool:
        """True when ANY of this family's own genes, in these exact clusters,
        was localized but neither polishing tool could model it.

        Scoped by (cluster, family, gene): a gene left unpolished in one cluster
        must never cap the tier of an independent cluster of the same family,
        nor of another family that merely shares a gene name. Agreement
        (`polished_agree` vs `polished_disagree`) is deliberately NOT consulted
        -- both are "polished" as far as tiering is concerned.
        """
        # Where both halves of an idiomorph pair are modelled on purpose
        # (`model_idiomorph_alternatives`), the losing half is not this locus's
        # gene: its failure to model says nothing about the call.
        live_genes = None
        if families_by_key[family_key].model_idiomorph_alternatives:
            live_genes = {
                h.gene_name for c in clusters if id(c) in cluster_ids for h in c.hits
                if h.family_key == family_key and h.superseded_by is None
            }
        # A gene whose every hit here is below the family's noise floor is
        # noise, not a failed model (review finding F6, 2026-09-28).
        noise = sub_floor_genes(
            [h for c in clusters if id(c) in cluster_ids for h in c.hits],
            family_key, families_by_key[family_key].flank_carried_min_bitscore,
        )
        # `--weak-coverage-noise-policy on` (#149): a gene whose every hit covers < 30% of its reference is noise too.
        # It acts only where `weak_coverage_noise.applies` says so (a determined idiomorph and best core coverage >= 50%).
        if weak_coverage_noise_policy == weak_coverage_noise.POLICY_ON and weak_coverage_applies:
            noise = noise | weak_coverage_noise.low_coverage_genes(
                [h for c in clusters if id(c) in cluster_ids for h in c.hits], family_key)
        return any(
            outcome.status == STATUS_UNPOLISHED
            for (cluster_id, key, gene_name), outcome in polish_by.items()
            if key == family_key and cluster_id in cluster_ids
            and (live_genes is None or gene_name in live_genes)
            # A weak, clearly separated cross-hit to the other allele's gene
            # (`tiering.allele_absent_genes_to_ignore`) is not this call's
            # gene either.
            and gene_name not in exclude
            and gene_name not in noise
        )

    def _modelled_gene_count(
        member_clusters: list[GeneCluster], family_key: FamilyKey
    ) -> int:
        return len(_modelled_gene_names(member_clusters, family_key, polish_by, model_losers))

    core_profile_cache: dict = {}

    def _partial_core_decision(family, member_clusters, evidence, vote):
        """`partial_core.evaluate` on this result's own evidence and models."""
        optional = {g["name"] for g in family.genes if g.get("optional", False)}
        core = {g: i for g, i in classifier_genes(family).items() if g not in optional}
        modelled = (STATUS_AGREE, STATUS_DISAGREE, STATUS_SINGLE)
        stats = []
        for e in evidence:
            if e.gene_name not in core or e.lost_to or e.status not in modelled:
                continue
            length = contig_lengths.get(e.contig)
            edge = min(e.start - 1, length - e.end) if length else None
            stats.append(partial_core.CoreStat(e.gene_name, core[e.gene_name], e.coverage, e.bitscore, edge))

        def profile_scores(genes):
            try:
                if family.key not in core_profile_cache:
                    core_profile_cache[family.key] = partial_core.load_core_profiles(db_root, family)
                clf = core_profile_cache[family.key]
                if clf is None:
                    return None
                proteins: dict[str, list[str]] = {}
                for gene in genes:
                    for c in member_clusters:
                        outcome = polish_by.get((id(c), family.key, gene))
                        for model in ((outcome.miniprot_model, outcome.exonerate_model) if outcome else ()):
                            if model is not None:
                                proteins.setdefault(gene, []).append(_translate_model(
                                    genome_fasta, model, genetic_code or 1, contig_seq_cache))
                return own_profile_scores(clf, {g: core[g] for g in genes}, proteins)
            except Exception as exc:  # noqa: BLE001 - profiles confirm; they must not crash a run
                logger.warning("partial-core profile scoring failed (%s: %s); treated as unavailable",
                               type(exc).__name__, exc)
                return None

        companions = family.idiomorph_companions
        wanted = {g for genes in companions.values() for g in genes}
        companion_stats = [
            partial_core.CoreStat(e.gene_name, "", e.coverage, e.bitscore, None)
            for e in evidence if e.gene_name in wanted and not e.lost_to and e.status in modelled
        ]
        return partial_core.evaluate(vote, stats, profile_scores, companions=companions,
                                     companion_stats=companion_stats)

    def _alpha_box_decision(family, called, evidence):
        """`alpha_box_vote.decide` on this result's own models and window: the note of a changed call, or None."""
        try:
            if family.key not in core_profile_cache:
                core_profile_cache[family.key] = partial_core.load_core_profiles(db_root, family)
            clf = core_profile_cache[family.key]
            if clf is None:
                return None
            return alpha_box_vote.note_for_evidence(
                called, evidence, family, clf, genetic_code=genetic_code or 1,
                translate=lambda span: _translate_model(genome_fasta, span, genetic_code or 1, contig_seq_cache),
                contig_sequence=lambda contig: _contig_sequence(genome_fasta, contig, contig_seq_cache),
                direct_model=lambda gene, window: polish_with_miniprot(
                    genome_fasta, family, gene, reference_fasta, record_families, window, genetic_code=genetic_code))
        except Exception as exc:  # noqa: BLE001 - a search that cannot run keeps the vote's call
            logger.warning("alpha-box vote check failed (%s: %s); call left as voted", type(exc).__name__, exc)
            return None

    def _homothallic_reclass(r):
        """`r` re-classed `homothallic_candidate` when `homothallic.evaluate` finds both complete genes."""
        family = families_by_key[r.family_key]
        if (r.locus_class not in (LOCUS_CLASS_MAT, LOCUS_CLASS_PARTIAL, LOCUS_CLASS_IDIOMORPH_ONLY)
                or not family.homothallic_screen):
            return r
        try:
            if family.key not in core_profile_cache:
                core_profile_cache[family.key] = partial_core.load_core_profiles(db_root, family)
            clf = core_profile_cache[family.key]
            if clf is None:
                return r
            note = homothallic.note_for_evidence(
                r.gene_evidence, family, clf,
                lambda span: _translate_model(genome_fasta, span, genetic_code or 1, contig_seq_cache),
                family.max_homothallic_separation_bp)
        except Exception as exc:  # noqa: BLE001 - a candidate label must never crash a run
            logger.warning("homothallic both_genes check failed (%s: %s); locus left as called",
                           type(exc).__name__, exc)
            return r
        if note is None:
            return r
        return _as_homothallic_candidate(r, note)

    def _confidence_cap_stats(family, called, evidence):
        """The called allele's core genes (any status, not `lost_to`) as `confidence_cap.CapStat`s."""
        pin = {g["name"]: set(g.get("present_in_idiomorphs") or ()) for g in family.genes}
        stats = []
        for e in evidence:
            if e.role != "core_MAT" or e.lost_to:
                continue
            allowed = pin.get(e.gene_name)
            if allowed and called != "undetermined" and called not in allowed:
                continue
            length = contig_lengths.get(e.contig)
            edge = min(e.start - 1, length - e.end) if length else None
            stats.append(confidence_cap.CapStat(e.gene_name, e.coverage, e.identity, e.bitscore, edge))
        return stats

    def _build(
        score: FamilyScore,
        member_clusters: list[GeneCluster],
        scores_in_context: list[FamilyScore],
        fragmented: bool,
    ) -> DetectionResult:
        family = families_by_key[score.family_key]
        ambiguous = is_ambiguous(scores_in_context, floor=ambiguity_floor)
        # The call's idiomorph and per-gene evidence are needed BEFORE the
        # tier (curator's ruling 2026-09-27): a weak, clearly separated
        # cross-hit to the other allele's gene must not cap the confidence.
        # Neither depends on the tier, so computing them first changes
        # nothing else.
        verdict = combine_verdicts([
            classifier_verdicts.get((id(c), score.family_key)) for c in member_clusters
        ])
        called_idiomorph = verdict.idiomorph if verdict is not None else assign_idiomorph(
            family, score.genes_found,
            [h for c in member_clusters for h in _own_live_hits(c, family.key)],
        )
        # The losing half of each resolved pair, from the same events that decided
        # it, so the figure can show only the winner.
        lost_to = {
            (id(c), loser): winner
            for c in member_clusters
            for loser, winner in lost_to_for_call(family, called_idiomorph, idiomorph_events_by_cluster.get(id(c), ())).items()
        }
        evidence = _gene_evidence(member_clusters, score.family_key, polish_by, lost_to=lost_to,
                                  record_lengths=record_protein_lengths)
        # A polished model with an internal stop codon is a defective gene (issue #151); a
        # frameshift is already carried on the evidence. Report-only: no tier reads either.
        evidence = _flag_internal_stops(evidence, genome_fasta, genetic_code or 1, contig_seq_cache)
        # The bitscore vote, computed once: the partial-coverage rule below reads it and
        # it is what the report carries as `idiomorph_candidates`.
        own_vote = idiomorph_candidates(
            family, score.genes_found,
            [h for c in member_clusters for h in _own_live_hits(c, family.key)],
        )
        # Partial-coverage rule (`partial_core`, off by default). Decided here,
        # before the tier and class, so every later step sees the call it makes.
        vote_note = None
        if (partial_core_policy == partial_core.POLICY_COVERAGE_PROFILE and verdict is None
                and called_idiomorph != "undetermined"):
            decision = _partial_core_decision(family, member_clusters, evidence, own_vote)
            if decision is not None:
                vote_note = decision.note
                if decision.decision == partial_core.DECISION_FLIPPED:
                    called_idiomorph = decision.idiomorph
                elif decision.decision == partial_core.DECISION_UNDETERMINED:
                    called_idiomorph = "undetermined"
        # Close vote between short fragments (`thin_vote`, off by default, #138): the call reports `undetermined`.
        if vote_note is None and called_idiomorph != "undetermined":
            note = thin_vote.decide(
                short_fragment_vote_policy, called_idiomorph, idiomorph_margin_from_vote(own_vote), len(own_vote),
                family.min_idiomorph_margin, [e.coverage for e in evidence if e.role == "core_MAT" and not e.lost_to])
            if note is not None:
                vote_note = note
                called_idiomorph = "undetermined"
        # A complete HMG-box gene and no alpha box (`alpha_box_vote`, off by default, #392): not the alpha-box idiomorph.
        if alpha_box_vote_policy == alpha_box_vote.POLICY_REQUIRE and verdict is None and called_idiomorph != "undetermined":
            note = _alpha_box_decision(family, called_idiomorph, evidence)
            if note is not None:
                if vote_note is not None:
                    note["earlier_note"] = vote_note
                vote_note, called_idiomorph = note, note["idiomorph"]
                # which half of a resolved pair is shown as lost depends on the call
                lost_to = {
                    (id(c), loser): winner
                    for c in member_clusters
                    for loser, winner in lost_to_for_call(
                        family, called_idiomorph, idiomorph_events_by_cluster.get(id(c), ())).items()
                }
                evidence = _flag_internal_stops(
                    _gene_evidence(member_clusters, score.family_key, polish_by, lost_to=lost_to, record_lengths=record_protein_lengths),
                    genome_fasta, genetic_code or 1, contig_seq_cache)
        identities: dict[str, float | None] = {}
        for e in evidence:
            if e.identity is not None:
                identities[e.gene_name] = max(e.identity, identities.get(e.gene_name) or 0.0)
            else:
                identities.setdefault(e.gene_name, None)
        # The class is decided BEFORE the tier too: a `homothallic_candidate`
        # may not have either allele ignored (curator's ruling 2026-09-27).
        # Classified BEFORE the result is built, because the class decides the
        # confidence cap: a `partial_locus` may never be `high`.
        partial_strength = is_partial_strength(
            score.fraction_found, ambiguity_floor, relaxed=False
        )
        locus_class = apply_partial_locus(
            classify_locus(member_clusters[0], family, full_length_models=full_length_models(
                polish_by, {id(c) for c in member_clusters}, score.family_key,
                record_protein_lengths,
                {g for c in member_clusters
                 for e in idiomorph_events_by_cluster.get(id(c), ())
                 for g in (e.winner, e.loser)},
            )),
            fraction_found=score.fraction_found,
            ambiguity_floor=ambiguity_floor,
            relaxed=False,
        )
        tier_ignored = allele_absent_genes_to_ignore(
            family, called_idiomorph, identities,
            _modelled_gene_names(member_clusters, score.family_key, polish_by, model_losers),
            locus_class=locus_class,
        )
        tier = assign_tier(
            score, family, member_clusters[0],
            any_gene_unpolished=_any_gene_unpolished(
                {id(c) for c in member_clusters}, score.family_key, exclude=tier_ignored,
                weak_coverage_applies=weak_coverage_noise.applies(
                    called_idiomorph, [e.coverage for e in evidence if e.role == "core_MAT"]),
            ),
            fragmented=fragmented,
            ignore_genes=tier_ignored,
        )
        rule_changed_call = vote_note is not None and vote_note["decision"] in (
            partial_core.DECISION_FLIPPED, partial_core.DECISION_UNDETERMINED, alpha_box_vote.DECISION)
        if rule_changed_call:
            tier = cap_at_medium(tier)  # a call that overrode the bitscore vote is never `high` (provisional)
        # The idiomorph calls behind this result, and the narrowest of them.
        # A thin margin does NOT withhold the call -- refusing would cost real
        # detections, and the rule is 23/23 correct on the ground-truth set
        # even at a 2.34-point separation. It caps the tier instead, so a
        # close call is visible at a glance rather than only to whoever opens
        # the diagnostics.
        own_resolutions = [
            event
            for cluster in member_clusters
            for event in idiomorph_events_by_cluster.get(id(cluster), ())
        ]
        # The margin of the call that was ACTUALLY MADE. Since the idiomorph is
        # decided by the bitscore vote rather than by overlap resolution, the
        # margin must come from the same ranking -- reporting the resolution's
        # identity margin here described a different mechanism and a different
        # quantity. Measured on Actinomucor sp. NRRL A-23671: this field read
        # 1.077 (identity) while the decision turned on a bitscore gap of 4.6.
        # Curator's ruling 2026-09-21: report the margin.
        #
        # Falls back to the resolution margin when the vote produced no ranking
        # (no idiomorph-restricted gene found), so nothing that used to be
        # reported is lost. Each resolution's own margin is unchanged and still
        # carried per event in `idiomorph_resolutions`.
        idiomorph_margin = idiomorph_margin_from_vote(own_vote)
        margin_is_resolution_gap = False
        if rule_changed_call:
            idiomorph_margin = None  # the vote's margin describes the idiomorph this rule set aside
        elif idiomorph_margin is None and own_resolutions:
            idiomorph_margin = min(e.margin for e in own_resolutions)
            margin_is_resolution_gap = True
        # Where the family has a profile-HMM classifier and a protein was
        # modelled, the classifier decides and its bit-score margin is THE
        # margin (curator's ruling 2026-09-26). Its own `min_margin` already
        # turns a close call into `undetermined`, so the identity-point
        # `min_idiomorph_margin` tier cap -- a different unit -- does not apply.
        if verdict is not None:
            own_vote = [
                {"idiomorph": k, "score": round(v, 1), "basis": "hmm_classifier"}
                for k, v in sorted(verdict.scores.items(), key=lambda kv: (-kv[1], kv[0]))
            ]
            idiomorph_margin = round(verdict.margin, 6)
        elif _thin_vote_margin_caps_tier(
            idiomorph_margin, margin_is_resolution_gap, family.min_idiomorph_margin, tier
        ):
            tier = "medium"
        # A CAAX-scan precursor satisfies the gene-count rules but cannot by
        # itself make a call `high` (curator's ruling 2026-09-27): it is a
        # motif match, not a homology model. When the call's modelled genes
        # reach the bar only through scan precursors, cap at medium.
        scan_names = {
            h.gene_name for c in member_clusters for h in c.hits
            if h.family_key == score.family_key and h.method == CAAX_METHOD
        }
        caax_dependent = False
        if scan_names:
            homology_modelled = _modelled_gene_names(
                member_clusters, score.family_key, polish_by, model_losers) - scan_names
            modelled_bar = max(min_polished_genes, MIN_POLISHED_GENES)
            if tier == "high" and len(homology_modelled) < modelled_bar:
                tier = "medium"
            caax_dependent = admitted_only_through_scan(
                set(score.genes_found), scan_names, len(homology_modelled), modelled_bar,
            )
        short_genes = short_orf_by_family.get(score.family_key, set())
        # Segments are widened to cover this result's own gene evidence, so a
        # polished or rescued gene can never fall outside the locus segment
        # that reports it.
        segments = _segments_for(member_clusters, contig_lengths, evidence)
        polished_genes = _modelled_gene_count(member_clusters, score.family_key)
        if polished_genes == 0:
            # Curator's rulings, 2026-09-22. (1) "without polishing it is low":
            # a locus whose every gene is a raw tblastn HSP that no tool could
            # model is not a medium-confidence call. Measured: 39,838 such loci
            # across the Pezizomycotina panels, mean identity 32.8%, and not
            # one of them is high-confidence today -- so nothing is demoted
            # from high by this.
            tier = "low"
            # (2) "same as 1, must have polished": `mat_locus` is the strongest
            # claim this pipeline makes, and 3,388 loci were making it on
            # entirely unpolished evidence. Demote to `partial_locus`, which is
            # already the strength class `apply_partial_locus` uses, rather
            # than inventing another. The composition classes
            # (`idiomorph_gene_only`, `flanking_gene_only`,
            # `homothallic_candidate`) are statements about WHICH genes are
            # present and are left alone, exactly as the floor-tie rule leaves
            # them.
            if locus_class == LOCUS_CLASS_MAT:
                locus_class = LOCUS_CLASS_PARTIAL
        final_confidence = cap_at_medium(tier) if partial_strength else tier
        # Confidence cap (`confidence_cap`, off by default): last, so it sees the tier every other rule
        # left. It only lowers `high`; a call the narrower caps above already put at `medium` is untouched.
        cap_note = None
        if confidence_cap_policy != confidence_cap.POLICY_OFF and final_confidence == "high":
            cap = confidence_cap.evaluate(
                final_confidence, _confidence_cap_stats(family, called_idiomorph, evidence),
                sum(1 for e in evidence if e.role in ("flanking_conserved", "flanking_variable")),
                policy=confidence_cap_policy,
            )
            if cap is not None:
                cap_note, final_confidence = cap.note, "medium"
        return DetectionResult(
            polished_genes=polished_genes,
            caax_dependent=caax_dependent,
            family_key=score.family_key,
            contig=segments[0].contig,
            start=segments[0].start,
            # A fragmented call spans more than one contig, so there is no valid
            # single (contig, start, end); the top-level coordinates name the
            # first segment and `segments` carries the rest.
            end=segments[0].end,
            # Capped on STRENGTH, not on the resulting class: a
            # `homothallic_candidate` that only tied the floor keeps its class
            # (it is a statement about which genes are present) but must not
            # keep `high` (that is a statement about how sure we are).
            confidence=final_confidence,
            confidence_cap=cap_note,
            idiomorph=called_idiomorph,
            idiomorph_candidates=own_vote,
            idiomorph_vote_note=vote_note,
            confidence_ignored_genes=sorted(tier_ignored),
            idiomorph_classifier=verdict.as_report() if verdict is not None else None,
            ambiguous_with=(
                [
                    s.family_key
                    for s in scores_in_context
                    if s.family_key != score.family_key and s.fraction_found >= ambiguity_floor
                ]
                if ambiguous
                else []
            ),
            genes_found=score.genes_found,
            genes_missing=[g for g in score.genes_missing if g not in short_genes],
            fragmented=fragmented,
            # Two reasons a gene could not be searched for, reported as one
            # list because they mean the same thing to a reader: scoring
            # already excluded the genes with no reference protein at all,
            # and `short_genes` names those whose only reference is too short
            # to localize reliably.
            genes_not_searchable=sorted(
                set(score.genes_not_searchable)
                | {g for g in score.genes_missing if g in short_genes}
            ),
            segments=segments,
            gene_evidence=evidence,
            supported_span=supported_span(member_clusters, score.family_key, segments[0].contig, evidence,
                                          segments[0].start, segments[0].end, supported_min_bitscore),
            reference_records=sorted({e.reference_record_id for e in evidence}),
            idiomorph_margin=idiomorph_margin,
            idiomorph_resolutions=own_resolutions,
            locus_class=locus_class,
            # Measured across the whole call, including every segment of a
            # fragmented one -- the span a reader sees in the report is the
            # thing being judged.
            span_exceeds_plausible_bound=span_exceeds_plausible_bound(
                min(s.start for s in segments), max(s.end for s in segments),
                family,
            ),
        )

    results: list[DetectionResult] = []
    # best (fraction, score, clusters) seen per family, for "not detected" reporting
    best_attempt: dict[FamilyKey, FamilyScore] = {}
    # Cluster ids actually reported as segments of a fragmented multi-segment
    # call, keyed per family. Only these specific clusters are suppressed from
    # the per-cluster loop below -- a family judged fragmented may still have
    # a separate, independent, above-floor cluster elsewhere in the genome
    # (e.g. a genuine second locus from gene duplication), and that cluster
    # must still go through normal per-cluster reporting rather than being
    # dropped just because it shares a family_key with the fragmented call.
    fragmented_reported_cluster_ids: dict[FamilyKey, set[int]] = {}
    #: (score, cluster, scores) for admitted clusters with a modelled gene that
    #: fell below the fraction floor -- reported as `BELOW_FRACTION_FLOOR`.
    below_floor: list[tuple] = []

    for family_key, member_clusters in fragmented_segments.items():
        merged = GeneCluster(
            member_clusters[0].contig,
            member_clusters[0].start,
            member_clusters[0].end,
            [h for c in member_clusters for h in c.hits],
        )
        scores = score_cluster(merged, families, searchable_genes=searchable_genes)
        score = next((s for s in scores if s.family_key == family_key), None)
        if score is None:
            continue
        best_attempt[family_key] = score
        if score.fraction_found < ambiguity_floor and not is_ambiguous(scores, floor=ambiguity_floor):
            continue
        results.append(_build(score, member_clusters, scores, fragmented=True))
        fragmented_reported_cluster_ids[family_key] = {id(c) for c in member_clusters}

    for cluster in clusters:
        scores = score_cluster(cluster, families, searchable_genes=searchable_genes)
        ambiguous = is_ambiguous(scores, floor=ambiguity_floor)
        for score in scores:
            if id(cluster) in fragmented_reported_cluster_ids.get(score.family_key, ()):
                continue  # this exact cluster was already reported as a segment of the fragmented call
            previous = best_attempt.get(score.family_key)
            if previous is None or score.fraction_found > previous.fraction_found:
                best_attempt[score.family_key] = score
            if (id(cluster), score.family_key) in ssg_only:
                continue  # what `off` does with it (unpolished, below the floor); see ssg_only
            if score.fraction_found < ambiguity_floor and not ambiguous:
                if _modelled_gene_names([cluster], score.family_key, polish_by, model_losers):
                    below_floor.append((score, cluster, scores))
                continue
            results.append(_build(score, [cluster], scores, fragmented=False))

    # The relaxed second pass, and ONLY when the strict pass found nothing
    # REPORTABLE anywhere in this genome. Gating on the whole genome rather
    # than per family is the curator's ruling and the conservative reading: a
    # genome with any confident call is left exactly as it was, so the relaxed
    # bar can never dilute a run that already worked.
    #
    # Curator's ruling (3), 2026-09-22: "yes require more than 1". A cluster
    # must carry at least MIN_POLISHED_GENES polished gene models to be
    # REPORTED; and (2026-09-26) a call with no modelled core gene is kept at
    # `low` only under the flank-carried rule (see `flank_carried`).
    #
    # Review finding F1 (2026-09-28, results/2026-09-28_fable_review/): these
    # withhold rules now run on the strict results BEFORE the relaxed gate, so
    # the gate sees only strict calls that survive. Before, a strict candidate
    # the bar later withheld still blocked the relaxed pass; new flank
    # references made 0-modelled noise clusters clear the strict floor and
    # silenced real relaxed loci (Rhizomucor pusillus FCH_5_7, Absidia glauca).
    # The same rules are applied to the relaxed calls afterwards.
    #
    # Nothing is destroyed: the per-candidate rows are already on disk in the
    # evidence-diagnostics stream, a family whose only calls were withheld
    # still gets a `not_detected` entry naming the reason, and the count is
    # carried on the outcome.
    flank_windows = {f.key: f.flank_carried_window_bp for f in families}
    flank_bits = {f.key: f.flank_carried_min_bitscore for f in families}

    classifier_specs = {f.key: f.idiomorph_classifier for f in families}

    def _withhold(candidates):
        """(kept, withheld, n_by_bar, n_by_flank, n_by_gate) after the bar, the
        flank rule and the MAT-gene gate (`mat_gene_gate`; curator's ruling
        2026-09-28: the classifier margin types a gene but does not tell a MAT
        gene from an HMG paralog)."""
        by_bar = [
            replace(r, withheld_reason=MODELLED_GENE_BAR)
            for r in candidates if r.polished_genes < min_polished_genes
        ]
        kept = [r for r in candidates if r.polished_genes >= min_polished_genes]
        kept, by_flank = apply_flank_carried_rule(kept, flank_windows, flank_bits)
        kept, by_gate = apply_mat_gene_gate(kept, classifier_specs)
        return kept, by_bar + by_flank + by_gate, len(by_bar), len(by_flank), len(by_gate)

    results, suppressed, suppressed_by_bar, suppressed_by_flank, suppressed_by_gate = _withhold(results)
    # The gate step withholds both MAT-gene-gate calls and paralog-class calls;
    # count them apart (recomputed from `suppressed` at the end).

    if not results and relaxed_second_pass:
        def _record_relaxed(result, cluster, score):
            # Exploration data (curator, 2026-09-26: "explore the implications"
            # of the fixed `medium`): the tier the strict path's rule WOULD give
            # this call, beside the confidence actually reported.
            if evidence_diagnostics_path is None:
                return
            family = families_by_key[score.family_key]
            _append_diagnostics_row(evidence_diagnostics_path, {
                "kind": "relaxed_call",
                "run_id": run_id,
                "genome_id": genome_id,
                "family": f"{family.key.phylum}:{family.key.locus_name}",
                "contig": result.contig, "start": result.start, "end": result.end,
                "idiomorph": result.idiomorph,
                "fraction_found": score.fraction_found,
                "genes_found": list(score.genes_found),
                "polished_genes": result.polished_genes,
                "confidence_reported": result.confidence,
                "tier_uncapped": assign_tier(
                    score, family, cluster,
                    any_gene_unpolished=_any_gene_unpolished({id(cluster)}, score.family_key),
                    fragmented=False,
                ),
            })

        relaxed = _relaxed_results(
            clusters, families,
            supported_min_bitscore=supported_min_bitscore,
            record_lengths=record_protein_lengths,
            partial_core_decide=(
                _partial_core_decision if partial_core_policy == partial_core.POLICY_COVERAGE_PROFILE else None),
            alpha_box_decide=_alpha_box_decision if alpha_box_vote_policy == alpha_box_vote.POLICY_REQUIRE else None,
            searchable_genes=searchable_genes,
            evidence_floor=evidence_floor,
            ambiguity_floor=ambiguity_floor,
            polish_by=polish_by,
            contig_lengths=contig_lengths,
            on_relaxed_call=_record_relaxed,
            model_losers=model_losers,
            classifier_verdicts=classifier_verdicts,
            genome_fasta=genome_fasta, genetic_code=genetic_code, contig_seq_cache=contig_seq_cache,
        )
        results, relaxed_withheld, relaxed_by_bar, relaxed_by_flank, relaxed_by_gate = _withhold(relaxed)
        suppressed += relaxed_withheld
        suppressed_by_bar += relaxed_by_bar
        suppressed_by_flank += relaxed_by_flank
        suppressed_by_gate += relaxed_by_gate
        if relaxed:
            logger.info(
                "strict pass found no locus; %d admitted by the relaxed pass "
                "(>=2 distinct genes incl. a core gene), capped at medium",
                len(relaxed),
            )

    if suppressed:
        logger.info(
            "withheld %d locus/loci (modelled-gene bar or flank-carried rule)",
            len(suppressed),
        )

    # Curator's ruling 2026-09-27: a locus the assembly split across contigs.
    # For a family still unreported, one MODELLED core gene >= 95% near a
    # contig end, with the family's flanks on other contigs, is reported as
    # `partial_locus` at `low` instead of being withheld. See `split_locus`.
    split_calls = _split_locus_calls(
        results, clusters, families, _build,
        searchable_genes=searchable_genes, contig_lengths=contig_lengths, skip=ssg_only,
    )
    # A split-locus call is never judged by the MAT-gene gate (it requires
    # roster flanks by construction), but a known paralog is never a MAT gene:
    # the gate step withholds only its paralog-class calls here.
    split_calls, split_paralogs = apply_mat_gene_gate(split_calls, classifier_specs)
    suppressed = suppressed + split_paralogs
    if split_calls:
        logger.info("reported %d split locus/loci (core gene alone at a contig end)",
                    len(split_calls))
        results = results + split_calls
        suppressed = [
            s for s in suppressed
            if not any(
                s.family_key == c.family_key and s.contig == c.split_locus["core_contig"]
                and s.start <= c.split_locus["core_end"] and s.end >= c.split_locus["core_start"]
                for c in split_calls
            )
        ]

    # Curator's decision 2026-10-17 (policy `on` only): a family still unreported
    # whose cluster holds one lone, modelled, near-full-length core gene at >= 85%
    # identity is reported as `idiomorph_gene_only` at `low`. After the split-locus
    # pass, so nothing already reported is touched. See `strong_single_gene`.
    if strong_single_gene_policy == ssg.POLICY_ON:
        strong_calls = _strong_single_gene_calls(
            results, clusters, families, _build,
            searchable_genes=searchable_genes, params=strong_single_gene_params, only=ssg_only,
        )
        # The MAT-gene gate applies in full: the call has no roster flank to fall
        # back on, so the classifier must have scored the modelled protein.
        strong_calls, strong_gated = apply_mat_gene_gate(strong_calls, classifier_specs)
        suppressed = suppressed + strong_gated
        if strong_calls:
            logger.info("reported %d strong single-gene locus/loci", len(strong_calls))
            results = results + strong_calls
            suppressed = [
                s for s in suppressed
                if not any(
                    s.family_key == c.family_key and s.contig == c.strong_single_gene["core_contig"]
                    and s.start <= c.strong_single_gene["core_end"]
                    and s.end >= c.strong_single_gene["core_start"]
                    for c in strong_calls
                )
            ]

    # `--homothallic-policy both_genes` (default off): re-class a reported locus whose modelled core genes include a
    # complete alpha-box and a complete HMG-box protein, confirmed by the gene-identity profiles. Last, after every
    # rule that builds or withholds a call, so it sees the final gene evidence; changes the class, the note and (curator
    # ruling 2026-10-22) reports the idiomorph as `undetermined`, keeping the vote's winner in the note.
    if homothallic_policy == homothallic.POLICY_BOTH_GENES:
        results = [_homothallic_reclass(r) for r in results]

    floor_withheld = []
    for score, cluster, scores in below_floor:
        if any(r.family_key == score.family_key and r.contig == cluster.contig
               and r.start <= cluster.end and r.end >= cluster.start for r in results):
            continue  # reported after all, e.g. by the relaxed pass
        built = _build(score, [cluster], scores, fragmented=False)
        best_identity = max((h.identity for h in cluster.hits
                             if h.family_key == score.family_key and h.identity is not None),
                            default=None)
        floor_withheld.append(replace(
            built, withheld_reason=BELOW_FRACTION_FLOOR,
            withheld_detail={"fraction_found": round(score.fraction_found, 3),
                             "floor": ambiguity_floor, "best_identity": best_identity},
        ))
        if evidence_diagnostics_path is not None:
            family = families_by_key[score.family_key]
            _append_diagnostics_row(evidence_diagnostics_path, {
                "kind": BELOW_FRACTION_FLOOR, "run_id": run_id, "genome_id": genome_id,
                "family": f"{family.key.phylum}:{family.key.locus_name}",
                "contig": cluster.contig, "start": cluster.start, "end": cluster.end,
                "fraction_found": score.fraction_found, "floor": ambiguity_floor,
                "genes_found": list(score.genes_found), "polished_genes": built.polished_genes,
                "best_identity": best_identity,
            })

    reported = {r.family_key for r in results}
    #: family -> the best withheld call for it, so `not_detected` can say that
    #: something WAS built and why it did not survive, rather than falling
    #: through to the generic below-the-floor wording.
    suppressed_best: dict[FamilyKey, DetectionResult] = {}
    for r in suppressed:
        best = suppressed_best.get(r.family_key)
        if best is None or r.polished_genes > best.polished_genes:
            suppressed_best[r.family_key] = r
    not_detected: list[NotDetectedFamily] = []
    for family in families:
        if family.key in reported:
            continue
        short_genes = short_orf_by_family.get(family.key, set())
        score = best_attempt.get(family.key)
        withheld = suppressed_best.get(family.key)
        if withheld is not None and withheld.withheld_reason == WITHHELD_MAT_GENE_GATE:
            d = withheld.withheld_detail or {}
            not_detected.append(NotDetectedFamily(
                family_key=family.key,
                reason=(
                    "best cluster's core gene was not shown to be the MAT gene: "
                    f"classifier score {d.get('best_score')} bits "
                    f"({d.get('classifier_input')}) is below {d.get('mat_gene_min_score'):g} "
                    f"or not model-based, and it has {len(d.get('supporting_flanks', []))} "
                    f"roster flank(s) modelled at >= {d.get('flank_support_min_identity'):g}% "
                    f"(needs {d.get('flank_support_min_genes')})"
                ),
                best_fraction_found=score.fraction_found if score else 0.0,
                genes_found=list(withheld.genes_found),
                genes_missing=[g for g in withheld.genes_missing if g not in short_genes],
                genes_not_searchable=sorted(short_genes),
            ))
            continue
        if withheld is not None and withheld.withheld_reason == WITHHELD_PARALOG_CLASS:
            d = withheld.withheld_detail or {}
            not_detected.append(NotDetectedFamily(
                family_key=family.key,
                reason=(
                    f"best cluster's core gene is the known non-MAT paralog "
                    f"{d.get('paralog_class')}: it scores {d.get('paralog_score')} bits on that "
                    f"paralog class against {d.get('best_mat_score')} on the best MAT class "
                    f"(margin {d.get('margin')} >= {d.get('min_margin')})"
                ),
                best_fraction_found=score.fraction_found if score else 0.0,
                genes_found=list(withheld.genes_found),
                genes_missing=[g for g in withheld.genes_missing if g not in short_genes],
                genes_not_searchable=sorted(short_genes),
            ))
            continue
        if withheld is not None and withheld.withheld_reason == WITHHELD_FLANK_CARRIED:
            not_detected.append(NotDetectedFamily(
                family_key=family.key,
                reason=(
                    "best cluster was flank-carried -- no core gene could be "
                    "modelled -- and its strongest core hit scores below "
                    f"{family.flank_carried_min_bitscore:g} bits or lies outside the flank "
                    f"span (+-{family.flank_carried_window_bp} bp)"
                ),
                best_fraction_found=score.fraction_found if score else 0.0,
                genes_found=list(withheld.genes_found),
                genes_missing=[g for g in withheld.genes_missing if g not in short_genes],
                genes_not_searchable=sorted(short_genes),
            ))
            continue
        if withheld is not None:
            modelled = (
                "none of its genes could be modelled" if withheld.polished_genes == 0
                else f"only {withheld.polished_genes} of its genes could be modelled"
            )
            not_detected.append(NotDetectedFamily(
                family_key=family.key,
                reason=(
                    f"best cluster carried {withheld.polished_genes} modelled "
                    f"gene(s), below the {min_polished_genes} required to report a "
                    f"locus; {modelled}"
                ),
                best_fraction_found=score.fraction_found if score else 0.0,
                genes_found=list(withheld.genes_found),
                genes_missing=[g for g in withheld.genes_missing if g not in short_genes],
                genes_not_searchable=sorted(short_genes),
            ))
            continue
        if score is None and reference_fasta.exists() and not searchable_genes.get(family.key):
            # Nothing to search with: every record of the family was withheld
            # (a holdout) or none is curated. "No hits" would blame the genome.
            # A MISSING file is "no information" (see searchable_genes_by_family),
            # not an empty set, so it keeps the generic wording below.
            not_detected.append(NotDetectedFamily(
                family_key=family.key,
                reason="no reference protein for this family is in the search set "
                       "(none curated, or all withheld)",
                best_fraction_found=0.0,
                genes_missing=[g["name"] for g in family.genes if g["name"] not in short_genes],
                genes_not_searchable=sorted(short_genes),
            ))
        elif score is None:
            not_detected.append(NotDetectedFamily(
                family_key=family.key,
                reason="no reference-protein hits found for this family in this genome",
                best_fraction_found=0.0,
                genes_missing=[g["name"] for g in family.genes if g["name"] not in short_genes],
                genes_not_searchable=sorted(short_genes),
            ))
        else:
            not_detected.append(NotDetectedFamily(
                family_key=family.key,
                reason=(
                    f"best cluster matched {score.fraction_found:.2f} of this family's expected "
                    f"genes, below the ambiguity floor of {ambiguity_floor:.2f}"
                ),
                best_fraction_found=score.fraction_found,
                genes_found=score.genes_found,
                genes_missing=[g for g in score.genes_missing if g not in short_genes],
                genes_not_searchable=[g for g in score.genes_missing if g in short_genes],
            ))

    # Curator's ruling 2026-09-26: a family with no call whose flank anchors an
    # N block is reported as an assembly gap at the locus, not left to read as
    # absence. Only uncalled families are checked, so no call is ever altered.
    unreported_hits = {
        family.key: [h for c in clusters for h in c.hits if h.family_key == family.key]
        for family in families if family.key not in reported
    }
    assembly_gaps = find_gaps_at_locus(
        {key: hits for key, hits in unreported_hits.items() if hits}, genome_fasta,
    )

    # Curator's ruling 2026-09-27: families of one physical locus type that
    # called the same locus are reported once (`locus_merge`). After every
    # per-family decision above, so `not_detected` and the withheld lists are
    # unaffected; before the labels below, which then see the merged call.
    # Curator's ruling 2026-09-28 (review finding F4): every call admitted only
    # through a CAAX-scan precursor is unverified.
    results = label_caax_unverified(results)
    results = merge_overlapping(
        results, {f.key: (f.merge_group, f.merge_generic, f.merge_separately) for f in families},
    )
    # Curator's decision 2026-10-29 (#188/#189): cross-family calls and the family flag, after every
    # call decision and the merge. A failed lineage lookup is an unknown lineage: nothing is flagged
    # and only the score decides a cross-call.
    if cross_family_policy != family_status.POLICY_OFF and results:
        lineage: set[int] = set()
        if taxid is not None:
            try:
                lineage = {taxid, *zygosity_lineage_resolver(taxid)}
            except Exception as exc:  # noqa: BLE001 - logged, treated as an unknown lineage
                logger.warning("lineage lookup for the cross-family rule failed: %s", exc)
        results = family_status.apply(results, families, lineage, cross_family_policy,
                                      lambda a, b: shared_flank_check(genome_fasta, a, b))

    # A Basidiomycota MAT call outside its scope that rests on STE3/PAN6/RPL39 alone is labelled unverified (`scope_label`, off by
    # default, #170). Report only; an unknown lineage is never flagged.
    if out_of_scope_label_policy != scope_label.POLICY_OFF and results:
        label_lineage: set[int] = set()
        if taxid is not None:
            try:
                label_lineage = {taxid, *zygosity_lineage_resolver(taxid)}
            except Exception as exc:  # noqa: BLE001 - logged, treated as an unknown lineage
                logger.warning("lineage lookup for the out-of-scope label failed: %s", exc)
        results = scope_label.apply(results, families, label_lineage, out_of_scope_label_policy)

    # Curator's ruling 2026-09-26: a call made by searching a family outside
    # the genome's phylum (an override route) is unverified. A failed lookup
    # is an unknown phylum, never an error that loses the calls.
    if results and routing.routing_mode in OVERRIDE_ROUTES:
        genome_phylum = None
        if taxid is not None:
            try:
                genome_phylum = phylum_name_resolver(taxid)
            except Exception as exc:  # noqa: BLE001 - logged, treated as an unknown phylum
                logger.warning("phylum lookup for the unverified label failed: %s", exc)
        results = label_verification(results, routing.routing_mode, genome_phylum)

    # Weak-fragment cap (`weak_fragment_cap`, off by default, #275): on the FINAL results, after every other stage (the relaxed
    # second pass sets its own tiers), so a note always names the tier that was actually reported and what it became.
    results = _apply_weak_fragment_cap(results, weak_fragment_cap_policy)
    # Weak-flank cap (`weak_flank_cap`, off by default, #129): also on the final results; lowers `high` to `medium` only.
    results = _apply_weak_flank_cap(results, weak_flank_cap_policy)
    # Single-region cap (`single_region_cap`, off by default, #167): Basidiomycota `high` to `medium`; tier only.
    results = _apply_single_region_cap(results, single_region_cap_policy)
    # Single-candidate identity gap reported apart from the vote margin (`margin_basis`, off by default, #145): report only.
    results = margin_basis.apply(results, idiomorph_margin_policy)

    # Curator's ruling 2026-09-26: in a taxon whose assemblies collapse MTL
    # heterozygosity, a single-idiomorph genome is of unknown zygosity.
    zygosity = genome_zygosity(
        results, taxid, load_zygosity_rules(db_root), zygosity_lineage_resolver,
    )

    # Curator's ruling 2026-09-29 (test first): a family that called both
    # idiomorphs gets a neutral statement of arrangement, evidence and every
    # possible cause. Report-level only; the contigs are read only then.
    two_idiomorphs = _two_idiomorph_statements(results, families, genome_fasta, genetic_code)

    # Curator's ruling 2026-10-01 (B9): a report-only cross-lineage class.
    results = _with_idiomorph_class(results, families)

    # Report-only receptor arrays (analysis/2026-10-06_agaricomycetes-pr-arrays.md,
    # options 1 and 2): after every call decision, so no call, tier or label can
    # depend on it.
    results, receptor_arrays = attach_array_support(
        results, families, build_receptor_arrays(families, hits))

    return DetectionOutcome(
        results=results,
        not_detected=not_detected,
        families_attempted=[f.key for f in families],
        routing_mode=routing.routing_mode,
        routing_error=routing.routing_error,
        genetic_code=genetic_code,
        genetic_code_error=genetic_code_error,
        suppressed_unpolished=suppressed_by_bar,
        suppressed_loci=suppressed + floor_withheld,
        suppressed_flank_carried=suppressed_by_flank,
        suppressed_mat_gene_gate=sum(
            r.withheld_reason == WITHHELD_MAT_GENE_GATE for r in suppressed),
        suppressed_paralog_class=sum(
            r.withheld_reason == WITHHELD_PARALOG_CLASS for r in suppressed),
        assembly_gaps_at_locus=assembly_gaps,
        zygosity=zygosity,
        two_idiomorphs=two_idiomorphs,
        receptor_arrays=receptor_arrays,
        contig_lengths=contig_lengths,
    )


def _two_idiomorph_statements(results, families, genome_fasta, genetic_code) -> list[dict]:
    """The `two_idiomorphs` statements, reading contig sequences only when needed."""
    from MATPredict.detect.assembly_gap import _contig_sequences
    from MATPredict.detect.report import _family_label
    from MATPredict.detect.two_idiomorphs import calls_from_results, two_idiomorph_statements

    enabled = {_family_label(f.key) for f in families if f.two_idiomorphs_report}
    # A family whose calls include strong single-gene loci is checked too: two
    # opposite lone genes are flagged, never resolved (curator, 2026-10-17).
    enabled |= {_family_label(r.family_key) for r in results if r.strong_single_gene}
    if not enabled:
        return []
    calls = [c for c in calls_from_results(results) if c["family"] in enabled]
    per_family: dict[str, set[str]] = {}
    for c in calls:
        if c["idiomorph"] not in (None, "", "undetermined"):
            per_family.setdefault(c["family"], set()).add(c["idiomorph"])
    if not any(len(v) >= 2 for v in per_family.values()):
        return []
    wanted = {c["contig"] for c in calls} | {
        g["contig"] for c in calls for g in c["gene_evidence"]}
    seqs = _contig_sequences(genome_fasta, wanted) if genome_fasta else {}
    return two_idiomorph_statements(calls, enabled, seqs, genetic_code=genetic_code or 1)


def not_searched_reason(routing: RoutingDecision) -> str:
    """One sentence for a `not_searched` report: why, and how to search anyway."""
    override = "use --exhaustive, or --phylum, to search it anyway"
    if routing.phylum:
        return (f"phylum {routing.phylum} has no curated MAT locus family; "
                f"not searched ({override})")
    if routing.routing_error:
        return (f"taxonomy lookup failed ({routing.routing_error}); not searched -- "
                f"re-run once the lookup succeeds, or {override}")
    return f"no taxid, or no phylum could be resolved; not searched ({override})"

