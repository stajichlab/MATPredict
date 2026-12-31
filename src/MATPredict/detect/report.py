"""GFF3 and validation-style YAML report writers for detection results.

Both writers consume a `DetectionOutcome` so that families which were
attempted but fell short of the ambiguity floor are reported as "not
detected" with a reason, rather than silently omitted (spec section 3).

The GFF3 follows `db/gff_export.write_gff3`'s conventions so predictions and
curated records are directly comparable: 1-based fully-closed coordinates, a
`##sequence-region` line per segment, and one `gene` feature per detected
gene carrying `Name`, `role` and `present`.
"""
from __future__ import annotations

import logging
from pathlib import Path

import yaml
from Bio import SeqIO
from Bio.Seq import Seq

from MATPredict.detect.benchmark import (
    _open_fasta_text,
    translate_gene_from_contig_sequence,
)
from MATPredict.detect.idiomorph import LOCUS_CLASS_HOMOTHALLIC
from MATPredict.detect.resolution_flags import resolution_flags
from MATPredict.detect.pipeline import DetectionOutcome, DetectionResult
from MATPredict.detect.receptor_arrays import RECEPTOR_ARRAYS_NOTE
from MATPredict.detect.scoring import count_distinct_intervals

logger = logging.getLogger(__name__)

# Standard FASTA sequence-line width, matching what the rest of this project
# writes (see `db/gff_export.py`).
_FASTA_LINE_WIDTH = 60


def _family_label(key) -> str:
    return f"{key.phylum}:{key.locus_name}"


def _locus_id(result: DetectionResult, index: int) -> str:
    return f"{result.family_key.phylum}_{result.family_key.locus_name}_{index}"


def _written_to_gff3(r: DetectionResult, e) -> bool:
    """Is this gene written as a GFF3 feature?

    The losing half of a resolved pair (`lost_to`) is recorded in the YAML only. The exception is a gene MODEL on a
    `homothallic_candidate` call: that class is set after the pair was resolved and rests on both idiomorphs' genes, so
    the model is written and marked `lost_to=<winner>` (#384; 508 of 615 modelled MAT1-2-1 on v0.9.0 candidates). A losing
    search hit with no model stays out: it lies on the winner and adds no gene."""
    if not getattr(e, "lost_to", None):
        return True
    return r.locus_class == LOCUS_CLASS_HOMOTHALLIC and str(e.status).startswith("polished")


def write_detection_gff3(
    outcome: DetectionOutcome, out_path: Path, genome_fasta: Path | None = None,
) -> None:
    """Write one locus-region feature plus one gene feature per detected gene.

    When `genome_fasta` is given (the rollout genome's own FASTA, already on
    local disk at detection time -- no network fetch needed), two additions
    are made, both purely additive so a caller that omits `genome_fasta`
    (the default) gets byte-identical output to before this parameter
    existed:

    * A companion FASTA is written at `out_path.with_suffix(".fasta")`,
      using the SAME contig/seqid names the GFF3 itself uses, so clinker's
      GFF3+FASTA input convention (same base filename) is satisfied. Each
      contig referenced anywhere in this outcome gets one FASTA record
      holding its REAL, full sequence sliced directly out of `genome_fasta`
      -- never a placeholder -- so the GFF3's own absolute contig
      coordinates line up against it exactly as written, wrapped at the
      standard 60 columns. A contig the GFF3 references but `genome_fasta`
      doesn't contain (e.g. a report/genome contig-name mismatch) is logged
      and simply omitted from the companion FASTA -- never fabricated.
    * Each gene feature gains a sibling `CDS` feature (same coordinates,
      `Parent` pointing at the `gene` feature's own ID) carrying a
      `translation=` attribute, re-derived via `benchmark.py`'s
      `translate_gene_from_contig_sequence` -- reused directly rather than
      re-implemented here, since it splices `GeneEvidence.exons` (when
      present) via `_splice_transcript` with the minus-strand exon-order
      handling already tested there. A gene whose sequence can't be
      extracted (same contig-mismatch case, or any other extraction
      failure) simply gets no `CDS` feature -- logged, never crashing the
      rest of the write.

    When `genome_fasta` is given it is opened and parsed EXACTLY ONCE, up
    front, into an in-memory `{contig: Seq}` map covering every contig this
    outcome references (locus/segment contigs plus every gene-evidence
    contig); both additions above read from that map. The earlier shape
    called `benchmark._extract_translated_gene(genome_fasta, ...)` per gene
    -- each call re-opening and re-parsing the WHOLE genome -- and then
    parsed the genome once more for the companion FASTA, i.e. N+1 full
    parses of a tens-of-MB file for one locus. A genome FASTA that cannot be
    opened at all is logged once and yields neither CDS features nor a
    companion FASTA, instead of raising out of the gene loop and losing the
    GFF3 entirely.

    Genes the family expects but which were not found are emitted with
    `present=false` at the locus region's own coordinates (they have no
    coordinates of their own), mirroring sub-project 1's `present` semantics
    so an absence is explicit rather than an empty space. Genes classified
    "not searchable by this method" (short-ORF case) carry
    `not_searchable=true` so an absence caused by a tool limitation is never
    read as a curated negative.

    A fragmented locus's segments can land on different contigs. GFF3's
    Parent/child model assumes a child feature's parent is declared on the
    SAME seqid, so one shared `MAT_locus` feature spanning two contigs would
    make a second-contig gene's `Parent` point at a feature GFF3 tooling
    would consider undeclared on that seqid. Rather than the larger
    redesign of a true spec-correct multi-contig feature model, each segment
    gets its OWN `MAT_locus` feature (scoped to its own contig, `ID=
    <locus>.seg<N>` when there is more than one segment), and every gene
    feature's `Parent` points at whichever segment shares its contig -- so
    every Parent reference is same-contig and valid. A shared
    `locus_group=<locus_id>` attribute on each segment's feature keeps the
    multi-segment grouping visible without a cross-contig Parent claim.

    `##sequence-region` pragmas are collected across the WHOLE outcome
    first and deduplicated per contig (widened to the min start/max end
    seen for that contig across all results), so two separate
    `DetectionResult`s that happen to reference the same contig do not each
    emit their own, duplicate pragma for it.
    """
    contig_extent: dict[str, tuple[int, int]] = {}
    for r in outcome.results:
        segments = r.segments or [None]
        for segment in segments:
            contig = segment.contig if segment else r.contig
            start = segment.start if segment else r.start
            end = segment.end if segment else r.end
            if contig in contig_extent:
                prev_start, prev_end = contig_extent[contig]
                contig_extent[contig] = (min(prev_start, start), max(prev_end, end))
            else:
                contig_extent[contig] = (start, end)

    contig_sequences: dict[str, Seq] = {}
    if genome_fasta is not None:
        # Read the genome ONCE, here, before any line is built. Both the CDS
        # features and the companion FASTA need real contig sequence, and
        # every one of them comes from this same small set of contigs, so a
        # single pass serves all of them. The previous shape called
        # `_extract_translated_gene(genome_fasta, ...)` inside the per-gene
        # loop -- a full open+parse of the whole genome per gene -- and then
        # opened it once more for the companion FASTA; on a real fungal
        # genome that is tens of MB re-read per gene for no benefit.
        # Gene-evidence contigs are unioned in with the locus-region contigs
        # because a gene's own contig is not guaranteed to appear in
        # `contig_extent` (which is built from locus/segment coordinates), and
        # dropping it here would silently lose that gene's CDS feature.
        wanted = set(contig_extent)
        for r in outcome.results:
            for evidence in r.gene_evidence:
                wanted.add(evidence.contig)
        try:
            with _open_fasta_text(genome_fasta) as handle:
                for record in SeqIO.parse(handle, "fasta"):
                    if record.id in wanted:
                        # The Biopython `Seq` is kept, not `str(record.seq)`:
                        # minus-strand extraction needs `reverse_complement()`,
                        # and converting per gene would copy a whole contig
                        # each time.
                        contig_sequences[record.id] = record.seq
        except OSError:
            logger.warning(
                "write_detection_gff3: could not open genome FASTA %s -- writing the "
                "GFF3 without CDS features and without a companion FASTA", genome_fasta,
            )
            contig_sequences = {}

    lines = ["##gff-version 3"]
    for contig, (start, end) in contig_extent.items():
        lines.append(f"##sequence-region {contig} {start} {end}")

    for index, r in enumerate(outcome.results):
        segments = r.segments or [None]
        multi_segment = len(segments) > 1
        locus_id = _locus_id(r, index)
        # Per-contig id for each segment's own MAT_locus feature, so every
        # gene's Parent can point at a feature declared on its own contig.
        segment_ids: dict[str, str] = {}

        for seg_index, segment in enumerate(segments):
            contig = segment.contig if segment else r.contig
            start = segment.start if segment else r.start
            end = segment.end if segment else r.end
            seg_id = f"{locus_id}.seg{seg_index + 1}" if multi_segment else locus_id
            segment_ids[contig] = seg_id

            attrs = (
                f"ID={seg_id};family={_family_label(r.family_key)};confidence={r.confidence}"
                f";idiomorph={r.idiomorph};fragmented={str(r.fragmented).lower()}"
            )
            if multi_segment:
                attrs += f";locus_group={locus_id}"
            core = core_span(r)
            if core is not None and contig == r.contig:
                attrs += f";core_start={core['start']};core_end={core['end']};beyond_core_bp={core['beyond_core_bp']}"
            sup = r.supported_span
            if sup is not None and contig == r.contig:
                attrs += f";supported_start={sup['start']};supported_end={sup['end']};beyond_supported_bp={sup['beyond_supported_bp']}"
            if r.ambiguous_with:
                attrs += ";ambiguous_with=" + ",".join(_family_label(k) for k in r.ambiguous_with)
            if r.reference_records:
                attrs += ";reference_records=" + ",".join(r.reference_records)
            if getattr(r, "family_status", None):
                attrs += ";family_status=" + r.family_status["status"]
            if getattr(r, "cassette", None):
                attrs += ";cassette=" + r.cassette["idiomorph"] + "_cassette"
            if getattr(r, "cross_call", None):
                attrs += ";cross_call=" + ",".join(c["family"] for c in r.cross_call)
            if getattr(r, "family_ambiguous", None):
                attrs += ";family_ambiguous=" + "|".join(f"{f}:{v}" for f, v in r.family_ambiguous["identities"].items())
            lines.append("\t".join([
                contig, "MATPredict", "MAT_locus", str(start), str(end), ".", ".", ".", attrs,
            ]))

        primary_id = segment_ids.get(r.contig, locus_id)

        shown_genes = [e for e in r.gene_evidence if _written_to_gff3(r, e)]
        for gene_index, evidence in enumerate(shown_genes):
            parent_id = segment_ids.get(evidence.contig, primary_id)
            gene_attrs = (
                f"ID={locus_id}.gene{gene_index};Parent={parent_id};Name={evidence.gene_name}"
                f";role={evidence.role};present=true;identity={evidence.identity}"
                f";reference_record={evidence.reference_record_id};method={evidence.method}"
                f";status={evidence.status}"
            )
            if evidence.coverage is not None:
                gene_attrs += f";coverage={evidence.coverage}"
            if evidence.alternate_model is not None:
                alt = evidence.alternate_model
                gene_attrs += (
                    f";alt_method={alt['method']};alt_contig={alt['contig']}"
                    f";alt_start={alt['start']};alt_end={alt['end']};alt_identity={alt['identity']}"
                )
            if getattr(evidence, "lost_to", None):
                gene_attrs += f";lost_to={evidence.lost_to}"
            gene_id = f"{locus_id}.gene{gene_index}"
            lines.append("\t".join([
                evidence.contig, "MATPredict", "gene", str(evidence.start), str(evidence.end),
                ".", evidence.strand or ".", ".", gene_attrs,
            ]))

            if genome_fasta is not None:
                exons = list(evidence.exons) if evidence.exons else None
                contig_sequence = contig_sequences.get(evidence.contig)
                protein = None
                if contig_sequence is not None:
                    protein = translate_gene_from_contig_sequence(
                        contig_sequence, evidence.start, evidence.end,
                        evidence.strand, exons,
                    )
                if protein:
                    cds_attrs = f"ID={locus_id}.cds{gene_index};Parent={gene_id};translation={protein}"
                    lines.append("\t".join([
                        evidence.contig, "MATPredict", "CDS", str(evidence.start), str(evidence.end),
                        ".", evidence.strand or ".", ".", cds_attrs,
                    ]))
                else:
                    logger.warning(
                        "write_detection_gff3: could not extract/translate gene %r on "
                        "contig %r from genome FASTA %s (contig not found, or extraction "
                        "failed) -- omitting its CDS feature",
                        evidence.gene_name, evidence.contig, genome_fasta,
                    )

        absent_index = len(r.gene_evidence)
        for gene_name in r.genes_missing:
            lines.append("\t".join([
                r.contig, "MATPredict", "gene", str(r.start), str(r.end), ".", ".", ".",
                f"ID={locus_id}.gene{absent_index};Parent={primary_id};Name={gene_name};present=false",
            ]))
            absent_index += 1
        for gene_name in r.genes_not_searchable:
            lines.append("\t".join([
                r.contig, "MATPredict", "gene", str(r.start), str(r.end), ".", ".", ".",
                f"ID={locus_id}.gene{absent_index};Parent={primary_id};Name={gene_name}"
                f";present=false;not_searchable=true",
            ]))
            absent_index += 1

    out_path.write_text("\n".join(lines) + "\n")

    if genome_fasta is not None:
        needed_contigs = set(contig_extent)
        missing_contigs = needed_contigs - contig_sequences.keys()
        for contig in sorted(missing_contigs):
            logger.warning(
                "write_detection_gff3: contig %r referenced in detection results not "
                "found in genome FASTA %s -- omitting it from the companion FASTA",
                contig, genome_fasta,
            )

        present = [c for c in contig_extent if c in contig_sequences]
        if present:
            fasta_lines = []
            for contig in present:
                fasta_lines.append(f">{contig}")
                sequence = str(contig_sequences[contig])
                # Standard 60-column FASTA wrapping. A real fungal contig is
                # megabases long; one unwrapped line makes the file unusable
                # in a pager and is mishandled by some downstream parsers.
                for offset in range(0, len(sequence), _FASTA_LINE_WIDTH):
                    fasta_lines.append(sequence[offset:offset + _FASTA_LINE_WIDTH])
            out_path.with_suffix(".fasta").write_text("\n".join(fasta_lines) + "\n")


def defective_genes(result) -> list[str]:
    """Names of the genes whose polished model is defective (a frameshift or an
    internal stop codon), from the call's own evidence; the losing half of a
    resolved pair is not this locus's gene and is skipped. Sorted, de-duplicated."""
    return sorted({
        e.gene_name for e in (getattr(result, "gene_evidence", None) or [])
        if getattr(e, "defective", False) and not getattr(e, "lost_to", None)
    })


def core_span(r: DetectionResult) -> dict | None:
    """Extent of the locus's own gene models on its contig, and how far the reported span goes beyond it.

    Report only. The cluster span (`start`/`end`) is built from every hit of every family, so a weak hit from another
    family's short query can stretch it without adding a gene (analysis/2026-10-08_cinerea-b43-trace.md). This is the
    span of the genes the locus actually lists, with no threshold. None when the locus has no gene model on its contig."""
    own = [g for g in r.gene_evidence if g.contig == r.contig]
    if not own:
        return None
    start, end = min(g.start for g in own), max(g.end for g in own)
    return {"start": start, "end": end, "beyond_core_bp": (r.end - r.start + 1) - (end - start + 1)}


def _result_doc(r: DetectionResult, contig_lengths: dict | None = None) -> dict:
    flags = resolution_flags(r.gene_evidence, contig_lengths)
    return {
        "family": _family_label(r.family_key),
        "contig": r.contig,
        "start": r.start,
        "end": r.end,
        # Extent of this locus's own genes and how much of start-end lies outside it (report only).
        "core_span": core_span(r),
        # Extent of this locus's modelled genes plus its own hits at or above a bitscore floor (report only).
        "supported_span": r.supported_span,
        "confidence": r.confidence,
        # Why this call may not be a resolved locus (contig edge, partial or short core gene); report only, never changes a call.
        "resolution_flags": list(flags),
        "resolution_flag_genes": flags,
        "idiomorph": r.idiomorph,
        # Cross-lineage class (B9, 2026-10-01): MAT1-1 / MAT1-2 / unassigned,
        # or null for families with no map. Report only.
        "idiomorph_class": r.idiomorph_class,
        # Every idiomorph with evidence here, best score first. On an exact tie
        # `idiomorph` stays "undetermined" and BOTH appear here, per the
        # curator's 2026-09-21 ruling -- a tie is reported, not guessed at.
        "idiomorph_candidates": r.idiomorph_candidates,
        # `strict` or `relaxed`. Emitted for every locus, not only relaxed
        # ones, so "this was a strict call" is distinguishable from "this
        # output predates the field", and so strict-only consumers can filter.
        "detection_pass": r.detection_pass,
        # WHAT was found, as opposed to how it was admitted. An
        # `idiomorph_gene_only` call is a lone sexM or sexP with no flank: not
        # a locus, but kept on purpose as per-idiomorph HMM training material.
        # `homothallic_candidate` is both idiomorphs in one locus, the real
        # architecture of a homothallic Mucorale; its `idiomorph` is `undetermined`
        # and the vote's winner is in `homothallic_note.vote_idiomorph`.
        "locus_class": r.locus_class,
        # True on a flank-carried call kept inside the flank span: its
        # idiomorph rests on core hits no tool could model.
        "idiomorph_unmodelled": r.idiomorph_unmodelled,
        # Set when the family was searched outside the genome's phylum by an
        # override route (curator's ruling 2026-09-26; see `verification`).
        "verification": r.verification,
        # `--cross-family-policy on` (curator's decision 2026-10-29): written only when set.
        **({"family_status": r.family_status} if getattr(r, "family_status", None) else {}),
        **({"cross_call": list(r.cross_call)} if getattr(r, "cross_call", None) else {}),
        **({"cassette": r.cassette} if getattr(r, "cassette", None) else {}),
        **({"family_ambiguous": r.family_ambiguous} if getattr(r, "family_ambiguous", None) else {}),
        # Same-locus calls folded into this one (curator's ruling 2026-09-27;
        # see `locus_merge`). Empty list when unmerged.
        "merged_from": r.merged_from,
        # The subloci of a merged A or B call (curator's ruling 2026-09-28).
        "subloci": r.subloci,
        # PR calls only (`receptor_arrays`): the array this call sits in and
        # its support flag. A flag, never a gate; arrays occur for mating and
        # non-mating receptors alike. Absent for every other call.
        **(r.receptor_array if getattr(r, "receptor_array", None) else {}),
        # How many of this locus's genes a polishing tool could actually model.
        # The sharpest discriminator measured to date: across 46,647
        # lineage-routed Pezizomycotina loci, every high-confidence call had
        # two or more and no call below that bar was high-confidence. Emitted
        # on every locus so a reader can see the evidence the bar is applied
        # to, not just its verdict.
        "polished_genes": r.polished_genes,
        # Genes whose polished model is defective (a frameshift or an internal stop codon): a
        # pseudogene is a result, e.g. C. parapsilosis MTLa1 (issue #151). Absent when none, so
        # reports of intact loci are unchanged. Report-only: neither the tier nor `polished_genes`
        # reads it.
        **({"defective_genes": defective_genes(r)} if defective_genes(r) else {}),
        # How many separate places on the genome this call's evidence actually
        # occupies, grouping hits that overlap by >=50% of the shorter one.
        # A FIELD, not a gate -- emitted so a threshold can be set from data
        # rather than guessed. Measured on 334 Tremellales genomes: all 2,157
        # low-confidence calls occupy exactly one interval (median span 152 bp)
        # while every high and medium call occupies two or more. Gene count
        # cannot make that distinction, because several roster names can land
        # on one ORF.
        "distinct_intervals": count_distinct_intervals(
            [e for e in r.gene_evidence] if r.gene_evidence else []
        ),
        # Wider than this family's curated plausible span. A FLAG, never a
        # filter: the curator ruled 2026-09-20 that large MAT loci are real
        # and must still be reported. Emitted for every locus so "not
        # flagged" is distinguishable from "output predates the field".
        "span_exceeds_plausible_bound": r.span_exceeds_plausible_bound,
        # How close the idiomorph call was, and what it collapsed. Reported
        # even when the call is comfortable, so a reader never has to infer
        # from silence whether a resolution happened. `None` means none was
        # needed. Every member of every resolved pair is listed with both
        # identities and coverages: a narrow margin may mark a hybrid or a
        # novel locus rather than a mistake, and these are also the
        # observations the provisional overlap threshold will be recalibrated
        # against.
        "idiomorph_margin": r.idiomorph_margin,
        # `--idiomorph-margin-policy separate` (#145): written only when set.
        **({"idiomorph_identity_gap": r.idiomorph_identity_gap} if getattr(r, "idiomorph_identity_gap", None) is not None else {}),
        # The profile-HMM classifier's scores on the modelled core proteins,
        # when the family has one (curator's ruling 2026-09-26). When present
        # it decided `idiomorph`; `undetermined` means its margin fell below
        # the family's `min_margin`.
        "idiomorph_classifier": r.idiomorph_classifier,
        # The partial-coverage rule's reasoning (`--partial-core-policy`), written only when it
        # triggered or its contig-edge guard stopped it.
        **({"idiomorph_vote_note": r.idiomorph_vote_note} if getattr(r, "idiomorph_vote_note", None) else {}),
        # `--homothallic-policy both_genes`: the complete alpha-box and HMG-box genes behind a `homothallic_candidate`
        # that this policy set; written only then.
        **({"homothallic_note": r.homothallic_note} if getattr(r, "homothallic_note", None) else {}),
        # `--confidence-cap-policy`: written only when it lowered this call from high to medium.
        **({"confidence_cap": r.confidence_cap} if getattr(r, "confidence_cap", None) else {}),
        **({"weak_fragment_cap": r.weak_fragment_cap} if getattr(r, "weak_fragment_cap", None) else {}),
        **({"weak_flank_cap": r.weak_flank_cap} if getattr(r, "weak_flank_cap", None) else {}),
        **({"single_region_cap": r.single_region_cap} if getattr(r, "single_region_cap", None) else {}),
        # Other-allele cross-hits the confidence tier did not count (curator's
        # ruling 2026-09-27). Written only when non-empty.
        **({"confidence_ignored_genes": list(r.confidence_ignored_genes)}
           if getattr(r, "confidence_ignored_genes", None) else {}),
        **({"split_locus": r.split_locus} if getattr(r, "split_locus", None) else {}),
        # Set only by `--strong-single-gene-policy on` (curator's decision 2026-10-17): a lone,
        # modelled, near-full-length core gene; the call is `idiomorph_gene_only` at `low`.
        **({"strong_single_gene": r.strong_single_gene} if getattr(r, "strong_single_gene", None) else {}),
        "idiomorph_resolutions": [
            {
                "contig": res.contig,
                "winner": res.winner,
                "loser": res.loser,
                "winner_identity": res.winner_identity,
                "loser_identity": res.loser_identity,
                "overlap_fraction": res.overlap_fraction,
                "winner_coverage": res.winner_coverage,
                "loser_coverage": res.loser_coverage,
                "basis": res.basis,
                "winner_model_score": res.winner_model_score,
                "winner_hmm_score": res.winner_hmm_score,
                "loser_hmm_score": res.loser_hmm_score,
                "loser_model_score": res.loser_model_score,
                # Where the verdict applies; written only when known.
                **({"winner_span": list(res.winner_span)} if getattr(res, "winner_span", None) else {}),
                **({"loser_span": list(res.loser_span)} if getattr(res, "loser_span", None) else {}),
            }
            for res in r.idiomorph_resolutions
        ],
        "ambiguous_with": [_family_label(k) for k in r.ambiguous_with],
        "genes_found": r.genes_found,
        "genes_missing": r.genes_missing,
        "genes_not_searchable": r.genes_not_searchable,
        "fragmented": r.fragmented,
        "reference_records": r.reference_records,
        "segments": [
            {
                "contig": s.contig,
                "start": s.start,
                "end": s.end,
                "contig_edge_distance": s.contig_edge_distance,
            }
            for s in r.segments
        ],
        "gene_evidence": [
            {
                "gene": e.gene_name,
                "role": e.role,
                "contig": e.contig,
                "start": e.start,
                "end": e.end,
                "strand": e.strand,
                "identity": e.identity,
                "coverage": e.coverage,
                "reference_record": e.reference_record_id,
                "method": e.method,
                "status": e.status,
                "alternate_model": e.alternate_model,
                **({"frameshifts": e.frameshifts} if getattr(e, "frameshifts", 0) else {}),
                # Defective (pseudogenised) gene model: a frameshift or an internal stop codon
                # (issue #151). Absent for an intact gene, so existing reports are unchanged.
                **({"internal_stops": e.internal_stops} if getattr(e, "internal_stops", 0) else {}),
                **({"defective": True} if getattr(e, "defective", False) else {}),
                **({"lost_to": e.lost_to} if getattr(e, "lost_to", None) else {}),
                "exons": [{"start": s, "end": end} for s, end in e.exons] if e.exons else None,
                "evalue": e.evalue,
                "bitscore": e.bitscore,
                # CAAX-scan precursors only (`detect.caax`); absent otherwise,
                # so homology-gene entries are unchanged.
                **({"orf_length_aa": e.orf_length_aa, "caax_motif": e.caax_motif,
                    "orf_count": e.orf_count} if e.caax_motif is not None else {}),
            }
            for e in r.gene_evidence
        ],
    }


def _taxonomy_source() -> str:
    from MATPredict.db.local_taxonomy import source_label
    try:
        return source_label()
    except Exception as exc:  # an unreadable table must not lose the report
        return f"error reading local taxonomy table: {type(exc).__name__}: {str(exc)[:120]}"


WITHHELD_DETAIL_POLICIES = ("off", "on")
DEFAULT_WITHHELD_DETAIL_POLICY = "off"


def withheld_gene_detail(r) -> list[dict]:
    """The live genes of a withheld locus, compactly: name, role, polish status, identity, coverage and bitscore (`--withheld-detail-policy on`,
    report only). It shows which gene carried the one polished model when a locus fell under the polished-gene bar."""
    return [{"gene": e.gene_name, "role": e.role, "status": str(e.status),
             "identity": None if e.identity is None else round(e.identity, 2),
             "coverage": None if e.coverage is None else round(e.coverage, 2),
             "bitscore": None if e.bitscore is None else round(e.bitscore, 1)}
            for e in r.gene_evidence if not getattr(e, "lost_to", None)]


def write_detection_report(outcome: DetectionOutcome, out_path: Path, run: dict | None = None) -> None:
    detail = ((run or {}).get("parameters") or {}).get("withheld_detail_policy", DEFAULT_WITHHELD_DETAIL_POLICY) == "on"
    # `routing_mode` is written next to `families_attempted` because the two
    # are only meaningful together: the list says WHICH families were searched,
    # the mode says why -- and an `exhaustive` run's not-detected entries for
    # out-of-phylum families are an artefact of the fallback, not a biological
    # negative. Written unconditionally, as an explicit null when unknown, so a
    # consumer never has to distinguish "no fallback happened" from "this writer
    # predates the field". See `family_registry.RoutingDecision` for the values.
    doc = {
        "routing_mode": outcome.routing_mode,
        # Non-null means a taxonomy lookup failed and routing was WIDENED
        # because of it: this report searched more families than its taxid
        # warrants and should be re-run once the lookup succeeds.
        "routing_error": outcome.routing_error,
        "fallback_search": outcome.fallback_search,
        # Set only on a `not_searched` route (curator's ruling 2026-09-26):
        # why no family was searched, and how to search anyway.
        "not_searched_reason": outcome.not_searched_reason,
        "genetic_code": outcome.genetic_code,
        "genetic_code_error": outcome.genetic_code_error,
        # What answered taxonomy lookups: a local NCBI snapshot (with its date)
        # or NCBI E-utilities. Routing and the genetic code depend on it.
        "taxonomy_source": _taxonomy_source(),
        # Loci that were built and then withheld for carrying fewer than
        # `pipeline.MIN_POLISHED_GENES` polished gene models. Written
        # unconditionally, including as 0, so a genome that reports one locus
        # says whether six others were withheld or never existed. The
        # per-candidate detail is in the evidence-diagnostics stream.
        "suppressed_unpolished": outcome.suppressed_unpolished,
        # Flank-carried calls withheld because a core hit lay outside the
        # flank span (`flank_carried`). Also listed in `suppressed_loci`.
        "suppressed_flank_carried": outcome.suppressed_flank_carried,
        "suppressed_mat_gene_gate": outcome.suppressed_mat_gene_gate,
        # Calls whose core protein is a known non-MAT paralog class (R4).
        "suppressed_paralog_class": outcome.suppressed_paralog_class,
        # The withheld loci themselves, compactly: enough to place each one
        # against a known locus (a holdout truth span, a curated record) and to
        # see what the bar cost, without the full evidence of a reported call.
        "suppressed_loci": [
            {
                "family": _family_label(r.family_key),
                "contig": r.contig,
                "start": r.start,
                "end": r.end,
                "idiomorph": r.idiomorph,
                "polished_genes": r.polished_genes,
                "genes_found": list(r.genes_found),
                # Where this withheld locus's own genes lie, and how far its span runs beyond them (report only;
                # the same fields as on a called locus, so a span change can be judged on withheld loci too).
                "core_span": core_span(r),
                "supported_span": r.supported_span,
                "withheld_reason": r.withheld_reason,
                **({"genes": withheld_gene_detail(r)} if detail else {}),
                **(r.withheld_detail or {}),
                # The classifier verdict (or null), so a withheld locus's
                # idiomorph margin can be audited. Review finding F5,
                # 2026-09-28 (results/2026-09-28_fable_review/).
                "idiomorph_classifier": r.idiomorph_classifier,
            }
            for r in outcome.suppressed_loci
        ],
        # A flank-anchored N block where an uncalled family's locus should be
        # (curator's ruling 2026-09-26; see `assembly_gap`): the assembly never
        # resolved the locus, so the not-detected entry is not evidence of
        # absence. Written unconditionally, as [] when there is none.
        "assembly_gap_at_locus": [
            {
                "family": _family_label(g.family_key),
                "contig": g.contig,
                "start": g.start,
                "end": g.end,
                "n_bases": g.n_bases,
                "anchors": list(g.anchors),
            }
            for g in outcome.assembly_gaps_at_locus
        ],
        # Genome-level zygosity (curator's ruling 2026-09-26; see `zygosity`):
        # `unknown` when this taxon's assemblies collapse MTL heterozygosity
        # and the calls name one idiomorph. Null when no rule applies.
        "zygosity": outcome.zygosity,
        # Families that called both idiomorphs (curator's ruling 2026-09-29,
        # test first; see `two_idiomorphs`): arrangement, evidence and every
        # possible cause. Never a homothallism verdict. [] when none.
        "two_idiomorphs": outcome.two_idiomorphs,
        # Pheromone-receptor arrays (`receptor_arrays`), each listed once with
        # the number of calls in it. Report only; written unconditionally, as
        # [] when the genome has none or no family scans for receptors.
        "receptor_arrays_note": RECEPTOR_ARRAYS_NOTE,
        "receptor_arrays": [a.as_report() for a in getattr(outcome, "receptor_arrays", [])],
        "families_attempted": [_family_label(k) for k in outcome.families_attempted],
        "detected": [_result_doc(r, getattr(outcome, "contig_lengths", None)) for r in outcome.results],
        "not_detected": [
            {
                "family": _family_label(n.family_key),
                "reason": n.reason,
                "best_fraction_found": n.best_fraction_found,
                "genes_found": n.genes_found,
                "genes_missing": n.genes_missing,
                "genes_not_searchable": n.genes_not_searchable,
            }
            for n in outcome.not_detected
        ],
    }
    # `run` (detect.provenance): input, code and database identity. First, so a
    # reader sees what the report describes before what it found; absent when
    # the caller gives none (tests, older callers), never written as null.
    if run is not None:
        doc = {"run": run, **doc}
    out_path.write_text(yaml.safe_dump(doc, sort_keys=False))
