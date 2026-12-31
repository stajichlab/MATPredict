"""Gene-order figure of one called locus, as inline SVG.

Written here rather than with pyGenomeViz so the figure is vector in the PDF,
a few kB, and needs no plotting dependency in `detect`'s environment.
Colours are written as SVG presentation attributes (light theme), so engines
that ignore page CSS inside SVG (WeasyPrint) draw them; the page's CSS class
rules win over attributes and re-theme the figure on screen (dark mode).

Encoding (the page's legend shows only the keys a figure uses):
- fill = gene role; the roles differ in lightness as well as hue, so they
  survive greyscale printing: core MAT dark orange and drawn taller,
  conserved flank mid blue, variable flank white with a blue outline, other
  grey;
- outline = model status: solid (a gene model), solid dark outline with a
  thin bar under the gene (the two modelling tools disagree on the structure;
  the bar is the other tool's model), pale fill with a dashed outline (a
  search hit only, no model). A dashed outline means only that: weak evidence;
- the main figure draws what the call counts (`hide_reason`): it leaves out
  (a) a search hit with no model that the tier ignores as a weak, clearly
  separated hit to the other idiomorph's gene (`confidence_ignored_genes`, a
  curator-ruled pipeline decision), and (b) the losing half of a resolved pair
  (`lost_to`) where it overlaps the gene it lost to, on a call with a single
  idiomorph. A gene with a model is never left out by (a); nothing is left out
  by (b) on an `undetermined` call. The page names what was left out and can
  draw it (`show_all=True`, muted). Every gene stays in the gene table and the
  YAML report; the GFF3 already omits `lost_to` genes;
- arrowhead = strand; blocks joined by a line = exons and introns;
- a bracket under the axis = the reported locus; a cap or an arrow at the
  axis end = where the contig ends.
Genes and their labels are packed into lanes by their drawn width, so no
label is drawn over another.
"""
from __future__ import annotations

from html import escape

WIDTH = 960
MARGIN_X = 28
LANE_H = 36
GENE_H = 14
CORE_H = 18
LABEL_H = 16
AXIS_Y = 22
TRACK_TOP = 52
CHAR_PX = 7.0

ROLE_FILL = {"r-core": "#b8471a", "r-flank": "#2a6fb0", "r-var": "#ffffff", "r-other": "#6b7480"}
ROLE_STROKE = {"r-core": "#b8471a", "r-flank": "#2a6fb0", "r-var": "#2a6fb0", "r-other": "#6b7480"}
INK, INK_2, MUTED, LINE_2 = "#1b1f24", "#4a525c", "#5f6873", "#9aa3ad"
FONT = 'font-family="Helvetica, Arial, sans-serif"'
_ROLE_WORDS = {"core_MAT": "core MAT gene", "flanking_conserved": "conserved flank", "flanking_variable": "variable flank"}
_STATUS_WORDS = {"s-model": "gene model", "s-disagree": "the two modelling tools disagree", "s-hit": "search hit only"}


def role_class(role: str | None) -> str:
    return {"core_MAT": "r-core", "flanking_conserved": "r-flank",
            "flanking_variable": "r-var"}.get(role or "", "r-other")


def status_class(gene: dict) -> str:
    status = gene.get("status") or ""
    if status == "polished_disagree":
        return "s-disagree"
    if status.startswith("polished"):
        return "s-model"
    return "s-hit"


def _exons(gene: dict) -> list[tuple[int, int]]:
    out = [(int(e["start"]), int(e["end"])) for e in (gene.get("exons") or []) if e]
    return sorted(out) or [(int(gene["start"]), int(gene["end"]))]


def assign_lanes(extents: list[tuple[float, float]], modelled: list[bool], gap_px: float = 6.0) -> list[int]:
    """Greedy packing of pixel extents (gene body plus label); modelled genes first, so they keep lane 0."""
    order = sorted(range(len(extents)), key=lambda i: (not modelled[i], extents[i][0]))
    lane_ends: list[float] = []
    lanes = [0] * len(extents)
    for i in order:
        lo, hi = extents[i]
        for lane, end in enumerate(lane_ends):
            if lo > end + gap_px:
                lanes[i] = lane
                lane_ends[lane] = hi
                break
        else:
            lanes[i] = len(lane_ends)
            lane_ends.append(hi)
    return lanes


def _nice_step(span: int) -> int:
    for step in (100, 200, 500, 1000, 2000, 5000, 10_000, 20_000, 50_000, 100_000, 200_000, 500_000):
        if span / step <= 7:
            return step
    return 1_000_000


def _fmt_kb(bp: int, step: int) -> str:
    return f"{bp / 1000:,.0f} kb" if step >= 1000 else f"{bp / 1000:,.1f} kb"


def contig_end(segment: dict) -> tuple[str, int] | None:
    """('left'|'right', position of the contig end) from a segment's `contig_edge_distance`.

    The distance is to the nearer contig end; when it equals start - 1 the
    nearer end is the contig's first base, otherwise it lies `distance` bases
    past the segment end."""
    d = segment.get("contig_edge_distance")
    if d is None:
        return None
    if int(segment["start"]) - 1 == int(d):
        return "left", 1
    return "right", int(segment["end"]) + int(d)


NOT_COUNTED = "not_counted"
SET_ASIDE = "set_aside"


def _modelled(gene: dict) -> bool:
    return str(gene.get("status") or "").startswith("polished")


def _overlaps(a: dict, b: dict) -> bool:
    return (a.get("contig") == b.get("contig") and a.get("start") is not None and b.get("start") is not None
            and min(a["end"], b["end"]) >= max(a["start"], b["start"]))


def hide_reason(gene: dict, call: dict) -> str | None:
    """Why the main figure leaves `gene` out, or None when it is drawn.

    * `set_aside`: the gene lost an overlapping-pair resolution (`lost_to`) to a gene it overlaps, and the call has
      a single idiomorph. `lost_to` is set per gene name, so a loser elsewhere in the locus is drawn (its label says
      what it was set aside for); on an `undetermined` call both halves are drawn.
    * `not_counted`: a search hit with NO model that the tier ignores as a weak, clearly separated hit to the other
      idiomorph's gene (`confidence_ignored_genes`). A modelled gene is never hidden this way, and nothing is on a
      `homothallic_candidate` or `undetermined` call.
    Calls are unchanged; only the picture follows them."""
    winner = gene.get("lost_to")
    if winner and call.get("idiomorph") not in (None, "", "undetermined"):
        if any(g.get("gene") == winner and not g.get("lost_to") and _overlaps(gene, g)
               for g in call.get("gene_evidence") or []):
            return SET_ASIDE
    if (gene.get("gene") in set(call.get("confidence_ignored_genes") or []) and not _modelled(gene)
            and not _two_sided(call)):
        return NOT_COUNTED
    return None


def _two_sided(call: dict) -> bool:
    """A call whose figure must show both idiomorphs. The tier rule never builds an ignore list for these, but
    `pipeline.py:_as_homothallic_candidate` changes the class after the tier step and keeps the old list (75 genes on
    v0.9.0 `homothallic_candidate` calls, #381), so the figure checks the class itself."""
    return call.get("locus_class") == "homothallic_candidate" or call.get("idiomorph") in (None, "", "undetermined")


def label_text(gene: dict, call: dict) -> str:
    """The figure label: the gene name, plus why it does not count when it is drawn muted."""
    hidden, name = hide_reason(gene, call), str(gene.get("gene"))
    if hidden == NOT_COUNTED:
        return name + " (not counted)"
    if hidden == SET_ASIDE or (gene.get("lost_to") and not _two_sided(call)):
        return f"{name} (set aside for {gene['lost_to']})"
    return name


def is_drawn(gene: dict, call: dict) -> bool:
    return hide_reason(gene, call) is None


def drawn_genes(call: dict) -> list[dict]:
    """The call's gene evidence that the main figure draws (see `hide_reason`)."""
    return [g for g in (call.get("gene_evidence") or []) if is_drawn(g, call)]


def hidden_genes(call: dict, reason: str | None = None) -> list[str]:
    """Names of the genes the main figure leaves out (for one reason, or any), first-seen order, no repeats."""
    out: list[str] = []
    for g in call.get("gene_evidence") or []:
        why = hide_reason(g, call)
        if why and (reason is None or why == reason) and g.get("gene") not in out:
            out.append(str(g.get("gene")))
    return out


def is_muted(gene: dict, call: dict) -> bool:
    """Drawn muted: a gene the main figure leaves out (when the full figure shows it) or a set-aside gene it keeps.
    On a `homothallic_candidate` or `undetermined` call a `lost_to` gene is not muted: the call rests on both genes,
    and there the identity rule can name the real gene the loser (all 62 *P. tritici-repentis* MAT1-2-1, #381/#384)."""
    return bool(hide_reason(gene, call) or (gene.get("lost_to") and not _two_sided(call)))


def label_center(x0: float, x1: float, text: str) -> float:
    """Centre of a gene's label, moved inward so the whole label stays inside the figure (#381, defect 2)."""
    half = (len(text) * CHAR_PX + 4) / 2
    c = (x0 + x1) / 2
    if 2 * half >= WIDTH - 4:
        return WIDTH / 2
    return min(max(c, 2 + half), WIDTH - 2 - half)


def figure_keys(genes: list[dict], call: dict | None = None) -> set[str]:
    """Legend keys this figure uses: role classes, status classes, 'alt', and 'muted' (given the call)."""
    keys: set[str] = set()
    for g in genes:
        if call is not None and is_muted(g, call):
            keys.add("muted")
        keys.add(role_class(g.get("role")))
        sc = status_class(g)
        keys.add(sc)
        if sc == "s-disagree" and g.get("alternate_model"):
            keys.add("alt")
    return keys


def locus_svg(call: dict, contig: str, fig_id: str, label: str, show_all: bool = False) -> str:
    """SVG of the genes of `call` on `contig` (one figure per contig of a split locus). With `show_all`, the genes
    `hide_reason` leaves out are drawn too, muted, with the reason in their label."""
    genes = [g for g in (call.get("gene_evidence") or []) if (show_all or is_drawn(g, call)) and g.get("contig") == contig
             and g.get("start") is not None and g.get("end") is not None]
    segs = [s for s in (call.get("segments") or []) if s.get("contig") == contig]
    lo_bp = min([g["start"] for g in genes] + [s["start"] for s in segs] or [call["start"]])
    hi_bp = max([g["end"] for g in genes] + [s["end"] for s in segs] or [call["end"]])
    pad = max(300, int((hi_bp - lo_bp) * 0.05))
    lo, hi = max(1, lo_bp - pad), hi_bp + pad
    ends = [c for c in (contig_end(s) for s in segs) if c]
    for side, pos in ends:  # show a nearby contig end inside the window
        if side == "left" and lo - pos < pad * 3:
            lo = pos
        if side == "right" and pos - hi < pad * 3:
            hi = pos
    span = max(hi - lo, 1)
    plot_w = WIDTH - 2 * MARGIN_X

    def x(bp: float) -> float:
        return MARGIN_X + (bp - lo) / span * plot_w

    extents, modelled = [], []
    for g in genes:
        x0, x1 = x(g["start"]), x(g["end"])
        half = (len(label_text(g, call)) * CHAR_PX + 4) / 2
        c = label_center(x0, x1, label_text(g, call))
        extents.append((min(x0, c - half), max(x1, c + half)))
        modelled.append(status_class(g) != "s-hit" and is_drawn(g, call))
    lanes = assign_lanes(extents, modelled)
    n_lanes = max(lanes, default=0) + 1
    height = TRACK_TOP + n_lanes * (LANE_H + LABEL_H) - LABEL_H + 10

    ordered = sorted(genes, key=lambda g: g["start"])
    desc = (f"{label}: genes from left to right on {contig}, {lo_bp:,} to {hi_bp:,}: "
            + "; ".join(f"{g['gene']} ({_ROLE_WORDS.get(g.get('role'), 'other gene')}, "
                        f"{'minus' if g.get('strand') == '-' else 'plus'} strand)" for g in ordered) + ".")
    core = [x(g["start"]) for g in ordered if role_class(g.get("role")) == "r-core"]
    core_attr = f' data-core-x="{core[0]:.0f}"' if core else ""
    parts = [
        f'<svg class="locus-fig"{core_attr} viewBox="0 0 {WIDTH} {height}" role="img" '
        f'aria-labelledby="{fig_id}-t {fig_id}-d" preserveAspectRatio="xMinYMin meet">'
        f'<title id="{fig_id}-t">Gene order of the {escape(label)} on {escape(contig)}</title>'
        f'<desc id="{fig_id}-d">{escape(desc)}</desc>'
    ]
    # Axis with ticks.
    step = _nice_step(span)
    parts.append(f'<line class="axis" x1="{x(lo):.1f}" y1="{AXIS_Y}" x2="{x(hi):.1f}" y2="{AXIS_Y}" '
                 f'stroke="{LINE_2}" stroke-width="1.5"/>')
    t = (lo // step + 1) * step
    while t < hi:
        tx = x(t)
        parts.append(f'<line class="tick" x1="{tx:.1f}" y1="{AXIS_Y - 4}" x2="{tx:.1f}" y2="{AXIS_Y + 4}" stroke="{LINE_2}"/>')
        parts.append(f'<text class="tick-label" x="{tx:.1f}" y="{AXIS_Y - 8}" text-anchor="middle" '
                     f'fill="{MUTED}" font-size="11" {FONT}>{_fmt_kb(t, step)}</text>')
        t += step
    # Contig ends: a cap when inside the window, else an arrow with the distance.
    for side, pos in ends:
        if lo <= pos <= hi:
            cx = x(pos)
            parts.append(f'<line class="contig-end" x1="{cx:.1f}" y1="{AXIS_Y - 9}" x2="{cx:.1f}" y2="{AXIS_Y + 9}" '
                         f'stroke="{INK}" stroke-width="2.5"/>')
            anchor, dx = ("start", 5) if side == "left" else ("end", -5)
            parts.append(f'<text class="end-label" x="{cx + dx:.1f}" y="{AXIS_Y + 14}" text-anchor="{anchor}" '
                         f'fill="{INK_2}" font-size="11" {FONT}>contig end</text>')
        else:
            dist = (lo - pos) if side == "left" else (pos - hi)
            dist_txt = f"{dist / 1000:,.1f} kb" if dist >= 1000 else f"{dist:,} bp"
            if side == "left":
                parts.append(f'<text class="end-label" x="{x(lo):.1f}" y="{AXIS_Y + 14}" text-anchor="start" '
                             f'fill="{MUTED}" font-size="11" {FONT}>← {dist_txt} more to contig end</text>')
            else:
                parts.append(f'<text class="end-label" x="{x(hi):.1f}" y="{AXIS_Y + 14}" text-anchor="end" '
                             f'fill="{MUTED}" font-size="11" {FONT}>{dist_txt} more to contig end →</text>')
    # Reported locus: a neutral bracket.
    for s in segs or [{"start": call["start"], "end": call["end"]}]:
        bx0, bx1, by = x(s["start"]), x(s["end"]), AXIS_Y + 26
        parts.append(f'<path class="bracket" d="M{bx0:.1f},{by - 4} V{by} H{bx1:.1f} V{by - 4}" fill="none" '
                     f'stroke="{INK_2}" stroke-width="1"/>')
        parts.append(f'<text class="bracket-label" x="{(bx0 + bx1) / 2:.1f}" y="{by - 3}" text-anchor="middle" '
                     f'fill="{INK_2}" font-size="10" {FONT}>called locus</text>')

    for g, lane in zip(genes, lanes):
        rc, sc = role_class(g.get("role")), status_class(g)
        hidden = hide_reason(g, call)
        h = CORE_H if rc == "r-core" else GENE_H
        mid = TRACK_TOP + lane * (LANE_H + LABEL_H) + LABEL_H + CORE_H / 2
        top = mid - h / 2
        x0, x1 = x(g["start"]), x(g["end"])
        minus = g.get("strand") == "-"
        tip = min(8.0, max(3.0, (x1 - x0) * 0.3))
        fill, stroke = ROLE_FILL[rc], ROLE_STROKE[rc]
        narrow_paint = None
        muted = is_muted(g, call)
        if muted:
            # Muted, whether left out of the main figure or kept there as a set-aside gene (#381, defects 4 and 5);
            # dashed still means only "no model".
            paint = (f'fill="{MUTED}" fill-opacity="0.25" stroke="{MUTED}" stroke-width="1"'
                     + (' stroke-dasharray="2 2"' if sc == "s-hit" else ""))
        elif sc == "s-hit":
            paint = f'fill="{stroke}" fill-opacity="0.3" stroke="{stroke}" stroke-width="1.5" stroke-dasharray="3 2"'
        elif sc == "s-disagree":
            paint = f'fill="{fill}" stroke="{INK}" stroke-width="1.2"'
            # A narrow exon would be all outline and lose its role colour (#381, defect 3): role outline there.
            narrow_paint = f'fill="{fill}" stroke="{stroke}" stroke-width="1"'
        else:
            paint = f'fill="{fill}" stroke="{stroke}" stroke-width="{2 if rc == "r-var" else 1.2}"'
        tooltip = (f"{g['gene']}: {_ROLE_WORDS.get(g.get('role'), 'other gene')}, {g['start']:,}–{g['end']:,} "
                   f"({g.get('strand') or '?'}), identity {g.get('identity')}%, {_STATUS_WORDS.get(sc)}")
        if hidden:
            tooltip += "; " + ("set aside for the overlapping " + str(g["lost_to"]) if hidden == SET_ASIDE
                               else "weak hit to the other idiomorph's gene, not counted by the call")
        # The classes carry the paint on screen: the page's CSS overrides presentation attributes (#381 acceptance
        # check), so `muted` and `narrow` have CSS rules in report/html.py; the attributes serve standalone SVG.
        parts.append(f'<g class="gene {rc} {sc}{" hidden-gene" if hidden else ""}{" muted" if muted else ""}">'
                     f'<title>{escape(tooltip)}</title>')
        parts.append(f'<line class="intron" x1="{x0:.1f}" y1="{mid:.1f}" x2="{x1:.1f}" y2="{mid:.1f}" '
                     f'stroke="{INK_2}" stroke-width="1"/>')
        exons = _exons(g)
        whole = paint
        for i, (es, ee) in enumerate(exons):
            ex0, ex1 = x(es), x(ee)
            narrow = bool(narrow_paint) and ex1 - ex0 < 6
            paint = narrow_paint if narrow else whole
            ecls = "exon narrow" if narrow else "exon"
            is_tip = (i == 0 and minus) or (i == len(exons) - 1 and not minus)
            if is_tip and ex1 - ex0 > 1.5:
                tl = min(tip, ex1 - ex0)
                if minus:
                    pts = [(ex0, mid), (ex0 + tl, top), (ex1, top), (ex1, top + h), (ex0 + tl, top + h)]
                else:
                    pts = [(ex0, top), (ex1 - tl, top), (ex1, mid), (ex1 - tl, top + h), (ex0, top + h)]
                parts.append(f'<polygon class="{ecls}" points="' + " ".join(f"{a:.1f},{b:.1f}" for a, b in pts)
                             + f'" {paint}/>')
            else:
                parts.append(f'<rect class="{ecls}" x="{ex0:.1f}" y="{top:.1f}" width="{max(1.5, ex1 - ex0):.1f}" '
                             f'height="{h}" {paint}/>')
        paint = whole
        lx, anchor = label_center(x0, x1, label_text(g, call)), "middle"
        style = (f'fill="{INK_2}" font-style="italic"' if sc == "s-hit"
                 else f'fill="{INK}" font-weight="{700 if rc == "r-core" else 600}"')
        label = escape(label_text(g, call))
        if muted:
            style = f'fill="{MUTED}" font-weight="400"'
        parts.append(f'<text class="gene-label" x="{lx:.1f}" y="{top - 4:.1f}" text-anchor="{anchor}" '
                     f'font-size="12" {FONT} {style}>{label}</text>')
        alt = g.get("alternate_model")
        if sc == "s-disagree" and alt and alt.get("contig") == contig:
            ay = top + h + 3
            for e in (alt.get("exons") or [{"start": alt["start"], "end": alt["end"]}]):
                parts.append(f'<rect class="alt" x="{x(e["start"]):.1f}" y="{ay:.1f}" '
                             f'width="{max(1.0, x(e["end"]) - x(e["start"])):.1f}" height="3" fill="{INK_2}" opacity="0.75"/>')
        parts.append("</g>")
    parts.append("</svg>")
    return "".join(parts)
