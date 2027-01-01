# `--alpha-box-vote-policy require`: a complete MAT1-2-1 with no alpha box is not MAT1-1 (#392)

Date 2026-12-31. Opt-in, off by default, in no preset.

## The rule
A locus voted MAT1-1 is reported MAT1-2 when it holds a complete MAT1-2-1 (190 aa or more, 120 bits or more on the HMG-box profile) and no alpha box is found by any of three searches: its gene models, its open reading frames in six frames, and a direct miniprot search. The last two cover the locus and 5 kb each side. A score of 25 bits on the alpha-box profile from any search keeps the MAT1-1 call. The new call is `medium` at most, and the old vote is kept in `idiomorph_vote_note`.

A MAT1-1 locus with no complete MAT1-2-1 is never touched.

## Results
| Genomes | Number | `main` against this branch, option off | Calls changed with the option on |
|---|---:|---|---:|
| Ascomycota panel | 300 | identical | 0 |
| Basidiomycota panel | 120 | identical | 0 |
| Mucoromycotina panel | 90 | identical | 0 |
| FungiDB | 313 | identical | 0 |
| Other genomes with a MAT1-1 call and an HMG model of 115 bits or more in the v0.9.0 run | 359 | identical | 23 |

"Identical" covers the whole report except the `run` block (lists of gene names compared as sets) and the GFF3 features. No run failed.

### The 23 changed calls
Coordinates and locus class are unchanged in all 23. Two go from `high` to `medium`.

| Genome | Species | Old call | New call | Gene that won the old vote (bits) | MAT1-2-1 (aa, HMG bits) | Best alpha-box score |
|---|---|---|---|---|---|---:|
| GCA_002572885.1 | *Blastomyces parvus* | MAT1-1, medium | MAT1-2, medium | MAT1-1-4 (153) | 213, 249 | 14.6 |
| GCA_001014755.1 | *Blastomyces silverae* | MAT1-1, medium | MAT1-2, medium | MAT1-1-4 (153) | 213, 249 | 14.4 |
| GCA_003795275.1 | *Cytospora chrysosperma* | MAT1-1, medium | MAT1-2, medium | MAT1-1-2 (519) | 297, 222 | 11.4 |
| GCA_023079475.1 | *Cytospora mali* | MAT1-1, medium | MAT1-2, medium | MAT1-1-2 (368) | 297, 232 | 11.6 |
| GCA_016508685.1 | *Cytospora piceae* | MAT1-1, medium | MAT1-2, medium | MAT1-1-2 (310) | 297, 213 | 10.1 |
| GCA_023375665.1 | *Cytospora piceae* | MAT1-1, medium | MAT1-2, medium | MAT1-1-2 (310) | 297, 212 | 10.1 |
| GCA_023375675.1 | *Cytospora piceicola* | MAT1-1, medium | MAT1-2, medium | MAT1-1-2 (308) | 297, 208 | 10.2 |
| GCA_001513895.1 | *Graphilbum fragrans* | MAT1-1, medium | MAT1-2, medium | MAT1-1-1 (177) | 230, 157 | 7.8 |
| GCA_000313325.1 | *Histoplasma capsulatum* | MAT1-1, medium | MAT1-2, medium | MAT1-1-4 (142) | 213, 247 | 10.8 |
| GCF_000143105.1 | *Leptographium clavigerum* | MAT1-1, high | MAT1-2, medium | MAT1-1-1 (242) | 225, 145 | 12.7 |
| GCA_059058375.1 | *Leptographium truncatum* | MAT1-1, high | MAT1-2, medium | MAT1-1-1 (235) | 221, 143 | 10.5 |
| GCA_051943555.1 | *Microsporum audouinii* | MAT1-1, medium | MAT1-2, medium | MAT1-1-4 (142) | 318, 235 | 7.3 |
| GCA_054126585.1 | *Microsporum audouinii* | MAT1-1, medium | MAT1-2, medium | MAT1-1-4 (142) | 318, 232 | 5.5 |
| GCA_054126515.1 | *Microsporum audouinii* | MAT1-1, medium | MAT1-2, medium | MAT1-1-4 (142) | 318, 235 | 7.3 |
| GCA_051943575.1 | *Microsporum audouinii* | MAT1-1, medium | MAT1-2, medium | MAT1-1-4 (142) | 318, 235 | 7.3 |
| GCA_022344085.1 | *Microsporum audouinii* | MAT1-1, medium | MAT1-2, medium | MAT1-1-4 (142) | 318, 235 | 7.3 |
| GCA_054126505.1 | *Microsporum audouinii* | MAT1-1, medium | MAT1-2, medium | MAT1-1-4 (142) | 318, 235 | 7.3 |
| GCA_051943415.2 | *Microsporum ferrugineum* | MAT1-1, medium | MAT1-2, medium | MAT1-1-4 (144) | 318, 233 | 5.5 |
| GCA_054126625.1 | *Microsporum ferrugineum* | MAT1-1, medium | MAT1-2, medium | MAT1-1-4 (144) | 318, 233 | 5.5 |
| GCA_054126565.1 | *Microsporum ferrugineum* | MAT1-1, medium | MAT1-2, medium | MAT1-1-4 (144) | 318, 233 | 5.5 |
| GCA_030015455.1 | *Microsporum ferrugineum* | MAT1-1, medium | MAT1-2, medium | MAT1-1-4 (144) | 318, 233 | 5.5 |
| GCA_051943445.2 | *Microsporum ferrugineum* | MAT1-1, medium | MAT1-2, medium | MAT1-1-4 (142) | 318, 233 | 5.5 |
| GCA_056247895.1 | *Paracoccidioides sp. americana* | MAT1-1, medium | MAT1-2, medium | MAT1-1-4 (120) | 210, 230 | 11.7 |

- **Supported by a publication (12):** the 11 *Microsporum* genomes (both species are reported only as MAT1-2, [doi](https://doi.org/10.1007/s11046-019-00390-3)) and GCF_000143105.1, *Grosmannia clavigera* kw1407, the strain described as MAT1-2 ([doi](https://doi.org/10.1534/g3.112.004986)).
- **Match a published MAT1-2 gene layout, strain not typed (5):** *Cytospora* ([doi](https://doi.org/10.1534/g3.116.037853)).
- **No publication checked for the species (6):** *Blastomyces* 2, *Histoplasma* 1, *Paracoccidioides* 1, *Graphilbum* 1, *Leptographium truncatum* 1. The gene evidence is the same.

### Loci the rule leaves alone
Ten of the 33 MAT1-1 loci with a complete MAT1-2-1 keep their call, because an alpha box was found. One is *Peltula* (GCA_026054615.1), which #392 listed as having none: two neighbouring open reading frames score 40 and 39 bits, as an alpha box split by an intron would.

### Is 25 bits a safe threshold?
- 278 `high` MAT1-1 loci with a modelled alpha box, one per genus: the open-reading-frame search alone scores 60 bits or more on every one.
- The 23 changed loci score 14.6 or less.

## Limits
- The option was not run on all 19,343 Ascomycota genomes. The 359 were chosen from the v0.9.0 gene models, so a genome whose models differ now could be missed.
- The 278 loci were picked because their alpha box was already modelled. A very divergent alpha box could still score under 25 bits.
- An alpha box on another contig, or beyond 5 kb, is not seen.
- Run time was not compared.

Runs: commits `fb5bce3` (`main`) and `5a85200` (branch), `--preset v0.9.1 --withheld-detail-policy on`, Slurm job 34019733. Threshold check: job 34019701. Data and scripts (HPCC): `results/2026-12-31_alpha_box_vote_392/`.
