# Re-verification of the #158 fix round — independent verifier

**Reviewer:** Claude (Opus 5), the session that wrote `SCREENING_REVIEW_158.md`
**Date:** 2026-12-20
**Scope:** commits `9160aee`, `4174d11`, `fbfba8c`. Verification only; nothing outside this file was written.

---

## VERDICT: **not yet A — one blocking item (F15)**

Everything else passes. All twelve items I marked BLOCKING are done, and I re-derived
the substantive ones from the data rather than reading the fixer's reports. The paper is
one factual correction away from A; the three items after F15 are optional.

---

## 1. My review file

`git diff 1a8d8dc..HEAD -- audit/SCREENING_REVIEW_158.md` is exactly one hunk: the
absolute path on line 5 replaced by `<project>`. Nothing else in the file changed, and the
working tree matches the committed copy. The fixer's note that it was not its file to touch
is accurate, and the edit is the right one for a public release.

## 2. The twelve blocking items, walked individually

| # | Item | Verified against |
|---|---|---|
| F1 | Win8 reclassified | `TableS2a_revised.tsv`: `kind=Unplaced_contig_SRR11908123_149`, `status=NOT_ORTHOLOGOUS(20-26%_id)`, with `status_as_shipped` / `kind_as_shipped` kept as an audit trail. Absent from every panel in `audit/fixer/r3/*.faa`. Fig 1C greys the row and labels it EXCLUDED; the "PROGRESSIVE DECAY" annotation is gone. §"the *Morchella* Win8 contig is excluded" also argues the other way (k-mer ratio 7.3 vs the page's 7–10×; 37.6/31.3/31.9% vs the page's 32/39%) and still excludes it — balanced, and `r16_win8_check.out` carries those numbers. |
| F2 | ATPase ΔlnL 1004.70 withdrawn | `TableS4b_orthology_families.tsv`: four AAA+ families (1F+3M, 2F+1M, 1F+1M, 0F+1M), none with ≥2 fungal and ≥2 MRE — matches my own identity analysis exactly. "all three head genes" is gone from abstract, README and feedback; 1004.70 appears only as "superseded (paralogy)". Fig 2E is labelled "unpruned panel, as shipped … not an ortholog tree, so no AU claim". |
| F3 | Capsid ω median 0.140 withdrawn | Withdrawn in manuscript §selection, README and `ANTHROPIC_FEEDBACK.txt`, with the cap mechanism stated. |
| F4 | Two lowest ATPase ω | `0.128` no longer appears in README or feedback; the paper reports median 0.732, range 0.128–0.909, and flags that 13 of 15 pairs are cross-family. |
| F5 | Promoter *p*-values | `5.11e-4` / `1.33e-4` appear nowhere in the repo's text files; the paper says they "came from no script and are withdrawn". Replaced by fold-enrichment under orders 1, 3 and 5. Methods now say "targeted, not an unbiased, scan". Fig 3C callout rebuilt. |
| F6 | Core housekeeping hit | Both filters reported, both loci named (`mread185_000243`, `DHMRE_RS02725`, 7% coverage). `TableS1_revised.tsv` carries `*_unfiltered` columns and a `core_loci_hit_unfiltered` column. |
| F7 | Fig 3C boxes | Redrawn at the computed positions; the spurious `ORF15/Phage Region` box is gone. |
| F9 | "26 MRE genomes" | **Independently reproduced:** 14 kept / 12 excluded, 320 records, 11,141,440 bp (11.14 Mb) kept vs 450,080,842 bp (450.1 Mb) excluded. `mre_genome_manifest.tsv` matches. |
| R1 | Table S1 both filters | **Reproduces my own `a01` output to the digit:** 15/23 vs 0/125, p 3.73e-15; unfiltered 1/125, p 5.63e-14; 8/28 vs 0/106, p 1.49e-6; unfiltered 1/106, p 1.15e-5. |
| R3 | Orthology-pruned AU | See §3. |
| R4 | MRE filter + motif rerun | **Independently reproduced:** scanning only the 14 kept assemblies, the 12-mer occurs **9** times in 11.14 Mb (one copy in each of nine assemblies), and **182** times in the 450.1 Mb excluded set. Both match. |
| R5 | Fig 3C computed, not hard-coded | `fig3_panelC_coordinates.tsv`: ATPase 1875–3828, Capsid 4281–5283, Scaffold 6033–7125, Portal 7142–8066 — exactly the values `a04` derived. No coordinate literals remain in `r5_fig3.py`. |

Non-blocking F8, F10–F14 and R2, R6, R7 are also done. F8: Fig 1B now reads "in 5 fungi"
with 87/101, which I recomputed from `TableS2a_revised.tsv` (18 INTACT rows, 5 species,
87 TGA / 14 TGG); Win8's 25/32 is excluded.

## 3. R3 is reported honestly

The question was whether Capsid survives pruning, because if only Portal had survived the
paper would have to say portal alone. **Both survive, on panels that are genuinely single
orthologous families.** I recomputed the pairwise identities from the alignments:

* Portal (5F+4M): minimum 48.2%, median 64.9% — no pair below the 40% cut.
* Capsid (5F+4M): minimum 41.9% (*Picoa*–*Tirmania*), median 50.8% — likewise.
* The four divergent Capsid MRE sequences I flagged (`GCA_021409645_21544`,
  `NUCC_LN828718_269361`, `GCA_021409645_5707`, `GCA_001017685_6182`) are in
  `fam2`–`fam4` and are not tested. Correct.

AU numbers match the `.iqtree` files: Portal ΔlnL 49.558, p_AU 8.8e-4; Capsid 124.38,
p_AU 6.99e-49 (quoted as the bound <1e-4); Capsid at the 80% cut 64.663, p_AU 1.3e-4.
All 27 robustness runs in `r11_au_robustness.tsv` reject, with the ranges the paper gives.
The ATPase is correctly reported as having no testable family. The tree topologies in the
text (*Terfezia*+*Picoa* 100/100; *Tirmania*+`CP125274_326008` 100/100; *Picoa*+
`CP125275_164055` weakly at 59.5/65) match the treefiles.

## 4. Limitations cross-check

Every one of the seven limitations the Introduction attributes to the page is on the page,
in the page's own words: capsid-forming satellite (§head genes), nuclear copies in other
morel strains and weak *nad5* linkage (§reads), free virions or an endobacterium because
cells were not fractionated (§circle), decaying DNA from lysed endobacteria, unrooted trees
allowing fungus-to-bacterium transfer, and gene replacement or rate differences behind the
capsid divergence (§multiple acquisitions). **No over-attribution.** What the paper keeps as
its own — Win8, the paralogy artefact, saturation, the unscripted *p*-values, the
non-bacterial genomes, the target-class dependence, the Pfam non-reproduction — are all
findings about the *first analysis*, not about the page, so they are correctly held as ours.
Two small under-attributions are listed as F16 and F17.

## 5. Also checked and correct

Window-free Fisher *p*-values recomputed from the 2×2 tables (2.90e-4, 1.41e-2, 7.67e-4,
0.037, 0.224, 0.602 — all exact). 205 of 238 alignments on the focal contigs. The
annotation breakdown of the 49 outside-window hits (9+10+5+3+1+1 and 7+4+1+3+4+1) matches
`TableS1_hit_loci.tsv` product by product. Motif distribution: 238 copies in 28 records,
211 in 23 distinct genomes, 18 carriers, median 12, max 19. Native TGA proxy 692/1,573 =
44.0%. RNA rerun 43 contigs, 41 at 100%, 10,253/20,850 = 49.2%. Pfam counts 9/14/5/13
distinct sequences with the two seed copies removed; the five UniProt controls recovered at
191/243/244/510/698 bits; P13849 hits PF25622 at 8.1e-134 and P13848 has no hit; 1 of the
24 *Gyromitra* six-frame ORFs hits anything, and nothing hits PF25622. The 244-test
inventory adds up (69+18+90+64+3) and the Bonferroni table matches §Interpretation.
`fbfba8c` deletes nothing; its 115 modifications are path stripping and the User-Agent
email removal only, plus retargeting `scripts/08` to `first_analysis/`; `scripts/fastq_sanitize.py`
exists, so the new relative path resolves. 15 pages, 0 overfull boxes.

---

## Remaining list

### F15 — "one PacBio read" is two. **BLOCKING.**

*Protects: abstract item 7, §Raw reads, §changes, Limitations (5), README, feedback.*

The paper states in five places that one read joins the *Tirmania* head-gene contig to
mitochondrial *nad4*. The fixer's own rerun found two.

`audit/fixer/r13_pacbio_blastx.tsv` (plain BLASTX, code 4, vs the 18 *T. calosporum*
mitochondrial proteins):

```
SRR8529727.23354|len=7900   nad4 YP_010033062.1  28.8%  312 aa  read 663-1586   E 6.08e-17  76.3
SRR8529727.2715 |len=9036   nad4 YP_010033062.1  39.5%  109 aa  read 171-482    E 5.73e-08  47.4
```

and `results/raw_verification/tirmania_pb_vs_pezmt.tsv`:

```
SRR8529727.2715|len=9036  WHUY01000373.1  90.6%  3590 bp  read 5597-9036 -> contig 11-3515
```

Read `SRR8529727.2715` carries its *nad4* match at read positions 171–482 and 3,590 bp of
the head-gene contig at 5,597–9,036 — non-overlapping parts of one 9,036-bp molecule.
That is the same kind of junction as `23354`, on a second read, and its contig alignment is
the longer of the two (3,590 bp at 90.6% against 1,650 bp at 88.4%).

The error is conservative — it understates the evidence and no conclusion is inflated — but
the count is stated as fact in the abstract and is contradicted by a file in the repository,
and the caveat built on it ("a single read cannot exclude a chimera", Limitations (5)) rests
on the wrong number. Fix, with the asymmetry kept:

> We recovered two such reads. In `SRR8529727.23354` (7,900 bp) a frameshift-aware DIAMOND
> alignment (code 4) covers 326 aa of *nad4* at read positions 663–1,630 (50.3% identity,
> 196 bits, *E* = 1.65 × 10⁻⁵⁶) and 1,650 bp align to the start of `WHUY01000373.1` at
> 88.4%. In `SRR8529727.2715` (9,036 bp) 3,590 bp align to the same contig at 90.6%
> (read 5,597–9,036) while a weaker BLASTX-only match to *nad4* lies at read 171–482
> (39.5% over 109 aa, *E* = 5.7 × 10⁻⁸); the frameshift-aware run did not report it.

and in Limitations (5) replace "one *Tirmania* read, which cannot exclude a chimera" with
"two *Tirmania* reads, which cannot exclude chimeras formed in library preparation or
assembly". README and `ANTHROPIC_FEEDBACK.txt` item 5 carry the same number.

Related, not an error: `SRR8529727.4125/4126/4127` align 5.2–6.0 kb of the 6,156-bp contig
but carry no mitochondrial sequence, so none of them spans flank to flank and the page's
count of 7 spanning reads is still not reproduced. Worth one clause if the paragraph is
being rewritten anyway.

### F16 — one page limitation is missing from the Introduction's list. Non-blocking.

The Introduction lists seven of the page's limitations. It omits the one in the page's
head-gene section: *"Their phi29 link is less certain than their phage origin, because other
phages' portals and packaging ATPases gave similar structural matches."* That one bears
directly on §roles, where the paper reports failing to reproduce the page's phi29 capsid
match. Adding it strengthens the paper's own position rather than weakening it.

### F17 — credit the page's own *Moeniiplasma* motif search. Non-blocking.

§promoter presents the motif's absence from the two *Moeniiplasma* chromosomes purely as a
correction of the first analysis. The page itself searched for its motif in five
*Moeniiplasma* genomes and around 181 bacterial loci with head genes and reports it near
none of them (§circle, Method). One clause — that this part agrees with the page, with the
new work being the multi-order nulls and the 14-assembly denominator — closes the gap.

### F18 — Fig 2C/D hide the weak support values. Non-blocking.

`r8_tables_figures.py` line ~236 prints a node label only `if uf >= 85 or sh >= 90`, so the
Portal tree's two weakest nodes (85.5/80 and 59.5/65) are drawn unlabelled. An unlabelled
node reads as "no information", not "weakly supported", and 59.5/65 is the node the text
itself calls out. Either drop the threshold, or add "nodes below 85% UFBoot are unlabelled;
see text" to the caption.

---

No R-items. Nothing in this round needs recomputation.

---

# Round 2 — commit `c2bd8ac`

## VERDICT: **A — the paper's claims are carried by the evidence shown.**

### F15 closed, correctly

The count now reads two in all seven places (abstract item 7, §Raw reads, §changes,
Limitations (5), Figure 3 callout, README, `ANTHROPIC_FEEDBACK.txt` item 5), and the
asymmetry is kept: `.23354` with the frameshift-aware DIAMOND alignment, `.2715` with
3,590 bp at 90.6% and a BLASTX-only *nad4* match (39.5% over 109 aa, *E* = 5.73e-8) that
DIAMOND did not report. §Raw reads also states that of the seven reads in the first
analysis's file, only these two have a BLASTX hit to the 18 mitochondrial proteins.

**The fixer's restraint on `.4125`–`.4127` is right and my F15 wording was not.** The text
says those three "align over 5.2–6.0 kb of the 6,156-bp contig without one" — without a
BLASTX hit to the 18 mitochondrial proteins. My F15 said they "carry no mitochondrial
sequence", which a protein-level search against 18 proteins cannot establish. The
manuscript's wording is the correct one.

### F16, F17 closed

F16 is in the Introduction's list, in §roles (with the right scope: our Pfam scan bears on
the phi29 link, not on phage origin) and in Limitations (11).

F17: **the narrowing is correct, and I checked the page rather than taking it on report.**
The page gives a result only for the bacterial loci — "but not near any of 181 bacterial
loci with head genes" (§circle). The five *Moeniiplasma* genomes appear in that section's
**Inputs** as something the motif "was also sought in", with no result stated anywhere in
the page text. The manuscript's "sought its motif in five *Moeniiplasma* genomes and around
181 bacterial loci with head genes and reports it near none of the latter" says exactly
that, and no more.

### F18 closed — but my description of the old figure was right, not slightly off

The fixer reports that only the 59.5/65 node was unlabelled, because 85.5/80 passed the
UFBoot ≥ 85 rule. It did not. The old rule at `r8_tables_figures.py:236` was
`if uf >= 85 or sh >= 90`, and IQ-TREE writes the label as SH-aLRT/UFBoot, so that node is
SH-aLRT 85.5 with **UFBoot 80**: 80 ≥ 85 is false and 85.5 ≥ 90 is false, so it was not
drawn. The old figure (`git show fbfba8c:figures/fig2_…png`) confirms it — the node joining
`MRE_…_11431` and `MRE_…_2188` carries no label there, and the new figure prints `86/80` in
that position. Two Portal nodes were unlabelled, as F18 said.

What F18 did **not** say, and should have, is that the Capsid panel was missing two as well
(83.1/74 and 81/72). Both are now labelled. The fix — dropping the threshold and adding the
rounding note to the caption — closes the item for both panels, so the outcome is right
even though the diagnosis of my claim was not.

### Also re-checked this round

15 pages, 0 overfull boxes. The only remaining "one read" in the text is the unrelated
stranded-RNA sentence, which is correct. `c2bd8ac` touches only the manuscript, README,
feedback, changelog, the two figure scripts, `r9_numbers`, `audit/manuscript_numbers.tsv`
and the regenerated figures; no table or result file changed, so nothing verified in round 1
needed re-verification.
