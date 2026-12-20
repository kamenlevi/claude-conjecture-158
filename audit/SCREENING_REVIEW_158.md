# Independent screening review — Conjecture #158 investigation

**Reviewer:** Claude (Opus 5), independent audit session
**Date:** 2026-12-20
**Subject:** `/Users/kamen/.gemini/antigravity/scratch/conjecture-158` (manuscript, figures, tables, scripts 01–08, results)
**Scope:** Verification only. No file outside `audit/` was modified. Audit scripts: `audit/a01_recompute_tableS1.py`, `a02_window_sensitivity.py`, `a03_promoter.py`, `a04_ml121749_coords.py`, scratch in `audit/tmp/`.

---

## VERDICT: **B — publish after the targeted fixes listed below**

The two central conclusions survive independent recomputation:

* **Selective mobile-element transfer, not bulk capture of lysed endobacterial DNA.** Robust. Holds under every filter I tried (p ≤ 5.6 × 10⁻¹⁴ and ≤ 1.2 × 10⁻⁵).
* **More than one transfer into Pezizales.** Holds for Portal; weaker than claimed elsewhere.

But four specific published numbers are artifacts and must be withdrawn or restated, and one taxon row is a misassignment that propagates into three figures, three tables and the AU tests:

1. **`Morchella` Win8 "intact Portal/Capsid/ATPase" is not real orthology** (20–26 % identity; non-mitochondrial contig). Blocking.
2. **ATPase ΔlnL = 1004.70 is a paralogy artifact**, not evidence of multiple transfers. Blocking.
3. **Capsid fungal–MRE dN/dS median 0.140 is a pure artifact of the Jukes–Cantor cap.** Blocking.
4. **The promoter binomial p-values (5.11 × 10⁻⁴, 1.33 × 10⁻⁴) are not reproducible from any script and are not significant under a composition-matched background.** Blocking.

None of these invalidates the paper's thesis, so this is not a C. But item 2 means one of the five README "Key Findings" bullets has to be rewritten rather than reworded, and the count of required changes is large enough that I would not publish the current PDF.

---

## Answers to the brief, point by point

### 1. Prophage vs housekeeping enrichment (Table S1, Fig 1A) — **substantially correct, wording and one number need fixing**

Recomputed from `results/02_moeniiplasma_vs_all_mtdna_hits.tsv` + both GenBank files (`audit/a01_recompute_tableS1.py`):

| filter | CP125275.1 prophage | core HK | p vs core | NZ_LN828718.1 prophage | core HK | p vs core |
|---|---|---|---|---|---|---|
| **as published** (bs≥50, E≤1e-6, AND cov≥0.25 or bs≥80) | 15/23 | **0/125** | 3.73e-15 | 8/28 | **0/106** | 1.49e-06 |
| **bs≥50 only** (as the brief asked) | 15/23 | **1/125** | 5.63e-14 | 8/28 | **1/106** | 1.15e-05 |
| bs≥50, no E cut | 15/23 | 1/125 | 5.63e-14 | 8/28 | 1/106 | 1.15e-05 |
| bs≥40 | 15/23 | 1/125 | 5.63e-14 | 8/28 | 2/106 | 4.95e-05 |
| bs≥80 only | 13/23 | 0/125 | 7.50e-13 | 6/28 | 0/106 | 5.25e-05 |

**The headline "0.0 % (0/125 and 0/106)" exists only because of the coverage filter.** At plain bitscore ≥ 50 there is one core housekeeping hit in each genome — in both cases a tRNA ligase hitting the *Gyromitra* 13.3-kb circle at 7 % query coverage (`mread185_000243` Isoleucine–tRNA ligase, bs 62; `DHMRE_RS02725` class I tRNA ligase, bs 63). At bs ≥ 40 `DHMRE_RS00365` (excinuclease ABC subunit UvrC, bs 47, 19 % coverage) joins them. These are plainly partial/low-complexity artifacts and the coverage filter is defensible — but the paper must report both numbers, because the claim "**zero** authentic core bacterial metabolic, translational, or DNA-replication genes transferred" (manuscript §Results) is false as literally written. The conclusion is unaffected: p changes from 3.7e-15 to 5.6e-14.

**Cherry-picking check on the windows — the windows are hit-driven, and the label "prophage head island" is the author's, not GenBank's.** `audit/a02_window_sensitivity.py` walks every CDS ±8 kb around each window:

* Not one CDS in either window is annotated as phage, capsid, portal, terminase or prophage. The annotations inside CP125275.1 154–166 kb are `hypothetical protein` (×11), `Cell division protein FtsL`, `Internalin A`, `Lon protease`, `Cell division coordinator CpoB`, `Chromosome partition protein Smc`, `ATP-dependent DNA helicase PcrA`. In NZ_LN828718.1 269–287 kb the only named genes are `AAA family ATPase` and `tyrosine-type recombinase/integrase`; the rest are hypothetical/LRR/coiled-coil.
* The boundaries exclude strong hits that sit just outside: two XerD hits at 146.2 kb and 147.9 kb (bs 54, 58), and a XerC hit at 211.2 kb with **bs 326** — immediately past the 207–211 kb window edge.
* Window perturbations (CP125275.1): as published 15/23 (65.2 %); widened to 150–170 k + 203–215 k → 17/50 (34.0 %, p 8.7e-11); narrowed → 12/16 (75.0 %); shifted ±10 kb → 2/20 and 3/23 (p 0.02 and 0.003 vs core, and p 0.35 / 0.16 vs non-prophage, i.e. gone). NZ_LN828718.1 behaves the same way.

Shifting destroys the signal, which is what a genuinely localised island should do — so this is **not** evidence of fabrication. The problem is that the Methods assert the classification was made "**a priori** by genomic coordinate and GenBank annotation" when the coordinates were in fact drawn around the hit distribution, and 65.2 % is "CDS inside a 16-kb mobile region", not "prophage head genes". The boundary-free version of the test (every hit is a mobile/selfish gene; 1/231 core housekeeping genes hit) carries the same conclusion without the circularity, and should lead.

### 2. Non-head cargo in *Morchella* (Table S3, Fig 1B) — **loci are real, the ORF column is not**

* **Are they Moeniiplasma-derived?** Yes, for the top loci. Hits are to `Soj/ParA`, LRAT/NlpC and prophage hypotheticals at 35.7–77.6 % aa identity, bs 46–267. These are not standard fungal mitochondrial ORFs and not linear-plasmid polymerases (no pPolB/DNA-pol hits anywhere in the cargo set). The *Soj*/ParA locus (`QB326773.1:562715–563494`, 53.6 % id, 267 bits) is solid. The weakest rows (bs 46–53) are ~110–175 bp alignments and should be flagged, not presented as "loci".
* **`orf_aa_code4` is wrong by construction.** `scripts/07b` takes a ±900 bp window around each hit and calls the longest stretch between TAA/TAG as "the ORF" — no start codon required, no terminating stop required. So `orf_aa_code4 = 633` for a 762-bp hit is 1 899 nt of mostly flanking sequence, not a gene. Every length in that column, and therefore `max_frag_aa_code1` and `shattered_by_nuclear_code`, is inflated. The "shattered" criterion (`n_TGA>0 and max_frag_code1 < 0.75 × len`) is also near-circular: splitting a segment at its own TGA codons necessarily shortens it.
* **`QB326773.1:569654-570823` (`orf_aa_code4 = 0`).** Confirmed it does **not** affect 38/55 or 10/16: it contributes 0 TGA and 0 TGG, and is scored `NO`. Dropping it gives 38/55 (unchanged) and 10/15 = 66.7 %. But a row with no callable ORF should not be counted as one of "16 cargo loci" — the honest count is 15.
* **The 112/133 TGA count and the "in 5 fungi" label.** Verified: `head_tga = 112`, `head_tgg = 21` is the sum over `status == "INTACT"` rows of Table S2a, which is **six** species — *Gyromitra*, *Terfezia*, *Picoa*, *Tirmania* (Portal + Capsid only), *Tuber shii*, **and *Morchella* Win8**. The Fig 1B axis label "in 5 fungi" (`scripts/08` line 167) is wrong. Win8 contributes 25 of the 112 TGA (22 %). Excluding Win8 gives 87/101 = 86.1 %, so the percentage is robust — only the count and the label are wrong.
* **Interpretation caveat.** High TGA/Trp in a sequence sitting inside a table-4 mitogenome shows the sequence is mitochondrial, which the coordinates already show. It does not by itself demonstrate Moeniiplasma origin or "compartmental filtering". The genuinely informative version of this test — TGA at Trp columns conserved with the bacterial donor — was done for the head genes (`tga_at_W`) but not for the cargo.

### 3. *Morchella* Win8 head genes — **critical, confirmed: script 04 grabbed non-orthologs on a non-mitochondrial contig**

This is the brief's suspicion, and it is correct in a stronger form than suspected.

* **The whole SRR11908123 Logan assembly yields only ATPase hits.** `results/head_genes/Morchella_Win8_DNA_SRR11908123_head_hits.tsv` contains five rows, all `ATPase|…`. There is **no** Portal, Capsid or Scaffold hit anywhere in the assembly at diamond `--sensitive`, E ≤ 1e-5.
* **The Table S2a Portal and Capsid rows are the best-scoring other ORFs on the same contig.** From `fungal_orfs_vs_seeds.tsv`: `Morchella_Win8__21` Portal **23.3 % id, bs 73.6**; `Morchella_Win8__16` Capsid **22.5 % id, bs 44.3**; `Morchella_Win8__14` ATPase **26.4 % id, bs 181**. All three are on contig `SRR11908123_149`. For comparison, the other fungal taxa score 417–613 bits (Portal) and 180–729 (Capsid). The E-values look respectable only because the diamond database is eight sequences (~2.7 kaa); at genome scale bs 44 is noise.
* **Pairwise identity confirms non-orthology** (computed from `*_mre_full.linsi.aln.faa`): Win8 Portal is **20.8–23.9 %** to every other sequence in the Portal panel, which is otherwise 48–88 % internally. Win8 Capsid is **19.7–22.8 %** against a panel that is 42–72 % internally. That is the 4.10 branch length on Portal.
* **The contig is not demonstrably mitochondrial.** `SRR11908123_149` is 14 436 bp, 32.0 % GC, coverage `ka:f:405.7` against 55× for the other three Win8 hit contigs. Sensitive blastn (`-task blastn -word_size 11`, E ≤ 1e-10) against all 28 Pezizales mitogenomes — six *Morchella* mitogenomes included — returns **58 bp total**. tblastn of its three ORFs against the same 28 mitogenomes returns **nothing** at E ≤ 1e-3. By contrast its 30 ORFs best-match *Moeniiplasma*/MRE proteins, up to **64.3 % identity over 269 aa** (`c149_17` vs `CP125275.1_prot_WNE40804.1`). Its head-gene trio best-matches a *second* MRE element at **NZ_LN828718.1 494.7–510.6 kb** (`DHMRE_RS03060`, `RS03095`, `RS03130` = "P-loop NTPase family protein") at 31–38 % — not the 269–287 kb region the paper calls the prophage island.
* **The contradiction with the conjecture page is explained: they are different sequences.** The page describes an 18.0-kb insert inside a circular 514-kb *Morchella* mitochondrial genome, with intact capsid and portal, a disrupted packaging ATPase, and 124 Nanopore reads crossing from one mitochondrial flank to the other (run SRR11908113). This repo analysed Illumina Logan contigs from SRR11908123 and never reproduced that junction evidence. The repo's own ONT file (`results/raw_verification/morchella_win8_ont_head_contigs.fna`, SRR11908113) contains only two contigs, both weak ATPase hits (bs 62.4, 42.4). So Antigravity did not find the page's insert; it found something else and labelled it `Integrated_mtDNA`.

  I could not decide between "contig 149 is an internal fragment of the page's 18-kb insert, with no flank on this contig" and "contig 149 is a free-living MRE/prophage contig in the metagenome". Either way the Table S2a row is unsupported as `Integrated_mtDNA`, and either way the three ORFs are not orthologs of the Pezizales clade.
* **Do the AU tests hold on verified orthologs only?** The Win8-excluded row of Table S4 is the valid analysis and still rejects monophyly for all three genes. But excluding Win8 is not sufficient for Capsid and ATPase — see point 4.

### 4. Full-MRE phylogenies and AU tests (Table S4, Fig 2B–E) — **numbers reproduce exactly; ATPase is a paralogy artifact**

* **Numbers match.** Every logL, ΔlnL, p_SH and p_AU in Table S4 and manuscript Table 2 matches the `USER TREES` block of `Portal_mre_au.iqtree`, `Capsid_mre_au.iqtree`, `ATPase_mre_au.iqtree`. Panel sizes match (6F+4M, 6F+8M, 6F+8M). No transcription errors.
* **The ATPase panel is not one orthologous family.** Pairwise identity splits it into at least four groups: *Terfezia*+*Picoa*+`MRE_GCA_001017685_6897` (57–89 %); *Gyromitra*+*Tirmania*+five MRE (40–86 %); *Tuber shii*+`MRE_GCA_001017685_19615` (56 %); and two singletons (Win8, `MRE_..._33978`) at 20–34 % to everything. **Terfezia/Picoa ATPase is 25 % identical to Gyromitra/Tirmania/Tuber ATPase.** The unconstrained tree places each fungal sequence beside its own paralog family; forcing fungal monophyly must then break three families apart, which is exactly what ΔlnL = 1004.70 measures. The panel also contains a 329-aa fragment (*Tirmania*, itself marked `TRUNC/DISRUPT` in Table S2a), a 467-aa partial (*Picoa*), and two near-identical MRE sequences from different strains (`GCA_021409665_70088` / `GCA_021409705_10776`, 97.9 %).
  So **ΔlnL ≈ 1005 is a paralogy signal, not a multiple-transfer signal**, and the two cannot be separated with this alignment. The manuscript is internally inconsistent here: §Results already explains the ATPase dS saturation by saying "those fungi acquired distinct MRE packaging ATPase subfamilies", then uses the same mixed alignment as the AU test evidence for multiple transfers, citing the tree as confirmation ("as confirmed phylogenetically below"). The Methods claim that "strict ortholog filtering required bitscore ≥ 200" did not prevent this.
* **Capsid is partly affected.** The main clade (9 sequences) is coherent at 42–72 %, but the panel also carries a divergent second family (`GCA_021409645_21544` / `NUCC_LN828718_269361` at 76.6 % to each other, 22–33 % to the main clade) plus `GCA_001017685_6182` at ~28 %, and a 242-aa *Tirmania* fragment. Some of ΔlnL = 164 is paralogy.
* **Portal is the clean result.** 48–88 % internally once Win8 is dropped, no fragments, ΔlnL = 49.56, p_AU = 1.80 × 10⁻³. This is the one AU test I would publish as it stands. Note its interleaving is weakly supported at the relevant node (*Picoa* + `MRE_CP125275_164055`, SH-aLRT 41.1 / UFBoot 59).
* **"Trees remain unrooted with respect to non-MRE phages"** is acknowledged in the feedback and is a real limitation: the phi29 outgroups were downloaded (`data/moeniiplasma/phi29_outgroups.faa`) but no tree in `results/phylogeny` uses them.

### 5. Genetic-code-4 dN/dS (script 06, Table S2b) — **site counting is correct; the conclusions are not supportable as stated**

* **Nei–Gojobori implementation is sound.** I read the site-counting loop in `scripts/04`/`06`: it enumerates all 64 codons under table 4, excludes TAA/TAG as stops, counts TGA as a sense codon, and correctly treats TGA/TGG as a two-fold degenerate Trp family — at a TGA/TGG third position the third-position synonymous fraction is computed from the valid non-stop neighbours, so TGA↔TGG is counted synonymous. ATA/ATG is handled by the same general code (Ile/Met, non-synonymous), which is right for table 4. Multi-difference codon pairs are averaged over all shortest paths with stop-containing paths excluded. No bug found here.
* **The JC cap is the problem.** `dS = -0.75 ln(1 - 4·min(pS, 0.73)/3)`. At pS = 0.73 this returns exactly **2.7183**, which is why that value recurs in Table S2b. Counts across the 45 pairs:

| role | n | dS at the cap (pS ≥ 0.73) | dS > 1.0 (unreliable) | dS < 1.0 | median ω |
|---|---|---|---|---|---|
| Portal | 15 | 0 | 14 | 1 | 0.195 |
| Capsid | 15 | **6** | 9 | 0 | 0.236 |
| ATPase | 15 | 0 | 14 | 1 | **0.732** |

  **Synonymous sites are saturated in 44 of 45 pairs.** Pairwise NG86 ω is not interpretable at these divergences.
* **Capsid fungal–MRE median 0.140 must be withdrawn.** All five Capsid fungal–MRE pairs sit exactly at the cap, so their ω values (0.1077, 0.1200, 0.1396, 0.1455, 0.1839) are just dN/2.7183 — a number chosen by the cap, not estimated from the data. The manuscript reports this as "(median **0.140**)" evidence of purifying selection.
* **ATPase is cherry-picked.** The 15 ATPase ω values are 0.128, 0.268, 0.425, 0.503, 0.635, 0.706, 0.726, 0.732, 0.827, 0.829, 0.846, 0.846, 0.861, 0.907, 0.909 — **median 0.732**, i.e. close to neutral. `ANTHROPIC_FEEDBACK.txt` and the README quote only the two lowest (0.128 and 0.268). The manuscript is better (it calls them "closely related ortholog pairs" and explains the rest as saturation) but still presents them as showing "equally strong purifying constraint".
* **What survives.** dN is 0.10–0.53 against dS ≥ 0.7 throughout, so the qualitative direction (dN ≪ dS → purifying selection) is right, and the least-divergent pairs give credible values: Portal *Gyromitra*–*Tuber shii* ω = 0.110 at dS 0.871, *Gyromitra*–*Tirmania* 0.140, *Tirmania*–*Tuber shii* 0.099. **Purifying selection on Portal is supportable; on Capsid it is supportable for fungal–fungal only; on ATPase it is not supportable from this table.**

### 6. Promoter motif TTCTATAAGTAA — **the two p-values are wrong and are not in the code; the real signal is different and is already on the conjecture page**

`audit/a03_promoter.py`, counting both strands, with a 1st-order Markov (composition-matched) expectation:

| dataset | length | GC % | observed | E[i.i.d.] | E[Markov-1] | P(obs) |
|---|---|---|---|---|---|---|
| Moeniiplasma, 2 complete chromosomes | 1.264 Mb | 31.9 | **0** | 1.35 | 0.75 | **0.47** |
| *T. shii* nuclear 2.5 Mb | 2.505 Mb | 47.5 | **0** | 0.44 | 0.34 | **0.71** |
| 28 Pezizales mitogenomes | 7.082 Mb | 38.4 | **238** | 3.99 | 4.29 | **< 1e-300** |
| *T. shii* mtDNA (panel) | 613 kb | 30.7 | **24** | — | 0.77 | ~1e-26 |
| *Gyromitra* 13.3-kb circle | 13.4 kb | 31.7 | **1** | 0.01 | 0.019 | **0.018** |
| *T. shii* circle (3 contigs) | 15.9 kb | 31.6 | **1** | — | 0.019 | **0.019** |

* **The absences are not evidence of anything.** Under a composition-matched background fewer than one copy is expected in either 1.26 Mb of Moeniiplasma (0.75) or 2.50 Mb of nuclear DNA (0.34). Observing zero is p = 0.47 and p = 0.71. The published p = 5.11 × 10⁻⁴ and p = 1.33 × 10⁻⁴ cannot be reproduced; **grep finds them in `manuscript.tex`, `README.md`, `ANTHROPIC_FEEDBACK.txt` and a hard-coded figure caption string in `scripts/08` (line ~535), and in no computation anywhere in `scripts/`.** The Methods attribute them to `scripts/07b`, which computes no binomial test. Whatever null generated them, it was not composition-matched — an AT-rich 12-mer is simply rarer in 47 % GC nuclear DNA than in 30 % GC mtDNA.
* **The genuine finding is the enrichment, not the absence.** The motif is 55× enriched in Pezizales mitogenomes over a Markov background and 31× in *T. shii* mtDNA. One copy on each 13–16 kb circle against 0.019 expected is nominally p ≈ 0.018 each. That is a real and reportable observation.
* **"ALL 9 Moeniiplasma genomes" in `scripts/07b` is actually 2.** The loader globs `data/moeniiplasma/*.fna`, which matches only `CP125275.1.fna` and `LN828718.1.fna`; `all_mre_ncbi/` is never scanned. Across `all_mre_ncbi/*.fna` the exact 12-mer occurs **191 times** — but see the next paragraph before using that number.
* **The motif was not found by an "unbiased scan".** `scripts/07b` intersects shared 12-mers and then filters for those containing `TATAAGTA`/`ATATAAGT`/`TTATAAGT`. Searching for a known ascomycete mt-promoter core is a legitimate prior hypothesis, but the manuscript's "An unbiased scan of shared 12-mers … independently recovered" is not an accurate description of the code.
* **This finding is already on the conjecture page.** The page states the *T. shii* circle "contained a mitochondrial promoter (one copy, compared with 0.02 expected by chance)" and that "An exact copy of this promoter also occurred in the false morel *Gyromitra*". My independent expectation is 0.019 — the page's own number. The manuscript presents it as a new result.

### 7. Raw-read checks (Fig 3) — **one claim is strong, two are weaker than presented, Fig 3C coordinates are wrong**

* **Tirmania PacBio linkage: verified, and it is the best single piece of evidence in the paper.** Read `SRR8529727.23354` (7 900 bp) aligns to `WHUY01000373.1` over 1 650 bp at 88.4 % identity (read 6278–7879 → contig 1–1549; PacBio CLR accuracy makes 88 % expected) and separately encodes *nad4* at 50.3 % aa identity over 326 aa, E = 1.65 × 10⁻⁵⁶, against `NC_053885.1` *Tuber calosporum* YP_010033062.1. Mitochondrial gene and phage block on one molecule. This matters because `WHUY01000373.1` has **0 bp** of blastn homology to any of the 28 Pezizales mitogenomes, so the read is the only evidence that the *Tirmania* locus is mitochondrial.
* **Fig 3C gene coordinates: two of four boxes are mislocated.** The `gene_boxes` list in `scripts/08` (~line 507) is a hand-written literal; `ml_h` is read from the hits table on the line above and then never used. Recomputed true ORF positions (`audit/a04_ml121749_coords.py`, which reproduces the script-04 seed slices exactly):

  | gene | true (kb) | Fig 3C box (kb) | error |
  |---|---|---|---|
  | ATPase 651 aa | 1.88–3.83 | 2.04–3.99 | **+165 bp** |
  | Capsid 334 aa | 4.28–5.28 | 4.30–5.30 | +20 bp (ok) |
  | Scaffold 364 aa | 6.03–7.12 | 5.45–6.55 | **−580 bp** |
  | Portal 308 aa | 7.14–8.07 | 7.14–8.07 | correct |

  The box labels (308/364/334/651 aa, 9 TGA) all match Table S2a; only two positions are wrong.
* **The "38 exact 100 %-identity transcripts" overstate the transcription evidence.** The 38 Logan contigs do map at 100 % identity, and I verified the per-gene coverage: ATPase 38.6 %, Capsid 19.5 %, Scaffold 53.7 %, Portal 44.6 %, XerC 50.9 %, mt flank 70.4 % — against **48.7 % for the whole 20.85-kb contig**, at depth 1 almost everywhere. The contigs tile the entire contig roughly uniformly, intergenic regions included, with no ORF enrichment. That pattern fits genomic-DNA carryover in the RNA library at least as well as transcription. The single "intergenic control" (3829–4280, 451 bp, 0 % covered) is one of many gaps of that size and carries no weight.
  Worse, the repo's own read-level test disagrees: `results/raw_verification/05_terfezia_stranded_rna_expression.tsv` reports **1 read on ATPase and 0 on Capsid, Scaffold, Portal, ORF15 and the mt flank** (the BAM is 547 bytes). That table is a slice, not the full run, so it is not a true contradiction — but an RPKM/strand-bias table built on one read should not appear in the paper, and the manuscript does not disclose the read-level result at all.
* **Tuber Nanopore p = 0.898 is absence of evidence.** n = 29 reads on the circle. A non-significant Mann–Whitney against mtDNA (median 750 vs 701 bp) does not establish equivalence, and read length is a weak compartment discriminator. The direction is fine and the nuclear contrast (p = 7.25 × 10⁻⁷) is real. Note the conjecture page already reports this comparison (0.4 % / 2.4 % / 43 % of reads ≥ 10 kb).

### 8. Overclaiming — additional items

* **"26 public NCBI *Moeniiplasma*/MRE genome FASTAs" is wrong.** `data/moeniiplasma/all_mre_ncbi/` holds 461 Mb across 26 `.fna` files, of which only ~12 are Mollicutes/MRE. The rest are **four *Aspergillus* genomes** (147 Mb), a **271.7 Mb *Melaleuca quinquenervia* plant genome** (`GCA_030064395.1`), two ***Phytophthora plurivora*** chromosomes (`NUCC_CP125272/273.1`), a ***Listeria monocytogenes*** chromosome (`NUCC_CP125278.1`) and four ***Endobacterium cereale/panacihumi*** genomes (24 Mb, Rhizobiaceae — unrelated to MRE). The taxon-ID queries in `scripts/01` evidently returned host assemblies alongside the MAGs and nothing filtered them.
  **Good news:** I checked `results/phylogeny/07c_seeds_vs_all_mre_tblastn.tsv` — every sequence that reached the Portal/Capsid/ATPase panels came from a genuine MRE assembly (`GCA_0010176*`, `GCA_0214096*`, `NUCC_CP12527[45]`, `NUCC_LN828718`). **The trees are not contaminated.** But any denominator over "26 MRE genomes" or "461 Mb" is wrong, which is why the 191 motif copies above must not be quoted as an MRE count.
* **Role labels are unverified.** `Portal`/`Scaffold`/`Capsid`/`ATPase` enter the pipeline as four hard-coded coordinate slices of the *Gyromitra* and *Terfezia* contigs (`scripts/04` lines 59–68) with no provenance in the repo and no HMM/Pfam confirmation anywhere (`grep` finds no `hmmscan`/`hmmsearch`/Pfam in any script). The four PDB structures (`1FOU`, `5HD9`, `6QYD`, `7JQ6`, 117 MB) were downloaded by `scripts/01` and **never used by any analysis**. The structural and Pfam evidence for these being head genes is the conjecture page's, not this paper's. Notably, the *Gyromitra* "Scaffold" seed's best Moeniiplasma match is annotated `Chromosome partition protein Smc` (38.6 % id), and the ATPase seeds match `AAA family ATPase` / `P-loop NTPase family protein` — the paper's own UniProt search "returned only distant chromosomal Lon proteases" for ATPase. For a paper whose title claim is capsid genes, one `hmmscan` against Pfam would settle this.
* **"Missing annotation reported as missing gene":** `status = "INTACT" if len(aa) >= 0.70 × ref_len` is a length test only — no start codon, no stop codon, no motif. So "INTACT" in Table S2a means "≥70 % of reference length", and `ABSENT` means "no diamond hit against an 8-sequence database". Win8 `Scaffold = ABSENT` and the three *Pseudorhizina* `ABSENT` rows are absence of a weak BLAST hit, not demonstrated gene loss. Fig 1C renders these as a presence/absence matrix with a "PROGRESSIVE DECAY" annotation.
* **Already on the conjecture page** (presented in the manuscript as new): the mitochondrial promoter and its 0.02 expectation; the *Gyromitra* copy of it; the Nanopore read-length compartment comparison; the four-separate-branches topology; Picoa/Terfezia/Tuber shii/Gyromitra as the head-gene-bearing taxa; the *Tuber shii* free circle with three intact head genes. Genuinely new here: the CDS-level enrichment census, the *Morchella* cargo loci, the formal AU tests, the dN/dS attempt, and the Tirmania *nad4* read.
* **Statistics treating correlated sites as independent:** the promoter binomial (overlapping 12-mer windows on both strands are not independent trials — the Poisson/Markov treatment above is the minimum fix), and the dN/dS pairwise tables (45 pairs from 6–7 sequences are phylogenetically non-independent, so "all 10 fungal–fungal pairs" is not 10 observations).

---

## Fix list

### F-items (text and figure edits)

**F1 — Win8 row: remove or reclassify.** *Protects: Table S2a, Fig 1C, Fig 2B–E, claim 3.* **BLOCKING.**
`tables/TableS2a_Fungal_Head_Gene_Inventory.tsv`: the four `Morchella_Win8` rows. Either delete them, or change `kind` from `Integrated_mtDNA` to `Unplaced_contig_SRR11908123_149` and `status` from `INTACT` to `NOT_ORTHOLOGOUS(20-26%_id)` for Portal/Capsid/ATPase. Same for `results/head_genes/04_fungal_head_gene_inventory.tsv` (do not overwrite — write to `audit/`).
`manuscript/manuscript.tex`, §Results, current: `\textit{Morchella} 2015-Win8 lacks Scaffold;`
replace with: `the \textit{Morchella} 2015-Win8 Logan contig \texttt{SRR11908123\_149} yields only distant head-gene relatives (20--26\% identity; best matches in \texttt{NZ\_LN828718.1} 494.7--510.6 kb rather than the Pezizales clade) and is excluded from ortholog analyses, since it shows no homology to any of the 28 Pezizales mitogenomes and is not the 18.0-kb mitochondrial insert reported for this strain;`

**F2 — withdraw the ATPase AU result as multiple-transfer evidence.** *Protects: claim 4, README bullet 4.* **BLOCKING.**
`manuscript/manuscript.tex`, current: `\item \textbf{Packaging ATPase} (6 fungal + 8 MRE): Constrained monophyly incurs $\Delta\ln L = 1,004.70$`
The whole bullet must be reframed: report ΔlnL = 1004.70 as the cost of forcing monophyly on a panel that pairwise identity shows is **not a single orthologous family** (*Terfezia*/*Picoa* are 25 % identical to *Gyromitra*/*Tirmania*/*Tuber shii*), state that paralogy and multiple transfers are not separable in this alignment, and do not count ATPase among the genes for which single transfer is rejected. Remove "across **all three** head genes" from the abstract, §Results heading and `README.md` bullet 4; replace with "for Portal, and for Capsid after paralog pruning (R3)".
Also fix the Methods claim `To prevent paralog contamination in ATPase comparisons, strict ortholog filtering required bitscore $\ge 200$` — it did not.

**F3 — withdraw the Capsid fungal–MRE dN/dS median.** *Protects: claim 5.* **BLOCKING.**
`manuscript/manuscript.tex`, current: `and Capsid (median $0.308$ and $0.140$)` (abstract) and `fungal--\textit{Moeniiplasma} pairs yield a median of \textbf{0.140} (range $0.108$--$0.184$)` (§Results).
All five Capsid fungal–MRE pairs have dS pinned at the cap value 2.7183 (pS ≥ 0.73). Delete the 0.140 median and the range; state that synonymous divergence is saturated for fungal–MRE Capsid pairs so ω is not estimable. Same edit in `README.md` bullet 3 and `ANTHROPIC_FEEDBACK.txt` §3.

**F4 — stop quoting the two lowest ATPase ω values.** *Protects: claim 5.* **BLOCKING.**
`ANTHROPIC_FEEDBACK.txt`, current: `ATPase Terfezia-Picoa 0.128 and Gyromitra-Moeniiplasma 0.268.`
Replace with the distribution: `ATPase median 0.732 across 15 pairs (range 0.128-0.909); synonymous sites saturated in 14/15 pairs, so these values are lower bounds and do not establish purifying selection on the ATPase.` Make the matching change in `manuscript.tex` §Results (`\textit{Terfezia}--\textit{Picoa} $d_N/d_S = \mathbf{0.128}$; \textit{Gyromitra}--\textit{Moeniiplasma} $d_N/d_S = \mathbf{0.268}$`) and `README.md` bullet 3.

**F5 — replace the promoter p-values.** *Protects: claim 6.* **BLOCKING.**
Four places carry `p = 5.11 \times 10^{-4}` / `5.11e-4` / `5.1e-4` and `1.33 \times 10^{-4}` / `1.33e-4` / `1.3e-4`: `manuscript.tex` (abstract, §Results item 3, §Limitations), `README.md` bullet 3, `ANTHROPIC_FEEDBACK.txt` §3, and the hard-coded `callout` string in `scripts/08` (~line 535).
Replace the framing with the enrichment, e.g.: `the 12-mer occurs 238 times in 7.08 Mb of Pezizales mitogenomes against 4.3 expected under a composition-matched 1st-order Markov background (55-fold), 24 times in 613 kb of \textit{T. shii} mtDNA (0.77 expected), and once on each free circle (0.019 expected, $p = 0.018$ and $0.019$); its absence from 1.26 Mb of \textit{Moeniiplasma} and 2.50 Mb of nuclear DNA is expected by composition alone (0.75 and 0.34 copies expected; $p = 0.47$ and $0.71$) and is not evidence of mitochondrial origin.`
Also change `An unbiased scan of shared 12-mers` → `A targeted scan of 12-mers shared between the two free circles, filtered for the canonical ascomycete mt-promoter core \texttt{TATAAGTA},` and add that this reproduces the promoter observation already reported on the conjecture page.

**F6 — report the housekeeping hit honestly.** *Protects: claim 1.* **BLOCKING** (one sentence is factually false).
`manuscript.tex` §Results, current: `with zero authentic core bacterial metabolic, translational, or DNA-replication genes transferred.`
Replace with: `with no core bacterial metabolic, translational, or DNA-replication gene passing the coverage filter; the only core-annotated genes with any bitscore $\ge 50$ hit are a tRNA ligase in each chromosome (\texttt{mread185\_000243}, \texttt{DHMRE\_RS02725}), both at 7\% query coverage against the \textit{Gyromitra} circle, which we treat as partial-domain artifacts (1/125 and 1/106 unfiltered; Fisher $p = 5.63 \times 10^{-14}$ and $1.15 \times 10^{-5}$).`
Add the unfiltered counts as extra columns in `TableS1` (see R1).

**F7 — correct Fig 3C gene boxes.** *Protects: claim 7, Fig 3C.* **BLOCKING** (figure is wrong).
`scripts/08`, `gene_boxes` literal: change `(2.04, 3.99, "Packaging ATPase\n(651 aa, 9 TGA)", "#E65100")` → `(1.88, 3.83, ...)` and `(5.45, 6.55, "Scaffold\n364 aa", "#8E24AA")` → `(6.03, 7.12, ...)`; `(4.30, 5.30, ...)` → `(4.28, 5.28, ...)`. Better: compute them from the ORF store instead of hard-coding (R5). Note the `(0.32, 1.86, "ORF15/Phage\nRegion")` box conflicts with my finding that 0–1 kb of `ML121749.1` carries 931 bp at 97 % identity to a Pezizales mitogenome — check that label.

**F8 — Fig 1B label "in 5 fungi".** *Protects: claim 2, Fig 1B.* Non-blocking but trivial.
`scripts/08` line 167: `"Head Operon\n(Portal/Capsid/ATPase\nin 5 fungi)"` → `"Head Operon\n(Portal/Capsid/ATPase\nin 6 fungi)"`, or `in 5 fungi` after Win8 is removed per F1 — in which case the counts become **87/101 (86.1 %)** and the `112/133` figures in `manuscript.tex` (abstract and §Results), `README.md` bullet 2 and `ANTHROPIC_FEEDBACK.txt` §2 must change too. Decide F1 first.

**F9 — "26 MRE genomes".** *Protects: Methods integrity.* **BLOCKING.**
`manuscript.tex` Methods: `assembling 26 public \textit{Moeniiplasma}/MRE genome FASTAs and 9 annotated proteomes` and §Results `Scanning 26 public NCBI MRE genomes`. The directory contains four *Aspergillus* genomes, a 271.7-Mb *Melaleuca quinquenervia* genome, two *Phytophthora plurivora* chromosomes, a *Listeria monocytogenes* chromosome and four *Endobacterium* genomes. State the true count of Mollicutes/MRE assemblies after filtering (see R4) and add that the host/unrelated assemblies were excluded. Add the reassurance I verified: no non-MRE sequence entered any tree.

**F10 — "a priori" classification and the island label.** *Protects: claim 1.* Non-blocking.
`manuscript.tex` Methods: `Each \textit{Moeniiplasma} CDS was classified a priori by genomic coordinate and GenBank annotation into (i) prophage head islands`. The windows were drawn around the hit distribution and no CDS in them is annotated as phage. Replace "a priori" with a statement that the island boundaries were defined from the head-gene homology block, note that the region is annotated only as hypothetical/cell-division/LRR genes, report the window-perturbation sensitivity from `audit/a02_window_sensitivity.py`, and lead with the boundary-free comparison (every hit is mobile/selfish; 1/231 core housekeeping).

**F11 — ORF-length and "shattered" columns in Table S3.** *Protects: claim 2.* Non-blocking if R2 is done; blocking if not.
Either rerun per R2, or add a Table S3 footnote: `orf_aa_code4 is the longest TAA/TAG-free segment in a $\pm$900 bp window around each hit, not a start-to-stop ORF; lengths are therefore upper bounds and max_frag_aa_code1 and shattered_by_nuclear_code are computed on those segments.` Change "16 cargo loci" to 15 wherever it appears (`QB326773.1:569654-570823` yields no callable ORF), or justify keeping it.

**F12 — soften the Terfezia transcription and Tuber Nanopore claims.** *Protects: claim 7.* Non-blocking.
`manuscript.tex` §Results item 5, current: `\textbf{38 exact 100.0\%-identity transcripts} spanning \texttt{ML121749.1}, covering all four integrated head genes`. Add that the 38 contigs tile 48.7 % of the whole 20.85-kb contig at depth ~1 with no ORF enrichment (ATPase 38.6 %, Capsid 19.5 %, Scaffold 53.7 %, Portal 44.6 %, mt flank 70.4 %), so genomic carryover in the RNA library is not excluded, and disclose the read-level result (`05_terfezia_stranded_rna_expression.tsv`: 1 read on ATPase, 0 elsewhere — a slice, not the full run). Either drop the RPKM/strand-bias table or label it as based on a single read.
For item 1, change `are statistically indistinguishable from host \textit{T. shii} mtDNA` → `do not differ detectably from host mtDNA (n = 29; absence of evidence rather than evidence of equivalence)`.

**F13 — role-label provenance.** *Protects: the title claim.* Non-blocking but important for credibility.
Add to Methods that Portal/Scaffold/Capsid/ATPase assignments were taken from the coordinates reported in Conjecture #158 and propagated by homology, that no independent Pfam/HMM or structural verification was performed in this work (the four downloaded PDB structures are unused), and that the closest annotated Moeniiplasma matches are generic (`AAA family ATPase`, `P-loop NTPase family protein`, `Chromosome partition protein Smc`). Either that, or do R6.

**F14 — "INTACT"/"ABSENT" semantics.** *Protects: Fig 1C, Table S2a.* Non-blocking.
Footnote Table S2a and the Fig 1C caption: `INTACT` = ORF ≥ 70 % of reference length under code 4 (no start/stop or motif requirement); `ABSENT` = no diamond hit at E ≤ 1e-5 against the 8-sequence seed database, which is not the same as demonstrated gene loss.

### R-items (reruns)

**R1 — Table S1 with both filters.** *Protects: claim 1.* **BLOCKING** (needed for F6).
Write `audit/fixer/r1_tableS1.py` based on `audit/a01_recompute_tableS1.py` (already written and working). Inputs: `results/02_moeniiplasma_vs_all_mtdna_hits.tsv`, `data/moeniiplasma/Moeniiplasma_{CP125275_CP125275.1,LN828718_NZ_LN828718.1}.gb`. Add `core_housekeeping_hits_unfiltered` and `fisher_p_vs_core_unfiltered` columns plus the window-perturbation rows from `a02`. Command: `nice -n 10 .../python3 -I audit/fixer/r1_tableS1.py`. Output: `audit/fixer/TableS1_revised.tsv`. **Verdict changes if** the unfiltered core count exceeds ~3/125 or p rises above 1e-6 — then the enrichment claim needs rethinking, not rewording. (I measured 1/125 and 5.63e-14, so I expect it to hold.)

**R2 — proper ORF calling for the Morchella cargo.** *Protects: claim 2.* Non-blocking (F11 is the cheap alternative).
Rewrite the ORF extraction in `scripts/07b` (copy to `audit/fixer/r2_cargo_orfs.py`): require a start codon (ATG/GTG/TTG) and a terminating TAA/TAG inside the window, and report the start-to-stop ORF. Inputs: `results/02_moeniiplasma_vs_all_mtdna_hits.tsv`, `data/pezizales_mtdna/all_pezizales_mtdna.fna`. Output: `audit/fixer/TableS3_revised.tsv`. **Verdict changes if** the 38/55 TGA fraction moves materially or fewer than ~10 loci retain a real ORF — then "16 cargo loci" must shrink.

**R3 — orthology-pruned AU tests.** *Protects: claim 4.* **BLOCKING** (needed for F2).
Write `audit/fixer/r3_pruned_au.py`. For each role, start from `results/phylogeny/{role}_mre_full.faa`; drop Win8, drop fragments (< 70 % of the panel median length: *Tirmania* ATPase 329 aa, *Picoa* ATPase 467 aa, *Tirmania* Capsid 242 aa), collapse near-duplicates > 95 % identity (`GCA_021409665_70088` / `GCA_021409705_10776`), and retain only sequences in a single-linkage cluster at ≥ 40 % pairwise identity to the fungal clade. Then rerun MAFFT L-INS-i + IQ-TREE exactly as `scripts/07c` does (`-m LG+F+G4 -B 1000 -alrt 1000`, then `-z … -zb 10000 -au -g` constraint). Keep it to `-T 2 -nt 1` — the Mac is shared. Outputs: `audit/fixer/{role}_pruned_au.iqtree`, `audit/fixer/TableS4_revised.tsv`.
**Verdict changes:** if Portal still rejects monophyly (expected), the paper's thesis stands. If Capsid stops rejecting after pruning, F2 must also drop Capsid and the claim becomes "Portal only" — that is a C for the "all three head genes" bullet. If ATPase splits into clean families that each reject monophyly separately, the multiple-transfer claim can be re-made properly, per family.

**R4 — filter the MRE genome set.** *Protects: Methods, claim 6 denominators.* **BLOCKING** (needed for F9).
Write `audit/fixer/r4_filter_mre.py`: read every `data/moeniiplasma/all_mre_ncbi/*.fna` header, keep only Mollicutes/Mycoplasmataceae/Moeniiplasma assemblies, and emit the kept list with accession, organism, size and GC. Output: `audit/fixer/mre_genome_manifest.tsv`. Then rerun the `a03` motif counts over the filtered set only. **Verdict changes if** the filtered MRE set shows the 12-mer enriched rather than absent — that would weaken the promoter story further.

**R5 — compute Fig 3C boxes instead of hard-coding.** *Protects: Fig 3C.* **BLOCKING** (needed for F7).
In the Fig 3C block of `scripts/08` (copy to `audit/fixer/r5_fig3.py`), derive the boxes from the same code-4 ORF enumeration used in `scripts/04` — `audit/a04_ml121749_coords.py` already does this and reproduces the seeds exactly; lift its `store` logic. Output: regenerated `fig3` into `audit/fixer/`. Verification: ATPase 1.88–3.83, Capsid 4.28–5.28, Scaffold 6.03–7.12, Portal 7.14–8.07 kb.

**R6 — Pfam/HMM confirmation of the four role assignments.** *Protects: the title claim.* Non-blocking but high value.
`hmmer` is on PATH. Fetch the relevant Pfam HMMs (Phage_capsid / Capsid_phi29, Phage_portal, Terminase_1/Terminase_6, plus AAA/AAA_22 as the competing hypothesis) and `hmmscan` `results/head_genes/{Portal,Capsid,ATPase}_all.faa`. Output: `audit/fixer/pfam_roles.tsv`. **Verdict changes if** the "ATPase" set scores better against generic AAA/P-loop families than against terminase families — then "packaging ATPase" must be renamed throughout, which would be a significant retitling. This is the single cheapest check with the largest effect on how the paper reads. Downloads are small (a few MB), well under the 1 GB limit.

**R7 — dN/dS without the cap, plus a codon model.** *Protects: claim 5.* Non-blocking if F3/F4 are done.
Copy `scripts/06`'s `strict_dnds_and_clean_tnf` to `audit/fixer/r7_dnds.py`; report `pN`, `pS`, uncapped `dN`, `dS` (NaN where pS ≥ 0.75 rather than capping), and flag saturated pairs. Add pN/pS alongside. If `codeml`/`yn00` is available, run M0 with `icode = 3` (mold/protozoan mt) on the pruned Portal and Capsid alignments from R3; otherwise state that pairwise ω is not estimable and report dN with the saturation caveat. Output: `audit/fixer/TableS2b_revised.tsv`. **Verdict changes if** Portal's unsaturated pairs also fail to show ω < 1 — then the purifying-selection claim goes entirely.

---

## Checked and found correct — do not redo

1. **Every AU-test number in Table S4 and manuscript Table 2** matches the `USER TREES` block of the three `*_mre_au.iqtree` files (logL, ΔlnL, bp-RELL, p-KH, p-SH, p-AU, both panels). No transcription errors. Panel sizes 6F+4M / 6F+8M / 6F+8M are as stated.
2. **The Nei–Gojobori genetic-code-4 site counting is correct.** TGA is treated as a sense codon, TGA/TGG as a two-fold degenerate Trp family, ATA/ATG as non-synonymous, TAA/TAG as the only stops, and multi-difference pairs are averaged over all shortest stop-free paths. The bug is the cap, not the counting.
3. **Table S3 arithmetic is right.** `sum(n_TGA_Trp) = 38`, `sum(n_TGG_Trp) = 17`, 38/55 = 69.1 %, and exactly 10 of 16 rows are `YES`. The `orf_aa_code4 = 0` row does not affect either number.
4. **The 112/133 = 84.2 % head-gene figure is arithmetically right** for the `status == "INTACT"` subset of Table S2a. Only the species count in the label ("5 fungi" vs six) and the inclusion of Win8 are at issue.
5. **The Tirmania PacBio linkage verifies.** Read `SRR8529727.23354` genuinely carries both *nad4* (E = 1.65e-56) and 1 650 bp of `WHUY01000373.1`.
6. **The 38 Terfezia RNA contigs are real** — 37/38 at exactly 100.000 % identity, most full-length within `ML121749.1`. The issue is interpretation, not the alignment.
7. **No non-MRE sequence entered any phylogeny.** Despite the contaminated genome directory, all panel members in `07c_seeds_vs_all_mre_tblastn.tsv` trace to genuine MRE assemblies.
8. **Mitochondrial provenance is supported for Terfezia, Picoa and Pseudorhizina.** Sensitive blastn vs the 28 Pezizales mitogenomes: `ML121749.1` 122.7 kb aligned, concentrated at 0–1 kb (931 bp at 97.0 % identity) and 18–21 kb, with the head-gene block at 1.8–8.1 kb carrying none — exactly the flank/insert/flank architecture claimed. `JBISWP010000003.1` 148.9 kb aligned. `JBAMAG010000634.1` 3.3 kb aligned. The *Gyromitra* and *Tuber shii* circles show ~0, which is consistent with their being free circles rather than mtDNA.
9. **The ML121749.1 seed coordinates in `scripts/04` are correct** and are reproduced exactly by independent code-4 ORF enumeration (`audit/a04`): Portal 7142–8066, Scaffold 6033–7125, Capsid 4281–5283, ATPase 1875–3828. Only the Fig 3C drawing is off.
10. **Fisher's exact tests, window arithmetic and CDS totals** (717 and 697 CDS; 23 and 28 island CDS; 125 and 106 core; 694 and 669 non-prophage) all reproduce from the GenBank files.
11. **The Euphorbia negative control is real** — no Moeniiplasma phage hit in 886 kb at bitscore ≥ 45.

## Known harmless bugs (worth a line in the code, not in the paper)

* `scripts/02` sections 3 and 7 filter on `genome == "Moeniiplasma_CP125275.1"` while the label built from the filename is `Moeniiplasma_CP125275`, so those print blocks are silently empty. The written TSV is unaffected.
* `scripts/07b` builds `prod_map` from `data/moeniiplasma/CP125275.1.gb` and `NZ_LN828718.1.gb`, which do not exist (the real names are prefixed). `prod_map` is always empty and the code falls through to the `product` column of the hits TSV, which is correct — so the output is right by luck.
* `scripts/07b` advertises "ALL 9 Moeniiplasma genomes" but globs only two files.
* `results/phylogeny/07c_ncbi_nr_blastp.tsv` is 0 bytes. "Zero hits in 75.5 M UniProtKB bacterial proteins" and a query that never returned are indistinguishable from the repo; worth confirming before the claim is repeated.
