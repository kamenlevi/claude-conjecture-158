# Conjecture #158: provenance inventory (fixer, Phase 0)

Built 2026-12-20 by reading `manuscript/manuscript.tex`, `README.md`, `ANTHROPIC_FEEDBACK.txt`, `scripts/01`-`08` (incl. `07b`, `07c`), the four supplementary tables, the three figures and every file under `results/`. Nothing in the original tree was changed. Numbers below were cross-checked by `audit/fixer/p0_number_check.py` (output in `p0_number_check.out`) plus a few one-off greps and a Logan-header lookup, all read-only.

This is an inventory, not a verdict. It says where every number comes from and whether a file and a script stand behind it. Whether the science holds is the verifier's call.

## Legend

| Code | Meaning |
|---|---|
| **OK** | A script in `scripts/` computes it, a result file holds it, and the text matches the file |
| **MISMATCH** | The file holds a different value from the text |
| **NO-SCRIPT** | The output file exists but nothing in `scripts/` writes it (an ad-hoc command was run) |
| **STDOUT** | A script computes it but only prints it; no log was saved, so no file holds it |
| **TYPED** | The number or label is typed into the figure script, or exists only in the manuscript text, with no file behind it |
| **UNREPORTED** | A result file exists and is not mentioned in the text |

## 1. Headline flags, most serious first

### 1a. Claims with no computation behind them (TYPED / NO-SCRIPT / STDOUT)

| # | Claim in text | What exists | Where it is used |
|---|---|---|---|
| P1 | **Promoter statistics**: `TTCTATAAGTAA` 1 copy on each circle, 7.48 / 6.31 per 100 kb, **24 copies in "T. shii mtDNA"**, 4.07 per 100 kb, 0 in 1.26 Mb *Moeniiplasma* (binomial p = 5.11e-4), 0 in 2.50 Mb nuclear (p = 1.33e-4) | No script computes any of it. `07b` (lines 125-164) only prints the number of shared 12-mers and counts three short motifs (the 8-mer `TATAAGTA` and 9-mers `ATATAAGTA`, `TTATAAGTA`; not this 12-mer) in the *Moeniiplasma* FASTAs. No binomial test, no host-mtDNA count, no nuclear count and no rate per 100 kb exist anywhere in `scripts/`. | abstract, §3.5(3), Fig 3C callout (typed), Discussion, README, feedback |
| P2 | **"T. shii mtDNA"** (24 copies; "host mtDNA contigs 589.6 kb"; Nanopore "host mtDNA" reads) | The reference called MTDNA is *Tuber calosporum* `NC_053885.1` (287,403 bp) plus *T. panzhihuanense* `CM115277.1` (302,175 bp) = 589,578 bp (`scripts/05` lines 157-159; checked in `results/raw_verification/tuber_shii_panel_ref.fna`). No *T. shii* mitochondrial contig is used anywhere. | §2.5, §3.5(1) and (3), Fig 3A labels ("Host mtDNA") |
| P3 | **Tirmania PacBio read links *nad4* to the phage block** (7,900 bp read, 326 aa, 196 bits, E = 1.65e-56) | `results/raw_verification/tirmania_pb_vs_mtprots.tsv` and `tuber_calosporum_mt_prots.faa` hold it, but no script writes either. `scripts/05` (lines 229-242) runs `blastn` against nucleotide mtDNA, not the `blastx` against mt proteomes that the methods describe. The 196 bits, E-value and "*nad4*" come from the *Tuber calosporum* protein at 50.3% identity. The E-value and read ID are typed again in the `08` callout (lines 533-534). | abstract, §3.5(3), Fig 3C callout |
| P4 | **RNA-seq: "38 exact 100% transcripts spanning all four head genes"; "k-mer coverage 2.1-5.5x phage vs 2.7-20.9x flank"** | `results/raw_verification/terfezia_logan_rna_vs_ML121749.tsv` (38 rows, all 100.0%) has no writer. The depth ranges are not in any file; I reproduced them from the `ka:f:` field of the Logan contig headers (phage region 2.1-5.5x, flank 2.7-20.9x), so they are real but only recoverable by hand. The 38 contigs are 66-1,124 bp and together cover 10,145 of 20,850 bp (49%), including intergenic stretches. | abstract, §3.5(4), Fig 3C |
| P5 | **Stranded raw-read RNA mapping result is not reported.** `scripts/05` maps 205,173 stranded SRR4051876 reads onto `ML121749.1`. | `results/raw_verification/05_terfezia_stranded_rna_expression.tsv`: **1 read in total** (1 on the ATPase gene, 0 on Capsid, Scaffold, Portal, ORF15, flank). The manuscript cites only the Logan-contig result. | omitted from the paper |
| P6 | **Walker A/B motifs "intact"**, quoted strings `GPPGIGKS/IILLDE`, `GDPGLGKS/LIFFDE` | `scripts/04` (line 208) tests Walker A only, with regex `[AG].{4}GK[TS]`, and stores a boolean. **Walker B is never tested** in any script (`06`'s docstring promises "Walker A/B/Arginine-finger" but the code has none). The motif strings are not in any output table; they can only be read off the alignments by eye. "Walker A/B lost" in *Tirmania* is also unsupported (only the boolean `walker_a = False`). | §3.3, abstract, Discussion |
| P7 | **TGA at conserved Trp columns: 14/15 (93.3%) Portal, 15/18 (83.3%) Capsid** | No file holds these counts. `06_strict_dnds_table4.tsv` has per-pair `tga_at_W`/`tot_W` (Portal max 4, Capsid max 5); neither 15 nor 18 can be derived from it. | §3.2 |
| P8 | **"100% of intact fungal head genes would be shattered under nuclear Code 1"** | Never computed. `07b` translates under Code 1 only the 16 *Morchella* cargo ORFs. For the head genes the "100% shattered" is a typed string in the `08` Fig 1B annotation (line 182) and typed text. | abstract, §3.2, Fig 1B, README |
| P9 | **Sensitivity AU tests excluding *Morchella* Win8** (Table 2 rows 4-6, TableS4 lower half, Fig 2B orange bars) | The `*_nm_*` files exist (`Portal_nm_au.iqtree` etc.) but **no script runs them**: they come from ad-hoc IQ-TREE commands. `08` only parses the `.iqtree` reports. The numbers do match those reports (see 3.5). | abstract, §3.4, Table 2 |
| P9b | `04_dnds_table4_pairwise.tsv`, `06_iqtree3_au_test_summary.tsv`, `04_tetranucleotide_amelioration.tsv` | Written by `04`/`06` but not used by `08` or the text. See 1c for what two of them say. | not used |
| P10 | **Prophage windows** (154-166 kb and 207-211 kb on CP125275.1; 269-287 kb on LN828718.1) and the `core_cell_re` regex | Typed in both `03` (lines 100-110) and `08` (lines 47-58). No derivation file; the text says "classified a priori", but `02` prints the neighbourhood of every hit to find the boundaries (lines 188-203). The verifier's `audit/a01`, `a02` look at this. | abstract, §2.2, Table 1, Fig 1A |
| P11 | **"Manual inspection of all non-prophage hits revealed they consist exclusively of mobile elements"**; "Euphorbia returned only plastid-derived *rpoB/rpoC/rps12/rpl16*" | `03` prints the 'Bacterial_Housekeeping' hits to the console only; no annotated list of the 29 + 20 non-prophage hits was saved. The Euphorbia hits are in `02_moeniiplasma_vs_all_mtdna_hits.tsv` (16 hits >= 50 bits, top 432 bits, *rpoB*), but the "plastid-derived" reading is the author's. | §3.1, Discussion |
| P12 | **"GenBank nuclear gene prediction on ML121749.1 introduces spurious introns around internal TGA"** | Observed by eye in the `.gb`; no script or file. | §3.2 |
| P13 | **Fig 3C gene boxes and counts**: `L_ml = 20850`, box coordinates (ATPase 2.04-3.99 kb, Capsid 4.30-5.30, Scaffold 5.45-6.55, Portal 7.14-8.07, XerC 8.53-9.34, "phage-associated region" 11.17-20.80), box labels ("651 aa, 9 TGA", "334 aa", "364 aa", "308 aa"), legend "n = 38 contigs" | All typed (`08` lines 492, 503, 507-515). They disagree with the coordinates `scripts/04` and `05` use for the same genes (ATPase 1,875-3,828; Capsid 4,281-5,283; **Scaffold 6,033-7,125**; Portal 7,142-8,066): the Scaffold box is drawn about 0.6 kb too far left and the ATPase box about 0.17 kb right. The ORF coordinates are never saved (`orf_store` in `04` is in memory only). | Fig 3C |
| P14 | **Other typed figure strings** | `08`: Fig 1A tick labels "(717 CDS)", "(697 CDS)" (line 132); Fig 1B "100% shattered under Code 1" and "10/16 (62.5%) shattered" (lines 182-183); Fig 1C region labels "FREE CIRCLES (100% Intact)" and "INTEGRATED mtDNA (Progressive Decay)" (lines 234-235); Fig 2A threshold annotations; Fig 2 tree branch cap at 1.35 (line 265, hides the 4.10 *Morchella* Portal branch); Fig 3A y-ticks. Only the Fig 1A and 1B counts have a file behind them. | Figs 1-3 |
| P15 | **Stdout-only numbers.** No run logs were saved. | The *T. shii* Nanopore circle-vs-mtDNA MWU **p = 0.898** and "0 chimeric circle-mtDNA junctions" are printed by `05`/`07` and recomputed inside the Fig 3A plotting code, but `07_tuber_shii_nanopore_3way_stats.tsv` stores only the p-values against nuclear. The circle contig depths (71-104x) and GC are in the Logan headers and `06_clean_tetranucleotide_similarity.tsv` but not summarised anywhere. | abstract, §3.5(1) |

### 1b. Text number disagrees with its file (MISMATCH) or with the data

| # | Text | File / data |
|---|---|---|
| M1 | *NZ_LN828718.1* non-prophage Fisher **p = 1.78e-6** (manuscript §3.1 and Table 1 text, README is silent, `ANTHROPIC_FEEDBACK.txt` item 1) | `tables/TableS1…tsv` `fisher_p_vs_nonprophage` = **4.30e-6** (`08` computes it; the 1.78e-6 appears nowhere in any file). The core-comparison p-values (3.73e-15, 1.49e-6) and the CP125275.1 non-prophage p (1.83e-14) match. |
| M2 | "**26 public NCBI *Moeniiplasma*/MRE genomes**", "scanning 26 public NCBI MRE genomes ... 265 hits" | The 26 FASTAs in `data/moeniiplasma/all_mre_ncbi/` are: **14 MRE** (7 *Moeniiplasma* GCA_0214096xx/7xx, 2 Mycoplasmataceae MAGs GCA_00101768/7705, CP125274-77, LN828718), plus **12 non-MRE**: 4 *Aspergillus* genomes (GCA_003184585/625/645/685, 31-43 Mb each), 1 *Melaleuca quinquenervia* genome (GCA_030064395.1, 272 Mb), 4 *Endobacterium* genomes (Rhizobiales), CP125272/CP125273 (*Phytophthora plurivora* chromosomes) and CP125278 (*Listeria*). 23 of the 265 tblastn hits fall in the non-MRE genomes. Every sequence that reached a tree is from a genuine MRE genome (checked from the panel IDs), so the AU results are not directly affected, but the count and wording are wrong. The accession list is hand-typed in `07c` (lines 59-65) and no manifest records what was downloaded. |
| M3 | Fig 1B left bar labelled "Head Operon ... **in 5 fungi**"; text "112/133 (84.2%)" | The 112/133 sums the INTACT rows of **6** taxa, including *Morchella* Win8 (25 TGA / 7 TGG), whose Portal and Capsid hits score only 73.6 and 44.3 bits. Without it: 87/101 (86.1%). The 84.2% is arithmetically right for the file. |
| M4 | "**16** non-redundant non-head loci", "**10/16 shattered**" | One of the 16 rows (*M. galilaea* 569,654-570,823, LRAT, 189 bits) has `orf_aa_code4 = 0`: no ORF was extracted, so it contributes 0 TGA / 0 TGG and counts as "not shattered". Real ORFs: 15. The 38/55 (69.1%) and 10 shattered are what the file holds. |
| M5 | "closely related ortholog pairs exhibit equally strong purifying constraint (ATPase 0.128; 0.268)", discussion "dN/dS ≈ 0.14-0.31" | These are the **two lowest** ATPase pairs. ATPase medians are **0.729** (fungal-fungal, range 0.128-0.909) and **0.827** (fungal-*Moeniiplasma*, 0.268-0.861); Fig 2A shows this, the text does not. |
| M6 | Capsid fungal-*Moeniiplasma* median dN/dS **0.140** | Median dS for these pairs is 2.718, the Jukes-Cantor cap in the code (`min(pS, 0.73)`); 6 of 45 pairs are at the cap. dN/dS there is dN divided by a saturated dS, not an estimate. |
| M8 | LRAT "up to 48.3% identity, 189 bits" (§3.2) | The two numbers belong to different loci (see 3.3). Also: 3 of the 16 cargo loci score below 50 bits (48.1, 46.2, 46.2), under the 50-bit rule used for Table 1, and the TGA counts are per whole ORF (up to 633 aa, extended to the first start codon inside a +/-900 bp window), whereas the homologous hit can be only 24-254 aa. |
| M7 | "1,416 CDS" (docstring of `02`) | 717 + 697 = 1,414 queries (`moeniiplasma_all_cds.faa` has 1,414 headers). Text uses 1,414. |

### 1c. Result files that exist but the manuscript does not mention (UNREPORTED)

| File | What it says |
|---|---|
| `results/phylogeny/06_iqtree3_au_test_summary.tsv` | The earlier **strict-ortholog** AU tests: Capsid (5 fungal + 3 *Moeniiplasma*) ΔlnL = 16.2, **p_AU = 0.0668**; ATPase (5 + 2) ΔlnL = 6.6e-6, **p_AU = 1.0**. Monophyly was **not** rejected there. The headline tests (07c) use bigger MRE panels. Portal was skipped (too few taxa). |
| `results/raw_verification/05_terfezia_stranded_rna_expression.tsv` | 1 read in all features (see P5). |
| `results/raw_verification/morchella_win8_ont_head_hits.tsv` | The Morchella 2015-Win8 ONT contigs hit the ATPase seeds at only 62 and 42 bits (22-43% identity); no Portal or Capsid hit. The manuscript uses Win8 as a six-taxon member of every tree. |
| `results/phylogeny/07c_ncbi_nr_blastp.tsv` | Empty (0 bytes); no script writes it. |
| `results/head_genes/04_tetranucleotide_amelioration.tsv` | An older run where the "Tuber shii circle" had 43.3% GC (contaminated); superseded by `06_clean_tetranucleotide_similarity.tsv`, which is the one cited. |

### 1d. Things that stop a clean rerun

* All ten scripts hard-code `BASE = "/Users/kamen/.gemini/antigravity/scratch/conjecture-158"`. Scripts `05` and `07` also call `/Users/kamen/.gemini/antigravity/scratch/conjecture-235/.venv/bin/python3` and a **helper from another project** (`conjecture-235/scripts/fastq_sanitize.py`, 17 lines; I have a vendored copy ready in `scaffold/`).
* `07` hard-codes six EBI BLAST job IDs (lines 49-56) that expire; the results are cached as `results/phylogeny/ebi_bact_*.txt`.
* `05`/`07` stream a **prefix** of each FASTQ with `curl --range 0-N --max-time 240`; a timeout silently truncates the slice. The 205,173 / 24,818 / 3,097 / 6,712 reads in the `*_nreads.txt` files are the only record. The circle/mtDNA Nanopore reads come from a 180 MB slice and the nuclear reads from a *different* 100 MB slice of the same run.
* `data/pdb/` (117 MB; 6QYD, 1FOU, 7JQ6, 5HD9) is downloaded by `01` and used by nothing.
* `07b` looks for `data/moeniiplasma/CP125275.1.gb` and `NZ_LN828718.1.gb`, names that do not exist (the files are `Moeniiplasma_CP125275_CP125275.1.gb` etc.). Harmless: it falls back to the `product` column.
* `07`'s UniProt-panel AU section never produced output (`07_full_panel_iqtree3_au_tests.tsv` does not exist); superseded by `07c`.
* Table 1 in the compiled PDF runs off the right margin (the "Fisher p" column is cut off; Overfull hbox 100.7 pt). Present in the shipped PDF too.

## 2. Figure lineage

| Fig / panel | Data read | Computed in `08` | Typed in `08` |
|---|---|---|---|
| 1A | TableS1 (from `02` hits + the two GenBank files) | bars, Fisher p labels | tick labels with CDS counts |
| 1B | TableS2a inventory (INTACT rows), TableS3 (`07b`) | TGA/(TGA+TGG) for both bars | "in 5 fungi" (6 are used), "100% shattered", "10/16 (62.5%) shattered", x-limit text |
| 1C | TableS2a inventory | grid colours and cell text (status, length, TGA, Walker A) | row labels, free-circle/integrated bracket text |
| 2A | `06_strict_dnds_table4.tsv` (TableS2b) | box plots, medians | threshold-line annotations |
| 2B | `07c_full_mre_au_tests.tsv` + `*_nm_au.iqtree` | bars, ΔlnL and p_AU labels | none |
| 2C-E | `{Portal,Capsid,ATPase}_mre_unconstrained.treefile` | cladograms, support labels (shown only if UFBoot >= 85 or SH-aLRT >= 90) | branch-length cap 1.35 (not annotated on the figure) |
| 3A | `tuber_shii_ont_SRR41478670.sorted.bam`, `ts_ont_nuc.bam` | violin, MWU p (0.898, 7.25e-7) | y-tick labels |
| 3B | `06_clean_tetranucleotide_similarity.tsv` | heat map | none |
| 3C | `terfezia_logan_rna_vs_ML121749.tsv` (NO-SCRIPT) | coverage track | contig length, all gene boxes and labels, "n = 38", whole callout box (P3, P1 numbers) |

## 3. Claim-by-claim inventory

Section and claim numbers refer to `manuscript.tex`. "File" is relative to the project root.

### 3.1 Data and methods counts

| Claim | Text | Script | File | Status |
|---|---|---|---|---|
| 11 focal contigs | §2.1 | `01` (`NAMED_NUCCORE`) | `data/contigs/*`, `results/01_named_contigs.tsv` | OK (11 files) |
| 28 Pezizales mitogenomes, 7.0 Mb, up to 583.7 kb | abstract, §2.1 | `01` (Entrez query on `Pezizales`, `mitochondrion[Filter]`, 20 kb-2 Mb) | `data/pezizales_mtdna/all_pezizales_mtdna.fna`, `results/01_pezizales_mtdna_catalog.tsv` | OK numerically (28 records, 7,081,652 bp, max 583,697). The query does not select "complete" genomes. |
| CP125275.1 717 CDS; NZ_LN828718.1 697 CDS; 1,414 total | abstract, §2.1, §2.2 | `02`, `08` | TableS1 `total_cds`; `results/scan_tmp/moeniiplasma_all_cds.faa` (1,414) | OK |
| 26 MRE genomes, 9 proteomes | abstract, §2.1, §2.4, §3.4 | `07c` | `data/moeniiplasma/all_mre_ncbi/` | **MISMATCH** (M2): 14 of 26 are MRE. 9 proteomes = 2 + 7: OK. |
| 75,545,453 UniProtKB bacterial proteins | abstract, §3.4 | `07` (EBI BLAST, cached) | `results/phylogeny/ebi_bact_*.txt` (header: 75,545,453 sequences) | OK |
| UniProt search: 0 Portal/Capsid hits, ATPase only Lon <= 116 bits | §3.4 | `07` | `ebi_bact_Portal_*`, `ebi_bact_Capsid_*` ("No hits found"); `ebi_bact_ATPase_*` top hit 107 bits Lon. "<= 116" not checked line by line. | OK (Portal/Capsid), partly checked (ATPase) |
| 265 tblastn hits | §3.4 | `07c` | `results/phylogeny/07c_seeds_vs_all_mre_tblastn.tsv` (265 lines) | OK, but 23 are in non-MRE genomes |
| IQ-TREE 3 v3.1.4, LG+F+G4, 1,000 UFBoot + 1,000 SH-aLRT, 10,000 RELL | §2.4 | `07c`, `iqtree3 --version` = 3.1.4 | `.iqtree` reports | OK (no model selection was run; the model is fixed) |
| Portal 6F+4M, Capsid 6F+8M, ATPase 6F+8M | §2.4, Table 2 | `07c` | `results/phylogeny/*_mre_full.faa` | OK (counted) |
| Tuber shii circle 15,858 bp, 31.56% GC, 71-104x | §2.5 | `04`/`06` | `06_clean_tetranucleotide_similarity.tsv` (15,858; 31.56); Logan `ka:f:` headers 70.6-104.1 | OK except depth range lives only in contig headers |
| Nuclear control 2.50 Mb, 44-52% GC, 25-45x | §2.5, §3.5 | `07` | `tuber_shii_nuclear_2mb.fna` (2,504,971 bp) | OK |
| Host mtDNA 589.6 kb | §2.5 | `05` | `tuber_shii_panel_ref.fna` | OK as a number; label wrong (P2) |
| 12-mers / promoter | §2.5 | `07b` (partial) | none | NO-SCRIPT (P1) |
| `blastx` of PacBio reads vs mt proteomes | §2.5 | not in `scripts/` | `tirmania_pb_vs_mtprots.tsv` | NO-SCRIPT (P3) |
| Logan RNA contigs vs ML121749.1 by `blastn >= 99%` | §2.5 | not in `scripts/` | `terfezia_logan_rna_vs_ML121749.tsv` | NO-SCRIPT (P4) |

### 3.2 Enrichment (§3.1, Table 1, TableS1, Fig 1A)

| Claim | Text value | File value | Status |
|---|---|---|---|
| CP125275.1 prophage 15/23 (65.2%) | text | TableS1: 15, 23, 65.2 | OK |
| CP125275.1 core 0/125; Fisher p | 3.73e-15 | 3.7303e-15 | OK |
| CP125275.1 non-prophage 29/694 (4.2%); p | 1.83e-14 | 1.828e-14 | OK |
| LN828718.1 prophage 8/28 (28.6%) | text | 8, 28, 28.6 | OK |
| LN828718.1 core 0/106; p | 1.49e-6 | 1.4917e-6 | OK |
| LN828718.1 non-prophage 20/669 (3.0%); p | **1.78e-6** | **4.295e-6** | **MISMATCH** (M1) |
| "Core housekeeping = 15-17% of the chromosome" | §3.1 | 125/717 = 17.4%, 106/697 = 15.2% | OK (derived) |
| Strong-hit rule `alen/qlen >= 0.25 or bitscore >= 80`, E <= 1e-6, bits >= 50 | §2.2 | `03` lines 90-115, `08` lines 45-60 | OK; the thresholds are typed |
| Euphorbia: 886 kb, zero *Moeniiplasma* prophage hits | §3.1 | `OY755230.1` = 886,364 bp; 02 hits file has 16 Euphorbia hits >= 50 bits, top *rpoB* 432 bits | OK for length; the reading "plastid-derived" is not computed (P11) |

### 3.3 Cargo and TGA (§3.2, TableS3, Fig 1B)

| Claim | Text | File | Status |
|---|---|---|---|
| 16 loci in *M. galilaea* + *M. crassipes* | 16 | `07b` TSV: 16 rows (9 + 7) | OK (see M4: 15 with an ORF) |
| TGA 38/55 = 69.1% | 38/55 | 38, 17 | OK |
| 10/16 shattered | 10/16 | `shattered_by_nuclear_code == YES`: 10 | OK, includes the no-ORF row as "NO" |
| Soj/ParA 300 aa, 53.6% id, 267 bits, `QB326773.1:562715-563494` | text | row 1: 53.6, 267, 562715-563494, 300 aa | OK |
| LRAT "up to 48.3% identity, 189 bits" | text | the 189-bit locus has 35.7% identity (and no ORF extracted); the 48.3% locus scores 48.1 bits (E = 3.1e-6) | **MISMATCH** (M8): two different loci merged into one claim |
| prophage hypotheticals up to 77.6% | text | max pident 77.6 | OK |
| Head operon TGA 112/133 = 84.2% | text | 112, 133 over 21 INTACT rows, 6 taxa | OK but M3 |
| Portal 14/15, Capsid 15/18 at conserved Trp | text | none | TYPED (P7) |
| 100% shattered under Code 1 | text, Fig 1B | none | TYPED (P8) |

### 3.4 Head-operon inventory and selection (§3.3, TableS2a, TableS2b, Fig 1C, Fig 2A)

| Claim | Text | File | Status |
|---|---|---|---|
| Both circles have 4/4 head genes intact | text | inventory: Gyromitra and Tuber shii circle rows all INTACT (length >= 70% of a hard-coded reference length; the T. shii Scaffold has 80.5 bits) | OK per file; "intact" = a length rule (`04` line 187-209) |
| Walker A/B on circles | text | Walker A boolean only | P6 |
| *Tirmania*: Portal + Capsid kept, Scaffold 163 aa, ATPase 329 aa; *Morchella* Win8 no Scaffold; *Pseudorhizina* 154-aa Capsid only | text | inventory | OK |
| Portal F-F: 10 pairs, 0.099-0.304, median 0.213 | text | 10; 0.099; 0.304; 0.213 | OK |
| Portal F-M: median 0.194, range 0.145-0.303 | text | 0.194; 0.1445-0.3031; 5 pairs | OK |
| Capsid F-F: 0.201-0.373, median 0.308 | text | same | OK |
| Capsid F-M: median 0.140, range 0.108-0.184 | text | same, but dS capped (M6) | OK numerically |
| ATPase 0.128 (*Terfezia*-*Picoa*) and 0.268 (*Gyromitra*-*Moeniiplasma*) | text | rows exist (0.1277; 0.2679) | OK for those rows; M5 |
| dS > 1.0 for deep ATPase comparisons | text | ATPase dS median 1.14 | OK |
| "median 0.213 fungal-fungal" etc. in abstract | abstract | OK | OK |
| dN/dS method: Nei-Gojobori, Jukes-Cantor, MAFFT L-INS-i back-translation, codon pairs >= 80 | §2.3 | `06` (lines 212-304); JC cap `min(p, 0.73)` | OK; the cap is not described in the text |

### 3.5 Trees and AU tests (§3.4, Table 2, TableS4, Fig 2B-E)

Checked against `results/phylogeny/*_mre_au.iqtree` and `*_nm_au.iqtree` (`p0_number_check.out`):

| Gene / panel | ΔlnL | p_SH | p_AU | File | Status |
|---|---|---|---|---|---|
| Portal full | 47.431 | 0.0075 | 0.00316 | `Portal_mre_au.iqtree` | OK |
| Capsid full | 164.27 | 0 (< 1e-4) | 5.72e-42 | `Capsid_mre_au.iqtree` | OK |
| ATPase full | 1004.7 | 0 | 5.43e-54 | `ATPase_mre_au.iqtree` | OK |
| Portal excl. Win8 | 49.558 | 0.0014 | 0.0018 | `Portal_nm_au.iqtree` | OK file; no script (P9) |
| Capsid excl. Win8 | 127.17 | 0 | 1.5e-6 | `Capsid_nm_au.iqtree` | OK file; no script |
| ATPase excl. Win8 | 904.84 | 0 | 1.67e-41 | `ATPase_nm_au.iqtree` | OK file; no script |

* The p_AU values near 1e-42 to 1e-54 and the ATPase p_KH/p_SH of exactly 0 are IQ-TREE output at 10,000 RELL replicates; the file holds them.
* Node support quoted in §3.4 (99.1/96, 94/96, 92/82, 90.9/92, 100/100, 98.7/96, 97.2/95 ...) is in `*_mre_unconstrained.treefile` node labels; not individually checked in Phase 0 (the Phase 1 subagent number check covers it).
* The earlier strict-panel tests in `06_iqtree3_au_test_summary.tsv` do not agree (UNREPORTED, 1c).

### 3.6 Raw-data checks (§3.5, Fig 3)

| Claim | Text | File | Status |
|---|---|---|---|
| Circle Nanopore reads n = 29, median 750, mean 1,062, 0.0% >= 10 kb | text | `05_tuber_shii_nanopore_lengths.tsv`, `07_tuber_shii_nanopore_3way_stats.tsv` | OK |
| mtDNA n = 453, median 701, mean 1,086 | text | same | OK; reference is other *Tuber* species (P2) |
| Nuclear n = 214, median 1,936, mean 3,737, 7.5% >= 10 kb | text | `07_...3way_stats.tsv` | OK; different FASTQ slice (1d) |
| circle vs nuclear p = 7.25e-7; mtDNA vs nuclear 1.45e-31 | text | `07_...3way_stats.tsv` | OK |
| circle vs mtDNA p = 0.898 | text | none | STDOUT (P15) |
| zero chimeric circle-mtDNA junctions | text | none | STDOUT (P15) |
| Tetranucleotide 0.951-0.972 (Tuber mt), 0.971-0.979 (prophage), 0.806-0.812 (nuclear), GC 31.7/31.6/31.4/33.3/46.6 | text | `06_clean_tetranucleotide_similarity.tsv` | OK (Terfezia GC is 31.45, text says 31.4) |
| Promoter: all numbers | text | none | NO-SCRIPT (P1) |
| PacBio read `SRR8529727.23354`, 7,900 bp, nad4 326 aa 196 bits E 1.65e-56 | text | `tirmania_pb_vs_mtprots.tsv`, `tirmania_pb_vs_pezmt.tsv` | NO-SCRIPT (P3) |
| 38 exact RNA contigs; 2.1-5.5x vs 2.7-20.9x | text | `terfezia_logan_rna_vs_ML121749.tsv` | NO-SCRIPT (P4) |

### 3.7 Text-only statements with no number to trace

* "Four separate fungal lineages each pair with distinct MRE homologs" (ATPase) and the rest of the tree-topology narrative in §3.4 are read off the unconstrained trees.
* "released December 17, 2026", "Anthropic conjecture's own limitations" and the quoted conjecture-page claims (e.g. *Morchella* Win8 having "a disrupted packaging ATPase", which the inventory contradicts by calling it INTACT 751 aa) were not checked against the conjecture page in Phase 0.
* All literature citations (`ezawa2023`, `longley2023`, `milner2021`, `sakuta2026`, `zumkeller2023`, `zurcher2022`) are unverified in Phase 0; a real-reference check belongs in Phase 1.

## 4. What Phase 1 should add

1. A single script (e.g. `audit/fixer/…`) that computes every P1-P8 and P13 quantity from archived inputs and writes them to files, so the text and Fig 3C callout can read them.
2. A manifest of the MRE panel (accession, organism, role) and a rewrite of the "26 genomes" wording.
3. A `manuscript_numbers.tsv` mapping every number in the final text to its file and column (the pattern used in #235), verified by a subagent.
4. A path fix and the vendored `fastq_sanitize.py`, so scripts run from a clean checkout.

## 5. Status after the fixer rounds (2026-12-20)

Items 1-4 above are done: `r9_numbers.py` writes `audit/manuscript_numbers.tsv` (every number in the paper, README, feedback and CHANGELOG, checked by `r9b_check_text_numbers.py`); `r4_filter_mre.py` writes the MRE manifest; the path fix and vendored `fastq_sanitize.py` are applied by `scaffold/release_prep.py` (dry run by default; `--apply` waits for the author's go-ahead).

Results that had no script in the first analysis now have one: the motif counts (`r4b`, `r12`), the PacBio read alignment and the RNA-contig alignment (`r13`), the pruned AU tests (`r3`, `r11`), the Pfam role scan with controls (`r6`, `r10`), the length and decoy controls (`r10`) and the test inventory (`r14`). Still without a reproducible script: the first-analysis RNA table of 38 contigs (superseded by `r13`), the earlier unscripted Portal AU run (p = 1.8e-3, quoted once as a seed-like repeat), and the NCBI nr search output (empty).

### 5b. Verdict-A round (second adversarial check)

New scripts: `r15_target_split.py` (focal contigs vs 28 mitogenome records, length-matched expectation by class, alignment counts), `r16_win8_check.py` (blastp of the three Win8 ORFs against all 1,414 *Moeniiplasma* CDS; Logan k-mer abundance of the contig against three other Win8 unitigs), `r17_native_tga.py` (TGA share in stop-to-stop segments of at least 250 codons of the two *Morchella* mitogenomes). `r10_controls.py` gained part D (24 six-frame ORFs of the *Gyromitra* contig against the 1,061-HMM panel). `r14_test_inventory.py` was rewritten (244 p-values, 39 exact repeats, bounds for p_AU below 1e-4). `r9_numbers.py` carries the new rows, including the values read from the conjecture page (ids starting `page.`; source = the page, script `-`).

Status of what the page reports and this work did not test (each is listed in the paper's Limitation 2): the structure-based and profile-based role evidence, the Goldman–Yang branch-model dN/dS, the 18-fold capsid divergence, the 7-of-79-species survey, the yellow-morel ATPase remnant (18 of 19), the 124 Win8 and at-least-36 Tirmania read counts (one Tirmania read was recovered), the RNA read-start enrichment, the 17,218-bp *T. shii* circle, the *Euphorbia* head genes (no window CDS hits OY755230.1 here).

`r9b_check_text_numbers.py` checks only that every numeric token in a text appears somewhere in the manifest; a token that matches an unrelated number passes. The semantic check was done by a second reader (a read-only subagent, twice).
