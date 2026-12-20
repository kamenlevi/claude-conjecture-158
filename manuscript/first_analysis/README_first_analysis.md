<!-- First-analysis file (Google Antigravity), kept unchanged except that the author's e-mail and local paths were removed. Superseded by the README in the repository root; its claims are NOT current. -->

# Independent Computational Audit and Extension of Claude Conjecture #158

**Conjecture #158:** *"The mitochondria of some truffles and morels may have acquired capsid genes from tailed bacteriophages"* (`https://conjectures.claude.com/`)

**Author:** Kamen Petrov Levi (Independent Researcher, `[author e-mail removed]`, ORCID: `0009-0003-1626-5919`)

## Key Findings
1. **Passive lysed-endobacterium DNA capture decisively refuted (`TableS1`, Fig. 1A):** Prophage head-island CDS on complete *Moeniiplasma* chromosomes transfer into Pezizales mtDNA at **65.2% (15/23)** in `CP125275.1` and **28.6% (8/28)** in `NZ_LN828718.1`, versus **0.0% (0/125 and 0/106)** of core bacterial cellular housekeeping genes (two-sided Fisher $p = 3.73 \times 10^{-15}$ and $p = 1.49 \times 10^{-6}$). Plant *Euphorbia lathyris* mtDNA (`OY755230.1`) has zero *Moeniiplasma* phage hits.
2. **Follow-up #2 answered directly (`TableS3`, Fig. 1B):** Complete NCBI mitogenomes of *Morchella galilaea* (`QB326773.1`) and *M. crassipes* (`MN542893.2`) harbor **16 non-head *Moeniiplasma* mobile cargo loci** (`Soj/ParA`, `LRAT/NlpC`, prophage hypotheticals) using `TGA` for **69.1%** of tryptophans (10/16 shattered by nuclear Genetic Code 1), alongside **84.2% `TGA`** (100% shattered by Code 1) in intact fungal head operons.
3. **Episomal preservation vs. integrated decay & purifying selection (`TableS2a/b`, Fig. 1C, Fig. 2A):** Both free circles (*Gyromitra* 13.3 kb & *Tuber shii* 15.9 kb) keep 4/4 head genes 100% intact with catalytic Walker A/B ATPase motifs and share the exact Pezizales mitochondrial promoter `TTCTATAAGTAA` (24 copies in *T. shii* mtDNA; 0 in 1.26 Mb *Moeniiplasma*, $p = 5.11 \times 10^{-4}$; 0 in 2.50 Mb nuclear DNA, $p = 1.33 \times 10^{-4}$). Exact Genetic-Code-4 $d_N/d_S$ confirms purifying selection in Portal (med `0.213`/`0.194`) and Capsid (med `0.308`/`0.140`).
4. **Full-MRE IQ-TREE 3 AU tests reject single transfer across all 3 head genes (`TableS4`, Fig. 2B–E):** Across 26 NCBI MRE genomes, single-transfer fungal monophyly is rejected for Portal ($p_{\text{AU}} = 3.16 \times 10^{-3}$), Capsid ($p_{\text{AU}} = 5.72 \times 10^{-42}$), and Packaging ATPase ($p_{\text{AU}} = 5.43 \times 10^{-54}$), and remains strongly rejected in sensitivity tests excluding the long-branch *Morchella* Win8 copy ($p_{\text{AU}} = 1.80 \times 10^{-3}$, $1.50 \times 10^{-6}$, $1.67 \times 10^{-41}$).
5. **Multi-modal raw verification (Fig. 3):** *T. shii* Nanopore read lengths match mtDNA ($p = 0.898$) vs. nuclear DNA ($p = 7.25 \times 10^{-7}$); *Tirmania* PacBio read `SRR8529727.23354` links mt-`nad4` ($E = 1.65 \times 10^{-56}$) to the phage block; and 38 exact 100%-id RNA-seq transcripts (`SRR4051876`) span all four head genes in *Terfezia boudieri* (`ML121749.1`).

## Repository Layout
- `manuscript/manuscript.pdf` & `manuscript/manuscript.tex` — Compiled publication-grade manuscript
- `ANTHROPIC_FEEDBACK.txt` — Structured feedback ready for submission
- `figures/fig1..fig3.{png,pdf}` — 300 DPI publication figures
- `tables/TableS1..TableS4.tsv` — Supplementary data tables
- `scripts/01..08_*.py` — Fully reproducible end-to-end analysis scripts
