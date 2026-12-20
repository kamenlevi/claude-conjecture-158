# An independent computational test of Claude Conjecture #158: *Moeniiplasma*-related genes in Pezizales mitochondrial DNA

**Author:** Kamen Petrov Levi (independent researcher) · ORCID [0009-0003-1626-5919](https://orcid.org/0009-0003-1626-5919)
**Conjecture:** [Claude Conjectures #158](https://conjectures.claude.com/genome-gazing/158), *"The mitochondria of some truffles and morels may have acquired capsid genes from tailed bacteriophages"*
**Paper:** [`manuscript/manuscript.pdf`](manuscript/manuscript.pdf) (source: `manuscript/manuscript.tex`)
**Preprint:** Levi KP (2026). Zenodo. [doi:10.5281/zenodo.25461915](https://doi.org/10.5281/zenodo.25461915)
**Archive:** [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25461481.svg)](https://doi.org/10.5281/zenodo.25461481)

## What this is

The conjecture proposes that portal, major-capsid and packaging-ATPase genes of tailed phages, closest to those of *Candidatus* Moeniiplasma (Mollicutes-related endobacteria, MRE) of fungi, sit in the mitochondrial genomes and in small circular elements of some Pezizales (truffles, false morels, morels). This repository re-tests it with public data only (NCBI, ENA, Logan assemblies, UniProt).

**Several of the first analysis's headline results did not survive an independent audit and are withdrawn or restated here.** The table below says, claim by claim, which results only confirm what the conjecture page already reports and which are new. Nothing in this work proves mitochondrial residency or capsid assembly; that needs experiments.

## Results in brief

| Claim | Evidence | Status |
|---|---|---|
| Hits of *Moeniiplasma* CDS on the focal contigs and 28 mitogenome records fall on non-core genes and avoid core housekeeping genes | Table 1, Table 2, Fig 1A, `r15_target_split.tsv`: window-free, `CP125275.1` 44/592 non-core vs 0/125 core (Fisher p = 2.90e-4); `NZ_LN828718.1` 28/591 vs 0/106 (p = 1.41e-2; 6.92e-2 without the coverage filter, not significant) | **Extends it (new test), qualified.** The contrast comes from the focal contigs, which are the sequences in which the conjecture reports head genes (205 of 238 alignments; p = 7.67e-4 and 0.037). **On the 28 mitogenome records alone it is not significant** (10/592 vs 0/125, p = 0.224; 7/591 vs 0/106, p = 0.602; length matching expects only 1.6 and 1.2 core hits, so power is low). Core CDS are longer, but a length-matched expectation is still 6.5 and 4.2 core hits (0 observed); reversed and shuffled copies of all 1,414 proteins give no hit. Windows drawn around the head-gene block (15/23 and 8/28 CDS; p = 3.73e-15, 1.49e-6) were drawn around the hits and are descriptive and circular. |
| Length and composition controls for the census | `r10_*.tsv` | **New.** Median core CDS 262 vs 140 aa (`CP125275.1`) and 220 vs 184 aa (`NZ_LN828718.1`); length-matched expectation 6.5 and 4.2 core hits, 0 observed (Poisson p = 1.5e-3, 1.5e-2). Decoys (1,414 reversed, 1,414 shuffled proteins): no hit under either filter. |
| Thirteen of 16 *Moeniiplasma*-like non-head loci in two *Morchella* mitogenomes carry a start-to-stop ORF and use TGA for 67.9% of Trp (36/53; 86.1% in the head-gene ORFs, Fisher p = 0.011 treating codons as independent) | Table S3, Fig 1B, `r17_native_tga.tsv` | **Extends it (new test).** Shows the ORFs are readable under code 4, not donor identity. A crude native proxy (stop-to-stop segments of at least 250 codons in the same mitogenomes) gives 44.0% TGA (692/1,573), below both. |
| TGA for 86.1% of Trp (87/101) in the head-gene ORFs of five fungi | Table S2a, Fig 1B | **Agrees with the page (restates it).** TGA is a Trp codon under code 4; a crude native proxy in the *Morchella* mitogenomes gives 44.0%. |
| The Gyromitra circle and the *T. shii* element keep ORFs of the expected lengths for the head genes | Table S2a, Fig 1C | **Agrees with the page.** The *T. shii* element analysed here is three Logan contigs (15,858 bp in all); the page describes a 17,218-bp circle that was not reconstructed. That integrated copies are "degraded" is **not supported** (four integrated taxa; "absent" is not shown to be lost). |
| *Morchella* Win8 "intact" portal, capsid and ATPase | Table S2a, `r16_win8_check.tsv` | **Excluded, not shown to be wrong.** Unplaced 14.4-kb contig, 22.5–26.4% identity to the seeds, not shown to be orthologous or mitochondrial. Whether it is part of the page's 18.0-kb Win8 insert is undetermined, and it may be: its ORFs match *Moeniiplasma* CDS at 37.6, 31.3 and 31.9% (the page gives 32% and 39%) and its k-mer abundance is 7.3 times that of the other Win8 unitigs (the page gives 7–10 times). |
| Role labels portal/capsid/packaging ATPase | Table 3 (Pfam), `pfam_roles.tsv`, `r10_phi29_control_hits.tsv`, `r10_gyromitra_orf_scan.tsv` | **Not confirmed.** A phi29 major-capsid protein hits its own family (E = 8.1e-134; a self-family control), but no portal or capsid family hit for 9 portal and 14 capsid distinct sequences; 12 of 13 ATPases best-hit generic AAA (PF00004). **No ORF of the Gyromitra contig hits the phi29 capsid family PF25622, although the page reports E = 4e-29 for its Gyromitra capsid against a phi29 Pfam capsid family**; this is unresolved. The page's other role evidence (hhsearch and jackhmmer phage-only profiles, Foldseek and US-align structures) was not run. The labels portal, capsid and packaging ATPase are the page's; "scaffold" is the first analysis's. A failure to confirm, not a refutation. |
| Purifying selection (dN/dS) | Table S2b, Fig 2A | **Not supported.** Synonymous sites saturated in 43 of 45 pairs; the earlier Capsid median of 0.140 was a cap artefact. pN/pS ratios are descriptive only; no inference on selection. |
| Fungal Portal and Capsid do not form one clade among MRE sequences | Table 4, Fig 2B–D, `r11_au_robustness.tsv` | **Agrees with the page in direction; extends it (orthology-pruned panels, robustness runs).** Portal ΔlnL 49.56, p_AU about 1e-3 (3.3e-4 to 2.3e-3 over nine variants); Capsid 124.38, p_AU < 1e-4 in all nine (64.66, at most 2.6e-4, without a fragment). Unrooted, so **no direction of transfer**; small panels; MRE-sampling dependent (earlier 5F+3M Capsid p_AU = 0.0668). RELL cannot resolve p below 1e-4, so those are quoted as bounds. |
| Same for the packaging ATPase | Table S4b | **Not tested.** Four AAA+ families; none with two fungal and two MRE members. The earlier ΔlnL of 1004.70 is a paralogy artefact. |
| Shared promoter-like 12-mer `TTCTATAAGTAA` | `promoter_*.tsv`, `r12_motif_markov.tsv` | **Agrees with the page** (one copy on each circle; the page uses a third-order null). 211 copies in 23 distinct Pezizales mitogenomes vs 3.1 to 4.5 expected under orders 1, 3, 5 (47- to 69-fold); the motif was chosen after the fact. In 14 genuine MRE assemblies 9 copies vs 4.68 to 7.09 expected (p = 0.28 to 0.049), **not read as enrichment**. Absence from *Moeniiplasma* is expected by composition. |
| *Tirmania* PacBio reads join mitochondrial *nad4* to the head-gene block | Fig 3, `r13_pacbio_*.tsv` | **Agrees with the page, which reports at least 36 such reads (7 spanning the insert); we recovered two (`SRR8529727.23354`, `.2715`) and did not count reads.** In `.23354` the 326-aa *nad4* alignment is frameshift-aware (DIAMOND `-F 15`; plain BLASTX 28.8% over 312 aa); in `.2715` (9,036 bp) 3,590 bp align to the contig at 90.6% and a weaker, BLASTX-only *nad4* match (39.5% over 109 aa) lies elsewhere on the read. Two reads cannot exclude chimeras; no spanning read beyond these two was identified. |
| *T. shii* contig reads are short (Nanopore) | Fig 3A | **Agrees with the page in direction; not comparable.** n = 29 on three contigs, so "do not differ detectably", not "equivalent"; the nuclear control (7.5% of reads of 10 kb or more) differs from the page's 43%. |
| RNA-seq "expression" of the head genes | Fig 3C, `r13_rna_contigs_vs_ML121749.tsv` | **Not supported.** 43 RNA contigs cover 49.2% of the contig at depth ~1, no enrichment on ORFs. |
| Statistical tests | `r14_test_inventory.tsv`, `r14_headline_bonferroni.tsv`, `r14_counts.tsv` | **244 p-values tabulated, none corrected; many repeat one hypothesis under another filter, model or seed, so 244 is a ceiling on independent tests.** At a Bonferroni threshold of 2.0e-4 over all 244, the windowed census (descriptive, circular) and the Capsid AU tests (adjusted p < 0.025, a bound) pass; the window-free census, the Portal AU test and the TGA comparison pass only within their own families; the two mitogenome-only census tests are not significant even uncorrected. |
| Not tested here | — | The page's Goldman–Yang criterion (named, no values in its text), the 18-fold capsid divergence of Terfezia vs Tirmania, the 7-of-79-species survey, the 124 Win8 reads and depth ratios, the yellow-morel ATPase remnant (18 of 19), the RNA read-start enrichment, the structure scores, the 17,218-bp T. shii circle, the *Euphorbia* head genes. |
| Mitochondrial residency, capsid assembly | — | **Not tested** (fractionation, DNase protection, cryo-EM needed). |

## Repository layout

```
manuscript/           the paper (manuscript.tex / manuscript.pdf)
figures/              Figures 1-3 (PDF and PNG), drawn from computed tables
tables/               Tables S1-S4 (TSV)
scripts/01-08, 07b, 07c   first-analysis pipeline (Google Antigravity), kept for the record; superseded where audit/ says so
results/              outputs of the first-analysis scripts
audit/                independent audit and revision (Anthropic Claude)
  SCREENING_REVIEW_158.md      the verifier's review
  CHANGELOG.md                 every fix, what changed, and the number that shows it
  manuscript_numbers.tsv       every number in the text, with its source file and script
  fixer/r1..r17*.py + .out     the reruns (R1-R7), controls (r10), AU robustness (r11), motif orders (r12), scripted read analyses (r13), test inventory (r14), target-class split (r15), Win8 check (r16), native TGA baseline (r17), table/figure builders, number manifest
  fixer/provenance.md          status of every number in the first analysis (OK / MISMATCH / NO-SCRIPT / ...)
data/contigs, data/pezizales_mtdna, data/moeniiplasma/*.{fna,faa,gb}   small public inputs, kept
ANTHROPIC_FEEDBACK.txt   text to be submitted on the conjecture page (not yet submitted)
```

The first-analysis files are kept under `scripts/`, `results/`, `tables/` and the `first_analysis/` subfolders of `manuscript/`, `figures/` and `tables/`; `audit/fixer/` supersedes them wherever the status table above says so. The release step moved the first-analysis manuscript, figures and tables, unchanged, into `first_analysis/` subfolders, kept the first-analysis README and feedback text (e-mail removed) as `manuscript/first_analysis/README_first_analysis.md` and `ANTHROPIC_FEEDBACK_first_analysis.txt`, and changed in the scripts only paths (to be relative to the repository) and the HTTP client string in two download scripts. `figures/` and `tables/` hold copies of `audit/fixer/figures_revised/` and `tables_revised/`; after rerunning `r5_fig3.py` or `r8_tables_figures.py`, copy them again. `scripts/08` writes its first-analysis outputs to the `first_analysis/` subfolders.

Large public inputs are **not** in git: `data/logan/`, `data/moeniiplasma/all_mre_ncbi/` (about 480 MB of genome FASTAs, 461.2 Mb of sequence; only 14 of its 26 files are genuine *Moeniiplasma*/Mycoplasmataceae assemblies, see `audit/fixer/mre_genome_manifest.tsv`), `data/pdb/` (downloaded by `scripts/01`, unused), the BLAST databases and `results/phylogeny/all_mre_genomes.fna`. `scripts/01`, `03`, `04` and `07c` fetch them from NCBI, ENA, Logan and RCSB.

## Where each number comes from

Every number in the paper is listed in `audit/manuscript_numbers.tsv` (`id`, `text_form`, `meaning`, `source_file`, `script`); `audit/fixer/r9_numbers.py` writes it, and `audit/fixer/r9b_check_text_numbers.py` checks that no numeric token in the text is missing from it.

| Paper item | Script | Output |
|---|---|---|
| Table 1, Fig 1A, window sensitivity | `audit/fixer/r1_tableS1.py` (reuses `results/02_*.tsv`, `scripts/03`) | `audit/fixer/TableS1_revised.tsv`, `TableS1_filter_sensitivity.tsv`, `TableS1_window_sensitivity.tsv`, `TableS1_hit_loci.tsv` |
| MRE genome filter (14 of 26) | `audit/fixer/r4_filter_mre.py` | `audit/fixer/mre_genome_manifest.tsv` |
| *Morchella* cargo ORFs, Table S3, Fig 1B | `audit/fixer/r2_cargo_orfs.py` | `audit/fixer/TableS3_revised.tsv` |
| Head-gene inventory, Table S2a, Fig 1C | `scripts/04` + `audit/fixer/r8_tables_figures.py` | `audit/fixer/tables_revised/TableS2a_revised.tsv` |
| Target-class split of the census, Table 2 | `audit/fixer/r15_target_split.py` | `audit/fixer/r15_target_split.tsv`, `r15_length_matched_by_target.tsv`, `r15_alignment_counts.tsv` |
| Pfam role scan, Table 3; Gyromitra ORF scan | `audit/fixer/r6_pfam_roles.py`, `r10_controls.py` | `audit/fixer/pfam_roles*.tsv`, `r10_gyromitra_orf_scan.tsv` |
| Win8 contig check; native TGA proxy | `audit/fixer/r16_win8_check.py`, `r17_native_tga.py` | `audit/fixer/r16_win8_check.tsv`, `r17_native_tga.tsv` |
| Saturation, pN/pS, Table S2b, Fig 2A | `audit/fixer/r7_dnds.py` | `audit/fixer/TableS2b_revised.tsv`, `TableS2b_summary.tsv` |
| Pruned phylogenies and AU tests, Table 4, Fig 2B–D | `audit/fixer/r3_pruned_au.py` | `audit/fixer/TableS4_revised.tsv`, `r3/*.iqtree`, `r3_families.tsv` |
| Promoter motif counts | `audit/fixer/r4b_promoter_counts.py` | `audit/fixer/promoter_motif_counts.tsv`, `promoter_per_mitogenome.tsv` |
| Fig 3, *Tirmania* read, Nanopore, RNA contigs | `audit/fixer/r5_fig3.py`, `r9_numbers.py` | `audit/fixer/figures_revised/fig3_*`, `fig3_panelC_coordinates.tsv` |
| Revised tables and Figs 1–2 | `audit/fixer/r8_tables_figures.py` | `audit/fixer/tables_revised/`, `audit/fixer/figures_revised/` |

The *Tirmania* PacBio blastx and the *Terfezia* RNA-contig alignments, previously archived outputs of commands that were not kept, are now written by `audit/fixer/r13_adhoc_reruns.py`. The first-analysis RNA table (38 contigs, 48.7%) is superseded by the rerun (43 contigs, 49.2%).

## Reproducing

External tools (versions used): BLAST+ 2.17.0, DIAMOND 2.2.9, MAFFT 7.526, IQ-TREE 3.1.4 (run with `-nt 1`), HMMER 3.4, minimap2, samtools, pdfLaTeX (TeX Live 2026). Python 3.14 with the packages in `requirements.txt`. `codeml` was not available, so no codon-model analysis was run.

```bash
python3 -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
for s in 01 02 03 04 05 06 07 07b 07c 08; do python3 scripts/${s}_*.py; done   # first-analysis pipeline, order matters
for r in r1_tableS1 r4_filter_mre r4b_promoter_counts r2_cargo_orfs r6_pfam_roles r7_dnds r3_pruned_au r10_controls r11_au_robustness r12_motif_markov r13_adhoc_reruns r15_target_split r16_win8_check r17_native_tga r14_test_inventory r5_fig3 r8_tables_figures r9_numbers; do python3 -I audit/fixer/$r.py; done
python3 -I audit/fixer/r9b_check_text_numbers.py manuscript/manuscript.tex
```

A full rerun re-downloads about 0.65 GB of inputs and about 20 MB of Pfam HMMs. Scripts 01 and 03 identify themselves with a generic client name in their HTTP header.

## How the work was done

The original analysis was done with Google Antigravity (Gemini). Anthropic Claude then audited it independently, reran the analyses and revised the paper (see `audit/CHANGELOG.md`). All of this was done under the direction of the author, who is responsible for the content.

## License and citation

Code: MIT. Manuscript text, figures and derived tables: CC BY 4.0 (see `LICENSE`). Cite the preprint, Levi KP (2026), Zenodo, doi:[10.5281/zenodo.25461915](https://doi.org/10.5281/zenodo.25461915), or this repository: Levi KP (2026), Zenodo, doi:[10.5281/zenodo.25461481](https://doi.org/10.5281/zenodo.25461481) (the concept DOI, which always resolves to the newest version; see also `CITATION.cff`).
