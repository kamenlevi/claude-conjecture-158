# Audit change log (Conjecture #158)

This log compares the first analysis (Google Antigravity; `../scripts/01–08`, `../manuscript/manuscript.tex`, `../README.md`, `../ANTHROPIC_FEEDBACK.txt`, all preserved unchanged in the first git commit) with the audited and revised version (`fixer/manuscript/manuscript.tex`, `fixer/r1…r9`). The independent review is `SCREENING_REVIEW_158.md` (verdict B: publish after targeted fixes). Each entry gives the problem, the fix, the number that shows it, and the effect on the claims. Every number in the revised text is in `manuscript_numbers.tsv`.

The first-analysis files were not edited. Revised files live under `audit/fixer/` and supersede them; `fixer/scaffold/release_prep.py` (not yet run) copies them into the top-level locations only on the author's go-ahead.

## A. Text and figure fixes (F-items)

**F1. *Morchella* Win8 head genes removed (blocking).**
- Problem: script 04 took "intact portal, capsid and ATPase" from contig `SRR11908123_149`, which is 14,436 bp, 32.0% GC and unplaced.
- Fix: the contig is marked `NOT_ORTHOLOGOUS(20-26%_id)` in Table S2a, left out of every tree and statistic, and the paper says so. The 18-kb *Morchella* insert on the conjecture page is a different sequence that this work never analysed (stated in the text).
- Evidence: best-seed identity 22.5–26.4% (bitscores 73.6, 44.3, 181.0); 58 bp of word-11 BLASTN homology to the 23 distinct mitogenomes (`TableS2a_revised.tsv`, `manuscript_numbers.tsv` `Win8.*`).
- Effect: head-gene taxa are five fungi; `TGA` in Trp is 87/101 (86.1%), not 112/133 (84.2%).

**F2. ATPase AU result withdrawn as multiple-transfer evidence (blocking).**
- Problem: ΔlnL 1004.70 compared paralogous AAA+ families, and the Methods claim that a bitscore ≥ 200 filter prevented paralogs was false.
- Fix: the paper reports it as a paralogy artefact and drops "all three head genes". The ATPase has no testable family after pruning (R3).

**F3. Capsid fungal–MRE dN/dS median 0.140 withdrawn (blocking).**
- Problem: all five pairs sit at the shipped JC cap (pS 0.762–0.781, above 0.73), so ω is dN/2.718.
- Fix: replaced by saturation results and pN/pS (R7).

**F4. The two lowest ATPase ω values no longer quoted (blocking).**
- Fix: the full distribution is given (median 0.732, range 0.128–0.909; 14 of 15 pairs saturated; 13 of 15 pairs are cross-family, median 0.827).

**F5. Promoter p-values replaced (blocking).**
- Problem: 5.11e-4 and 1.33e-4 came from no script.
- Fix: composition-matched Poisson tails (R4b). *Moeniiplasma* (2 chromosomes) 0 observed vs 0.75 expected, p = 0.47; *T. shii* nuclear 0 vs 0.34, p = 0.71. The real signal is 59.4-fold enrichment in 23 distinct Pezizales mitogenomes (211 vs 3.55 expected), already on the conjecture page in part.
- Also: "unbiased scan" changed to "targeted scan"; the motif's post hoc status is stated.

**F6. Housekeeping hits reported honestly (blocking).**
- Problem: "zero authentic core genes" was true only after the coverage filter.
- Fix: both filters reported. Two core tRNA-ligase CDS hit unfiltered (`mread185_000243`, 62.4 bits; `DHMRE_RS02725`, 62.8 bits; each 7% query coverage, subject the *Gyromitra* circle). "Every hit is mobile or selfish" removed: the 49 outside-window hits include 16 hypothetical proteins, 14 recombinases, 6 Lon proteases, 6 toxin–antitoxin proteins and 5 other P-loop ATPases (Soj/ParA among them).
- Also corrected: the `NZ_LN828718.1` non-prophage p is 4.30e-6, not 1.78e-6.

**F7. Fig 3C gene boxes computed (blocking).** See R5.

**F8. "5 fungi".** Fig 1B and the text now say five fungi (87/101).

**F9. "26 MRE genomes" (blocking).** 14 genuine Mollicutes assemblies (11.14 Mb) and 12 excluded (450.1 Mb). No excluded sequence entered a tree (R4).

**F10. "a priori" windows.**
- Fix: removed. The text says the windows were drawn around the hits and adds two checks:
  - a window-free test (all non-core CDS vs core);
  - ±10 kb perturbations.
- Both are weaker than the windowed test, and the paper says so (see "Finding to flag", below).

**F11. ORF-length and "shattered" columns.** Superseded by R2 (13 of 16 loci have a start-to-stop ORF).

**F12. RNA and Nanopore wording softened.**
- RNA: 48.7% contig coverage at depth ~1, no ORF enrichment, one stranded read of 205,173. No expression claim.
- Nanopore: "do not differ detectably" (n = 29), not "match".

**F13. Role-label provenance.**
- The paper states that the four labels were inherited from hard-coded coordinates and the conjecture page.
- R6 found no independent Pfam support. The ATPase is renamed "AAA+ ATPase (putative packaging)".

**F14. INTACT/ABSENT semantics.**
- INTACT means an ORF ≥ 70% of reference length, with no start, stop or motif test. ABSENT means no DIAMOND hit, not demonstrated loss.
- Footnoted in the Fig 1 caption and Methods, and defined in the `status_definition` column of Table S2a.

## B. Reruns (R-items)

**R1. Table S1 with both filters** (`fixer/r1_tableS1.py`).
- Published-filter numbers regress exactly. `CP125275.1`: 15/23 vs 0/125, p = 3.73e-15. `NZ_LN828718.1`: 8/28 vs 0/106, p = 1.49e-6.
- Unfiltered: 1/125 (p = 5.63e-14) and 1/106 (p = 1.15e-5).
- Window perturbation (Table S1 window sensitivity): `CP125275.1` windows shifted by ±10 kb lose the signal (p = 0.351 and 0.162). `NZ_LN828718.1` does not (+10 kb p = 1.97e-4).
- *E. lathyris*: 16 hits ≥ 50 bits, best an *rpoB* hit (432 bits), none to a window CDS.

**R2. Cargo ORFs with start and stop** (`fixer/r2_cargo_orfs.py`).
- 13 of 16 loci have an ORF.
- `TGA` is 36/53 = 67.9% of Trp (first analysis 38/55 = 69.1%).
- 10 of 13 truncated under code 1.
- 33/47 = 70.2% for the 12 loci ≥ 50 bits.

**R3. Orthology-pruned AU tests** (`fixer/r3_pruned_au.py`).
- Portal (5F+4M): ΔlnL 49.56, p_AU 8.8e-4.
- Capsid (5F+4M): 124.38, 7.0e-49. Without the *Tirmania* fragment: 64.66, 1.3e-4.
- ATPase: no family has ≥ 2 fungal and ≥ 2 MRE members.
- Earlier strict-panel runs did not reject (Capsid p_AU 0.0668; ATPase 1.0): not reported in the first analysis, disclosed here
- The same Portal alignment gave p_AU 1.8e-3 in an earlier run (no script): RELL-based p-values vary about two-fold between runs, so the paper quotes the order of magnitude.
- Caveats stated: unrooted, small panels, possible long-branch effects.

**R4. MRE genome filter** (`fixer/r4_filter_mre.py`, `r4b_promoter_counts.py`).
- 14 of 26 files are genuine. Of 265 head-gene `tblastn` hits, 242 lie in genuine assemblies and 23 in excluded ones; none of the 23 reached a tree.
- The 28 mitogenome records are 23 distinct genomes (five identical pairs; 6.03 Mb vs 7.08 Mb). Motif enrichment is quoted on the distinct set.

**R5. Fig 3C computed** (`fixer/r5_fig3.py`).
- ATPase 1875–3828, Capsid 4281–5283, Scaffold 6033–7125, Portal 7142–8066 on `ML121749.1`, matching the verifier's independent enumeration.
- Also checked: 38 RNA contigs cover 48.7% of the contig; mitochondrial homology of the contig is 1,786 bp, at the ends.

**R6. Pfam/HMM role check** (`fixer/r6_pfam_roles.py`).
- 1,061 HMMs (939 P-loop clan + 121 phage-head families + one Lon_C anchor). Five UniProt-verified positive controls all hit.
- 9 distinct portal and 14 distinct capsid sequences, none with any hit (11 and 16 entries counting the two seed copies of fungal ORFs). ATPase: 12 of 13 distinct best hits are generic AAA (PF00004) (14 of 15 entries).
- None of the 51 island CDS has a phage-head family hit.

**R7. dN/dS without the cap** (`fixer/r7_dnds.py`).
- 43 of 45 pairs saturated. Median pN/pS: Portal 0.349, Capsid 0.504, ATPase 0.868.
- **Declined:** the codon model. `codeml` is not installed and no download was authorised; the paper says that no codon model was run.

## C. Additional findings not on the review's list

- The 28 mitogenome records are 23 distinct genomes (R4 above). The first analysis counted duplicates as independent genomes.
- The shipped `phi29_outgroups.faa` has a wrong accession: `P07530` is a chicken beta-crystallin. The file is never used by any tree, and five UniProt-verified controls replace it for R6.
- `07c_ncbi_nr_blastp.tsv` is empty, so only the UniProt searches support the "no portal/capsid hits among bacteria" statement. The paper says so.
- Table 1 overfull hbox (100.7 pt), empty PDF title and author metadata, and the author's e-mail address in `\thanks`: fixed.
- References checked against PubMed. The *Virus Evolution* entry had the PMC number as its volume; its locator is volume 12, article veag047.
- The AI-disclosure statement now credits both tools correctly.
- Scripts `01` and `03` put the author's e-mail address in a `User-Agent` header, and the originals hard-code `BASE` paths and depend on a sibling-project helper. They were not modified. `fixer/scaffold/release_prep.py` makes these edits at release time and vendors `fastq_sanitize.py`.

## C2. Independent number check (subagent) and what it changed

A second reader checked about 345 numeric claims in the manuscript, README and feedback text against the result files. It found no wrong value, one arithmetic slip and 14 imprecise or overstated statements. All were fixed:
- 939 + 121 is 1,060; the 1,061st HMM is a Lon_C anchor (now stated).
- The Pfam role counts included the two seed entries per role, which are copies of fungal ORFs. Distinct sequences are 9 portal, 14 capsid, 5 scaffold and 13 ATPase (12 of 13 best-hit PF00004); one of 5 scaffold sequences hits a generic P-loop family.
- The abstract implied that the cargo (67.9%) and head-gene (86.1%) `TGA` fractions are alike; they differ (Fisher p = 0.011) and the text now says so.
- Soj/ParA, a P-loop ATPase, had been classed as "other": the outside-window hits are now 1 and 4 other P-loop ATPases and 1 and 1 single others.
- "Three integrated loci" is four integrated taxa (*Terfezia*, *Picoa*, *Tirmania*, *Pseudorhizina*).
- "Two regions" is three declared windows (two on `CP125275.1`, one on `NZ_LN828718.1`).
- The *Gyromitra* circle is 13.4 kb (13,367 bp); GC values are given to two decimals (31.70, 31.56, 31.45, 33.31).
- The *nad4* "326 aa" is the length of the blastx alignment, not of the protein; its read positions (663–1,630) are now given.
- The 16 *Euphorbia* hits are 16 alignments to 10 CDS.
- The claim that shifting windows "removes the signal" was too strong in the feedback text: it removes the enrichment relative to other CDS (p = 0.351 and 0.162), while the comparison with core CDS remains nominally significant.
- The "withdrawn or restated" list had omitted: the `NZ_LN828718.1` non-prophage p-value (1.78e-6 corrected to 4.30e-6) and the typed conserved-column `TGA` fractions (14/15, 15/18; no script). Both are now listed.
- Pruning described fully (identity needs ≥ 50 shared columns; near-duplicate MRE sequences above 95% were to be collapsed, none were).
- The review's own "44 of 45" saturated pairs is a slip: its table sums to 43 (14 + 15 + 14), as in the paper.

## D. Finding to flag

The boundary-free enrichment test is much weaker than the windowed one: `CP125275.1` p = 2.90e-4, `NZ_LN828718.1` p = 1.41e-2, and `NZ_LN828718.1` is not significant without the coverage filter (p = 0.069). The "decisive refutation of passive capture" in the first analysis is therefore strong for `CP125275.1` and modest for `NZ_LN828718.1`. The paper reports this in the abstract, Results and Discussion.

## E. Not done

- Full Pfam-A scan (a 658 MB download; needs the author's approval).
- A codon model (codeml).
- Rooting the trees: no non-MRE tailed-phage outgroup was available.
- Verification of the conjecture page's own claims (the 18-kb *Morchella* insert and the structure-based role assignments).
- Nothing pushed, published or submitted.
