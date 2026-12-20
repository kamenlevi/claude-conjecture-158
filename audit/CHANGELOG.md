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

The boundary-free enrichment test is much weaker than the windowed one: `CP125275.1` p = 2.90e-4, `NZ_LN828718.1` p = 1.41e-2, and `NZ_LN828718.1` is not significant without the coverage filter (p = 0.069). The abstract now leads with the window-free test and labels the windowed p-values descriptive. Section F3 adds length-matched and decoy controls, which support the core-gene avoidance but do not repair the `NZ_LN828718.1` filter dependence.

## E. Not done

- Full Pfam-A scan (a 658 MB download; needs the author's approval).
- A codon model (codeml, not installed).
- Rooting the trees: no non-MRE tailed-phage outgroup was available, so the direction of transfer is undetermined.
- Structure-based role checks (Foldseek, hhsearch not installed); the conjecture page's own claims (the 18-kb *Morchella* insert, the structure-based role assignments, the RNA read-start enrichment, the 17,218-bp *T. shii* circle) were not reproduced.
- `release_prep.py --apply` (promotes the revised files to the repository root and moves the first-analysis files into `first_analysis/`): waits for the author's go-ahead.
- Nothing pushed, published or submitted; the DOI placeholders remain until the Zenodo records exist.

## F. Round 2: toward verdict A (claims cut to the evidence)

**F1. The conjecture page was read, and the "already on the page" split corrected.** The page reports the head-gene taxa, one motif copy on the *T. shii* and *Gyromitra* circles (0.02 expected under a third-order Markov model), a Nanopore length comparison, and an AU rejection of a single clade on unrooted trees (P < 0.005). The paper and feedback no longer present these as new, and no longer say the page's role assignments are unsupported: the page uses structure comparison, which was not tested here.

**F2. The *T. shii* "circle" is three Logan contigs (6,822 + 6,939 + 2,097 = 15,858 bp), not a closed circle.** The page gives a 17,218-bp circle. All text, tables and figure labels now say "three contigs", and the mismatch is listed as a limitation.

**F3. Controls on the census** (`r10_controls.py`). (a) Decoys: reversed and shuffled copies of all 1,414 proteins, same command and filters: 0 hits under both filters (real proteins: 44 and 28 CDS with a hit). (b) Length matching: core CDS are longer (median 262 vs 140 aa; 220 vs 184), yet the length-matched expectation is 6.5 and 4.2 core hits (10.8 pooled) against 0 observed (Poisson p = 1.5e-3, 1.5e-2, 2.0e-5). (c) phi29 major-capsid protein P13849 hits Phi29_MCP (PF25622) at E = 8.1e-134; scaffold P13848 has no panel hit. The Pfam result is therefore stated as a failure to confirm the labels, not as evidence against them.

**F4. AU robustness** (`r11_au_robustness.py`; 27 runs). ModelFinder (BIC), JTT+F+G4, columns with more than 50% gaps removed, and six RELL seeds. Rejection holds in every variant: Portal p_AU 3.3e-4 to 2.3e-3; Capsid at most 2.2e-5; Capsid 80% cut 1.4e-7 to 2.6e-4. The RELL p-value of one Capsid alignment ranges from 2.2e-5 to 1.0e-57 over seeds, so every p_AU below 1e-4 is now quoted as a bound ("<1e-4"). The 7.0e-49, 5.72e-42 and 5.43e-54 values are withdrawn from the text (exact values stay in the TSVs). "Consistent with more than one transfer" is replaced by "does not support a single fungal clade"; the direction of transfer is undetermined because the trees are unrooted.

**F5. Motif null order** (`r12_motif_markov.py`). The page uses a third-order null; orders 1, 3 and 5 are now reported. Enrichment in 23 distinct Pezizales mitogenomes is 59.4-, 69.1- and 46.9-fold. In the 14 genuine MRE assemblies the 12-mer is 1.3-, 1.9- and 1.9-fold (p = 0.282, 0.059, 0.049): "neither enriched nor depleted" holds at order 1 only, and the text says so. The motif was chosen after the fact.

**F6. Ad hoc results are now scripted** (`r13_adhoc_reruns.py`). The *Tirmania* read alignment reproduces exactly with frameshift-aware DIAMOND (`-F 15`, code 4): 326 aa, 50.3%, 663–1,630, E = 1.65e-56; plain BLASTX gives 28.8% over 312 aa (663–1,586, E = 6.08e-17), now stated. The *Terfezia* RNA-contig table of the first analysis (38 contigs, 48.7%) could not be reproduced; the rerun finds 43 contigs (41 at 100%), 49.2% coverage, identical per-feature coverage, and replaces it. "Strongest single piece of evidence" is removed. (Superseded by G3: the page reports at least 36 such reads, so this is an agreement, not a new finding.)

**F7. Test count** (`r14_test_inventory.py`; superseded by G6, which gives 244 p-values). None is corrected for multiple testing; see G6 for the headline Bonferroni values.

**F8. Claims cut or softened.** Title no longer says "phage head genes". The abstract leads with the window-free census and calls the windowed p-values descriptive. The pN/pS sentence says "descriptive; no inference on selection". "Argues against indiscriminate capture" now says what it does and does not show. The Nanopore comparison is flagged as not comparable with the page's percentages.

**F9. Release scaffolding.** README (status table updated), LICENSE, CITATION.cff, `.zenodo.json`, requirements.txt, AI disclosure (README and paper), SUBMISSION_CHECKLIST (local) are in `audit/fixer/scaffold/`; no text contains an absolute path or `file:///` link.

## G. Round 3: second adversarial check (a read-only subagent returned B with nine blocking items; each was checked before acting)

**G1. Census target classes (B2, the most consequential)** (`r15_target_split.py`). Of the 238 alignments that pass the published filter, 205 are to the conjecture's focal contigs (Picoa, Pseudorhizina, Terfezia, Gyromitra, Tirmania), the sequences in which the conjecture reports head genes (two Terfezia contigs have no hit), and 33 to the 28 mitogenome records. Window-free Fisher on the focal contigs: `CP125275.1` 38/592 vs 0/125, p = 7.67e-4; `NZ_LN828718.1` 24/591 vs 0/106, p = 0.037. **On the 28 mitogenome records alone: 10/592 vs 0/125, p = 0.224; 7/591 vs 0/106, p = 0.602** (length matching expects 1.6 and 1.2 core hits, so power is low). Of the 44 and 28 hit CDS, 34 and 21 hit only focal contigs. The paper now says "focal contigs and 28 mitogenome records" instead of "mitochondrial", states the non-significance, drops "the evidence is clear" and "not what random capture would produce", adds Table 2 and extends Limitation 4. Fig 1A relabelled ("Declared head-gene-block windows"; y-axis names the targets). "Other CDS" in Table 1 now says "incl. core".

**G2. Euphorbia is not a negative control.** The page says OY755230.1 contains portal and major head genes. The paper says so; no window CDS hits it here, so this search does not reproduce the page's *Euphorbia* head genes.

**G3. The *Tirmania* read is not new (B3).** The page reports at least 36 PacBio reads joining the capsid gene to *nad4* (7 spanning the insert). The read is now listed under "agrees" and described as one of the reads the page reports; "new", "once" and "a second spanning read would be needed" were cut. A single recovered read still cannot exclude a chimera, which §3.8 and Limitation 5 keep as a caveat next to the page's count. We did not count reads.

**G4. Role evidence (B4)** (`r10_controls.py`, part D). All 24 six-frame code-4 ORFs of at least 80 aa on the *Gyromitra* contig were scanned against the same 1,061 HMMs: no hit to Phi29_MCP (PF25622); only the ATPase has any hit (generic AAA). The page reports E = 4e-29 for the *Gyromitra* capsid against a phi29 Pfam capsid family; this is now stated as unreproduced. The phi29 control is described as a self-family control. The page's hhsearch/jackhmmer and Foldseek evidence is listed as not run. "Scaffold" is attributed to the first analysis (the page names only capsid, portal and packaging ATPase); "coordinates reported in the conjecture" removed. Fig 1C title and label changed ("not confirmed by our Pfam scan"; "13,367-bp contig").

**G5. Win8 (B5)** (`r16_win8_check.py`). "Is a different sequence" is withdrawn. The three ORFs of `SRR11908123_149` match *Moeniiplasma* CDS at 37.6, 31.3 and 31.9% identity (page: 32% and 39%), and the contig's Logan k-mer abundance is 405.7 against a median of 55.7 for three other Win8 unitigs (7.3 times; page: 7–10 times). The contig may be part of the page's insert; the exclusion now rests only on orthology and residency not being shown here.

**G6. Test inventory (B6, nit 7)** (`r14_test_inventory.py`, rewritten). 244 tabulated p-values (69 Fisher incl. 12 by target class, 18 length-matched Poisson, 90 KH/SH/AU, 64 motif tails, 3 Mann–Whitney), plus 6 p_AU values quoted from superseded runs. Many entries are repeats (bs50 and bs50_noE filters give identical results; the 9 main AU tests recur in the robustness set), so 244 is a ceiling on independent tests; the earlier claim "39 exact repeats, 205 distinct" was not supported by a recount and is withdrawn. Bonferroni threshold 2.0e-4. The Capsid (70% cut) adjusted value is now the bound "<0.025" (it was derived from the withdrawn 7e-49); the windowed census "passes" but is stated to be descriptive and circular. Table 4 (AU) ranges now follow the "<1e-4 is a bound" rule.

**G7. Outgroup claim (B7).** The sentence "no non-MRE outgroup exists; zero hits in 75,545,453 UniProtKB bacterial proteins; ATPase best hit 116 bits" is deleted. The paper now says no outgroup was attempted and that the first analysis's database searches are not used as evidence that none exists.

**G8. Page items not tested (B9).** Goldman–Yang dN/dS, the 18-fold capsid divergence, the 7-of-79 survey, the yellow-morel ATPase remnant (18 of 19) and the read counts are listed in the abstract, Discussion and Limitation 2. The *Gyromitra* ORF-length agreement is restricted to capsid and portal (the page gives those two).

**G9. Release hygiene (B1, B8).** The PDF is rebuilt after the final figures. `check_publishable.py` now flags e-mail addresses and has `--history`; `release_prep.py` removes the address from the moved first-analysis paper source, deletes the first-analysis PDF, and tells the user to publish from a new root commit (the two local commits hold the first-analysis files with the author's e-mail and absolute paths; the commit author e-mail is the user's choice). README no longer says the first analysis is "in the first git commit"; "482 MB" is "about 480 MB (461.2 Mb)"; the feedback file is "to be submitted"; `# DRAFT` removed from `CITATION.cff`; Zenodo license id lowercase.

**G10. Nits.** KH noted as invalid for a selected ML tree (AU and SH are relied on). The page does not print its motif, so ours may differ. TGA Fisher treats codons as independent; a native proxy (`r17_native_tga.py`: 692/1,573 = 44.0% TGA in long stop-to-stop segments of the same two mitogenomes) is below the cargo (67.9%) and head-gene (86.1%) values, so "decoded as mitochondrial" became "readable under code 4". Hits cluster in paralogs (14 recombinases, 6 Lon proteases) and neighbouring CDS (Limitation 4). The *Tirmania* capsid ORF is "intact" (at least 70%) but dropped as a fragment at the 80% cut (Table 4 caption). Fig 3C ATPase label no longer overflows. Decoys control composition, not target selection (Limitation 4). `r9b` is a token-presence check only.

**G11. Still not done.** The same list as section E, plus: the page's own numbers listed in G8 were not reproduced.

## H. Round 3b: re-check of the round-3 state by a second read-only subagent (verdict B, seven blocking items, all wording or labels)

**H1. Distinct-test count.** "39 exact repeats, 205 distinct" does not survive a recount (far more repeats than the 39 claimed). Withdrawn everywhere; the text says 244 tabulated, many repeats, a ceiling. Own-family sizes (2, 3, 2, 1) are now defined as ad hoc.
**H2. TGA wording.** "TGA is the usual/dominant Trp codon" removed (a native proxy gives 44.0%); Fig 1B retitled "TGA and TGG among Trp codons (code 4)"; README: "Agrees with the page (restates it)". Section 3.2 retitled ("loci ... readable under code 4"); "cargo" replaced by "non-head".
**H3. The page's dN/dS.** The page names a pre-specified Goldman–Yang criterion (<0.3 in at least three of four genes) but gives no values in its text; the paper no longer says it "reports" a dN/dS. "Not estimable" became "pairwise Nei–Gojobori dN/dS is not interpretable; no codon model was run".
**H4. The withdrawn list** no longer lists "one read, chimera not excluded" (the paper keeps that caveat); it lists the first analysis's "direct, covalent single-molecule linkage" description. G3 corrected.
**H5. Labels.** "Prophage island", "Terfezia phage", "Picoa phage", "phage block" replaced (Fig 3B, Fig 3C callout, §3.8, Discussion).
**H6. Labels asserting mitochondrial status.** Fig 1C "contigs with mt flanks" is now "named contigs"; Fig 2 legend "Fungal head-gene sequences"; Fig 3C callout "Raw-data observations" and "12-mer (chosen post hoc)"; Introduction question (i) names the *Moeniiplasma*-like material, not "mitochondrial material". "Chosen because they carry the head genes" became "the sequences in which the conjecture reports head genes (two Terfezia contigs have no hit)".
**H7. README.** The Nanopore row says "short, not distinguishable from mtDNA reads at n = 29".
**Nits taken:** Win8 section now gives the evidence against identity with the page's insert (the page calls its Win8 ATPase disrupted, this contig has a 751-aa ATPase ORF; 14.4 kb against 18.0 kb; the other unitigs are not shown to be nuclear) and states "25 TGA among 32 Trp codons"; ten unverified "phi29-family" controls of the first analysis noted as unused; the excluded non-MRE assemblies give 182 motif copies against 70.5 expected (2.6-fold) at order 1; the unfiltered 0/125 bracket is in the abstract; the core-gene list was written after the hits were inspected; the GC difference of the nuclear control is noted; the supplementary-table locations are given; "confirms" became "agrees with" in the Discussion heading. **Not taken:** shortening the abstract (long; kept because each clause carries a number a reader needs); relabelling the first-analysis "kind" column of Table S2a (it is the first analysis's label, kept as shipped); "orthology-pruned" (kept; defined in Methods as 40% single-linkage families).

**H8. Overlap with the page's own limitations; "What this cannot settle".** The page carries a limitations paragraph in each section (phage satellite instead of autonomous phage; nuclear copies in other morels; weak *nad5* linkage; free virions or an endobacterium because cells were not fractionated; decaying DNA captured from lysed endobacteria; unrooted trees allowing transfer from fungi to bacteria; gene replacement or rate differences behind the capsid divergence). The paper now says in the Introduction that these are the page's, marks Limitations (1) and (5) as overlapping with them, and adds Limitation (11) for those it does not address. Findings of this audit that are not on the page: the misassigned Win8 contig, the paralogy artefact, saturated synonymous sites, p-values with no script, the reference directory that held non-bacterial genomes, the target-class dependence of the census, and the Pfam non-reproduction. A new section "What this cannot settle" says that no sequence analysis locates the DNA inside an organelle, names the experiment (mitochondrial fractionation with DNase protection, with mitochondrial, nuclear and endobacterial markers) and the protein-level data needed for capsid assembly, and notes that direction of transfer needs an outgroup.
**H9. Script path.** `r1_tableS1.py` reads the first-analysis Table S1 from `tables/` or, after `release_prep.py` has moved it, from `tables/first_analysis/`.


## I. Round 4: re-verification (`audit/REVERIFICATION_158.md`): one blocking item (F15) and three optional ones

**I1. F15 (blocking): two Tirmania reads, not one.** The first analysis's file of seven reads aligned to `WHUY01000373.1` contains two with a BLASTX hit to the 18 *T. calosporum* mitochondrial proteins: `SRR8529727.23354` (7,900 bp; frameshift-aware DIAMOND 326 aa, 50.3%, E = 1.65e-56; plain BLASTX 28.8% over 312 aa) and `SRR8529727.2715` (9,036 bp; 3,590 bp align to the contig at 90.6%, read positions 5,597–9,036; a weaker, plain-BLASTX-only nad4 match, 39.5% over 109 aa, E = 5.73e-8, at read positions 171–482; DIAMOND -F 15 did not report it). The abstract (item 7), Raw reads, the "agrees / differs" paragraph, Limitation (5), the Fig 3C callout, README and feedback text now say two, keep the asymmetry between the strong and the weaker nad4 match, and say that two reads cannot exclude chimeras. The other reads of the file (`.4125`–`.4127`, 5.2–6.0 kb aligned) have no mitochondrial-protein hit, so no spanning read beyond these two was identified; the page's 7 spanning reads is still not reproduced. The earlier count was an under-statement of our own evidence.
**I2. F16.** The page's own caveat that the phi29 link of the head genes is less certain than their phage origin (other phages' portals and ATPases gave similar structural matches) is now in the Introduction's list, in the roles section (our scan tested Pfam family membership only, so it bears on the phi29 link, not on the phage origin) and in Limitation (11).
**I3. F17.** The promoter section now says that the page also sought its motif in five *Moeniiplasma* genomes and around 181 bacterial loci with head genes (reporting it near none of the latter), that this part agrees with the page, and that the additions are the higher-order nulls, the 14-assembly denominator and the excluded-assembly calibration.
**I4. F18.** Fig 2C/D now label every internal node (the 60/65 Portal node was unlabelled); the caption says values are rounded (59.5/65 in the text). `figures/` copies refreshed.
**I5. Wording.** README and feedback said "phage block / phage-block contig"; now "head-gene block / contig".
**I6. Archive DOI.** After the GitHub release v1.0.0 was archived, the Zenodo concept DOI 10.5281/zenodo.25461481 (resolves to the newest version) was added to the README, `CITATION.cff`, the feedback text and the paper's data-availability paragraph. Only the preprint DOI remains a placeholder (README, feedback text).
**I7. Preprint DOI and shorter feedback text.** The Zenodo preprint concept DOI 10.5281/zenodo.25461915 replaces the last placeholder (README header and citation line, feedback text; placed as in the sibling conjecture projects, not in the paper, `CITATION.cff` or `.zenodo.json`). `ANTHROPIC_FEEDBACK.txt` was cut to little more than half its length: the four-part structure, every non-reproduced or withdrawn item and the links are kept; repeated statistics, ranges and hedging that the paper carries were removed.
**I8. Feedback text under a form limit.** The part of `ANTHROPIC_FEEDBACK.txt` from SUMMARY to the end was cut to under 4,000 characters (the submission form's limit). Order: not reproduced or not confirmed, withdrawn, new, agrees, gaps; links and the AI disclosure close the text. No negative finding was dropped; the paper holds the detail.

