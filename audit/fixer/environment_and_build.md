# Conjecture #158: environment, inputs and build check (fixer, Phase 0)

Checked 2026-12-20. Nothing was installed, downloaded or modified; the build went to `audit/fixer/build/`.

## 1. Environment

| Item | Result |
|---|---|
| Python | the `.venv/bin/python3` of the sibling #235 project → Python 3.14.7. It lives in the #235 project, not in #158. |
| Python packages | numpy 2.5.5, pandas 3.1.2, scipy 1.18.1, matplotlib 3.11.2, biopython 1.89, requests 2.34.2 (all import cleanly) |
| BLAST+ | `blastn`, `blastp`, `tblastn`, `makeblastdb` 2.17.0 |
| DIAMOND | 2.2.9 |
| MAFFT | v7.526 |
| IQ-TREE | `iqtree3` 3.1.4, single-core build (use `-nt 1`) |
| minimap2 / samtools / bcftools | 2.31-r1302 / 1.25 / 1.25 |
| HMMER | `hmmsearch` 3.4 |
| zstd | `zstdcat` present (scripts 04, 05, 07 need it) |
| LaTeX | `pdflatex` pdfTeX 3.141592653-2.6-1.40.29 (TeX Live 2026); `pdftotext`/`pdftoppm` available |
| curl | `/usr/bin/curl` |
| Disk | 79 GB free of 1.8 TB (96% used) |
| Git | `conjecture-158` is **not** a git repo. #152 and #235 are (first commit "Antigravity original analysis", then the audit commit). |

All tools named in the brief are present. Scripts 05 and 07 additionally need `conjecture-235/scripts/fastq_sanitize.py`; it exists today (17 lines), and a vendored copy is in `audit/fixer/scaffold/scripts_vendored/`. Fixing the scripts themselves is not part of Phase 0 (it would modify `scripts/`).

## 2. Inputs under `data/` (668 MB) and what a rerun must fetch

| Path | Size | Present | Fetched by | Used by | Notes |
|---|---|---|---|---|---|
| `data/contigs/` | 2.3 MB | yes (11 contigs, .fna + .gb) | `01` (Entrez) | 02, 04-08 | small, keep in git |
| `data/pezizales_mtdna/all_pezizales_mtdna.fna` | 6.9 MB | yes (28 records) | `01` (Entrez) | 02, 04, 05, 06, 07b | small, keep |
| `data/moeniiplasma/*.fna, *.faa, *.gb` (top level) | ~9 MB | yes (2 chromosomes + 7 MRE proteomes + phi29 outgroups) | `01`, `03` | 02-07c | small, keep |
| `data/moeniiplasma/all_mre_ncbi/` | **482 MB** | yes (26 `.fna`, 17 `.faa`; includes the 272 Mb *Melaleuca* genome and four *Aspergillus* genomes; see provenance M2) | `07c` (NCBI Datasets / Entrez) | 07c tblastn | git-ignore; **a manifest is missing** |
| `data/logan/*.zst` | 53 MB | yes (4 files) | `04` (`logan-pub.s3.amazonaws.com`) | 04, 05, 06, 07 | git-ignore |
| `data/pdb/*.cif` | 117 MB | yes (6QYD 115 MB, 1FOU, 7JQ6, 5HD9) | `01` (RCSB) | **nothing** | git-ignore; could be dropped |
| Raw-read slices (not stored; BAMs kept in `results/raw_verification/`) | 160 + 180 + 160 + 150 + 100 MB streamed | BAMs yes; FASTQ no | `05`, `07` (ENA, byte-range) | 05, 07, 08 | Slices are cached as BAM, so a rerun skips the download if the BAM exists |
| EBI BLAST results | 0.3 MB | cached in `results/phylogeny/ebi_bact_*.txt` | `07` (job IDs expired) | 07 | can't be rerun as written |

**Download volume.** Re-fetching every input a script downloads is about 0.67 GB stored (incl. PDB) + about 0.75 GB streamed = **about 1.4 GB, over the 1 GB limit, so I will ask before any full refetch.** Everything the likely fixes need is already on disk: the Logan assemblies, the MRE genomes (BLAST databases rebuild locally), the BAMs, the contigs and the mitogenomes. Only a *new* raw-read analysis (for example a larger or better-matched nuclear-control slice) would need new downloads; I would size and ask first.

**Contact details in network calls.** Scripts `01` and `03` put the author's email address into the `User-Agent` header of their NCBI requests. A rerun of those two scripts as written would send it again. For Phase 1 reruns I will not run `01`/`03` as written (their downloads are not needed); if they are ever rerun, the header should be a generic client name or read from an environment variable the user sets.

## 3. Compile check

```
cd audit/fixer/build && pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex   # run twice
```

| Result | |
|---|---|
| Exit status | 0 on both passes |
| Output | `audit/fixer/build/manuscript.pdf`, **11 pages**, 787,197 bytes (same size as the shipped `manuscript/manuscript.pdf`; the byte difference is the embedded timestamp). `manuscript/manuscript.pdf` was not touched. |
| Errors, undefined references, undefined citations | none |
| `microtype` warning | "Unable to apply patch `footnote`" (harmless) |
| `hyperref` warnings | 4 × "Token not allowed in a PDF string": math in a section title (input line 62) |
| Overfull `\hbox` | 5.6 pt (lines 76-77, §3.1 paragraph), **100.7 pt (lines 85-93, Table 1)**, 13.5 pt (lines 119-120, ATPase bullet) |
| Layout defect | **Table 1 runs off the right edge**: the "Fisher p (vs. Core)" column is cut off in the PDF (page 5). The shipped PDF has the same defect. |
| PDF metadata | Title and Author fields are empty (no `pdftitle`/`pdfauthor` in `\hypersetup`) |
| Figures | all three `../figures/*.pdf` found (via a symlink `audit/fixer/figures → ../../figures`; no files copied) |

The build used a copy of `manuscript.tex` in `audit/fixer/build/`; the `.aux/.log/.out` files in `manuscript/` are untouched.

## 4. Publication-readiness scan (what a commit would contain)

Dry run with the draft `.gitignore` in `audit/fixer/scaffold/` through a throwaway git dir (nothing created in the project): **260 files, 28.0 MB**, largest file 7.2 MB (`all_pezizales_mtdna.fna`). Output: `audit/fixer/scaffold/check_publishable.out`.

| Check | Result |
|---|---|
| Secrets (keys, tokens, passwords, private keys) | **none**. (An earlier regex hit "AKIA…" inside protein sequences; the final rule requires a digit.) |
| Files > 50 MB | none (the 461 MB concatenated MRE genome FASTA, the 115 MB BLAST index, the Logan files, the PDB files and the MRE genomes are git-ignored) |
| Absolute home-directory paths | **40 files** would carry the author's local path: the 10 scripts (`BASE = ...`; `05` and `07` also point at the #235 venv and helper), the 24 IQ-TREE `.iqtree` reports in `results/phylogeny/` (`Input file name:` lines), and 6 text files under `audit/` (the verifier's four scripts and review, plus my `provenance.md`). Figures, PDFs, tables, BAMs and `.ckp.gz` are clean (the `.ckp.gz` are git-ignored anyway). |
| `CLAUDE_AUDIT_PROMPT.md` | contains absolute paths; git-ignored in the draft (local-only) |
| Author contact address | in the manuscript, README, feedback text and the `User-Agent` header of scripts `01` and `03`; it is the public author address and no other personal data was found |

Decision for Phase 1 (nothing changed yet): the original `scripts/` and `results/*.iqtree` carry the path. The cleanest option that does not edit Antigravity's files in place is to commit the originals first (as in #235) and then ship scrubbed copies in the audit commit.

## 5. Scaffold drafts (in `audit/fixer/scaffold/`, not moved into place)

| File | State |
|---|---|
| `README.md` | final (results table and number-source table filled in Phase 1); only the two DOI placeholders remain, to be filled after the Zenodo records exist |
| `CITATION.cff`, `.zenodo.json` | final apart from the title (must match the final paper) and the one-sentence results summary in `.zenodo.json`; no DOI yet; the conjecture URL `https://conjectures.claude.com/genome-gazing/158` was checked (HTTP 200) |
| `LICENSE` | byte-identical to #235's (MIT for code, CC BY 4.0 for text, figures and derived tables) |
| `requirements.txt` | same lower bounds as #235 (numpy, scipy, pandas, matplotlib, biopython, requests) |
| `.gitignore` | tested by dry run (section 4) |
| `SUBMISSION_CHECKLIST.md` | local-only; GitHub + Zenodo code DOI + Zenodo preprint record + conjecture-page feedback (no bioRxiv) |
| `check_publishable.py` | reusable pre-release scan for paths, secrets, unfinished placeholder markers and file sizes |
| `scripts_vendored/fastq_sanitize.py` | copy of the #235 helper that `05` and `07` call |
