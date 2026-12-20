#!/usr/bin/env python3
"""R9b (fixer): mechanical coverage check of audit/manuscript_numbers.tsv against a text file (manuscript.tex, README.md, ANTHROPIC_FEEDBACK.txt).

Extracts every numeric token from the prose (LaTeX markup, citations, file names, accessions, URLs, figure/table/section numbers and the
bibliography are removed first) and reports each token that does not occur in any `text_form` of the manifest.  It is a coverage check,
not a semantic check: a token that matches a number belonging to something else will pass.  The semantic check is done by a second reader.

Run:  python3 -I audit/fixer/r9b_check_text_numbers.py <file> [<file> ...]
"""
import re, sys
from pathlib import Path
import pandas as pd

BASE = Path(__file__).resolve().parents[2]
man = pd.read_csv(BASE / "audit" / "manuscript_numbers.tsv", sep="\t", dtype=str)
TOK = re.compile(r"(?<![A-Za-z_.\d])\d[\d,]*(?:\.\d+)?(?:e-?\d+)?")


def norm_tokens(s):
    s = s.replace("−", "-").replace("–", "-")
    return {t.replace(",", "").rstrip(".") for t in TOK.findall(s)}


known = set()
for v in man["text_form"].fillna(""):
    known |= norm_tokens(str(v))
    # also accept coordinate-style values like 1.88 and 3.83 split on '-' or '/'
    for part in re.split(r"[-/ ]", str(v)):
        known |= norm_tokens(part)
extra = BASE / "audit" / "fixer" / "numbers_constants.txt"
if extra.exists():
    for line in extra.read_text().splitlines():
        if line.strip() and not line.startswith("#"):
            known |= norm_tokens(line.split("\t")[0])


def clean_tex(t):
    t = t.split("\\begin{thebibliography}")[0]
    t = re.sub(r"%.*", "", t)
    t = re.sub(r"\\(cite|ref|label|url|href|includegraphics|graphicspath|usepackage|documentclass|setstretch|hypersetup|captionsetup|pdftitle|pdfauthor)(\[[^\]]*\])?\{[^}]*\}", " ", t)
    t = re.sub(r"\\texttt\{[^}]*\}", " ", t)          # accessions, file names, motifs
    t = re.sub(r"\\setlength\{[^}]*\}\{[^}]*\}", " ", t)
    t = re.sub(r"\\(begin|end)\{[^}]*\}(\{[^}]*\})?", " ", t)
    t = re.sub(r"\\resizebox\{[^}]*\}\{[^}]*\}", " ", t)
    t = re.sub(r"\\geometry\{[^}]*\}", " ", t)
    t = re.sub(r"\[[a-z]{1,3}\]", " ", t)
    t = t.replace("\\times10^{", "e").replace("\\times 10^{", "e").replace("\\times10^", "e").replace("}$", "$")
    t = re.sub(r"\\(?:section|subsection)\*?\{", " ", t)
    t = re.sub(r"\\[a-zA-Z]+", " ", t)
    t = re.sub(r"(?<=e)-?\{(-?\d+)\}", r"\1", t)
    t = re.sub(r"\$e\{?(-?\d+)\}?", r"e\1", t)
    return t


def clean_md(t):
    t = re.sub(r"`[^`]*`", " ", t)
    t = re.sub(r"\]\([^)]*\)", "]", t)
    t = re.sub(r"https?://\S+", " ", t)
    return t


bad_all = 0
for fn in sys.argv[1:]:
    p = Path(fn); txt = p.read_text()
    txt = clean_tex(txt) if p.suffix == ".tex" else clean_md(txt)
    # sci notation written as 3.73e-15 / 3.73 x 10^-15 / 3.73e-15
    txt = re.sub(r"(\d(?:\.\d+)?)\s*[x×]\s*10\^?\{?(-?\d+)\}?", r"\1e\2", txt)
    toks = []
    for m in TOK.finditer(txt):
        tok = m.group(0).replace(",", "").rstrip(".")
        toks.append(tok)
    miss = []
    for tok in toks:
        if tok in known: continue
        # tolerate section/figure numbers and trivial counts
        if re.fullmatch(r"[0-9]", tok) or tok in {"10", "11", "12"} and False: continue
        miss.append(tok)
    uniq = sorted(set(miss), key=lambda s: (len(s), s))
    print(f"{p.name}: {len(toks)} numeric tokens, {len(uniq)} not found in manifest")
    if uniq: print("   ", " ".join(uniq))
    bad_all += len(uniq)
sys.exit(0 if bad_all == 0 else 1)
