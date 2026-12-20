#!/usr/bin/env python3
"""R11 (fixer): robustness of the orthology-pruned AU tests (R3) to the substitution model, to gap-rich columns and to the RELL seed.

For each R3 family (Portal_fam1, Capsid_fam1, Capsid_frag80_fam1) the R3 L-INS-i alignment and monophyly constraint are reused and
  - model:   LG+F+G4 (R3 setting) | the best-fit model chosen by ModelFinder under BIC (MFP) | JTT+F+G4 as a fixed alternative
  - columns: all | columns with <=50% gaps
  - seed:    the AU step repeated with 5 different seeds on the R3 setting, to show the run-to-run spread of the RELL-based p-values.
Each variant re-estimates the unconstrained and the constrained (fungal monophyly, -g) tree before the AU test.

Run:  nice -n 15 python3 -I audit/fixer/r11_au_robustness.py
Output: audit/fixer/r11_au_robustness.tsv  (scratch in audit/fixer/r11/)
"""
import re, subprocess
from pathlib import Path
import pandas as pd
from Bio import SeqIO

FIX = Path(__file__).resolve().parent
R3 = FIX / "r3"; W = FIX / "r11"; W.mkdir(exist_ok=True)
FAMS = ["Portal_fam1", "Capsid_fam1", "Capsid_frag80_fam1"]
SEED = 20261220


def iq(args, seed=SEED):
    subprocess.run(["iqtree3", *args, "-nt", "1", "-seed", str(seed), "-redo", "-quiet"], check=True)


def parse_au(path):
    txt_full = Path(path).read_text(); txt = txt_full.split("USER TREES", 1)[1]
    rows = [l.split() for l in txt.splitlines() if re.match(r"^\s+[12]\s+-?\d", l)]
    num = lambda t: [float(x) for x in t if re.match(r"^-?\d+(\.\d+)?([eE][+-]?\d+)?$", x)]
    n1, n2 = num(rows[0]), num(rows[1])
    ns = re.search(r"Input data: \d+ sequences with (\d+) amino-acid sites", txt_full)
    return dict(columns=int(ns.group(1)) if ns else None, logL_unconstrained=n1[1], logL_monophyly=n2[1], deltaL=n2[2], p_KH=n2[4], p_SH=n2[5], p_AU=n2[7])


def run_variant(fam, tag, aln, model):
    cons = R3 / f"{fam}_monophyly.constraint.tre"
    pu, pc, pa = str(W / f"{fam}_{tag}_u"), str(W / f"{fam}_{tag}_c"), str(W / f"{fam}_{tag}_au")
    iq(["-s", str(aln), "-m", model, "-pre", pu])
    iq(["-s", str(aln), "-m", model, "-g", str(cons), "-pre", pc])
    tl = W / f"{fam}_{tag}_both.treels"
    tl.write_text(Path(pu + ".treefile").read_text().strip() + "\n" + Path(pc + ".treefile").read_text().strip() + "\n")
    iq(["-s", str(aln), "-m", model, "-z", str(tl), "-n", "0", "-zb", "10000", "-au", "-pre", pa])
    return parse_au(pa + ".iqtree"), tl


rows = []
for fam in FAMS:
    aln = R3 / f"{fam}.linsi.aln.faa"
    # gap-filtered alignment (columns with more than 50% gaps removed)
    recs = list(SeqIO.parse(aln, "fasta")); L = len(recs[0].seq)
    keep = [i for i in range(L) if sum(r.seq[i] == "-" for r in recs) / len(recs) <= 0.5]
    gap = W / f"{fam}.gap50.aln.faa"
    with open(gap, "w") as fh:
        for r in recs: fh.write(f">{r.id}\n{''.join(r.seq[i] for i in keep)}\n")
    # ModelFinder
    iq(["-s", str(aln), "-m", "MFP", "-pre", str(W / f"{fam}_mf")])
    best = re.search(r"Best-fit model according to BIC:\s*(\S+)", (W / f"{fam}_mf.iqtree").read_text()).group(1)
    for tag, a, model in (("LG+F+G4", aln, "LG+F+G4"), ("ModelFinder_BIC", aln, best), ("JTT+F+G4", aln, "JTT+F+G4"), ("gap50_LG+F+G4", gap, "LG+F+G4")):
        res, tl = run_variant(fam, tag.replace("+", "p"), a, model)
        rows.append(dict(family=fam, variant=tag, model=model, seed=SEED, **res))
        if tag == "LG+F+G4":   # seed spread of the RELL/AU step on the R3 setting
            for sd in (1, 2, 3, 4, 5):
                pa = str(W / f"{fam}_seed{sd}_au")
                iq(["-s", str(aln), "-m", model, "-z", str(tl), "-n", "0", "-zb", "10000", "-au", "-pre", pa], seed=sd)
                rows.append(dict(family=fam, variant=f"LG+F+G4, AU seed {sd}", model=model, seed=sd, **parse_au(pa + ".iqtree")))
T = pd.DataFrame(rows); T.to_csv(FIX / "r11_au_robustness.tsv", sep="\t", index=False)
pd.set_option("display.width", 250)
print(T.to_string(index=False, float_format=lambda x: f"{x:.4g}"))
