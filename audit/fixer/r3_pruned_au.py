#!/usr/bin/env python3
"""R3 (fixer): orthology-pruned fungal-monophyly (AU) tests for Portal, Capsid and ATPase.

Supersedes tables/first_analysis/TableS4_*.tsv and the first-analysis manuscript Table 2 as the evidence for 'more than one transfer'.
Pruning of results/phylogeny/{role}_mre_full.faa, applied in this order:
  1. drop Morchella Win8 (non-orthologous 20-26 % identity sequences on a non-mitochondrial contig; review sec. 3)
  2. drop fragments: ungapped length < 70 % of the panel median
  3. collapse near-duplicates: MRE sequences > 95 % identical to an already-kept sequence
  4. cluster by single linkage at >= 40 % pairwise identity (measured in the existing L-INS-i alignment, >= 50 shared
     columns); keep every cluster holding >= 2 fungal sequences AND >= 2 MRE sequences (testable families), report the rest
Each kept family is re-aligned (MAFFT L-INS-i), and analysed exactly as scripts/07c: IQ-TREE 3 LG+F+G4 -bb 1000 -alrt 1000,
constrained ML (fungal monophyly, -g), then -z ... -zb 10000 -au.  Fixed -seed so results are reproducible.
Run:  nice -n 15 python3 -I audit/fixer/r3_pruned_au.py [--prune-only]
Outputs (audit/fixer/r3/): per-family fasta/alignments/IQ-TREE files; audit/fixer/TableS4_revised.tsv,
       audit/fixer/r3_families.tsv, audit/fixer/r3_pruning_log.tsv; copies of the *.iqtree reports as
       audit/fixer/{role}_pruned_au.iqtree
"""
import re, subprocess, sys, shutil, itertools
from pathlib import Path
import numpy as np, pandas as pd
from Bio import SeqIO, AlignIO

BASE = Path(__file__).resolve().parents[2]
FIX = Path(__file__).resolve().parent
PHY = BASE / "results" / "phylogeny"
W = FIX / "r3"; W.mkdir(exist_ok=True)
SEED = 20261220
PRUNE_ONLY = "--prune-only" in sys.argv
FRAG_FRAC, DUP_ID, LINK_ID, MIN_COLS = 0.70, 95.0, 40.0, 50


def ident(a, b):
    sh = [(x, y) for x, y in zip(a, b) if x != "-" and y != "-"]
    if len(sh) < MIN_COLS: return 0.0, len(sh)
    return 100.0 * sum(x == y for x, y in sh) / len(sh), len(sh)


log, fam_rows, au_rows = [], [], []
done_sets = {}          # frozenset(members) -> family name already analysed (avoid rerunning identical families)
VARIANTS = [("main", 0.70), ("frag80", 0.80)]   # frag80 = sensitivity: drop anything < 80 % of the panel median
for (vname, FRAG_FRAC), role in itertools.product(VARIANTS, ["Portal", "Capsid", "ATPase"]):
    recs = {r.id: str(r.seq).replace("-", "") for r in SeqIO.parse(PHY / f"{role}_mre_full.faa", "fasta")}
    aln = {r.id: str(r.seq) for r in AlignIO.read(str(PHY / f"{role}_mre_full.linsi.aln.faa"), "fasta")}
    ids = list(recs)
    med = float(np.median([len(s) for s in recs.values()]))
    keep = list(ids)
    for i in ids:
        why = None
        if "Win8" in i: why = "Win8: non-orthologous, non-mitochondrial contig"
        elif len(recs[i]) < FRAG_FRAC * med: why = f"fragment: {len(recs[i])} aa < {FRAG_FRAC:.0%} of panel median {med:.0f}"
        if why:
            keep.remove(i); log.append({"variant": vname, "role": role, "seq": i, "action": "dropped", "reason": why})
    # near-duplicate collapse (MRE only; a fungal sequence is never dropped as a duplicate)
    for i, j in itertools.combinations([k for k in keep], 2):
        if i in keep and j in keep:
            pid, n = ident(aln[i], aln[j])
            if pid > DUP_ID and not (i.startswith("FUNGAL_") and j.startswith("FUNGAL_")):
                drop = j if not j.startswith("FUNGAL_") else i
                keep.remove(drop); log.append({"variant": vname, "role": role, "seq": drop, "action": "dropped",
                                               "reason": f"{pid:.1f}% identical to {i if drop == j else j}"})
    # single-linkage clusters at >= LINK_ID
    parent = {k: k for k in keep}
    def find(x):
        while parent[x] != x: parent[x] = parent[parent[x]]; x = parent[x]
        return x
    for i, j in itertools.combinations(keep, 2):
        pid, n = ident(aln[i], aln[j])
        if pid >= LINK_ID: parent[find(i)] = find(j)
    comps = {}
    for k in keep: comps.setdefault(find(k), []).append(k)
    for ci, (root, members) in enumerate(sorted(comps.items(), key=lambda kv: -len(kv[1])), 1):
        nF = sum(m.startswith("FUNGAL_") for m in members); nM = len(members) - nF
        testable = nF >= 2 and nM >= 2
        fam = f"{role}_fam{ci}" if vname == "main" else f"{role}_{vname}_fam{ci}"
        # within-family min/median identity
        pids = [ident(aln[a], aln[b])[0] for a, b in itertools.combinations(members, 2)]
        fam_rows.append({"variant": vname, "role": role, "family": fam, "n_fungal": nF, "n_mre": nM, "testable": testable,
                         "median_pairwise_id": round(float(np.median(pids)), 1) if pids else np.nan,
                         "min_pairwise_id": round(min(pids), 1) if pids else np.nan,
                         "members": ";".join(sorted(members))})
        if not testable:
            for m in members: log.append({"variant": vname, "role": role, "seq": m, "action": "not tested", "reason": f"{fam}: {nF} fungal + {nM} MRE (needs >=2 + >=2)"})
        key = frozenset(members)
        if testable and key in done_sets:
            fam_rows[-1]["note"] = f"identical to {done_sets[key]}; not rerun"
        elif testable and not PRUNE_ONLY:
            done_sets[key] = fam
            fa = W / f"{fam}.faa"
            with open(fa, "w") as fh:
                for m in members: fh.write(f">{m}\n{recs[m]}\n")
            aln_p = W / f"{fam}.linsi.aln.faa"
            with open(aln_p, "w") as fh:
                subprocess.run(["mafft", "--localpair", "--maxiterate", "1000", "--quiet", "--thread", "2", str(fa)], check=True, stdout=fh)
            pu, pc, pa = str(W / f"{fam}_unconstrained"), str(W / f"{fam}_constrained"), str(W / f"{fam}_au")
            run = lambda args: subprocess.run(["iqtree3", *args, "-nt", "1", "-seed", str(SEED), "-redo", "-quiet"], check=True)
            run(["-s", str(aln_p), "-m", "LG+F+G4", "-bb", "1000", "-alrt", "1000", "-pre", pu])
            fung = [m for m in members if m.startswith("FUNGAL_")]; mre = [m for m in members if not m.startswith("FUNGAL_")]
            cons = W / f"{fam}_monophyly.constraint.tre"
            cons.write_text("((" + ",".join(fung) + ")," + ",".join(mre) + ");\n")
            run(["-s", str(aln_p), "-m", "LG+F+G4", "-g", str(cons), "-pre", pc])
            tl = W / f"{fam}_both.treels"
            tl.write_text(Path(pu + ".treefile").read_text().strip() + "\n" + Path(pc + ".treefile").read_text().strip() + "\n")
            run(["-s", str(aln_p), "-m", "LG+F+G4", "-z", str(tl), "-n", "0", "-zb", "10000", "-au", "-pre", pa])
            txt_full = Path(pa + ".iqtree").read_text()
            txt = txt_full.split("USER TREES", 1)[1]
            rows =[l.split() for l in txt.splitlines() if re.match(r"^\s+[12]\s+-?\d", l)]
            num = lambda t: [float(x) for x in t if re.match(r"^-?\d+(\.\d+)?([eE][+-]?\d+)?$", x)]
            n1, n2 = num(rows[0]), num(rows[1])
            ms = re.search(r"Input data: \d+ sequences with (\d+) amino-acid sites", txt_full)
            nsite = int(ms.group(1)) if ms else np.nan
            au_rows.append({"variant": vname, "role": role, "family": fam, "n_fungal": nF, "n_mre": nM, "alignment_columns": nsite,
                            "logL_unconstrained": n1[1], "logL_monophyly": n2[1], "deltaL": n2[2], "bp_RELL": n2[3],
                            "p_KH": n2[4], "p_SH": n2[5], "p_AU": n2[7]})
            shutil.copy(pa + ".iqtree", FIX / f"{fam}_pruned_au.iqtree")
            if role == "Portal": shutil.copy(pa + ".iqtree", FIX / "Portal_pruned_au.iqtree")

pd.DataFrame(log).to_csv(FIX / "r3_pruning_log.tsv", sep="\t", index=False)
fam = pd.DataFrame(fam_rows); fam.to_csv(FIX / "r3_families.tsv", sep="\t", index=False)
pd.set_option("display.width", 250, "display.max_colwidth", 200)
print(pd.DataFrame(log).to_string(index=False)); print()
print(fam.drop(columns=["members"]).to_string(index=False)); print()
for _, r in fam.iterrows(): print(r.family, "|", r.members.replace("FUNGAL_", "F:").replace("MRE_", "M:"))
if au_rows:
    au = pd.DataFrame(au_rows); au.to_csv(FIX / "TableS4_revised.tsv", sep="\t", index=False)
    print("\n### pruned AU tests"); print(au.to_string(index=False))
