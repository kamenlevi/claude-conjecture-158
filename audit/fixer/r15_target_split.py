#!/usr/bin/env python3
"""R15 (fixer): split the CDS census by target class.

The census searched every Moeniiplasma CDS against two kinds of target: (a) the conjecture's own focal contigs (Picoa, Pseudorhizina,
Terfezia, Gyromitra and Tirmania contigs, chosen because they carry Moeniiplasma-like head genes) and (b) 28 public Pezizales mitogenome
records that the conjecture did not select.  The window-free Fisher test (all non-core CDS vs core CDS) is repeated for each target class,
for the published and the unfiltered hit definitions, so that the part of the contrast that depends on the focal contigs is visible.

Run:  nice -n 15 python3 -I audit/fixer/r15_target_split.py
Output: audit/fixer/r15_target_split.tsv  (stdout in r15_target_split.out)
"""
from pathlib import Path
import pandas as pd

FIX = Path(__file__).resolve().parent
src = (FIX / "r1_tableS1.py").read_text()
src = src[: src.index("main_rows, filt_rows, win_rows, loci_rows")]
ns = {"__file__": str(FIX / "r1_tableS1.py")}
exec(compile(src, "r1_tableS1_helpers", "exec"), ns)
GENOMES, cds_table, tags, counts, hits, fisher = ns["GENOMES"], ns["cds_table"], ns["tags"], ns["counts"], ns["hits"], ns["fisher"]

hits = hits.assign(cls=hits.sseqid.map(lambda s: "28 mitogenomes" if s.startswith("PezMT") else "focal contigs"))
rows = []
for gb, gid, glbl, wins in GENOMES:
    d = cds_table(gb)
    for target in ("all targets", "focal contigs", "28 mitogenomes"):
        hf = hits[(hits.genome == gid)] if target == "all targets" else hits[(hits.genome == gid) & (hits.cls == target)]
        for filt in ("published", "bs50"):
            inpp, core, hit, c = counts(d, tags(hf, filt), wins)
            noncore_h = int((hit & ~core).sum()); noncore_t = int((~core).sum()); core_h, core_t = int((hit & core).sum()), int(core.sum())
            rows.append(dict(genome=glbl, target=target, filter=filt, noncore_hits=noncore_h, noncore_total=noncore_t, core_hits=core_h, core_total=core_t,
                             fisher_p_noncore_vs_core=fisher(noncore_h, noncore_t, core_h, core_t),
                             window_hits=c[0], window_total=c[1], hits_outside_windows=c[4],
                             cds_hitting_only_this_class=None))
T = pd.DataFrame(rows)
# CDS whose hits (published filter) are all to focal contigs
for gb, gid, glbl, wins in GENOMES:
    hf = hits[hits.genome == gid]
    foc, mit = tags(hf[hf.cls == "focal contigs"], "published"), tags(hf[hf.cls == "28 mitogenomes"], "published")
    T.loc[(T.genome == glbl) & (T.target == "all targets") & (T["filter"] == "published"), "cds_hitting_only_this_class"] = f"focal only {len(foc - mit)}; mitogenome only {len(mit - foc)}; both {len(foc & mit)}"
T.to_csv(FIX / "r15_target_split.tsv", sep="\t", index=False)
pd.set_option("display.width", 250, "display.max_colwidth", 60)
print(T.drop(columns=["window_total"]).to_string(index=False, float_format=lambda x: f"{x:.3g}"))
print("\nalignments per target class (all published-filter-eligible rows):"); print(hits.cls.value_counts().to_string())

# ---------------------------------------------------------------- length-matched expectation of core hits, by target class (as r10_controls.py, published filter)
import numpy as np
lm = []
for gb, gid, glbl, wins in GENOMES:
    d = cds_table(gb)
    for target in ("all targets", "focal contigs", "28 mitogenomes"):
        hf = hits[hits.genome == gid] if target == "all targets" else hits[(hits.genome == gid) & (hits.cls == target)]
        inpp, core, hit, c = counts(d, tags(hf, "published"), wins)
        t = d.assign(core=core.values, win=inpp.values, hit=hit.values)
        edges = np.quantile(t.aa, [0, .25, .5, .75, 1]); edges[-1] += 1
        t["q"] = pd.cut(t.aa, edges, right=False, labels=False, include_lowest=True)
        ref = t[(~t.core) & (~t.win)]
        E = sum(len(g) * ref[ref.q == q].hit.mean() for q, g in t[t.core].groupby("q"))
        lm.append(dict(genome=glbl, target=target, n_core=int(t.core.sum()), core_hits=int((t.core & t.hit).sum()),
                       expected_core_hits_length_matched=round(float(E), 2), p_zero_core_hits=float(np.exp(-E))))
LM = pd.DataFrame(lm); LM.to_csv(FIX / "r15_length_matched_by_target.tsv", sep="\t", index=False)
print("\nlength-matched expectation of core hits by target class (published filter, reference: non-core CDS outside windows):")
print(LM.to_string(index=False, float_format=lambda x: f"{x:.3g}"))

# ---------------------------------------------------------------- alignments per target class
ac = []
for lbl, sub in (("all tblastn alignments in the results file (E <= 1e-5)", hits), ("alignments at >= 50 bits", hits[hits.bitscore >= 50]),
                 ("alignments passing the published filter (>= 50 bits, E <= 1e-6, and query coverage >= 25% or >= 80 bits)", tags and hits[(hits.bitscore >= 50) & (hits.evalue <= 1e-6) & ((hits.alen / hits.qlen >= 0.25) | (hits.bitscore >= 80))])):
    ac.append(dict(set=lbl, focal_contigs=int((sub.cls == "focal contigs").sum()), mitogenome_records=int((sub.cls == "28 mitogenomes").sum()), total=len(sub)))
AC = pd.DataFrame(ac); AC.to_csv(FIX / "r15_alignment_counts.tsv", sep="\t", index=False)
print("\nalignments by target class (Euphorbia excluded):"); print(AC.to_string(index=False))
