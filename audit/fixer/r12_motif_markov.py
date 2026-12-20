#!/usr/bin/env python3
"""R12 (fixer): the same motif counts as r4b with Markov nulls of order 1, 3 and 5.

r4b used a first-order null.  The conjecture page uses a third-order Markov model (0.02 expected copies on the T. shii circle).
For each dataset the expected number of both-strand copies of TTCTATAAGTAA is computed under an order-k Markov chain fitted to that dataset
(P(motif) = P(first k-mer) * product of P(next base | previous k bases), strand-symmetrised by summing both orientations), and
the Poisson tail is reported.  Higher orders absorb more local composition (here, the AT-rich k-mer structure of mitogenomes).

Run:  nice -n 15 python3 -I audit/fixer/r12_motif_markov.py
Output: audit/fixer/r12_motif_markov.tsv  (stdout in r12_motif_markov.out)
"""
from pathlib import Path
import numpy as np, pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq
from scipy import stats

FIX = Path(__file__).resolve().parent
src = (FIX / "r4b_promoter_counts.py").read_text()
src = src[: src.index("mani = pd.read_csv")]
ns = {"__file__": str(FIX / "r4b_promoter_counts.py")}
exec(compile(src, "r4b_helpers", "exec"), ns)
BASE, M, LUT, load, count, load_unique = ns["BASE"], ns["M"], ns["LUT"], ns["load"], ns["count"], ns["load_unique"]
IX = {b: i for i, b in enumerate("ACGT")}


def kmer_counts(seqs, k):
    """counts of every k-mer over ACGT (index in base 4), skipping windows with other characters"""
    c = np.zeros(4 ** k)
    for s in seqs:
        a = LUT[np.frombuffer(s.encode(), dtype=np.uint8)].astype(np.int64)
        if len(a) < k: continue
        idx = np.zeros(len(a) - k + 1, dtype=np.int64); ok = np.ones(len(a) - k + 1, dtype=bool)
        for j in range(k):
            seg = a[j: len(a) - k + 1 + j]
            ok &= seg >= 0; idx = idx * 4 + np.where(seg >= 0, seg, 0)
        c += np.bincount(idx[ok], minlength=4 ** k)
    return c


def expected_order(seqs, motif, order):
    L = sum(len(s) for s in seqs); span = max(L - len(motif) + 1, 0)
    rc = str(Seq(motif).reverse_complement())
    strands = [motif] if rc == motif else [motif, rc]
    if order == 0:
        c = kmer_counts(seqs, 1); f = c / c.sum()
        return sum(np.prod([f[IX[b]] for b in m]) for m in strands) * span
    ck = kmer_counts(seqs, order); ck1 = kmer_counts(seqs, order + 1)
    p0 = ck / ck.sum()
    cond = ck1.reshape(4 ** order, 4); cond = cond / np.maximum(cond.sum(axis=1)[:, None], 1)
    tot = 0.0
    for m in strands:
        idx = 0
        for b in m[:order]: idx = idx * 4 + IX[b]
        p = p0[idx]
        for i in range(order, len(m)):
            p *= cond[idx, IX[m[i]]]
            idx = (idx * 4 + IX[m[i]]) % (4 ** order)
        tot += p
    return tot * span


panel = BASE / "results/raw_verification/tuber_shii_panel_ref.fna"
mani = pd.read_csv(FIX / "mre_genome_manifest.tsv", sep="\t")
kept = [BASE / "data/moeniiplasma/all_mre_ncbi" / f for f in mani[mani.kept == "KEEP_MRE"]["file"]]
sets = [
    ("Moeniiplasma, the 2 complete chromosomes", load(sorted((BASE / "data/moeniiplasma").glob("*.fna")))),
    ("14 genuine Mollicutes/MRE assemblies", load(kept)),
    ("T. shii nuclear contigs (2.5 Mb)", load([BASE / "results/raw_verification/tuber_shii_nuclear_2mb.fna"])),
    ("23 distinct Pezizales mitogenomes", load_unique(BASE / "data/pezizales_mtdna/all_pezizales_mtdna.fna")[0]),
    ("Tuber mtDNA panel (T. calosporum + T. panzhihuanense)", load([panel], "MTDNA")),
    ("Gyromitra 13.4-kb circle", load([BASE / "data/contigs/Gyromitra_13kb_JBAMAC010000199.1.fna"])),
    ("T. shii three free-circle contigs (15,858 bp)", load([panel], "CIRCLE")),
]
rows = []
for name, seqs in sets:
    n, L, gc = count(seqs, M)
    for k in (1, 3, 5):
        e = expected_order(seqs, M, k)
        rows.append(dict(dataset=name, length_bp=L, gc_pct=round(gc, 2), observed=n, markov_order=k, expected=e,
                         obs_over_exp=(n / e if e > 0 else float("nan")),
                         poisson_p_ge=(1.0 if n == 0 else float(stats.poisson.sf(n - 1, e))), poisson_p_le=float(stats.poisson.cdf(n, e))))
T = pd.DataFrame(rows); T.to_csv(FIX / "r12_motif_markov.tsv", sep="\t", index=False)
pd.set_option("display.width", 250, "display.max_colwidth", 70)
print(T.to_string(index=False, float_format=lambda x: f"{x:.4g}"))
