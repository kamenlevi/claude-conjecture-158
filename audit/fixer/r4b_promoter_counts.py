#!/usr/bin/env python3
"""R4b (fixer): counts of the 12-mer TTCTATAAGTAA (both strands) with an i.i.d. and a composition-matched
1st-order Markov expectation, and Poisson tail probabilities.  This is the script behind every motif number in the
revised paper; the shipped p = 5.11e-4 and 1.33e-4 were produced by no script (verifier review, section 6).

Based on audit/a03_promoter.py (numpy bincount for speed), but scans only genuine MRE genomes (R4 manifest) and
adds per-100-kb rates, the Poisson lower tail (for absences) and the full 9/12-mer family check.
Run:  nice -n 10 python3 -I audit/fixer/r4b_promoter_counts.py
Outputs: audit/fixer/promoter_motif_counts.tsv, promoter_motif_family.tsv  (stdout in r4b_promoter_counts.out)
"""
import math
from pathlib import Path
import numpy as np, pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq
from scipy import stats

BASE = Path(__file__).resolve().parents[2]
OUT = Path(__file__).resolve().parent
M = "TTCTATAAGTAA"
LUT = np.full(256, -1, dtype=np.int8)
for i, b in enumerate("ACGT"):
    LUT[ord(b)] = i


def load(paths, prefix=None):
    out = []
    for p in paths:
        for r in SeqIO.parse(str(p), "fasta"):
            if prefix is None or r.id.upper().startswith(prefix):
                out.append(str(r.seq).upper())
    return out


def count(seqs, motif):
    rc = str(Seq(motif).reverse_complement())
    n = sum(s.count(motif) + (s.count(rc) if rc != motif else 0) for s in seqs)
    L = sum(len(s) for s in seqs)
    gc = sum(s.count("G") + s.count("C") for s in seqs)
    return n, L, 100 * gc / max(L, 1)


def expected(seqs, motif):
    """(E_iid, E_markov1), both strands, from the composition of the scanned sequence itself."""
    mono = np.zeros(4); di = np.zeros(16); L = 0
    for s in seqs:
        L += len(s)
        a = LUT[np.frombuffer(s.encode(), dtype=np.uint8)]
        ok = a >= 0
        mono += np.bincount(a[ok], minlength=4)
        x, y = a[:-1].astype(np.int16), a[1:].astype(np.int16)
        k = (x >= 0) & (y >= 0)
        di += np.bincount(x[k] * 4 + y[k], minlength=16)
    f = mono / mono.sum()
    di = di.reshape(4, 4); tr = di / di.sum(axis=1)[:, None]
    ix = {b: i for i, b in enumerate("ACGT")}
    rc = str(Seq(motif).reverse_complement())

    def p_iid(m):
        p = 1.0
        for b in m: p *= f[ix[b]]
        return p

    def p_mm(m):
        p = f[ix[m[0]]]
        for i in range(len(m) - 1): p *= tr[ix[m[i]], ix[m[i + 1]]]
        return p
    span = max(L - len(motif) + 1, 0)
    strands = [motif] if rc == motif else [motif, rc]
    return sum(p_iid(m) for m in strands) * span, sum(p_mm(m) for m in strands) * span


def load_unique(path):
    """records of a FASTA with exact duplicates (same sequence, either strand) removed; first accession kept.
    The 28-record Pezizales panel holds 5 RefSeq/GenBank duplicate pairs, i.e. 23 distinct genomes."""
    seen, out, dup = set(), [], {}
    for r in SeqIO.parse(str(path), "fasta"):
        sq = str(r.seq).upper(); rc = str(Seq(sq).reverse_complement())
        key = min(sq, rc)
        if key in seen:
            dup[r.id] = True
            continue
        seen.add(key); out.append(sq)
    return out, dup


mani = pd.read_csv(OUT / "mre_genome_manifest.tsv", sep="\t")
kept = [BASE / "data/moeniiplasma/all_mre_ncbi" / f for f in mani[mani.kept == "KEEP_MRE"]["file"]]
chrom = [p for p in kept if p.name.startswith("NUCC_")]
mags = [p for p in kept if p.name.startswith("GCA_")]
excl = [BASE / "data/moeniiplasma/all_mre_ncbi" / f for f in mani[mani.kept != "KEEP_MRE"]["file"]]
panel = BASE / "results/raw_verification/tuber_shii_panel_ref.fna"

sets = [
    ("Moeniiplasma, the 2 complete chromosomes analysed in the paper (CP125275.1, LN828718.1)",
     load(sorted((BASE / "data/moeniiplasma").glob("*.fna")))),
    ("All genuine Mollicutes/MRE assemblies (R4 filtered set, 14 files)", load(kept)),
    ("  of which 5 complete MRE chromosomes (CP125274-277, LN828718)", load(chrom)),
    ("  of which 9 MAG assemblies (GCA_001017685/705, GCA_0214096-0214097)", load(mags)),
    ("EXCLUDED non-MRE assemblies (Aspergillus, Melaleuca, Phytophthora, Listeria, Endobacterium)", load(excl)),
    ("T. shii nuclear reads/contigs, 2.5 Mb (tuber_shii_nuclear_2mb.fna)", load([BASE / "results/raw_verification/tuber_shii_nuclear_2mb.fna"])),
    ("28 Pezizales mitogenome records (5 are exact duplicates)", load([BASE / "data/pezizales_mtdna/all_pezizales_mtdna.fna"])),
    ("23 distinct Pezizales mitogenomes (duplicates removed)", load_unique(BASE / "data/pezizales_mtdna/all_pezizales_mtdna.fna")[0]),
    ("Tuber mtDNA panel (T. calosporum NC_053885.1 + T. panzhihuanense CM115277.1)", load([panel], "MTDNA")),
    ("Gyromitra 13.3-kb circle", load([BASE / "data/contigs/Gyromitra_13kb_JBAMAC010000199.1.fna"])),
    ("Tuber shii free circle (3 CIRCLE contigs)", load([panel], "CIRCLE")),
]
rows = []
for name, seqs in sets:
    n, L, gc = count(seqs, M)
    ei, em = expected(seqs, M)
    rows.append({"dataset": name.strip(), "n_records": len(seqs), "length_bp": L, "gc_pct": round(gc, 2), "observed": n,
                 "expected_iid": ei, "expected_markov1": em,
                 "obs_over_exp_markov1": (n / em if em > 0 else float("nan")),
                 "per_100kb": 1e5 * n / L,
                 "poisson_p_ge_obs_markov1": (1.0 if n == 0 else float(stats.poisson.sf(n - 1, em))),
                 "poisson_p_le_obs_markov1": float(stats.poisson.cdf(n, em))})
t = pd.DataFrame(rows)
t.to_csv(OUT / "promoter_motif_counts.tsv", sep="\t", index=False)

fam = []
filt = load(kept)
for mot in ["TATAAGTAA", "ATATAAGTA", "TATAAGTA", "TTCTATAAGTAA"]:
    for lbl, seqs in [("filtered MRE set", filt), ("23 distinct Pezizales mitogenomes", sets[7][1])]:
        n, L, gc = count(seqs, mot); ei, em = expected(seqs, mot)
        fam.append({"motif": mot, "dataset": lbl, "length_bp": L, "observed": n, "expected_markov1": em,
                    "obs_over_exp": n / em})
pd.DataFrame(fam).to_csv(OUT / "promoter_motif_family.tsv", sep="\t", index=False)

# per-mitogenome counts (the 28 mitogenomes are phylogenetically related, so the Poisson tail overstates independence)
pm = []
_seen = {}
for r in SeqIO.parse(str(BASE / "data/pezizales_mtdna/all_pezizales_mtdna.fna"), "fasta"):
    s_ = str(r.seq).upper(); n_, L_, gc_ = count([s_], M); ei_, em_ = expected([s_], M)
    key = min(s_, str(Seq(s_).reverse_complement()))
    pm.append({"record": r.id, "description": r.description[:90], "length_bp": L_, "gc_pct": round(gc_, 2),
               "observed": n_, "expected_markov1": em_, "duplicate_of": _seen.get(key, "")})
    _seen.setdefault(key, r.id)
pm = pd.DataFrame(pm); pm.to_csv(OUT / "promoter_per_mitogenome.tsv", sep="\t", index=False)
u = pm[pm.duplicate_of == ""]
print(f"28 records, {len(u)} distinct genomes; distinct genomes with >=1 copy: {(u.observed > 0).sum()}/{len(u)}; "
      f"median {u.observed.median()}, max {u.observed.max()}, total {u.observed.sum()}")

pd.set_option("display.width", 250, "display.max_colwidth", 90)
print(t.drop(columns=["expected_iid"]).to_string(index=False, float_format=lambda x: f"{x:.4g}"))
print()
print(pd.DataFrame(fam).to_string(index=False, float_format=lambda x: f"{x:.4g}"))
