#!/usr/bin/env python3
"""R2 (fixer): proper start-to-stop ORF calling for the Morchella Moeniiplasma 'cargo' loci (Table S3).

scripts/07b took the longest TAA/TAG-free stretch in a +-900 bp window (no start codon, no terminating stop), so
orf_aa_code4, max_frag_aa_code1 and shattered_by_nuclear_code were inflated.  Here, for exactly the same loci (same
hit list, same de-duplication as 07b), an ORF must have a start codon (ATG/GTG/TTG) AND a terminating TAA/TAG inside
a +-2000 bp window and overlap >= 60 % of the tblastn hit; the longest such ORF is reported.  TGA is read as Trp (code 4).
Run:  nice -n 10 python3 -I audit/fixer/r2_cargo_orfs.py
Outputs: audit/fixer/TableS3_revised.tsv
"""
from pathlib import Path
import numpy as np, pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq

BASE = Path(__file__).resolve().parents[2]
FIX = Path(__file__).resolve().parent
PAD = 2000
STARTS = ("ATG", "GTG", "TTG")

hits = pd.read_csv(BASE / "results/02_moeniiplasma_vs_all_mtdna_hits.tsv", sep="\t")
mt = {r.id: r for r in SeqIO.parse(str(BASE / "data/pezizales_mtdna/all_pezizales_mtdna.fna"), "fasta")}
shipped = pd.read_csv(BASE / "results/07b_morchella_moeniiplasma_cargo_tga.tsv", sep="\t")

morch = hits[hits["sseqid"].str.contains("QB326773.1|MN542893.2", na=False)].sort_values("bitscore", ascending=False)


def call_orf(sub, hs, he):
    """longest start-to-stop ORF (code 4: stops TAA/TAG) in `sub` overlapping >=60% of the hit interval [hs, he)."""
    best = None
    for frame in range(3):
        s = str(sub[frame:]).upper(); n = len(s) // 3
        cod = [s[3 * i:3 * i + 3] for i in range(n)]
        stops = [-1] + [i for i, c in enumerate(cod) if c in ("TAA", "TAG")]
        for a, b in zip(stops, stops[1:]):               # only segments closed by a real stop; the last open segment is skipped
            st = next((i for i in range(a + 1, b) if cod[i] in STARTS), None)
            if st is None: continue
            o_s, o_e = frame + st * 3, frame + (b + 1) * 3     # includes the stop codon
            ov = max(0, min(o_e, he) - max(o_s, hs))
            if ov >= 0.6 * (he - hs):
                aa_codons = cod[st:b]
                if best is None or len(aa_codons) > len(best["cod"]):
                    best = {"cod": aa_codons, "o_s": o_s, "o_e": o_e}
    return best


kept, rows = [], []
for _, row in morch.iterrows():
    acc = "QB326773.1" if "QB326773.1" in str(row["sseqid"]) else "MN542893.2"
    s1, s2 = min(int(row["sstart"]), int(row["send"])), max(int(row["sstart"]), int(row["send"]))
    strand = 1 if int(row["sstart"]) < int(row["send"]) else -1
    if any(k[0] == acc and not (s2 < k[1] - 300 or s1 > k[2] + 300) for k in kept): continue   # same dedup as 07b
    kept.append((acc, s1, s2))
    seq_full = mt[acc].seq; L = len(seq_full)
    w1, w2 = max(0, s1 - PAD), min(L, s2 + PAD)
    sub = seq_full[w1:w2]
    if strand == -1:
        sub = sub.reverse_complement(); hs, he = w2 - s2, w2 - s1
    else:
        hs, he = s1 - w1, s2 - w1
    orf = call_orf(sub, hs, he)
    q = str(row["qseqid"]).split("|"); q_lt = q[1] if len(q) > 1 else q[0]
    rec = {"species": "Morchella_galilaea" if acc == "QB326773.1" else "Morchella_crassipes", "sseqid": acc, "s1": s1, "s2": s2,
           "strand": "+" if strand == 1 else "-", "moen_query": q_lt, "product": str(row.get("product", q[-1])),
           "pident": round(float(row["pident"]), 1), "bitscore": round(float(row["bitscore"]), 1), "evalue": float(row["evalue"]),
           "hit_aa_len": int(row["alen"]), "weak_hit_bitscore_lt50": bool(row["bitscore"] < 50)}
    if orf is None:
        rec.update({"orf_complete_start_stop": False, "orf_aa_code4": 0, "orf_nt_start": np.nan, "orf_nt_end": np.nan, "n_TGA_Trp": 0, "n_TGG_Trp": 0,
                    "max_frag_aa_code1": 0, "first_TGA_fraction_of_orf": np.nan, "shattered_by_nuclear_code": "NA_no_ORF"})
    else:
        c = orf["cod"]; nt = "".join(c)
        nT = sum(x == "TGA" for x in c); nG = sum(x == "TGG" for x in c)
        aa1 = str(Seq(nt).translate(table=1)); mf = max((len(x) for x in aa1.split("*")), default=0)
        firstTGA = next((i for i, x in enumerate(c) if x == "TGA"), None)
        g0 = (w1 + orf["o_s"]) if strand == 1 else (w2 - orf["o_e"]); g1 = (w1 + orf["o_e"]) if strand == 1 else (w2 - orf["o_s"])
        rec.update({"orf_complete_start_stop": True, "orf_aa_code4": len(c), "orf_nt_start": int(g0) + 1, "orf_nt_end": int(g1),
                    "n_TGA_Trp": nT, "n_TGG_Trp": nG, "max_frag_aa_code1": mf,
                    "first_TGA_fraction_of_orf": round(firstTGA / len(c), 3) if firstTGA is not None else np.nan,
                    "shattered_by_nuclear_code": "YES" if (nT > 0 and mf < 0.75 * len(c)) else "NO"})
    rows.append(rec)
d = pd.DataFrame(rows)
# bring in the shipped columns for side-by-side comparison
d["shipped_orf_aa_code4"] = shipped["orf_aa_code4"].values if len(shipped) == len(d) else np.nan
d["shipped_n_TGA_Trp"] = shipped["n_TGA_Trp"].values if len(shipped) == len(d) else np.nan
d["shipped_shattered"] = shipped["shattered_by_nuclear_code"].values if len(shipped) == len(d) else np.nan
same_loci = len(shipped) == len(d) and (shipped["s1"].values == d["s1"].values).all() and (shipped["sseqid"].values == d["sseqid"].values).all()
d.to_csv(FIX / "TableS3_revised.tsv", sep="\t", index=False)

pd.set_option("display.width", 290, "display.max_columns", 40, "display.max_colwidth", 38)
print(f"loci: {len(d)} (shipped table has {len(shipped)}); same loci in the same order: {same_loci}")
print(d[["species", "sseqid", "s1", "s2", "product", "pident", "bitscore", "orf_complete_start_stop", "orf_aa_code4", "shipped_orf_aa_code4",
         "n_TGA_Trp", "n_TGG_Trp", "shipped_n_TGA_Trp", "max_frag_aa_code1", "shattered_by_nuclear_code", "shipped_shattered"]].to_string(index=False))
ok = d[d.orf_complete_start_stop]
print(f"\nSHIPPED: TGA={int(shipped.n_TGA_Trp.sum())} TGG={int(shipped.n_TGG_Trp.sum())} -> {100*shipped.n_TGA_Trp.sum()/(shipped.n_TGA_Trp.sum()+shipped.n_TGG_Trp.sum()):.1f}% TGA; YES={int((shipped.shattered_by_nuclear_code=='YES').sum())}/{len(shipped)}")
print(f"REVISED: loci with a start-to-stop ORF: {len(ok)}/{len(d)}; TGA={int(ok.n_TGA_Trp.sum())} TGG={int(ok.n_TGG_Trp.sum())} -> "
      f"{100*ok.n_TGA_Trp.sum()/(ok.n_TGA_Trp.sum()+ok.n_TGG_Trp.sum()):.1f}% TGA of Trp; loci with >=1 TGA: {int((ok.n_TGA_Trp>0).sum())}/{len(ok)}; "
      f"shattered YES={int((ok.shattered_by_nuclear_code=='YES').sum())}/{len(ok)}")
print(f"        weak hits (bitscore<50): {int(d.weak_hit_bitscore_lt50.sum())}; of the loci with bitscore>=50: {int((~d.weak_hit_bitscore_lt50 & d.orf_complete_start_stop).sum())} have an ORF")
strong = ok[~ok.weak_hit_bitscore_lt50]
print(f"        restricted to bitscore>=50 hits with an ORF ({len(strong)}): TGA={int(strong.n_TGA_Trp.sum())} TGG={int(strong.n_TGG_Trp.sum())} "
      f"-> {100*strong.n_TGA_Trp.sum()/(strong.n_TGA_Trp.sum()+strong.n_TGG_Trp.sum()):.1f}%; YES={int((strong.shattered_by_nuclear_code=='YES').sum())}/{len(strong)}")
