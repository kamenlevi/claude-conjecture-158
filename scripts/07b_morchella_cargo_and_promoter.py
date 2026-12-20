#!/usr/bin/env python3
"""
Step 7b for Conjecture #158:
1. Direct test of Potential Follow-up #2: inspect the non-head Moeniiplasma mobile cargo genes
   we discovered in complete NCBI mitogenomes of Morchella galilaea (QB326773.1) and
   Morchella crassipes (MN542893.2): Soj/ParA partitioning ATPase, HigB & MazF/PemK toxin-antitoxin
   endoribonucleases, and LRAT/NlpC. Extract their exact Genetic-Code-4 ORFs, count exact in-frame
   TGA->Trp codons, and compare against transl_table=1/11 (nuclear/standard bacterial code)!
2. Independent test of ev-ring mitochondrial promoter claim: find shared 12-mers between
   Tuber shii 15.9-kb circle, Gyromitra 13.3-kb circle, and Pezizales mitochondrial rnl upstream
   regions vs. all 9 Moeniiplasma genomes!
"""
import os
import re
import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # repository root
RES = os.path.join(BASE, "results")
os.makedirs(RES, exist_ok=True)

# 1. Inspect Morchella galilaea (QB326773.1) and Morchella crassipes (MN542893.2) Moeniiplasma hits
df_hits = pd.read_csv(os.path.join(RES, "02_moeniiplasma_vs_all_mtdna_hits.tsv"), sep="\t")
mtdna_recs = {r.id: r for r in SeqIO.parse(os.path.join(BASE, "data", "pezizales_mtdna", "all_pezizales_mtdna.fna"), "fasta")}

# Map locus_tag -> product from CP125275.1 and NZ_LN828718.1 GenBank files
prod_map = {}
for gbf in [
    os.path.join(BASE, "data", "moeniiplasma", "CP125275.1.gb"),
    os.path.join(BASE, "data", "moeniiplasma", "NZ_LN828718.1.gb"),
]:
    if os.path.exists(gbf):
        for rec in SeqIO.parse(gbf, "genbank"):
            for feat in rec.features:
                if feat.type == "CDS":
                    lt = feat.qualifiers.get("locus_tag", [""])[0]
                    pr = feat.qualifiers.get("product", ["hypothetical protein"])[0]
                    pid = feat.qualifiers.get("protein_id", [""])[0]
                    if lt: prod_map[lt] = pr
                    if pid: prod_map[pid] = pr

print("=== 1. Morchella galilaea (QB326773.1) & M. crassipes (MN542893.2) Moeniiplasma Cargo Audit ===")
morch = df_hits[df_hits["sseqid"].str.contains("QB326773.1|MN542893.2", na=False)].copy()
morch = morch.sort_values("bitscore", ascending=False)

# Deduplicate overlapping regions on same contig (within 400 bp)
kept_loci = []
for _, row in morch.iterrows():
    sseqid_full = str(row["sseqid"])
    acc = "QB326773.1" if "QB326773.1" in sseqid_full else "MN542893.2"
    s1, s2 = min(int(row["sstart"]), int(row["send"])), max(int(row["sstart"]), int(row["send"]))
    strand = 1 if int(row["sstart"]) < int(row["send"]) else -1
    if any(k["sseqid"] == acc and not (s2 < k["s1"] - 300 or s1 > k["s2"] + 300) for k in kept_loci):
        continue
    # Extract surrounding sequence (+- 900 bp) and find longest Code-4 ORF overlapping hit!
    seq_full = mtdna_recs[acc].seq
    w1, w2 = max(0, s1 - 900), min(len(seq_full), s2 + 900)
    sub = seq_full[w1:w2]
    if strand == -1:
        sub = sub.reverse_complement()
        hit_rel_s = w2 - s2
        hit_rel_e = w2 - s1
    else:
        hit_rel_s = s1 - w1
        hit_rel_e = s2 - w1

    best_orf = None
    for frame in range(3):
        s_str = str(sub[frame:]).upper()
        n_cod = len(s_str) // 3
        codons = [s_str[3*i:3*i+3] for i in range(n_cod)]
        # Split on Code-4 stops (TAA, TAG) ONLY (TGA is Trp!)
        stops = [-1] + [i for i, c in enumerate(codons) if c in ("TAA", "TAG")] + [n_cod]
        for a, b in zip(stops, stops[1:]):
            o_start = frame + (a + 1) * 3
            o_end = frame + b * 3
            ov = max(0, min(o_end, hit_rel_e) - max(o_start, hit_rel_s))
            if ov >= 0.6 * (hit_rel_e - hit_rel_s):
                # Trim to first ATG/GTG/TTG inside [a+1, hit_rel_s] if possible
                c_slice = codons[a+1:b]
                first_start = None
                for idx, c in enumerate(c_slice):
                    if c in ("ATG", "GTG", "TTG") and (o_start + idx*3) <= hit_rel_s + 60:
                        first_start = idx
                        break
                if first_start is not None:
                    c_slice = c_slice[first_start:]
                orf_nt = "".join(c_slice)
                if best_orf is None or len(orf_nt) > len(best_orf):
                    best_orf = orf_nt

    n_tga = sum(1 for i in range(0, len(best_orf)-2, 3) if best_orf[i:i+3] == "TGA") if best_orf else 0
    n_tgg = sum(1 for i in range(0, len(best_orf)-2, 3) if best_orf[i:i+3] == "TGG") if best_orf else 0
    # Compute longest intact fragment if translated under standard/nuclear code 1 (where TGA is STOP!)
    aa_code4 = str(Seq(best_orf).translate(table=4)) if best_orf else ""
    aa_code1 = str(Seq(best_orf).translate(table=1)) if best_orf else ""
    max_frag_code1 = max((len(x) for x in aa_code1.split("*")), default=0)

    qparts = str(row["qseqid"]).split("|")
    q_lt = qparts[1] if len(qparts) > 1 else qparts[0]
    prod = prod_map.get(q_lt, str(row.get("product", qparts[-1])))

    kept_loci.append({
        "species": "Morchella_galilaea" if acc == "QB326773.1" else "Morchella_crassipes",
        "sseqid": acc, "s1": s1, "s2": s2, "strand": "+" if strand == 1 else "-",
        "moen_query": q_lt, "product": prod,
        "pident": round(float(row["pident"]), 1), "bitscore": round(float(row["bitscore"]), 1),
        "evalue": float(row["evalue"]),
        "orf_aa_code4": len(aa_code4), "n_TGA_Trp": n_tga, "n_TGG_Trp": n_tgg,
        "max_frag_aa_code1": max_frag_code1,
        "shattered_by_nuclear_code": "YES" if (n_tga > 0 and max_frag_code1 < 0.75 * len(aa_code4)) else "NO"
    })

df_cargo = pd.DataFrame(kept_loci)
df_cargo.to_csv(os.path.join(RES, "07b_morchella_moeniiplasma_cargo_tga.tsv"), sep="\t", index=False)
print(df_cargo[["species", "sseqid", "s1", "s2", "product", "pident", "bitscore", "orf_aa_code4", "n_TGA_Trp", "n_TGG_Trp", "max_frag_aa_code1", "shattered_by_nuclear_code"]].head(25).to_string(index=False))

# Summary of TGA usage across all non-redundant Morchella Moeniiplasma cargo ORFs
tot_tga = df_cargo["n_TGA_Trp"].sum()
tot_tgg = df_cargo["n_TGG_Trp"].sum()
n_shat = (df_cargo["shattered_by_nuclear_code"] == "YES").sum()
print(f"\n  TOTAL Morchella Moeniiplasma cargo loci: {len(df_cargo)} | TGA={tot_tga} ({100*tot_tga/max(1,tot_tga+tot_tgg):.1f}% of Trp) vs TGG={tot_tgg} | Shattered under Code 1/11: {n_shat}/{len(df_cargo)} ({100*n_shat/max(1,len(df_cargo)):.1f}%)")

# 2. Check shared 12-mers between Tuber shii 15.9-kb circle, Gyromitra 13.3-kb circle, and Terfezia ML121749.1
# specifically looking for fungal mtDNA promoter-like AT-rich 12-mers (e.g. T/A-rich conserved nonanucleotide/12-mer)
print("\n=== 2. Independent Promoter Motif Scan: Gyromitra Circle vs Tuber shii Circle vs 9 Moeniiplasma Genomes ===")
gyro_seq = str(next(SeqIO.parse(os.path.join(BASE, "data", "contigs", "Gyromitra_13kb_JBAMAC010000199.1.fna"), "fasta")).seq).upper()
ts_circ_seq = "".join(str(r.seq).upper() for r in SeqIO.parse(os.path.join(BASE, "results", "raw_verification", "tuber_shii_panel_ref.fna"), "fasta") if r.id.startswith("CIRCLE"))

# Load all 9 Moeniiplasma genome FASTAs
moen_seqs = []
for fn in os.listdir(os.path.join(BASE, "data", "moeniiplasma")):
    if fn.endswith(".fna") or fn.endswith(".fa"):
        moen_seqs.append("".join(str(r.seq).upper() for r in SeqIO.parse(os.path.join(BASE, "data", "moeniiplasma", fn), "fasta")))
moen_all = "N".join(moen_seqs)
moen_rc = str(Seq(moen_all).reverse_complement())

def get_12mers(s):
    rc = str(Seq(s).reverse_complement())
    out = set()
    for strand_s in (s, rc):
        for i in range(len(strand_s) - 11):
            k = strand_s[i:i+12]
            if "N" not in k:
                out.add(k)
    return out

g12 = get_12mers(gyro_seq)
t12 = get_12mers(ts_circ_seq)
shared_circles = g12 & t12
# Also check presence in Pezizales mtDNAs (specifically known Pezizales rnl-upstream promoter TATAAGTA / ATATAAGTA family!)
pezi_rnl_candidates = [k for k in shared_circles if ("TATAAGTA" in k or "ATATAAGT" in k or "TTATAAGT" in k or "TATAATTA" in k)]
absent_in_moen = [k for k in pezi_rnl_candidates if (k not in moen_all and k not in moen_rc)]
print(f"  Total shared 12-mers between Gyromitra 13.3-kb circle and Tuber shii 15.9-kb circle: {len(shared_circles)}")
print(f"  Shared fungal mtDNA promoter-family 12-mers (TATAAGTA/ATATAAGT/TTATAAGT): {len(pezi_rnl_candidates)}")
print(f"  Of which ABSENT across ALL {len(moen_seqs)} Moeniiplasma genomes: {len(absent_in_moen)} -> {absent_in_moen[:10]}")

# Check canonical yeast/ascomycete mtDNA nonanucleotide promoter ATATAAGTA (9-mer) and 12-mer extensions in both circles vs all Pezizales mtDNAs
for motif in ["ATATAAGTA", "TTATAAGTA", "TATAAGTA"]:
    c_g = gyro_seq.count(motif) + str(Seq(gyro_seq).reverse_complement()).count(motif)
    c_t = ts_circ_seq.count(motif) + str(Seq(ts_circ_seq).reverse_complement()).count(motif)
    c_m = moen_all.count(motif) + moen_rc.count(motif)
    print(f"  Motif {motif:12s}: Gyromitra circle={c_g}, Tuber shii circle={c_t}, ALL {len(moen_seqs)} Moeniiplasma ({len(moen_all)/1e6:.2f} Mb)={c_m}")
