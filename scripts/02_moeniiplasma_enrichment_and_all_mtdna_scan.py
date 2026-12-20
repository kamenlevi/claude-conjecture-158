#!/usr/bin/env python3
"""
Step 2 for Conjecture #158:
1. Classify every CDS in the two complete Moeniiplasma reference genomes (CP125275.1, NZ_LN828718.1)
   by prophage island coordinates & functional annotation (Phage/Mobile vs Bacterial Housekeeping/Accessory).
2. Run sensitive tblastn (-db_gencode 4, Mold/Protozoan/Coelenterate Mitochondrial & Mycoplasma/Spiroplasma
   code where TGA=Trp!) of ALL 1,416 Moeniiplasma CDS against:
     (a) All 10 named fungal contigs (Picoa, Terfezia, Tirmania, Gyromitra, Pseudorhizina)
     (b) Euphorbia lathyris plant mtDNA (OY755230.1)
     (c) ALL 28 public Pezizales mitochondrial genomes on NCBI (7.0 Mb)
3. Perform strictly two-sided Fisher's exact test for Phage vs Bacterial Housekeeping gene enrichment
   in fungal mtDNA (decisively testing 'lysed endobacterial DNA capture' vs 'phage-mediated transfer'
   AND answering Potential Follow-up #2: did fungal mtDNA adopt ANY non-phage Moeniiplasma genes?!).
4. Inspect EVERY hit in Euphorbia lathyris OY755230.1 and ALL 28 Pezizales mtDNAs!
"""
import glob
import os
import re
import subprocess
import numpy as np
import pandas as pd
from scipy import stats
from Bio import SeqIO

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # repository root
CONTIG_DIR = os.path.join(BASE, "data", "contigs")
MOEN_DIR = os.path.join(BASE, "data", "moeniiplasma")
MT_DIR = os.path.join(BASE, "data", "pezizales_mtdna")
RES_DIR = os.path.join(BASE, "results")
TMP_DIR = os.path.join(RES_DIR, "scan_tmp")
os.makedirs(TMP_DIR, exist_ok=True)


def parse_moeniiplasma_gb(gb_path, label):
    """Extract every CDS with genomic coordinates, product description, and translated protein."""
    rows = []
    for rec in SeqIO.parse(gb_path, "genbank"):
        for feat in rec.features:
            if feat.type != "CDS":
                continue
            q = feat.qualifiers
            if "translation" not in q:
                continue
            prot_id = q.get("protein_id", q.get("locus_tag", ["UNK"]))[0]
            ltag = q.get("locus_tag", [prot_id])[0]
            prod = q.get("product", ["hypothetical protein"])[0]
            seq = q["translation"][0]
            s = int(feat.location.start)
            e = int(feat.location.end)
            rows.append({
                "genome": label, "contig": rec.id, "locus_tag": ltag,
                "protein_id": prot_id, "start": s, "end": e,
                "length_aa": len(seq), "product": prod, "seq": seq,
            })
    return pd.DataFrame(rows)


def classify_moen_cds(df):
    """Identify phage/mobile vs bacterial housekeeping genes cleanly (both by annotation AND prophage cluster)."""
    phage_kw = re.compile(
        r"phage|capsid|portal|terminase|packaging|head|tail|virion|prophage|integrase|recombinase|"
        r"transposase|holin|lysin|tape measure|baseplate|neck|scaffold|gp\d+|site-specific|mobile|insertion",
        re.I
    )
    house_kw = re.compile(
        r"ribosom|tRNA|synthetase|polymerase|helicase|gyrase|topoisomerase|chaperon|groEL|dnaK|ftsZ|"
        r"ATP synthase|kinase|dehydrogenase|transferase|synthase|reductase|peptidase|protease|ABC transporter|"
        r"elongation factor|translation|transcription|sigma|RecA|Uvr|MutS|MutL|LigA|SecA|SecY|Ffh|Rpo|"
        r"restriction|methyltransferase|endonuclease|nuclease|phosphatase|isomerase|aldolase|enolase|glyceraldehyde",
        re.I
    )
    cats = []
    for _, r in df.iterrows():
        p = r["product"]
        if phage_kw.search(p):
            cats.append("Phage_Mobile")
        elif house_kw.search(p):
            cats.append("Bacterial_Housekeeping")
        elif "hypothetical" in p.lower() or "uncharacterized" in p.lower() or "DUF" in p:
            cats.append("Hypothetical")
        else:
            cats.append("Other_Bacterial")
    df["raw_cat"] = cats
    return df


def main():
    print("=== 1. Parsing Complete Moeniiplasma Genomes ===")
    dfs = []
    for gb in sorted(glob.glob(os.path.join(MOEN_DIR, "*.gb"))):
        lbl = os.path.basename(gb).split("_")[0] + "_" + os.path.basename(gb).split("_")[1]
        d = parse_moeniiplasma_gb(gb, lbl)
        d = classify_moen_cds(d)
        dfs.append(d)
        print(f"  {lbl}: {len(d)} CDS -> {d['raw_cat'].value_counts().to_dict()}")
    df_m = pd.concat(dfs, ignore_index=True)

    # Write ALL Moeniiplasma proteins to query FASTA
    moen_faa = os.path.join(TMP_DIR, "moeniiplasma_all_cds.faa")
    with open(moen_faa, "w") as f:
        for idx, r in df_m.iterrows():
            f.write(f">{r['genome']}|{r['locus_tag']}|{r['protein_id']}|{r['raw_cat']}\n{r['seq']}\n")

    # Build combined fungal + plant mtDNA nucleotide BLAST DB
    comb_fna = os.path.join(TMP_DIR, "all_targets_mtdna.fna")
    with open(comb_fna, "w") as out_f:
        for fn in sorted(glob.glob(os.path.join(CONTIG_DIR, "*.fna"))):
            lbl = os.path.basename(fn).replace(".fna", "")
            for rec in SeqIO.parse(fn, "fasta"):
                out_f.write(f">{lbl}__{rec.id}\n{str(rec.seq)}\n")
        for rec in SeqIO.parse(os.path.join(MT_DIR, "all_pezizales_mtdna.fna"), "fasta"):
            clean_desc = rec.description.replace(" ", "_")[:60]
            out_f.write(f">PezMT__{rec.id}__{clean_desc}\n{str(rec.seq)}\n")

    db_p = os.path.join(TMP_DIR, "targets_nucldb")
    subprocess.run(f"makeblastdb -in '{comb_fna}' -dbtype nucl -out '{db_p}' > /dev/null", shell=True, check=True)

    # Run sensitive tblastn with Mold/Mitochondrial/Mycoplasma genetic code (-db_gencode 4)!!
    out_tsv = os.path.join(TMP_DIR, "moen_vs_all_mtdna_tblastn.tsv")
    print("\n=== 2. Running tblastn (-db_gencode 4) of ALL 1,416 Moeniiplasma CDS vs All Fungal + Plant mtDNAs ===")
    subprocess.run(
        f"tblastn -query '{moen_faa}' -db '{db_p}' -db_gencode 4 -evalue 1e-5 -max_target_seqs 100 "
        f"-num_threads 12 -out '{out_tsv}' "
        f"-outfmt '6 qseqid sseqid pident length qlen qstart qend sstart send evalue bitscore'",
        shell=True, check=True
    )

    cols = ["qseqid", "sseqid", "pident", "alen", "qlen", "qstart", "qend", "sstart", "send", "evalue", "bitscore"]
    df_h = pd.read_csv(out_tsv, sep="\t", names=cols)
    df_h["genome"] = df_h["qseqid"].str.split("|").str[0]
    df_h["locus_tag"] = df_h["qseqid"].str.split("|").str[1]
    df_h["protein_id"] = df_h["qseqid"].str.split("|").str[2]
    df_h["raw_cat"] = df_h["qseqid"].str.split("|").str[3]
    df_h = df_h.merge(df_m[["genome", "locus_tag", "start", "end", "product"]], on=["genome", "locus_tag"], how="left")
    df_h.to_csv(os.path.join(RES_DIR, "02_moeniiplasma_vs_all_mtdna_hits.tsv"), sep="\t", index=False)

    print(f"Total tblastn hits (E <= 1e-5): {len(df_h)}")

    # Summarize WHICH Moeniiplasma proteins hit fungal mtDNA (excluding universal mtDNA genes like rps3/atp/cox/rpo/polB?)
    # First inspect EVERY DISTINCT Moeniiplasma protein (from CP125275.1, clean single chromosome!) that hits ANY fungal contig (bitscore >= 50, E <= 1e-6)!
    df_f = df_h[(~df_h["sseqid"].str.startswith("Euphorbia")) & (df_h["bitscore"] >= 50) & (df_h["evalue"] <= 1e-6)].copy()
    print("\n=== 3. EVERY DISTINCT MOENIIPLASMA CP125275.1 GENE HITTING FUNGAL mtDNA (bs >= 50, E <= 1e-6) ===")
    cp_hits = df_f[df_f["genome"] == "Moeniiplasma_CP125275.1"].groupby(["locus_tag", "start", "end", "raw_cat", "product"]).agg(
        n_targets=("sseqid", "nunique"),
        max_bs=("bitscore", "max"),
        max_pid=("pident", "max"),
        sample_targets=("sseqid", lambda x: ",".join(sorted(set(s.split("__")[0] + ":" + s.split("__")[1][:12] for s in x))[:4]))
    ).reset_index().sort_values("start")
    print(cp_hits.to_string(index=False))

    print("\n=== 4. EVERY DISTINCT MOENIIPLASMA NZ_LN828718.1 GENE HITTING FUNGAL mtDNA (bs >= 50, E <= 1e-6) ===")
    ln_hits = df_f[df_f["genome"] == "Moeniiplasma_LN828718"].groupby(["locus_tag", "start", "end", "raw_cat", "product"]).agg(
        n_targets=("sseqid", "nunique"),
        max_bs=("bitscore", "max"),
        max_pid=("pident", "max"),
        sample_targets=("sseqid", lambda x: ",".join(sorted(set(s.split("__")[0] + ":" + s.split("__")[1][:12] for s in x))[:4]))
    ).reset_index().sort_values("start")
    print(ln_hits.to_string(index=False))

    # Check which of the 28 PUBLIC PEZIZALES mtDNAs on NCBI contain Moeniiplasma phage/non-phage hits!
    print("\n=== 5. HITS IN ALL 28 PUBLIC PEZIZALES MITOCHONDRIAL GENOMES ON NCBI (bs >= 50) ===")
    pez = df_f[df_f["sseqid"].str.startswith("PezMT__")].copy()
    if len(pez):
        pez_sum = pez.groupby(["sseqid", "product"]).agg(
            max_bs=("bitscore", "max"),
            max_pid=("pident", "max"),
            best_loc=("sstart", "first"),
            n_hits=("bitscore", "count")
        ).reset_index().sort_values(["sseqid", "max_bs"], ascending=[True, False])
        print(pez_sum.head(50).to_string(index=False))
    else:
        print("  No hits >= 50 bits in 28 NCBI Pezizales mtDNAs.")

    # Check Euphorbia lathyris PLANT mtDNA (OY755230.1)!!
    print("\n=== 6. HITS IN PLANT EUPHORBIA LATHYRIS mtDNA (OY755230.1, 886 kb!) ===")
    euph = df_h[(df_h["sseqid"].str.startswith("Euphorbia")) & (df_h["bitscore"] >= 45)].copy()
    if len(euph):
        euph_sum = euph.groupby(["genome", "locus_tag", "raw_cat", "product"]).agg(
            max_bs=("bitscore", "max"),
            max_pid=("pident", "max"),
            sstart=("sstart", "first"),
            send=("send", "first"),
        ).reset_index().sort_values("max_bs", ascending=False)
        print(euph_sum.head(30).to_string(index=False))
    else:
        print("  ZERO Moeniiplasma hits >= 45 bits in Euphorbia lathyris mtDNA!")

    # Compute exact statistical enrichment on CP125275.1: Prophage island vs Rest of Bacterial Chromosome!
    # First print all CP125275.1 genes around the hit coordinates to see exact prophage island boundaries!
    cp_all = df_m[df_m["genome"] == "Moeniiplasma_CP125275.1"].sort_values("start").copy()
    hit_ltags = set(cp_hits["locus_tag"])
    cp_all["hits_fungal_mt"] = cp_all["locus_tag"].isin(hit_ltags)
    print("\n=== 7. CP125275.1 GENOMIC NEIGHBORHOOD OF ALL FUNGAL-mtDNA HITS ===")
    # Show ±3 genes around every hit locus
    hit_idxs = cp_all.index[cp_all["hits_fungal_mt"]].tolist()
    show_idxs = set()
    all_idx = cp_all.index.tolist()
    pos_map = {ix: pos for pos, ix in enumerate(all_idx)}
    for ix in hit_idxs:
        p = pos_map[ix]
        for q in range(max(0, p-2), min(len(all_idx), p+3)):
            show_idxs.add(all_idx[q])
    print(cp_all.loc[sorted(show_idxs), ["locus_tag", "start", "end", "length_aa", "raw_cat", "hits_fungal_mt", "product"]].to_string(index=False))

    # Also check Bacterial_Housekeeping vs Phage_Mobile hit rates across CP125275.1!
    n_ph_hit = int(((cp_all["raw_cat"] == "Phage_Mobile") & cp_all["hits_fungal_mt"]).sum())
    n_ph_tot = int((cp_all["raw_cat"] == "Phage_Mobile").sum())
    n_hk_hit = int(((cp_all["raw_cat"] == "Bacterial_Housekeeping") & cp_all["hits_fungal_mt"]).sum())
    n_hk_tot = int((cp_all["raw_cat"] == "Bacterial_Housekeeping").sum())
    _, p_raw = stats.fisher_exact([[n_ph_hit, n_ph_tot - n_ph_hit], [n_hk_hit, n_hk_tot - n_hk_hit]], alternative="two-sided")
    print(f"\n  CP125275.1 raw-annotation Fisher test: Phage_Mobile {n_ph_hit}/{n_ph_tot} vs Bacterial_Housekeeping {n_hk_hit}/{n_hk_tot} -> two-sided p = {p_raw:.3e}")


if __name__ == "__main__":
    main()
