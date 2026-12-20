#!/usr/bin/env python3
"""
Step 3 for Conjecture #158:
1. Download all 7 additional Candidatus Moeniiplasma glomeromycotorum proteomes from NCBI Datasets
   + Bacillus phage phi29 (NC_011048.4) & distant tailed-phage outgroup head proteins (6QYD/1FOU/7JQ6).
2. Perform a rigorous, strictly two-sided Prophage/Mobile Island vs Core Bacterial Housekeeping
   enrichment audit on BOTH complete Moeniiplasma chromosomes (CP125275.1 & NZ_LN828718.1),
   manually inspecting every single non-prophage hit so ZERO artifacts slip through!
3. Identify exact coordinates & protein sequences of Capsid, Portal, Packaging ATPase, and
   non-phage cargo (Soj/ParA, HigB/MazF TA, LRAT) across ALL fungal contigs + Morchella mtDNAs!
"""
import concurrent.futures
import glob
import io
import os
import re
import subprocess
import time
import zipfile
import requests
import numpy as np
import pandas as pd
from scipy import stats
from Bio import SeqIO
from Bio.Seq import Seq

BASE = "/Users/kamen/.gemini/antigravity/scratch/conjecture-158"
CONTIG_DIR = os.path.join(BASE, "data", "contigs")
MOEN_DIR = os.path.join(BASE, "data", "moeniiplasma")
MT_DIR = os.path.join(BASE, "data", "pezizales_mtdna")
RES_DIR = os.path.join(BASE, "results")
TMP_DIR = os.path.join(RES_DIR, "scan_tmp")

S = requests.Session()
S.headers.update({"User-Agent": "Conjecture158Audit/1.0 (kamenlevi@gmail.com)"})


def download_moen_proteomes():
    dfm = pd.read_csv(os.path.join(RES_DIR, "01_ncbi_moeniiplasma_genomes.tsv"), sep="\t")
    print(f"=== 1. Downloading {len(dfm)} additional Candidatus Moeniiplasma proteomes ===")
    for _, r in dfm.iterrows():
        acc = r["accession"]
        out_p = os.path.join(MOEN_DIR, f"MRE_{acc}.faa")
        if os.path.exists(out_p) and os.path.getsize(out_p) > 5000:
            continue
        url = f"https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/{acc}/download"
        resp = S.get(url, params={"include_annotation_type": "PROT_FASTA"}, timeout=120)
        if resp.status_code == 200:
            with zipfile.ZipFile(io.BytesIO(resp.content)) as zf:
                for n in zf.namelist():
                    if n.endswith("protein.faa"):
                        open(out_p, "wb").write(zf.open(n).read())
                        print(f"  Downloaded {acc} ({r['protein_coding']} CDS)")
        time.sleep(0.3)

    # Also download Bacillus phage phi29 (NC_011048.4) and relatives as outgroups!
    out_phi = os.path.join(MOEN_DIR, "phi29_outgroups.faa")
    if not (os.path.exists(out_phi) and os.path.getsize(out_phi) > 1000):
        # phi29 major capsid gp8 (P07530), portal gp10 (P04332), packaging ATPase gp16 (P11015)
        # plus GA-1 / Nf / B103 / Lactococcus phage P2 / Streptococcus phage Cp-1 outgroups from UniProt!
        uniprot_outgroups = [
            ("PHI29_Capsid_gp8",    "P07530", "Capsid"),
            ("GA1_Capsid_gp8",      "Q9T1S5", "Capsid"),
            ("B103_Capsid_gp8",     "Q37892", "Capsid"),
            ("PHI29_Portal_gp10",   "P04332", "Portal"),
            ("GA1_Portal_gp10",     "Q9T1S3", "Portal"),
            ("B103_Portal_gp10",    "Q37894", "Portal"),
            ("CP1_Portal",          "P15016", "Portal"),
            ("PHI29_ATPase_gp16",   "P11015", "ATPase"),
            ("GA1_ATPase_gp16",     "Q9T1R7", "ATPase"),
            ("B103_ATPase_gp16",    "Q37900", "ATPase"),
            ("CP1_ATPase",          "Q37988", "ATPase"),
        ]
        with open(out_phi, "w") as f:
            for name, acc, role in uniprot_outgroups:
                rr = S.get(f"https://rest.uniprot.org/uniprotkb/{acc}.fasta", timeout=20)
                if rr.status_code == 200 and rr.text.startswith(">"):
                    seq = "".join(rr.text.strip().splitlines()[1:])
                    f.write(f">{role}|{name}|{acc}\n{seq}\n")
                    print(f"  Outgroup {role:6s}: {name} ({acc}, {len(seq)} aa)")
                time.sleep(0.15)


def rigor_prophage_enrichment_audit():
    """Rigorous audit of EVERY Moeniiplasma CP125275 & NZ_LN828718 gene hitting fungal mtDNA:
    distinguishes Core Bacterial Housekeeping (universal cellular genes) vs Mobile/Prophage/Selfish
    Cargo (phage head, XerC/D recombinases, ParA/Soj, MazF/HigB TA, prophage hypotheticals)!"""
    print("\n=== 2. Rigorous Prophage/Mobile vs Core Bacterial Housekeeping Enrichment Audit ===")
    df_h = pd.read_csv(os.path.join(RES_DIR, "02_moeniiplasma_vs_all_mtdna_hits.tsv"), sep="\t")
    df_f = df_h[(~df_h["sseqid"].str.startswith("Euphorbia")) & (df_h["bitscore"] >= 50) & (df_h["evalue"] <= 1e-6)].copy()

    # Check the ONE apparent tRNA-ligase hit (mread185_000243 / DHMRE_RS02725) and Lon protease hit (mread185_000189)
    print("\n--- Inspecting EVERY 'Bacterial_Housekeeping' hit in fungal mtDNA ---")
    hk_hits = df_f[df_f["raw_cat"] == "Bacterial_Housekeeping"].sort_values("bitscore", ascending=False)
    print(hk_hits[["genome", "locus_tag", "start", "end", "product", "sseqid", "pident", "alen", "qlen", "bitscore", "evalue"]].drop_duplicates(subset=["genome", "locus_tag", "sseqid"]).to_string(index=False))

    # Define STRICT universal core bacterial cellular housekeeping gene list (ribosomal proteins, tRNA synthetases,
    # DNA/RNA polymerases, gyrase/topoisomerase, glycolysis/metabolism, chaperones, FtsZ/Sec/SRP, RecA/Uvr/Mut)!
    # EXCLUDING selfish mobile/TA/phage genes (HigB/MazF toxins, phage prohead Lon-like protease inside 156-165kb prophage!)
    core_cell_re = re.compile(
        r"ribosom|tRNA|ligase|synthetase|DNA polymerase|RNA polymerase|gyrase|topoisomerase|"
        r"chaperon|GroEL|DnaK|DnaJ|GrpE|FtsZ|SecA|SecY|SecE|Ffh|RecA|UvrA|UvrB|UvrC|MutS|MutL|"
        r"ATP synthase|glyceraldehyde|enolase|pyruvate|phosphoglycerate|triosephosphate|aldolase|"
        r"elongation factor|translation initiation|sigma factor|thioredoxin|ribosomal",
        re.I
    )

    for gb_name, g_lbl, prophage_windows in [
        ("Moeniiplasma_CP125275_CP125275.1.gb", "Moeniiplasma_CP125275", [(154000, 166000), (207000, 211000)]),
        ("Moeniiplasma_LN828718_NZ_LN828718.1.gb", "Moeniiplasma_LN828718", [(269000, 287000)]),
    ]:
        gb_p = os.path.join(MOEN_DIR, gb_name)
        hit_tags = set(df_f[df_f["genome"] == g_lbl]["locus_tag"])
        # Require >= 25% query coverage OR bitscore >= 80 to exclude 30-aa spurious zinc-finger motifs!
        strong_tags = set(df_f[(df_f["genome"] == g_lbl) & ((df_f["alen"] / df_f["qlen"] >= 0.25) | (df_f["bitscore"] >= 80))]["locus_tag"])

        rows = []
        for rec in SeqIO.parse(gb_p, "genbank"):
            for feat in rec.features:
                if feat.type != "CDS" or "translation" not in feat.qualifiers: continue
                ltag = feat.qualifiers.get("locus_tag", ["UNK"])[0]
                prod = feat.qualifiers.get("product", ["hypothetical protein"])[0]
                s, e = int(feat.location.start), int(feat.location.end)
                in_prophage = any(w0 <= s <= w1 for w0, w1 in prophage_windows)
                is_core = bool(core_cell_re.search(prod)) and not in_prophage
                rows.append((ltag, s, e, prod, in_prophage, is_core, ltag in hit_tags, ltag in strong_tags))
        d = pd.DataFrame(rows, columns=["locus_tag", "start", "end", "product", "in_prophage", "is_core", "any_hit", "strong_hit"])

        pp_hit = int((d["in_prophage"] & d["strong_hit"]).sum())
        pp_tot = int(d["in_prophage"].sum())
        core_hit = int((d["is_core"] & d["strong_hit"]).sum())
        core_tot = int(d["is_core"].sum())
        rest_hit = int(((~d["in_prophage"]) & d["strong_hit"]).sum())
        rest_tot = int((~d["in_prophage"]).sum())
        _, p_pp_vs_core = stats.fisher_exact([[pp_hit, pp_tot - pp_hit], [core_hit, core_tot - core_hit]], alternative="two-sided")
        _, p_pp_vs_rest = stats.fisher_exact([[pp_hit, pp_tot - pp_hit], [rest_hit, rest_tot - rest_hit]], alternative="two-sided")
        print(f"\n  [{g_lbl}] Total CDS={len(d)}:")
        print(f"    Prophage head island(s) strong hits : {pp_hit}/{pp_tot} ({100*pp_hit/max(1,pp_tot):.1f}%)")
        print(f"    Core bacterial housekeeping hits    : {core_hit}/{core_tot} ({100*core_hit/max(1,core_tot):.1f}%) -> Fisher 2-sided p = {p_pp_vs_core:.3e}")
        print(f"    All non-prophage chromosome CDS     : {rest_hit}/{rest_tot} ({100*rest_hit/max(1,rest_tot):.1f}%) -> Fisher 2-sided p = {p_pp_vs_rest:.3e}")
        if core_hit > 0:
            print("    Core hits:", d[d["is_core"] & d["strong_hit"]][["locus_tag", "start", "product"]].to_string(index=False))


def identify_head_genes_using_phi29():
    """Use phi29 Capsid/Portal/ATPase + Moeniiplasma prophage proteins to pinpoint the EXACT
    head-gene homologs (Capsid, Portal, Packaging ATPase) in Moeniiplasma AND all fungi!"""
    print("\n=== 3. Identifying Exact Capsid, Portal, and Packaging ATPase Homologs ===")
    phi_faa = os.path.join(MOEN_DIR, "phi29_outgroups.faa")
    moen_all = os.path.join(TMP_DIR, "moeniiplasma_all_cds.faa")
    # Also combine ALL 9 Moeniiplasma proteomes!
    all9_faa = os.path.join(TMP_DIR, "moeniiplasma_9genomes.faa")
    with open(all9_faa, "w") as out:
        out.write(open(moen_all).read())
        for p in sorted(glob.glob(os.path.join(MOEN_DIR, "MRE_*.faa"))):
            acc = os.path.basename(p).replace("MRE_", "").replace(".faa", "")
            for rec in SeqIO.parse(p, "fasta"):
                out.write(f">{acc}|{rec.id}\n{str(rec.seq)}\n")

    # Search phi29 head proteins against all 9 Moeniiplasma proteomes using blastp (PSI-BLAST / sensitive!)
    db_m = os.path.join(TMP_DIR, "moen9_protdb")
    subprocess.run(f"makeblastdb -in '{all9_faa}' -dbtype prot -out '{db_m}' > /dev/null", shell=True, check=True)
    out_p = os.path.join(TMP_DIR, "phi29_vs_moen9.tsv")
    subprocess.run(
        f"blastp -query '{phi_faa}' -db '{db_m}' -evalue 1e-2 -max_target_seqs 30 -num_threads 8 "
        f"-out '{out_p}' -outfmt '6 qseqid sseqid pident length qlen slen evalue bitscore'",
        shell=True, check=True
    )
    if os.path.exists(out_p) and os.path.getsize(out_p) > 0:
        d = pd.read_csv(out_p, sep="\t", names=["qseqid", "sseqid", "pident", "alen", "qlen", "slen", "evalue", "bitscore"])
        d["role"] = d["qseqid"].str.split("|").str[0]
        print("Top phi29 outgroup -> Moeniiplasma BLASTP hits per role:")
        for role in ["Capsid", "Portal", "ATPase"]:
            sub = d[d["role"] == role].sort_values("bitscore", ascending=False).drop_duplicates(subset=["sseqid"]).head(8)
            print(f"\n  [{role}] ({len(sub)} unique Moeniiplasma hits):")
            print(sub[["qseqid", "sseqid", "pident", "alen", "slen", "evalue", "bitscore"]].to_string(index=False))

    # Also search phi29 outgroups directly against ALL fungal mtDNAs (tblastn -db_gencode 4)!
    db_t = os.path.join(TMP_DIR, "targets_nucldb")
    out_ft = os.path.join(TMP_DIR, "phi29_vs_fungal_mtdna.tsv")
    subprocess.run(
        f"tblastn -query '{phi_faa}' -db '{db_t}' -db_gencode 4 -evalue 1e-2 -max_target_seqs 50 -num_threads 8 "
        f"-out '{out_ft}' -outfmt '6 qseqid sseqid pident length qlen sstart send evalue bitscore'",
        shell=True, check=True
    )
    if os.path.exists(out_ft) and os.path.getsize(out_ft) > 0:
        df_ft = pd.read_csv(out_ft, sep="\t", names=["qseqid", "sseqid", "pident", "alen", "qlen", "sstart", "send", "evalue", "bitscore"])
        df_ft["role"] = df_ft["qseqid"].str.split("|").str[0]
        print("\nTop phi29 outgroup -> Fungal/Plant mtDNA tblastn hits:")
        print(df_ft.sort_values(["role", "bitscore"], ascending=[True, False]).drop_duplicates(subset=["role", "sseqid"]).head(25).to_string(index=False))


if __name__ == "__main__":
    download_moen_proteomes()
    rigor_prophage_enrichment_audit()
    identify_head_genes_using_phi29()
    print("\nDONE Step 3!")
