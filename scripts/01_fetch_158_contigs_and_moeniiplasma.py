#!/usr/bin/env python3
"""
Step 1 for Conjecture #158:
1. Download all cited fungal mtDNA/element contigs + Euphorbia lathyris plant mtDNA (OY755230.1).
2. Download Moeniiplasma reference genomes & proteomes (CP125275.1, NZ_LN828718.1, plus all NCBI Moeniiplasma).
3. Query & download ALL public Pezizales mitochondrial genomes from NCBI nuccore.
4. Query ENA for direct HTTPS FASTQ URLs for Morchella (PRJNA635772), Tirmania (SRR8529726/27),
   Terfezia stranded RNA (SRR4051876), and Tuber shii (SRR41478670/72/57).
5. Download solved phage head cryo-EM/X-ray structures (6QYD, 1FOU, 7JQ6, 5HD9).
"""
import io
import os
import time
import zipfile
import requests
import pandas as pd

BASE = "/Users/kamen/.gemini/antigravity/scratch/conjecture-158"
CONTIG_DIR = os.path.join(BASE, "data", "contigs")
MOEN_DIR = os.path.join(BASE, "data", "moeniiplasma")
MT_DIR = os.path.join(BASE, "data", "pezizales_mtdna")
PDB_DIR = os.path.join(BASE, "data", "pdb")
RES_DIR = os.path.join(BASE, "results")
for d in (CONTIG_DIR, MOEN_DIR, MT_DIR, PDB_DIR, RES_DIR):
    os.makedirs(d, exist_ok=True)

S = requests.Session()
S.headers.update({"User-Agent": "Conjecture158Audit/1.0 (kamenlevi@gmail.com)"})

NAMED_NUCCORE = [
    ("Picoa_ctg003",       "JBISWP010000003.1", "Picoa sp."),
    ("Picoa_ctg010",       "JBISWP010000010.1", "Picoa sp."),
    ("Picoa_ctg1218",      "JBISWP010001218.1", "Picoa sp."),
    ("Picoa_ctg3575",      "JBISWP010003575.1", "Picoa sp."),
    ("Terfezia_ML121749",  "ML121749.1",        "Terfezia boudieri"),
    ("Terfezia_ML122005",  "ML122005.1",        "Terfezia boudieri"),
    ("Terfezia_ML121986",  "ML121986.1",        "Terfezia boudieri"),
    ("Tirmania_WHUY373",   "WHUY01000373.1",    "Tirmania nivea"),
    ("Gyromitra_13kb",     "JBAMAC010000199.1", "Gyromitra sp."),
    ("Pseudorhizina_634",  "JBAMAG010000634.1", "Pseudorhizina sp."),
    ("Euphorbia_plant_mt", "OY755230.1",        "Euphorbia lathyris (plant)"),
]

MOEN_REFS = [
    ("Moeniiplasma_CP125275", "CP125275.1"),
    ("Moeniiplasma_LN828718", "NZ_LN828718.1"),
]


def efetch_nuccore(acc, rettype="fasta"):
    url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
    for i in range(4):
        r = S.get(url, params={"db": "nuccore", "id": acc, "rettype": rettype, "retmode": "text"}, timeout=60)
        if r.status_code == 200 and len(r.text) > 100:
            return r.text
        time.sleep(1.5 * (i + 1))
    return ""


def main():
    print("=== 1. Downloading Cited Fungal Contigs & Plant mtDNA (OY755230.1) ===")
    contig_meta = []
    for label, acc, sp in NAMED_NUCCORE:
        fa_p = os.path.join(CONTIG_DIR, f"{label}_{acc}.fna")
        gb_p = os.path.join(CONTIG_DIR, f"{label}_{acc}.gb")
        if not (os.path.exists(fa_p) and os.path.getsize(fa_p) > 200):
            txt = efetch_nuccore(acc, "fasta")
            open(fa_p, "w").write(txt)
            time.sleep(0.35)
        if not (os.path.exists(gb_p) and os.path.getsize(gb_p) > 200):
            txt_gb = efetch_nuccore(acc, "gbwithparts")
            open(gb_p, "w").write(txt_gb)
            time.sleep(0.35)
        seq = "".join(l.strip() for l in open(fa_p) if not l.startswith(">"))
        gc = 100.0 * (seq.upper().count("G") + seq.upper().count("C")) / max(1, len(seq))
        print(f"  {label:20s} ({acc:18s}) | {sp:26s} | len={len(seq):>9,d} bp | GC={gc:5.2f}%")
        contig_meta.append({"label": label, "accession": acc, "species": sp, "length_bp": len(seq), "gc_pct": round(gc, 2)})
    pd.DataFrame(contig_meta).to_csv(os.path.join(RES_DIR, "01_named_contigs.tsv"), sep="\t", index=False)

    print("\n=== 2. Downloading Moeniiplasma Genomes & GenBank Annotations ===")
    for label, acc in MOEN_REFS:
        fa_p = os.path.join(MOEN_DIR, f"{label}_{acc}.fna")
        gb_p = os.path.join(MOEN_DIR, f"{label}_{acc}.gb")
        faa_p = os.path.join(MOEN_DIR, f"{label}_{acc}.faa")
        if not (os.path.exists(fa_p) and os.path.getsize(fa_p) > 200):
            open(fa_p, "w").write(efetch_nuccore(acc, "fasta"))
            time.sleep(0.35)
        if not (os.path.exists(gb_p) and os.path.getsize(gb_p) > 200):
            open(gb_p, "w").write(efetch_nuccore(acc, "gbwithparts"))
            time.sleep(0.35)
        if not (os.path.exists(faa_p) and os.path.getsize(faa_p) > 200):
            open(faa_p, "w").write(efetch_nuccore(acc, "fasta_cds_aa"))
            time.sleep(0.35)
        n_prot = open(faa_p).read().count(">")
        seq = "".join(l.strip() for l in open(fa_p) if not l.startswith(">"))
        gc = 100.0 * (seq.upper().count("G") + seq.upper().count("C")) / max(1, len(seq))
        print(f"  {label:24s} ({acc:15s}) | len={len(seq):>9,d} bp | GC={gc:5.2f}% | CDS={n_prot}")

    # Also query NCBI Datasets for ALL Moeniiplasma / Candidatus Moeniiplasma genomes!
    print("\n=== 2b. Querying ALL Moeniiplasma / Mollicutes-related Endobacteria Genomes on NCBI ===")
    for tax in ["1837364", "Moeniiplasma"]:
        r = S.get(f"https://api.ncbi.nlm.nih.gov/datasets/v2/genome/taxon/{tax}/dataset_report", params={"page_size": 100}, timeout=30)
        if r.status_code == 200:
            reps = r.json().get("reports", [])
            print(f"  NCBI Datasets taxon={tax}: {len(reps)} assemblies")
            rows = []
            for rep in reps:
                acc = rep.get("accession", "")
                org = rep.get("organism", {}).get("organism_name", "")
                l = rep.get("assembly_stats", {}).get("total_sequence_length", 0)
                n_pc = rep.get("annotation_info", {}).get("stats", {}).get("gene_counts", {}).get("protein_coding", 0)
                rows.append({"accession": acc, "organism": org, "length_bp": l, "protein_coding": n_pc})
            if rows:
                dfm = pd.DataFrame(rows)
                dfm.to_csv(os.path.join(RES_DIR, "01_ncbi_moeniiplasma_genomes.tsv"), sep="\t", index=False)
                print(dfm.head(20).to_string(index=False))
                break

    print("\n=== 3. Querying ALL Public Pezizales Mitochondrial Genomes on NCBI Nuccore ===")
    es = S.get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi", params={
        "db": "nuccore",
        "term": "Pezizales[Organism] AND mitochondrion[Filter] AND 20000:2000000[SLEN]",
        "retmax": 250,
        "retmode": "json",
    }, timeout=30).json()
    ids = es.get("esearchresult", {}).get("idlist", [])
    print(f"  Found {len(ids)} Pezizales mitochondrial sequences (20 kb – 2 Mb) on NCBI!")
    if ids:
        # Fetch summaries in batch
        sum_r = S.get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi", params={
            "db": "nuccore", "id": ",".join(ids[:200]), "retmode": "json"
        }, timeout=45).json()
        mt_rows = []
        res_obj = sum_r.get("result", {})
        for uid in ids[:200]:
            it = res_obj.get(uid, {})
            if not it: continue
            mt_rows.append({
                "uid": uid, "accession": it.get("accessionversion", ""),
                "title": it.get("title", ""), "organism": it.get("organism", ""),
                "slen": it.get("slen", 0),
            })
        df_mt = pd.DataFrame(mt_rows).sort_values("slen", ascending=False)
        df_mt.to_csv(os.path.join(RES_DIR, "01_pezizales_mtdna_catalog.tsv"), sep="\t", index=False)
        print(f"  Top 20 Pezizales mtDNAs (largest up to {df_mt['slen'].max():,} bp):")
        print(df_mt[["accession", "organism", "slen"]].head(20).to_string(index=False))

        # Download ALL Pezizales mtDNA FASTAs in batches of 40!
        all_mt_fa = os.path.join(MT_DIR, "all_pezizales_mtdna.fna")
        if not (os.path.exists(all_mt_fa) and os.path.getsize(all_mt_fa) > 1_000_000):
            with open(all_mt_fa, "w") as out_f:
                for start in range(0, len(ids[:200]), 40):
                    batch = ",".join(ids[start:start+40])
                    txt = efetch_nuccore(batch, "fasta")
                    out_f.write(txt)
                    time.sleep(0.4)
            print(f"  Downloaded {all_mt_fa} ({os.path.getsize(all_mt_fa)//1024:,d} KB)")

    print("\n=== 4. Querying ENA for Key Long-Read & RNA-seq Runs ===")
    srrs = [
        "SRR11908113", "SRR11908123",  # Morchella PRJNA635772
        "SRR8529726", "SRR8529727",    # Tirmania nivea PacBio
        "SRR4051876", "SRR3928116",    # Terfezia boudieri stranded RNA + DNA
        "SRR41478670", "SRR41478672", "SRR41478657",  # Tuber shii Nanopore + Illumina + RNA
        "SRR25428682",                 # Gyromitra false morel
        "SRR31099112",                 # Picoa
    ]
    q = " OR ".join(f'run_accession="{x}"' for x in srrs) + ' OR study_accession="PRJNA635772"'
    r = S.get("https://www.ebi.ac.uk/ena/portal/api/search", params={
        "result": "read_run", "query": q,
        "fields": "run_accession,study_accession,scientific_name,sample_alias,library_strategy,instrument_platform,read_count,base_count,fastq_ftp,fastq_bytes",
        "format": "json", "limit": 100
    }, timeout=30)
    if r.status_code == 200 and r.text.strip():
        df_ena = pd.DataFrame(r.json()).drop_duplicates(subset=["run_accession"])
        df_ena.to_csv(os.path.join(RES_DIR, "01_ena_key_runs.tsv"), sep="\t", index=False)
        print(df_ena[["run_accession", "study_accession", "scientific_name", "library_strategy", "instrument_platform", "base_count"]].head(25).to_string(index=False))

    print("\n=== 5. Downloading Solved Phage Head Structures (6QYD, 1FOU, 7JQ6, 5HD9) ===")
    for pdb in ["6QYD", "1FOU", "7JQ6", "5HD9"]:
        p = os.path.join(PDB_DIR, f"{pdb}.cif")
        if not (os.path.exists(p) and os.path.getsize(p) > 5000):
            rr = S.get(f"https://files.rcsb.org/download/{pdb}.cif", timeout=45)
            if rr.status_code == 200:
                open(p, "wb").write(rr.content)
                print(f"  Downloaded {pdb}.cif ({len(rr.content)//1024} KB)")

    print("\nDONE Step 1 for Conjecture #158!")


if __name__ == "__main__":
    main()
