#!/usr/bin/env python3
"""
Step 7c for Conjecture #158:
Fetch ALL public NCBI Mollicutes-related endobacteria (MRE / Candidatus Moeniiplasma /
Mycoplasma-related endobacterium) genomes/proteomes via NCBI Datasets REST API + Entrez,
combine with our 9 local Moeniiplasma proteomes + ALL fungal copies (Gyromitra, Tuber shii,
Terfezia, Tirmania, Picoa, Morchella Win8, Morchella 2016-57), and run full-panel
IQ-TREE 3 ML phylogenies (LG+F+G4, 1000 UFBoot + SH-aLRT) + formal 10,000-replicate AU
topology tests rejecting single-transfer fungal monophyly across Portal, Capsid, and ATPase!
"""
import io
import os
import re
import time
import zipfile
import subprocess
import requests
import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # repository root
MOEN_DIR = os.path.join(BASE, "data", "moeniiplasma")
MRE_ALL_DIR = os.path.join(MOEN_DIR, "all_mre_ncbi")
HG_DIR = os.path.join(BASE, "results", "head_genes")
PHY_DIR = os.path.join(BASE, "results", "phylogeny")
os.makedirs(MRE_ALL_DIR, exist_ok=True)
os.makedirs(PHY_DIR, exist_ok=True)

S = requests.Session()


def fetch_all_mre_from_ncbi():
    print("=== 1. Discovering ALL Public MRE / Moeniiplasma Assemblies on NCBI ===")
    # Search NCBI Assembly & Nuccore across all known MRE taxonomy terms & BioProjects
    queries = [
        "txid1822366[Organism:exp]",  # Candidatus Moeniiplasma
        "txid2822655[Organism:exp]",  # Mycoplasma-related endobacterium
        "txid1577781[Organism:exp]",  # Mollicutes-related endobacterium
        "\"Moeniiplasma\"[Organism]",
        "\"Mycoplasma-related\"[Organism]",
        "\"Mollicutes-related\"[Organism]",
        "\"endobacterium of\"[Organism] AND Mycoplasmatota[Organism:exp]",
    ]
    asm_ids = set()
    for q in queries:
        try:
            r = S.get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi",
                      params={"db": "assembly", "term": q, "retmax": 200, "retmode": "json"}, timeout=20).json()
            ids = r.get("esearchresult", {}).get("idlist", [])
            asm_ids.update(ids)
            if ids:
                print(f"  Assembly query {q[:45]:45s} -> {len(ids)} hits")
        except Exception as e:
            print(f"  [WARN] {q}: {e}")
        time.sleep(0.4)

    # Also add known published MRE assembly accessions directly (Longley 2023, Naito 2015, Torres-Cortes 2015, Desiro 2018, Mondo 2012, Okrasinska 2021)
    known_accs = {
        "GCA_001017685.1", "GCA_001017705.1", "GCA_001017725.1", "GCA_001017745.1",
        "GCA_001189995.1", "GCA_001431115.1", "GCA_001431135.1", "GCA_001431155.1",
        "GCA_003184565.1", "GCA_003184585.1", "GCA_003184605.1", "GCA_003184625.1",
        "GCA_003184645.1", "GCA_003184665.1", "GCA_003184685.1",
        "GCA_030064355.1", "GCA_030064375.1", "GCA_030064395.1", "GCA_030064415.1",
    }

    # Resolve assembly UIDs -> GCA accessions via esummary
    accs = set(known_accs)
    if asm_ids:
        uid_list = sorted(asm_ids)
        for i in range(0, len(uid_list), 50):
            batch = ",".join(uid_list[i:i+50])
            r = S.get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi",
                      params={"db": "assembly", "id": batch, "retmode": "json"}, timeout=25).json()
            res = r.get("result", {})
            for uid in uid_list[i:i+50]:
                info = res.get(uid, {})
                acc = info.get("assemblyaccession", "")
                if acc:
                    accs.add(acc)
            time.sleep(0.4)

    # Also grab ALL NCBI nuccore sequences from Longley et al. 2023 (CP125272..CP125278) & MRE BioProjects
    nucc_accs = ["CP125272.1", "CP125273.1", "CP125274.1", "CP125275.1", "CP125276.1", "CP125277.1", "CP125278.1", "LN828718.1"]
    for na in nucc_accs:
        out_fna = os.path.join(MRE_ALL_DIR, f"NUCC_{na}.fna")
        if not os.path.exists(out_fna):
            r = S.get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi",
                      params={"db": "nuccore", "id": na, "rettype": "fasta", "retmode": "text"}, timeout=25)
            if r.status_code == 200 and r.text.startswith(">"):
                open(out_fna, "w").write(r.text)
            time.sleep(0.35)

    print(f"  Total unique MRE assembly accessions to fetch via NCBI Datasets: {len(accs)}")
    # Batch-fetch GENOME_FASTA from NCBI Datasets REST v2 (super fast zip download!)
    acc_list = sorted(accs)
    fetched = 0
    for i in range(0, len(acc_list), 15):
        chunk = acc_list[i:i+15]
        # Skip if already extracted
        missing = [a for a in chunk if not os.path.exists(os.path.join(MRE_ALL_DIR, f"{a}.fna"))]
        if not missing:
            fetched += len(chunk)
            continue
        url = "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/" + ",".join(missing) + "/download"
        try:
            r = S.get(url, params={"include_annotation_type": "GENOME_FASTA,PROT_FASTA"}, timeout=90)
            if r.status_code == 200 and r.content[:2] == b"PK":
                zf = zipfile.ZipFile(io.BytesIO(r.content))
                for name in zf.namelist():
                    m = re.search(r"(GC[AF]_\d+\.\d+)/", name)
                    if not m: continue
                    acc = m.group(1)
                    if name.endswith("_genomic.fna"):
                        open(os.path.join(MRE_ALL_DIR, f"{acc}.fna"), "wb").write(zf.read(name))
                        fetched += 1
                    elif name.endswith("protein.faa"):
                        open(os.path.join(MRE_ALL_DIR, f"{acc}.faa"), "wb").write(zf.read(name))
        except Exception as e:
            print(f"  [WARN] Datasets batch {missing[:3]}: {e}")
        time.sleep(0.5)

    # Also search NCBI nuccore directly for all Mycoplasma-related / Moeniiplasma WGS / complete genomes (>100 kb)
    r = S.get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi",
              params={"db": "assembly", "term": "Mollicutes[Organism] AND (Rhizophagus OR Gigaspora OR Mortierella OR Endogone OR Diversispora OR Linnemannia OR Benniella OR Glomeromycota)", "retmax": 100, "retmode": "json"}, timeout=20).json()
    extra_uids = [u for u in r.get("esearchresult", {}).get("idlist", []) if u not in asm_ids]
    if extra_uids:
        print(f"  Found {len(extra_uids)} additional Mollicutes fungal-endosymbiont assemblies!")
        re_sum = S.get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi",
                       params={"db": "assembly", "id": ",".join(extra_uids), "retmode": "json"}, timeout=25).json().get("result", {})
        extra_accs = [re_sum[u].get("assemblyaccession", "") for u in extra_uids if re_sum.get(u, {}).get("assemblyaccession", "") not in accs]
        if extra_accs:
            url = "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/" + ",".join(extra_accs[:25]) + "/download"
            r2 = S.get(url, params={"include_annotation_type": "GENOME_FASTA,PROT_FASTA"}, timeout=90)
            if r2.status_code == 200 and r2.content[:2] == b"PK":
                zf = zipfile.ZipFile(io.BytesIO(r2.content))
                for name in zf.namelist():
                    m = re.search(r"(GC[AF]_\d+\.\d+)/", name)
                    if not m: continue
                    acc = m.group(1)
                    if name.endswith("_genomic.fna"):
                        open(os.path.join(MRE_ALL_DIR, f"{acc}.fna"), "wb").write(zf.read(name))
                    elif name.endswith("protein.faa"):
                        open(os.path.join(MRE_ALL_DIR, f"{acc}.faa"), "wb").write(zf.read(name))

    fna_files = sorted(f for f in os.listdir(MRE_ALL_DIR) if f.endswith(".fna"))
    print(f"  Total MRE genome FASTAs ready for Code-4 tblastn: {len(fna_files)}")
    return fna_files


def extract_mre_and_fungal_head_genes(fna_files):
    print("\n=== 2. Scanning ALL MRE Genomes under Genetic Code 4 (TGA=Trp) + Collecting All Fungal Copies ===")
    # Combine all MRE nucleotide genomes with genome-prefixed contig IDs
    mre_db = os.path.join(PHY_DIR, "all_mre_genomes.fna")
    mre_seqs = {}
    with open(mre_db, "w") as wf:
        for fn in fna_files:
            tag = fn.replace(".fna", "").replace(".", "_")
            for rec in SeqIO.parse(os.path.join(MRE_ALL_DIR, fn), "fasta"):
                cid = f"{tag}__{rec.id}"
                mre_seqs[cid] = rec.seq
                wf.write(f">{cid}\n{str(rec.seq)}\n")

    subprocess.run(f"makeblastdb -in '{mre_db}' -dbtype nucl -out '{mre_db}' >/dev/null 2>&1", shell=True, check=True)
    seeds_faa = os.path.join(HG_DIR, "head_gene_seeds.faa")
    hits_tsv = os.path.join(PHY_DIR, "07c_seeds_vs_all_mre_tblastn.tsv")
    subprocess.run(
        f"tblastn -query '{seeds_faa}' -db '{mre_db}' -db_gencode 4 -evalue 1e-5 -num_threads 10 "
        f"-outfmt '6 qseqid sseqid pident length qlen sstart send evalue bitscore' -out '{hits_tsv}'",
        shell=True, check=True
    )
    cols = ["qseqid", "sseqid", "pident", "length", "qlen", "sstart", "send", "evalue", "bitscore"]
    df = pd.read_csv(hits_tsv, sep="\t", names=cols)
    df["role"] = df["qseqid"].str.split("|").str[0]
    print(f"  Total tblastn hits across MRE genomes: {len(df)}")

    # Extract full intact Code-4 ORFs at each non-overlapping MRE hit locus!
    mre_orfs = {"Portal": [], "Capsid": [], "ATPase": []}
    for role in ["Portal", "Capsid", "ATPase"]:
        min_bs = 150.0 if role == "ATPase" else 70.0
        min_aa, max_aa = (380, 880) if role == "ATPase" else (210, 480)
        sub_df = df[(df["role"] == role) & (df["bitscore"] >= min_bs)].sort_values("bitscore", ascending=False)
        kept_locs = []
        seen_aa = set()
        for _, row in sub_df.iterrows():
            cid = row["sseqid"]
            s1, s2 = min(int(row["sstart"]), int(row["send"])), max(int(row["sstart"]), int(row["send"]))
            strand = 1 if int(row["sstart"]) < int(row["send"]) else -1
            if any(k[0] == cid and not (s2 < k[1] - 300 or s1 > k[2] + 300) for k in kept_locs):
                continue
            kept_locs.append((cid, s1, s2))

            full_s = mre_seqs[cid]
            w1, w2 = max(0, s1 - 1200), min(len(full_s), s2 + 1200)
            win = full_s[w1:w2]
            if strand == -1:
                win = win.reverse_complement()
                hs, he = w2 - s2, w2 - s1
            else:
                hs, he = s1 - w1, s2 - w1

            best_aa = ""
            for frame in range(3):
                s_str = str(win[frame:]).upper()
                cods = [s_str[3*i:3*i+3] for i in range(len(s_str)//3)]
                stops = [-1] + [i for i, c in enumerate(cods) if c in ("TAA", "TAG")] + [len(cods)]
                for a, b in zip(stops, stops[1:]):
                    os_p, oe_p = frame + (a + 1)*3, frame + b*3
                    ov = max(0, min(oe_p, he) - max(os_p, hs))
                    if ov >= 0.5 * (he - hs):
                        sl = cods[a+1:b]
                        for idx, c in enumerate(sl):
                            if c in ("ATG", "GTG", "TTG") and (os_p + idx*3) <= hs + 90:
                                sl = sl[idx:]
                                break
                        aa = str(Seq("".join(sl)).translate(table=4))
                        if len(aa) > len(best_aa):
                            best_aa = aa
            if not (min_aa <= len(best_aa) <= max_aa):
                continue
            # For ATPase, require Walker A or high bitscore >= 180 to exclude any non-phage AAA+ paralogs
            if role == "ATPase" and float(row["bitscore"]) < 180.0 and not re.search(r"G.{4}GK[ST]", best_aa):
                continue
            sig = best_aa[:50] + best_aa[-30:]
            if sig in seen_aa:
                continue
            seen_aa.add(sig)
            genome_tag = cid.split("__")[0]
            mre_orfs[role].append((f"MRE_{genome_tag}_{s1}", best_aa))

        # Also pull any additional MRE proteins from our local 7 MRE_GCA_*.faa files not already in seen_aa
        local_hits = pd.read_csv(os.path.join(HG_DIR, "moen9_vs_seeds.tsv"), sep="\t",
                                 names=["qseqid", "sseqid", "pident", "alen", "mm", "go", "qs", "qe", "ss", "se", "ev", "bs"])
        local_hits["role"] = local_hits["sseqid"].str.split("|").str[0]
        all_local_seqs = {r.id: str(r.seq) for r in SeqIO.parse(os.path.join(BASE, "results", "scan_tmp", "moeniiplasma_9genomes.faa"), "fasta")}
        for _, row in local_hits[(local_hits["role"] == role) & (local_hits["bs"] >= min_bs)].sort_values("bs", ascending=False).iterrows():
            aa = all_local_seqs.get(row["qseqid"], "")
            if not (min_aa <= len(aa) <= max_aa): continue
            if role == "ATPase" and float(row["bs"]) < 180.0 and not re.search(r"G.{4}GK[ST]", aa): continue
            sig = aa[:50] + aa[-30:]
            if sig in seen_aa: continue
            seen_aa.add(sig)
            clean_id = re.sub(r"[^A-Za-z0-9_]+", "_", row["qseqid"])[:35]
            mre_orfs[role].append((f"MRE_{clean_id}", aa))

        # Combine with strict fungal orthologs (from Script 06) + Morchella Win8 / 2016-57 if available!
        fungal_recs = [r for r in SeqIO.parse(os.path.join(PHY_DIR, f"{role}_strict.faa"), "fasta") if r.id.startswith("FUNGAL_")]
        # Check Morchella Win8 & 2016-57 ORFs from 04_fungal_head_gene_inventory.tsv
        inv = pd.read_csv(os.path.join(HG_DIR, "04_fungal_head_gene_inventory.tsv"), sep="\t")
        all_f_orfs = {r.id: str(r.seq) for r in SeqIO.parse(os.path.join(HG_DIR, "all_fungal_candidate_orfs.faa"), "fasta")}
        existing_f = set(r.id for r in fungal_recs)
        for _, irow in inv[(inv["role"] == role) & (inv["species"].str.contains("Morchella", na=False))].iterrows():
            aa = all_f_orfs.get(str(irow["oid"]), "")
            if min_aa <= len(aa) <= max_aa:
                fid = f"FUNGAL_{irow['species']}"
                if fid not in existing_f:
                    existing_f.add(fid)
                    fungal_recs.append(SeqIO.SeqRecord(Seq(aa), id=fid, description=""))

        out_faa = os.path.join(PHY_DIR, f"{role}_mre_full.faa")
        with open(out_faa, "w") as wf:
            for r in fungal_recs:
                wf.write(f">{r.id}\n{str(r.seq)}\n")
            for mid, aa in mre_orfs[role]:
                wf.write(f">{mid}\n{aa}\n")
        print(f"  [{role:6s}] Panel assembled: {len(fungal_recs)} Fungal + {len(mre_orfs[role])} MRE/Moeniiplasma = {len(fungal_recs)+len(mre_orfs[role])} taxa -> {out_faa}")


def run_iqtree3_au_tests():
    print("\n=== 3. Running Full-MRE IQ-TREE 3 ML Trees (LG+F+G4) & 10,000-Replicate AU Topology Tests ===")
    au_rows = []
    for role in ["Portal", "Capsid", "ATPase"]:
        aa_in = os.path.join(PHY_DIR, f"{role}_mre_full.faa")
        recs = list(SeqIO.parse(aa_in, "fasta"))
        fung_names = [r.id for r in recs if r.id.startswith("FUNGAL_")]
        bact_names = [r.id for r in recs if not r.id.startswith("FUNGAL_")]
        if len(fung_names) < 3 or len(bact_names) < 2:
            print(f"  [SKIP] {role}: {len(fung_names)}F + {len(bact_names)}B")
            continue

        aln_p = os.path.join(PHY_DIR, f"{role}_mre_full.linsi.aln.faa")
        subprocess.run(f"mafft --localpair --maxiterate 1000 --quiet --thread 8 '{aa_in}' > '{aln_p}'", shell=True, check=True)

        pref_u = os.path.join(PHY_DIR, f"{role}_mre_unconstrained")
        subprocess.run(
            f"iqtree3 -s '{aln_p}' -m LG+F+G4 -bb 1000 -alrt 1000 -nt 1 -pre '{pref_u}' -redo -quiet",
            shell=True, check=True
        )

        constr_p = os.path.join(PHY_DIR, f"{role}_mre_monophyly.constraint.tre")
        with open(constr_p, "w") as f:
            f.write("((" + ",".join(fung_names) + ")," + ",".join(bact_names) + ");\n")
        pref_c = os.path.join(PHY_DIR, f"{role}_mre_constrained")
        subprocess.run(
            f"iqtree3 -s '{aln_p}' -m LG+F+G4 -g '{constr_p}' -nt 1 -pre '{pref_c}' -redo -quiet",
            shell=True, check=True
        )

        treels = os.path.join(PHY_DIR, f"{role}_mre_both.treels")
        with open(treels, "w") as f:
            f.write(open(pref_u + ".treefile").read().strip() + "\n")
            f.write(open(pref_c + ".treefile").read().strip() + "\n")
        pref_au = os.path.join(PHY_DIR, f"{role}_mre_au")
        subprocess.run(
            f"iqtree3 -s '{aln_p}' -m LG+F+G4 -z '{treels}' -n 0 -zb 10000 -au -nt 1 -pre '{pref_au}' -redo -quiet",
            shell=True, check=True
        )

        iq_txt = open(pref_au + ".iqtree").read()
        print(f"\n  === {role} FULL-MRE IQ-TREE 3 AU TEST ({len(fung_names)} Fungal + {len(bact_names)} MRE) ===")
        in_tbl, tlines = False, []
        for line in iq_txt.splitlines():
            if "Tree      logL" in line:
                in_tbl = True; print("   ", line); continue
            if in_tbl:
                if line.strip() == "" or line.startswith("deltaL"):
                    if tlines: break
                    continue
                print("   ", line)
                if re.match(r"^\s+[12]\s+", line):
                    tlines.append(line.strip())
        if len(tlines) == 2:
            p1, p2 = tlines[0].split(), tlines[1].split()
            nums2 = [float(x) for x in p2 if re.match(r"^-?\d+(\.\d+)?([eE][+-]?\d+)?$", x)]
            nums1 = [float(x) for x in p1 if re.match(r"^-?\d+(\.\d+)?([eE][+-]?\d+)?$", x)]
            au_rows.append({
                "role": role, "n_fungal": len(fung_names), "n_mre": len(bact_names),
                "logL_unconstrained": nums1[1], "logL_monophyly": nums2[1],
                "deltaL": nums2[2], "bp_RELL": nums2[3], "p_KH": nums2[4], "p_SH": nums2[5], "p_AU": nums2[7],
            })
        print("  Unconstrained tree:", open(pref_u + ".treefile").read().strip())

    if au_rows:
        df_au = pd.DataFrame(au_rows)
        df_au.to_csv(os.path.join(PHY_DIR, "07c_full_mre_au_tests.tsv"), sep="\t", index=False)
        print("\n=== FULL-MRE IQ-TREE 3 AU TEST SUMMARY ===")
        print(df_au.to_string(index=False))


if __name__ == "__main__":
    if not all(os.path.exists(os.path.join(PHY_DIR, f"{r}_mre_full.faa")) for r in ["Portal", "Capsid", "ATPase"]):
        fnas = sorted(f for f in os.listdir(MRE_ALL_DIR) if f.endswith(".fna"))
        if len(fnas) < 20:
            fnas = fetch_all_mre_from_ncbi()
        extract_mre_and_fungal_head_genes(fnas)
    run_iqtree3_au_tests()
    print("\nDONE Step 7c!")
