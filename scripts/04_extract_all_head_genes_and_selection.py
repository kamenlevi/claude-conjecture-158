#!/usr/bin/env python3
"""
Step 4 for Conjecture #158:
1. Download Logan v1.2 assemblies for Tuber shii (SRR41478672), Morchella 2015-Win8 (SRR11908123),
   Morchella 2016-57 RNA (SRR11908135), and Terfezia boudieri RNA (SRR4051876).
2. Extract ALL Capsid, Portal, Packaging ATPase, and Scaffold proteins + nucleotide CDS (transl_table=4)
   across ALL fungal lineages + ALL 9 Moeniiplasma genomes!
3. Run:
   - Genetic-code (TGA/(TGA+TGG)) & conserved-Tryptophan alignment audit
   - Exact codon-aligned Nei-Gojobori dN/dS under genetic code 4 (TGA=Trp!) for Capsid, Portal, ATPase
   - 256-mer Tetranucleotide cosine similarity & GC/GC3 compositional amelioration audit
     (comparing Tuber shii & Gyromitra free circles vs integrated inserts vs host mtDNA vs Moeniiplasma!)
   - Check direct Logan RNA-seq transcription in Terfezia (SRR4051876) and Morchella (SRR11908135)!
"""
import glob
import itertools
import os
import re
import subprocess
import numpy as np
import pandas as pd
from scipy import stats
from Bio import SeqIO
from Bio.Seq import Seq

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # repository root
CONTIG_DIR = os.path.join(BASE, "data", "contigs")
MOEN_DIR = os.path.join(BASE, "data", "moeniiplasma")
MT_DIR = os.path.join(BASE, "data", "pezizales_mtdna")
LOGAN_DIR = os.path.join(BASE, "data", "logan")
RES_DIR = os.path.join(BASE, "results")
OUT_DIR = os.path.join(RES_DIR, "head_genes")
for d in (LOGAN_DIR, OUT_DIR):
    os.makedirs(d, exist_ok=True)

LOGAN_TARGETS = [
    ("Tuber_shii_DNA",     "SRR41478672"),
    ("Morchella_Win8_DNA", "SRR11908123"),
    ("Morchella_57_RNA",   "SRR11908135"),
    ("Terfezia_RNA",       "SRR4051876"),
]


def download_logan():
    print("=== 1. Downloading Logan v1.2 Contigs (Tuber shii, Morchella Win8/57, Terfezia RNA) ===")
    for lbl, acc in LOGAN_TARGETS:
        zst = os.path.join(LOGAN_DIR, f"{lbl}_{acc}.contigs.fa.zst")
        if not (os.path.exists(zst) and os.path.getsize(zst) > 50000):
            url = f"https://logan-pub.s3.amazonaws.com/c/{acc}/{acc}.contigs.fa.zst"
            subprocess.run(f"curl -sfL -o '{zst}' '{url}'", shell=True, check=True)
        print(f"  {lbl:20s} ({acc}): {os.path.getsize(zst)//1024:,d} KB")


def build_head_gene_seeds():
    """Extract the exact 4 core head-operon proteins from Gyromitra_13kb (free circle) + CP125275 + LN828718
    to serve as unambiguous seeds for Portal, Scaffold, Capsid, and Packaging ATPase!"""
    gyro = next(SeqIO.parse(os.path.join(CONTIG_DIR, "Gyromitra_13kb_JBAMAC010000199.1.fna"), "fasta")).seq
    seeds = {
        "Portal|Gyromitra":   str(gyro[2308:3226].translate(table=4)).rstrip("*"),
        "Scaffold|Gyromitra": str(gyro[3253:4114].translate(table=4)).rstrip("*"),
        "Capsid|Gyromitra":   str(gyro[4126:5251].translate(table=4)).rstrip("*"),
        "ATPase|Gyromitra":   str(gyro[5934:8115].translate(table=4)).rstrip("*"),
    }
    # Add Terfezia_ML121749 copies too!
    terf = next(SeqIO.parse(os.path.join(CONTIG_DIR, "Terfezia_ML121749_ML121749.1.fna"), "fasta")).seq
    seeds["Portal|Terfezia"]   = str(terf[7142:8066].reverse_complement().translate(table=4)).rstrip("*")
    seeds["Scaffold|Terfezia"] = str(terf[6033:7125].reverse_complement().translate(table=4)).rstrip("*")
    seeds["Capsid|Terfezia"]   = str(terf[4281:5283].reverse_complement().translate(table=4)).rstrip("*")
    seeds["ATPase|Terfezia"]   = str(terf[1875:3828].reverse_complement().translate(table=4)).rstrip("*")

    seed_faa = os.path.join(OUT_DIR, "head_gene_seeds.faa")
    with open(seed_faa, "w") as f:
        for k, v in seeds.items():
            f.write(f">{k}\n{v}\n")
    return seed_faa


def scan_logan_for_head_and_mtdna(seed_faa):
    """Extract all contigs hitting our 4 head genes (Portal, Scaffold, Capsid, ATPase) from Logan runs!"""
    print("\n=== 2. Scanning Logan Assemblies for Head Genes (Tuber shii, Morchella Win8, Terfezia RNA, Morchella 57 RNA) ===")
    dmnd = seed_faa + ".dmnd"
    subprocess.run(f"diamond makedb --in '{seed_faa}' -d '{dmnd}' --threads 2 --quiet", shell=True, check=True)

    extracted_fa = {}
    for lbl, acc in LOGAN_TARGETS:
        zst = os.path.join(LOGAN_DIR, f"{lbl}_{acc}.contigs.fa.zst")
        out_tsv = os.path.join(OUT_DIR, f"{lbl}_{acc}_head_hits.tsv")
        # CRITICAL: --query-gencode 4 so TGA=Trp during diamond blastx!!
        subprocess.run(
            f"zstdcat '{zst}' | diamond blastx -d '{dmnd}' -o '{out_tsv}' "
            f"--query-gencode 4 --sensitive -e 1e-5 --max-target-seqs 4 --threads 8 --quiet "
            f"--outfmt 6 qseqid sseqid pident length qlen qstart qend evalue bitscore",
            shell=True, check=True
        )
        hit_cids = set()
        if os.path.exists(out_tsv) and os.path.getsize(out_tsv) > 0:
            df = pd.read_csv(out_tsv, sep="\t", names=["qseqid", "sseqid", "pident", "alen", "qlen", "qstart", "qend", "evalue", "bitscore"])
            df["role"] = df["sseqid"].str.split("|").str[0]
            top = df.sort_values("bitscore", ascending=False).drop_duplicates(subset=["qseqid", "role"])
            print(f"\n  [{lbl} ({acc})]: {df['qseqid'].nunique()} contigs hit head genes!")
            print(top[["qseqid", "role", "pident", "alen", "bitscore", "evalue"]].head(12).to_string(index=False))
            hit_cids = set(top["qseqid"])
        else:
            print(f"\n  [{lbl} ({acc})]: 0 contigs hit head genes.")

        # Extract those exact contigs (with full headers including ka:f: depth!)
        if hit_cids:
            out_fna = os.path.join(OUT_DIR, f"{lbl}_{acc}_head_contigs.fna")
            p = subprocess.Popen(["zstdcat", zst], stdout=subprocess.PIPE, text=True)
            with open(out_fna, "w") as wf:
                keep = False
                for line in p.stdout:
                    if line.startswith(">"):
                        cid = line[1:].split()[0]
                        keep = cid in hit_cids
                    if keep:
                        wf.write(line)
            p.wait()
            extracted_fa[lbl] = out_fna
    return extracted_fa


def extract_best_orfs(seed_faa, extracted_fa):
    """Extract clean nucleotide + amino acid ORFs (transl_table=4) for Portal, Capsid, and ATPase
    across ALL fungal contigs (GenBank + Logan) and ALL 9 Moeniiplasma genomes!"""
    print("\n=== 3. Extracting All Fungal & Moeniiplasma Portal, Capsid, and Packaging ATPase ORFs ===")

    # 3A. Fungal sources: named GenBank contigs + extracted Logan contigs
    fungal_sources = [
        ("Gyromitra_circle",  "Free_Circle",     os.path.join(CONTIG_DIR, "Gyromitra_13kb_JBAMAC010000199.1.fna")),
        ("Terfezia_boudieri", "Integrated_mtDNA",os.path.join(CONTIG_DIR, "Terfezia_ML121749_ML121749.1.fna")),
        ("Picoa_sp",          "Integrated_mtDNA",os.path.join(CONTIG_DIR, "Picoa_ctg003_JBISWP010000003.1.fna")),
        ("Tirmania_nivea",    "Integrated_mtDNA",os.path.join(CONTIG_DIR, "Tirmania_WHUY373_WHUY01000373.1.fna")),
        ("Pseudorhizina_sp",  "Integrated_mtDNA",os.path.join(CONTIG_DIR, "Pseudorhizina_634_JBAMAG010000634.1.fna")),
    ]
    if "Tuber_shii_DNA" in extracted_fa:
        fungal_sources.append(("Tuber_shii_circle", "Free_Circle", extracted_fa["Tuber_shii_DNA"]))
    if "Morchella_Win8_DNA" in extracted_fa:
        fungal_sources.append(("Morchella_Win8", "Integrated_mtDNA", extracted_fa["Morchella_Win8_DNA"]))

    # Find all ORFs >= 100 aa (transl_table=4) in each fungal source and classify by BLASTP vs head_gene_seeds.faa
    all_orfs_faa = os.path.join(OUT_DIR, "all_fungal_candidate_orfs.faa")
    orf_store = {}
    with open(all_orfs_faa, "w") as f:
        for sp, kind, fa_p in fungal_sources:
            idx_c = 0
            for rec in SeqIO.parse(fa_p, "fasta"):
                seq = rec.seq
                L = len(seq)
                for strand, s in [(+1, seq), (-1, seq.reverse_complement())]:
                    for fr in range(3):
                        tr = str(s[fr:L-((L-fr)%3)].translate(table=4))
                        pos = 0
                        for seg in tr.split("*"):
                            if len(seg) >= 90:
                                m = seg.find("M")
                                if m >= 0 and len(seg) - m >= 90:
                                    aa = seg[m:]
                                    aa_s = pos + m
                                else:
                                    aa = seg
                                    aa_s = pos
                                nt_s = fr + aa_s * 3
                                nt_e = nt_s + len(aa) * 3
                                nt_seq = str(s[nt_s:nt_e]).upper()
                                oid = f"{sp}__{idx_c}"
                                idx_c += 1
                                orf_store[oid] = (sp, kind, rec.id, strand, nt_seq, aa)
                                f.write(f">{oid}\n{aa}\n")
                            pos += len(seg) + 1

    # BLAST fungal candidate ORFs vs head_gene_seeds
    dmnd = seed_faa + ".dmnd"
    f_hits = os.path.join(OUT_DIR, "fungal_orfs_vs_seeds.tsv")
    subprocess.run(
        f"diamond blastp -q '{all_orfs_faa}' -d '{dmnd}' -o '{f_hits}' "
        f"--ultra-sensitive -e 1e-5 --max-target-seqs 2 --threads 8 --quiet "
        f"--outfmt 6 qseqid sseqid pident length qlen slen evalue bitscore",
        shell=True, check=True
    )

    df_fo = pd.read_csv(f_hits, sep="\t", names=["oid", "sseqid", "pident", "alen", "qlen", "slen", "evalue", "bitscore"])
    df_fo["role"] = df_fo["sseqid"].str.split("|").str[0]
    df_fo = df_fo.sort_values("bitscore", ascending=False).drop_duplicates(subset=["oid"])

    # Keep best ORF per (species, role) — plus record if disrupted/fragmented (length < 75% of reference!)
    ref_lens = {"Portal": 308, "Scaffold": 329, "Capsid": 344, "ATPase": 651}
    summary_rows = []
    role_seqs_aa = {"Portal": [], "Capsid": [], "ATPase": []}
    role_seqs_nt = {"Portal": [], "Capsid": [], "ATPase": []}

    for sp, kind, _ in fungal_sources:
        for role in ["Portal", "Scaffold", "Capsid", "ATPase"]:
            sub = df_fo[(df_fo["oid"].str.startswith(sp + "__")) & (df_fo["role"] == role)].sort_values("bitscore", ascending=False)
            if len(sub) == 0:
                summary_rows.append({"species": sp, "kind": kind, "role": role, "status": "ABSENT", "len_aa": 0, "n_tga": 0, "n_tgg": 0, "tga_frac": np.nan, "gc_pct": np.nan, "gc3_pct": np.nan, "bitscore": 0, "walker_a": False})
                continue
            top = sub.iloc[0]
            oid = top["oid"]
            _, _, cid, strand, nt, aa = orf_store[oid]
            codons = [nt[i:i+3] for i in range(0, len(nt)-2, 3)]
            n_tga = codons.count("TGA")
            n_tgg = codons.count("TGG")
            tga_frac = n_tga / (n_tga + n_tgg) if (n_tga + n_tgg) > 0 else np.nan
            gc = 100.0 * (nt.count("G") + nt.count("C")) / max(1, len(nt))
            pos3 = [c[2] for c in codons if len(c) == 3]
            gc3 = 100.0 * sum(1 for b in pos3 if b in ("G", "C")) / max(1, len(pos3))
            wa = bool(re.search(r"[AG].{4}GK[TS]", aa))
            status = "INTACT" if len(aa) >= 0.70 * ref_lens[role] else f"TRUNC/DISRUPT({len(aa)}aa)"
            summary_rows.append({
                "species": sp, "kind": kind, "role": role, "status": status, "len_aa": len(aa),
                "n_tga": n_tga, "n_tgg": n_tgg, "tga_frac": round(tga_frac, 3) if not np.isnan(tga_frac) else np.nan,
                "gc_pct": round(gc, 1), "gc3_pct": round(gc3, 1), "bitscore": round(top["bitscore"], 1),
                "walker_a": wa, "contig": cid, "oid": oid,
            })
            if role in role_seqs_aa and len(aa) >= 130:
                role_seqs_aa[role].append((f"FUNGAL|{sp}", aa))
                role_seqs_nt[role].append((f"FUNGAL|{sp}", nt))

    # 3B. Now extract ALL Moeniiplasma Portal, Capsid, and Packaging ATPase proteins across ALL 9 Moeniiplasma genomes!
    all9_faa = os.path.join(RES_DIR, "scan_tmp", "moeniiplasma_9genomes.faa")
    m_hits = os.path.join(OUT_DIR, "moen9_vs_seeds.tsv")
    subprocess.run(
        f"diamond blastp -q '{all9_faa}' -d '{dmnd}' -o '{m_hits}' "
        f"--ultra-sensitive -e 1e-5 --max-target-seqs 2 --threads 8 --quiet "
        f"--outfmt 6 qseqid sseqid pident length qlen slen evalue bitscore",
        shell=True, check=True
    )
    moen_seqs = {rec.id: str(rec.seq) for rec in SeqIO.parse(all9_faa, "fasta")}
    # Also load nucleotide CDS from CP125275.1 & NZ_LN828718.1 GenBank files for dN/dS & TGA comparisons!
    moen_nt = {}
    for gb in glob.glob(os.path.join(MOEN_DIR, "*.gb")):
        g_lbl = os.path.basename(gb).split("_")[0] + "_" + os.path.basename(gb).split("_")[1]
        for rec in SeqIO.parse(gb, "genbank"):
            for feat in rec.features:
                if feat.type == "CDS" and "locus_tag" in feat.qualifiers:
                    lt = feat.qualifiers["locus_tag"][0]
                    pid = feat.qualifiers.get("protein_id", [lt])[0]
                    nt_s = str(feat.extract(rec.seq)).upper()
                    moen_nt[f"{g_lbl}|{lt}"] = nt_s
                    moen_nt[pid] = nt_s

    df_mo = pd.read_csv(m_hits, sep="\t", names=["qid", "sseqid", "pident", "alen", "qlen", "slen", "evalue", "bitscore"])
    df_mo["role"] = df_mo["sseqid"].str.split("|").str[0]
    df_mo = df_mo.sort_values("bitscore", ascending=False).drop_duplicates(subset=["qid"])

    # Filter strong full-length Moeniiplasma homologs (bitscore >= 80, len >= 180)
    for role in ["Portal", "Capsid", "ATPase"]:
        sub = df_mo[(df_mo["role"] == role) & (df_mo["bitscore"] >= 80) & (df_mo["qlen"] >= 180)].copy()
        print(f"  Moeniiplasma {role:6s} homologs (bs>=80, len>=180): {len(sub)}")
        seen_seq = set()
        for _, r in sub.iterrows():
            qid = r["qid"]
            aa = moen_seqs.get(qid, "")
            if not aa or aa[:60] in seen_seq:
                continue
            seen_seq.add(aa[:60])
            clean_id = re.sub(r"[^A-Za-z0-9_.-]", "_", qid)[:40]
            role_seqs_aa[role].append((f"MOEN|{clean_id}", aa))
            # Check if we have nucleotide sequence for CP125275/LN828718
            parts = qid.split("|")
            nt_key = f"{parts[0]}|{parts[1]}" if len(parts) >= 2 else qid
            if nt_key in moen_nt:
                nt = moen_nt[nt_key]
                # strip terminal stop codon
                if nt[-3:] in ("TAA", "TAG"):
                    nt = nt[:-3]
                role_seqs_nt[role].append((f"MOEN|{clean_id}", nt))

    df_sum = pd.DataFrame(summary_rows)
    df_sum.to_csv(os.path.join(OUT_DIR, "04_fungal_head_gene_inventory.tsv"), sep="\t", index=False)
    print("\n=== FUNGAL HEAD-GENE INVENTORY (FREE CIRCLES vs INTEGRATED mtDNA) ===")
    print(df_sum[["species", "kind", "role", "status", "len_aa", "n_tga", "n_tgg", "tga_frac", "gc_pct", "gc3_pct", "walker_a"]].to_string(index=False))

    # Write AA & NT FASTAs per role for dN/dS & phylogenetics!
    for role in ["Portal", "Capsid", "ATPase"]:
        with open(os.path.join(OUT_DIR, f"{role}_all.faa"), "w") as f:
            for k, v in role_seqs_aa[role]:
                f.write(f">{k}\n{v}\n")
        with open(os.path.join(OUT_DIR, f"{role}_cds.fna"), "w") as f:
            for k, v in role_seqs_nt[role]:
                f.write(f">{k}\n{v}\n")
    return df_sum, role_seqs_nt


def codon_dnds_table4(role):
    """Exact Nei-Gojobori dN/dS under Genetic Code 4 (TGA=Trp, TAA/TAG=Stop!)
    by aligning translated AA sequences with MAFFT L-INS-i and back-translating to codons!"""
    cds_p = os.path.join(OUT_DIR, f"{role}_cds.fna")
    recs = {r.id: str(r.seq).upper() for r in SeqIO.parse(cds_p, "fasta")}
    if len(recs) < 2:
        return pd.DataFrame()

    # Translate under table 4 and align with MAFFT L-INS-i
    aa_p = os.path.join(OUT_DIR, f"{role}_for_dnds.faa")
    aln_p = os.path.join(OUT_DIR, f"{role}_for_dnds.aln.faa")
    with open(aa_p, "w") as f:
        for k, nt in recs.items():
            nt3 = nt[:len(nt) - (len(nt) % 3)]
            aa = str(Seq(nt3).translate(table=4)).replace("*", "X")
            f.write(f">{k}\n{aa}\n")
    subprocess.run(f"mafft --localpair --maxiterate 1000 --quiet --thread 8 '{aa_p}' > '{aln_p}'", shell=True, check=True)

    # Back-translate aligned AA -> codon list
    aln_aa = {r.id: str(r.seq) for r in SeqIO.parse(aln_p, "fasta")}
    codon_aln = {}
    for k, aas in aln_aa.items():
        nt = recs[k]
        ci = 0
        clist = []
        for ch in aas:
            if ch == "-":
                clist.append("---")
            else:
                clist.append(nt[ci*3:ci*3+3] if (ci*3+3) <= len(nt) else "---")
                ci += 1
        codon_aln[k] = clist

    # Genetic code 4 table
    def trans4(cod):
        if len(cod) != 3 or any(b not in "ACGT" for b in cod):
            return None
        return str(Seq(cod).translate(table=4))

    # Precompute synonymous/nonsynonymous site fractions (S_c, N_c) for every sense codon under table 4!
    sense_sites = {}
    bases = "ACGT"
    for c in ["".join(x) for x in itertools.product(bases, repeat=3)]:
        aa0 = trans4(c)
        if aa0 == "*":
            continue
        s_cnt, n_cnt = 0.0, 0.0
        for pos in range(3):
            syn, nonsyn, valid = 0, 0, 0
            for b in bases:
                if b == c[pos]: continue
                c2 = c[:pos] + b + c[pos+1:]
                aa2 = trans4(c2)
                if aa2 == "*": continue
                valid += 1
                if aa2 == aa0: syn += 1
                else: nonsyn += 1
            if valid > 0:
                s_cnt += syn / valid
                n_cnt += nonsyn / valid
        sense_sites[c] = (s_cnt, n_cnt)

    def pair_ng86(c1_list, c2_list):
        S_tot, N_tot, Sd, Nd, n_cod, tga_conserved_w, total_w_aligned = 0.0, 0.0, 0.0, 0.0, 0, 0, 0
        for c1, c2 in zip(c1_list, c2_list):
            if c1 not in sense_sites or c2 not in sense_sites:
                continue
            n_cod += 1
            s1, n1 = sense_sites[c1]
            s2, n2 = sense_sites[c2]
            S_tot += 0.5 * (s1 + s2)
            N_tot += 0.5 * (n1 + n2)
            aa1, aa2 = trans4(c1), trans4(c2)
            if aa1 == "W" and aa2 == "W":
                total_w_aligned += 1
                if c1 == "TGA" or c2 == "TGA":
                    tga_conserved_w += 1
            if c1 == c2:
                continue
            diffs = [i for i in range(3) if c1[i] != c2[i]]
            if len(diffs) == 1:
                if aa1 == aa2: Sd += 1.0
                else: Nd += 1.0
            else:
                # Average over all shortest mutational paths
                paths = list(itertools.permutations(diffs))
                p_sd, p_nd, valid_p = 0.0, 0.0, 0
                for path in paths:
                    cur = c1
                    ok = True
                    sd_tmp, nd_tmp = 0.0, 0.0
                    for idx in path:
                        nxt = cur[:idx] + c2[idx] + cur[idx+1:]
                        if trans4(nxt) == "*":
                            ok = False
                            break
                        if trans4(nxt) == trans4(cur): sd_tmp += 1.0
                        else: nd_tmp += 1.0
                        cur = nxt
                    if ok:
                        p_sd += sd_tmp
                        p_nd += nd_tmp
                        valid_p += 1
                if valid_p > 0:
                    Sd += p_sd / valid_p
                    Nd += p_nd / valid_p
        if S_tot == 0 or N_tot == 0:
            return None
        pS = Sd / S_tot
        pN = Nd / N_tot
        # Jukes-Cantor correction (cap p < 0.74 for numerical stability)
        dS = -0.75 * np.log(1.0 - 4.0 * min(pS, 0.73) / 3.0)
        dN = -0.75 * np.log(1.0 - 4.0 * min(pN, 0.73) / 3.0)
        omega = dN / dS if dS > 0.005 else np.nan
        return (n_cod, pN, pS, dN, dS, omega, tga_conserved_w, total_w_aligned)

    keys = sorted(codon_aln.keys())
    rows = []
    for i in range(len(keys)):
        for j in range(i + 1, len(keys)):
            k1, k2 = keys[i], keys[j]
            res = pair_ng86(codon_aln[k1], codon_aln[k2])
            if not res or res[0] < 80:
                continue
            n_cod, pN, pS, dN, dS, om, tga_w, tot_w = res
            g1, g2 = k1.split("|")[0], k2.split("|")[0]
            pair_type = "Fungal-Fungal" if (g1 == "FUNGAL" and g2 == "FUNGAL") else ("Moen-Moen" if (g1 == "MOEN" and g2 == "MOEN") else "Fungal-Moen")
            rows.append({
                "role": role, "seq1": k1, "seq2": k2, "pair_type": pair_type,
                "n_codons": n_cod, "pN": round(pN, 4), "pS": round(pS, 4),
                "dN": round(dN, 4), "dS": round(dS, 4), "dN_dS": round(om, 4) if not np.isnan(om) else np.nan,
                "tga_at_conserved_W": tga_w, "total_conserved_W": tot_w,
            })
    return pd.DataFrame(rows)


def compositional_amelioration_audit():
    """Compare 256-mer tetranucleotide cosine similarity & GC% across:
      - Tuber shii 17.2-kb circle & Gyromitra 13.3-kb circle (free elements)
      - Terfezia & Picoa integrated phage blocks
      - Host fungal mtDNAs (Tuber calosporum, Morchella galilaea, Verpa bohemica, Pyronema)
      - Moeniiplasma chromosomes (CP125275, LN828718) & CP125275 prophage island!"""
    print("\n=== 5. Compositional Amelioration Audit (256-mer Tetranucleotide Cosine Similarity) ===")
    kmers = ["".join(x) for x in itertools.product("ACGT", repeat=4)]
    kidx = {k: i for i, k in enumerate(kmers)}

    def tnf_vec(seq_str):
        s = seq_str.upper()
        rc = str(Seq(s).reverse_complement())
        v = np.zeros(256, dtype=np.float64)
        for st in (s, rc):
            for i in range(len(st) - 3):
                k = st[i:i+4]
                if k in kidx:
                    v[kidx[k]] += 1.0
        norm = np.linalg.norm(v)
        return v / norm if norm > 0 else v

    # Gather reference sequences
    seqs = {}
    seqs["Gyromitra_13kb_circle"] = str(next(SeqIO.parse(os.path.join(CONTIG_DIR, "Gyromitra_13kb_JBAMAC010000199.1.fna"), "fasta")).seq)
    seqs["Terfezia_phage_20kb"]   = str(next(SeqIO.parse(os.path.join(CONTIG_DIR, "Terfezia_ML121749_ML121749.1.fna"), "fasta")).seq)
    seqs["Picoa_phage_30kb"]      = str(next(SeqIO.parse(os.path.join(CONTIG_DIR, "Picoa_ctg003_JBISWP010000003.1.fna"), "fasta")).seq)
    # Longest contig from Tuber shii Logan head contigs!
    ts_p = os.path.join(OUT_DIR, "Tuber_shii_DNA_SRR41478672_head_contigs.fna")
    if os.path.exists(ts_p):
        ts_recs = sorted(SeqIO.parse(ts_p, "fasta"), key=lambda r: -len(r.seq))
        seqs["Tuber_shii_circle_ctg"] = "".join(str(r.seq) for r in ts_recs[:3])
    # Host fungal mtDNAs
    for rec in SeqIO.parse(os.path.join(MT_DIR, "all_pezizales_mtdna.fna"), "fasta"):
        if rec.id.startswith("NC_053885"): seqs["Host_mtDNA_Tuber_calosporum"] = str(rec.seq)
        elif rec.id.startswith("CM115277"): seqs["Host_mtDNA_Tuber_panzhihuanense"] = str(rec.seq)
        elif rec.id.startswith("QB326773"): seqs["Host_mtDNA_Morchella_galilaea"] = str(rec.seq)
        elif rec.id.startswith("NC_045397"): seqs["Host_mtDNA_Morchella_importuna"] = str(rec.seq)
    # Moeniiplasma chromosomes & prophage island
    cp_seq = str(next(SeqIO.parse(os.path.join(MOEN_DIR, "Moeniiplasma_CP125275_CP125275.1.fna"), "fasta")).seq)
    ln_seq = str(next(SeqIO.parse(os.path.join(MOEN_DIR, "Moeniiplasma_LN828718_NZ_LN828718.1.fna"), "fasta")).seq)
    seqs["Moen_CP125275_chrom"]    = cp_seq
    seqs["Moen_CP125275_prophage"] = cp_seq[154000:166000]
    seqs["Moen_LN828718_chrom"]    = ln_seq

    vecs = {k: tnf_vec(v) for k, v in seqs.items()}
    names = list(vecs.keys())
    rows = []
    targets = [n for n in names if not n.startswith(("Host_", "Moen_"))]
    refs = [n for n in names if n.startswith(("Host_", "Moen_"))]
    for t in targets:
        row = {"element": t, "len_bp": len(seqs[t]), "gc_pct": round(100*(seqs[t].upper().count("G")+seqs[t].upper().count("C"))/len(seqs[t]), 2)}
        for r in refs:
            row[r] = round(float(np.dot(vecs[t], vecs[r])), 4)
        rows.append(row)
    df_tnf = pd.DataFrame(rows)
    df_tnf.to_csv(os.path.join(OUT_DIR, "04_tetranucleotide_amelioration.tsv"), sep="\t", index=False)
    print(df_tnf.to_string(index=False))


def main():
    download_logan()
    seed_faa = build_head_gene_seeds()
    extracted_fa = scan_logan_for_head_and_mtdna(seed_faa)
    extract_best_orfs(seed_faa, extracted_fa)

    print("\n=== 4. Exact Genetic-Code-4 Nei-Gojobori dN/dS (Purifying Selection & Conserved TGA->Trp Audit) ===")
    dnds_all = []
    for role in ["Portal", "Capsid", "ATPase"]:
        d = codon_dnds_table4(role)
        if len(d):
            dnds_all.append(d)
            print(f"\n  [{role}] Pairwise dN/dS summary by pair_type:")
            grp = d.groupby("pair_type").agg(
                n_pairs=("dN_dS", "count"),
                med_dN=("dN", "median"),
                med_dS=("dS", "median"),
                med_omega=("dN_dS", "median"),
                max_omega=("dN_dS", "max"),
                mean_tga_at_W=("tga_at_conserved_W", "mean"),
                mean_tot_W=("total_conserved_W", "mean"),
            )
            print(grp.round(4).to_string())
    if dnds_all:
        pd.concat(dnds_all, ignore_index=True).to_csv(os.path.join(OUT_DIR, "04_dnds_table4_pairwise.tsv"), sep="\t", index=False)

    compositional_amelioration_audit()
    print("\nDONE Step 4!")


if __name__ == "__main__":
    main()
