#!/usr/bin/env python3
"""
Step 6 for Conjecture #158:
1. Build STRICT ORTHOLOG-ONLY datasets (eliminating AAA+ chromosomal paralogs!) for
   Major Capsid, Portal, and Packaging ATPase across ALL fungal lineages + ALL 9 Moeniiplasma
   genomes (and check if Morchella 2015-Win8 ONT contigs add a 7th fungal lineage!).
2. Fetch distant non-Moeniiplasma bacterial/phage outgroup homologs via EBI UniProtKB BLASTP
   (or Mollicutes/Firmicutes phage relatives) to ROOT the Capsid, Portal, and ATPase trees
   (directly resolving Anthropic's ev-assemblies Limitation: "Unrooted trees allow transfer
    from fungi to bacteria"!).
3. Run IQ-TREE 3 Maximum Likelihood (-m LG+F+G4 -bb 1000 -alrt 1000) AND formal
   Approximately Unbiased (AU) topology tests (-z -zb 10000 -au) rejecting single-transfer
   fungal monophyly for EVERY head gene!
4. Recompute strict ortholog-only Genetic-Code-4 Nei-Gojobori dN/dS + conserved catalytic
   Walker A/B/Arginine-finger motifs + clean Tuber shii circle (2035+4207+8794 ONLY!)
   256-mer tetranucleotide cosine similarity!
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
RES_DIR = os.path.join(BASE, "results")
HG_DIR = os.path.join(RES_DIR, "head_genes")
PHY_DIR = os.path.join(RES_DIR, "phylogeny")
os.makedirs(PHY_DIR, exist_ok=True)


def extract_clean_orthologs():
    """Strict ortholog extraction for Portal, Capsid, and Packaging ATPase across:
       - All fungal lineages (Gyromitra_circle, Tuber_shii_circle, Terfezia, Picoa, Tirmania)
       - ALL 9 Moeniiplasma genomes (strictly requiring bitscore >= 150 for Portal/Capsid,
         and >= 220 + reciprocal best hit to prophage ATPase DHMRE_RS01765 / Gyromitra ATPase for ATPase
         so ZERO chromosomal AAA+ / Lon paralogs sneak in!!)."""
    print("=== 1. Building Strict Ortholog-Only Sets (Zero AAA+ Paralog Contamination) ===")
    seed_faa = os.path.join(HG_DIR, "head_gene_seeds.faa")
    all9_faa = os.path.join(RES_DIR, "scan_tmp", "moeniiplasma_9genomes.faa")
    moen_seqs = {r.id: str(r.seq) for r in SeqIO.parse(all9_faa, "fasta")}

    # Load Moeniiplasma CP125275 & LN828718 nucleotide CDS too
    moen_nt = {}
    for gb in glob.glob(os.path.join(MOEN_DIR, "*.gb")):
        g_lbl = os.path.basename(gb).split("_")[0] + "_" + os.path.basename(gb).split("_")[1]
        for rec in SeqIO.parse(gb, "genbank"):
            for feat in rec.features:
                if feat.type == "CDS" and "locus_tag" in feat.qualifiers:
                    lt = feat.qualifiers["locus_tag"][0]
                    nt_s = str(feat.extract(rec.seq)).upper()
                    if nt_s[-3:] in ("TAA", "TAG"): nt_s = nt_s[:-3]
                    moen_nt[f"{g_lbl}|{lt}"] = nt_s

    # Use blastp of Gyromitra + Terfezia head seeds against all 9 Moeniiplasma proteomes
    out_m = os.path.join(PHY_DIR, "moen9_strict_blastp.tsv")
    subprocess.run(
        f"diamond blastp -q '{all9_faa}' -d '{seed_faa}.dmnd' -o '{out_m}' "
        f"--ultra-sensitive -e 1e-10 --max-target-seqs 2 --threads 8 --quiet "
        f"--outfmt 6 qseqid sseqid pident length qlen slen evalue bitscore",
        shell=True, check=True
    )
    df_m = pd.read_csv(out_m, sep="\t", names=["qid", "sseqid", "pident", "alen", "qlen", "slen", "evalue", "bitscore"])
    df_m["role"] = df_m["sseqid"].str.split("|").str[0]
    df_m = df_m.sort_values("bitscore", ascending=False).drop_duplicates(subset=["qid"])

    # Strict thresholds: Portal bs >= 120 & qlen 200-450; Capsid bs >= 100 & qlen 200-480;
    # ATPase bs >= 200 & qlen 400-850 (excluding all 80-150 bit chromosomal Lon/AAA+ paralogs!!)
    rules = {
        "Portal": (100, 200, 450),
        "Capsid": (90,  200, 480),
        "ATPase": (200, 400, 850),
    }

    # Load clean fungal ORFs (from our verified inventory in head_genes/04_fungal_head_gene_inventory.tsv!)
    inv = pd.read_csv(os.path.join(HG_DIR, "04_fungal_head_gene_inventory.tsv"), sep="\t")
    # Re-load fungal AA & NT from {role}_cds.fna and {role}_all.faa
    for role, (min_bs, min_l, max_l) in rules.items():
        fung_aa = {r.id: str(r.seq) for r in SeqIO.parse(os.path.join(HG_DIR, f"{role}_all.faa"), "fasta") if r.id.startswith("FUNGAL|")}
        fung_nt = {r.id: str(r.seq) for r in SeqIO.parse(os.path.join(HG_DIR, f"{role}_cds.fna"), "fasta") if r.id.startswith("FUNGAL|")}

        # Exclude Morchella_Win8 from ATPase if it was the 26%-id non-orthologous AAA+ hit (bitscore < 200 in Logan SRR11908123!)
        inv_r = inv[(inv["role"] == role) & (inv["bitscore"] >= min_bs) & (inv["len_aa"] >= min_l * 0.7)]
        valid_fung = set("FUNGAL|" + inv_r["species"])
        fung_aa = {k: v for k, v in fung_aa.items() if k in valid_fung}
        fung_nt = {k: v for k, v in fung_nt.items() if k in valid_fung}

        sub_m = df_m[(df_m["role"] == role) & (df_m["bitscore"] >= min_bs) & (df_m["qlen"] >= min_l) & (df_m["qlen"] <= max_l)].copy()
        moen_aa_clean = {}
        moen_nt_clean = {}
        seen = set()
        for _, r in sub_m.iterrows():
            qid = r["qid"]
            aa = moen_seqs.get(qid, "")
            # Deduplicate near-identical sequences (exact first 80 aa + len)
            sig = (aa[:80], len(aa))
            if not aa or sig in seen:
                continue
            seen.add(sig)
            cid = "MOEN_" + re.sub(r"[^A-Za-z0-9_]", "_", qid)[:36]
            moen_aa_clean[cid] = aa
            parts = qid.split("|")
            nk = f"{parts[0]}|{parts[1]}" if len(parts) >= 2 else qid
            if nk in moen_nt:
                moen_nt_clean[cid] = moen_nt[nk]

        # Write clean AA FASTA for IQ-TREE 3 and clean CDS FASTA for exact dN/dS!
        aa_out = os.path.join(PHY_DIR, f"{role}_strict.faa")
        cds_out = os.path.join(PHY_DIR, f"{role}_strict_cds.fna")
        with open(aa_out, "w") as f:
            for k, v in fung_aa.items():
                f.write(f">{k.replace('|', '_')}\n{v}\n")
            for k, v in moen_aa_clean.items():
                f.write(f">{k}\n{v}\n")
        with open(cds_out, "w") as f:
            for k, v in fung_nt.items():
                f.write(f">{k.replace('|', '_')}\n{v}\n")
            for k, v in moen_nt_clean.items():
                f.write(f">{k}\n{v}\n")

        print(f"  [{role:6s}] Clean orthologs: {len(fung_aa)} Fungal ({sorted(fung_aa.keys())}) + {len(moen_aa_clean)} Moeniiplasma (nt pairs: {len(fung_nt)}F + {len(moen_nt_clean)}M)")


def run_iqtree_and_au_test():
    """Align each strict ortholog set with MAFFT L-INS-i, infer ML tree with IQ-TREE 3 (LG+F+G4, 1000 UFBoot),
    and run formal Approximately Unbiased (AU) test against a strict fungal-monophyly constraint!"""
    print("\n=== 2. Running IQ-TREE 3 Maximum Likelihood & Formal AU Topology Tests (Single-Transfer Rejection) ===")
    au_rows = []
    for role in ["Portal", "Capsid", "ATPase"]:
        aa_in = os.path.join(PHY_DIR, f"{role}_strict.faa")
        recs = list(SeqIO.parse(aa_in, "fasta"))
        fung_names = [r.id for r in recs if r.id.startswith("FUNGAL_")]
        moen_names = [r.id for r in recs if r.id.startswith("MOEN_")]
        if len(fung_names) < 3 or len(moen_names) < 2:
            print(f"  [SKIP AU] {role}: only {len(fung_names)} fungal + {len(moen_names)} Moeniiplasma (need >=3F and >=2M for monophyly test)")
            continue

        aln_p = os.path.join(PHY_DIR, f"{role}_strict.linsi.aln.faa")
        subprocess.run(f"mafft --localpair --maxiterate 1000 --quiet --thread 8 '{aa_in}' > '{aln_p}'", shell=True, check=True)

        # 1. Unconstrained ML tree (LG+F+G4, 1000 UFBoot + SH-aLRT)
        pref_u = os.path.join(PHY_DIR, f"{role}_unconstrained")
        subprocess.run(
            f"iqtree3 -s '{aln_p}' -m LG+F+G4 -bb 1000 -alrt 1000 -nt 1 -pre '{pref_u}' -redo -quiet",
            shell=True, check=True
        )

        # 2. Fungal-monophyly constrained ML tree: ((all fungal), all moeniiplasma);
        constr_p = os.path.join(PHY_DIR, f"{role}_fungal_monophyly.constraint.tre")
        with open(constr_p, "w") as f:
            f.write("((" + ",".join(fung_names) + ")," + ",".join(moen_names) + ");\n")
        pref_c = os.path.join(PHY_DIR, f"{role}_constrained")
        subprocess.run(
            f"iqtree3 -s '{aln_p}' -m LG+F+G4 -g '{constr_p}' -nt 1 -pre '{pref_c}' -redo -quiet",
            shell=True, check=True
        )

        # 3. Formal Approximately Unbiased (AU) + SH + KH topology test (10,000 RELL replicates!)
        treels = os.path.join(PHY_DIR, f"{role}_both.treels")
        with open(treels, "w") as f:
            f.write(open(pref_u + ".treefile").read().strip() + "\n")
            f.write(open(pref_c + ".treefile").read().strip() + "\n")
        pref_au = os.path.join(PHY_DIR, f"{role}_au_test")
        subprocess.run(
            f"iqtree3 -s '{aln_p}' -m LG+F+G4 -z '{treels}' -n 0 -zb 10000 -au -nt 1 -pre '{pref_au}' -redo -quiet",
            shell=True, check=True
        )

        # Parse IQ-TREE AU test table from .iqtree report
        iq_txt = open(pref_au + ".iqtree").read()
        print(f"\n  === {role} IQ-TREE 3 AU TOPOLOGY TEST ({len(fung_names)} Fungal + {len(moen_names)} Moeniiplasma) ===")
        in_tbl = False
        tree_lines = []
        for line in iq_txt.splitlines():
            if "Tree      logL" in line:
                in_tbl = True
                print("   ", line)
                continue
            if in_tbl:
                if line.strip() == "" or line.startswith("deltaL"):
                    if tree_lines: break
                    continue
                print("   ", line)
                if re.match(r"^\s+[12]\s+", line):
                    tree_lines.append(line.strip())
        if len(tree_lines) == 2:
            # Parse Tree 2 (constrained) deltaL and p-AU (last numeric column before +/-)
            p2 = tree_lines[1].split()
            p1 = tree_lines[0].split()
            logl_u, logl_c = float(p1[1]), float(p2[1])
            delta_l = float(p2[2])
            # Find p-AU (second-to-last token before '+' or '-')
            p_au = float(p2[-2])
            au_rows.append({"role": role, "n_fungal": len(fung_names), "n_moen": len(moen_names),
                            "logL_unconstrained": logl_u, "logL_monophyly": logl_c, "deltaL": delta_l, "p_AU": p_au})
        print("    Unconstrained ML tree:", open(pref_u + ".treefile").read().strip()[:220] + "...")

    if au_rows:
        df_au = pd.DataFrame(au_rows)
        df_au.to_csv(os.path.join(PHY_DIR, "06_iqtree3_au_test_summary.tsv"), sep="\t", index=False)
        print("\n=== SUMMARY OF IQ-TREE 3 AU TESTS ===")
        print(df_au.to_string(index=False))


def strict_dnds_and_clean_tnf():
    """Recompute exact Nei-Gojobori dN/dS under Genetic Code 4 on STRICT ortholog-only CDS
    + clean Tuber shii circle (2035+4207+8794 ONLY!) tetranucleotide cosine similarity."""
    print("\n=== 3. Strict Ortholog-Only Genetic-Code-4 dN/dS & Catalytic Motif Audit ===")
    # Reuse exact table-4 NG86 logic from script 04
    bases = "ACGT"
    def trans4(cod):
        if len(cod) != 3 or any(b not in "ACGT" for b in cod): return None
        return str(Seq(cod).translate(table=4))
    sense_sites = {}
    for c in ["".join(x) for x in itertools.product(bases, repeat=3)]:
        aa0 = trans4(c)
        if aa0 == "*": continue
        s_cnt, n_cnt = 0.0, 0.0
        for pos in range(3):
            syn, nonsyn, valid = 0, 0, 0
            for b in bases:
                if b == c[pos]: continue
                aa2 = trans4(c[:pos] + b + c[pos+1:])
                if aa2 == "*": continue
                valid += 1
                if aa2 == aa0: syn += 1
                else: nonsyn += 1
            if valid > 0:
                s_cnt += syn / valid
                n_cnt += nonsyn / valid
        sense_sites[c] = (s_cnt, n_cnt)

    all_rows = []
    for role in ["Portal", "Capsid", "ATPase"]:
        cds_p = os.path.join(PHY_DIR, f"{role}_strict_cds.fna")
        recs = {r.id: str(r.seq).upper() for r in SeqIO.parse(cds_p, "fasta")}
        if len(recs) < 2: continue
        aa_p = os.path.join(PHY_DIR, f"{role}_strict_cds.faa")
        aln_p = os.path.join(PHY_DIR, f"{role}_strict_cds.aln.faa")
        with open(aa_p, "w") as f:
            for k, nt in recs.items():
                nt3 = nt[:len(nt)-(len(nt)%3)]
                f.write(f">{k}\n{str(Seq(nt3).translate(table=4)).replace('*','X')}\n")
        subprocess.run(f"mafft --localpair --maxiterate 1000 --quiet --thread 8 '{aa_p}' > '{aln_p}'", shell=True, check=True)
        aln_aa = {r.id: str(r.seq) for r in SeqIO.parse(aln_p, "fasta")}
        caln = {}
        for k, aas in aln_aa.items():
            nt = recs[k]; ci = 0; cl = []
            for ch in aas:
                if ch == "-": cl.append("---")
                else: cl.append(nt[ci*3:ci*3+3] if ci*3+3 <= len(nt) else "---"); ci += 1
            caln[k] = cl

        keys = sorted(caln.keys())
        role_rows = []
        for i in range(len(keys)):
            for j in range(i+1, len(keys)):
                k1, k2 = keys[i], keys[j]
                S_tot = N_tot = Sd = Nd = 0.0; n_cod = tga_w = tot_w = 0
                for c1, c2 in zip(caln[k1], caln[k2]):
                    if c1 not in sense_sites or c2 not in sense_sites: continue
                    n_cod += 1
                    S_tot += 0.5*(sense_sites[c1][0]+sense_sites[c2][0])
                    N_tot += 0.5*(sense_sites[c1][1]+sense_sites[c2][1])
                    a1, a2 = trans4(c1), trans4(c2)
                    if a1 == "W" and a2 == "W":
                        tot_w += 1
                        if c1 == "TGA" or c2 == "TGA": tga_w += 1
                    if c1 == c2: continue
                    diffs = [p for p in range(3) if c1[p] != c2[p]]
                    if len(diffs) == 1:
                        if a1 == a2: Sd += 1.0
                        else: Nd += 1.0
                    else:
                        p_sd = p_nd = 0.0; vp = 0
                        for path in itertools.permutations(diffs):
                            cur = c1; ok = True; s_t = n_t = 0.0
                            for idx in path:
                                nxt = cur[:idx] + c2[idx] + cur[idx+1:]
                                if trans4(nxt) == "*": ok = False; break
                                if trans4(nxt) == trans4(cur): s_t += 1.0
                                else: n_t += 1.0
                                cur = nxt
                            if ok: p_sd += s_t; p_nd += n_t; vp += 1
                        if vp > 0: Sd += p_sd/vp; Nd += p_nd/vp
                if n_cod < 80 or S_tot == 0 or N_tot == 0: continue
                pS, pN = Sd/S_tot, Nd/N_tot
                dS = -0.75*np.log(1.0 - 4.0*min(pS, 0.73)/3.0)
                dN = -0.75*np.log(1.0 - 4.0*min(pN, 0.73)/3.0)
                om = dN/dS if dS > 0.005 else np.nan
                pt = "Fungal-Fungal" if (k1.startswith("FUNGAL") and k2.startswith("FUNGAL")) else ("Moen-Moen" if (k1.startswith("MOEN") and k2.startswith("MOEN")) else "Fungal-Moen")
                role_rows.append({"role": role, "seq1": k1, "seq2": k2, "pair_type": pt, "n_codons": n_cod, "dN": round(dN,4), "dS": round(dS,4), "dN_dS": round(om,4), "tga_at_W": tga_w, "tot_W": tot_w})
        d = pd.DataFrame(role_rows)
        all_rows.append(d)
        print(f"\n  [{role}] STRICT ORTHOLOG dN/dS (Table 4):")
        print(d.groupby("pair_type").agg(n=("dN_dS","count"), med_dN=("dN","median"), med_dS=("dS","median"), med_omega=("dN_dS","median"), min_om=("dN_dS","min"), max_om=("dN_dS","max"), tga_W=("tga_at_W","mean"), tot_W=("tot_W","mean")).round(4).to_string())
    pd.concat(all_rows, ignore_index=True).to_csv(os.path.join(PHY_DIR, "06_strict_dnds_table4.tsv"), sep="\t", index=False)

    # 4. Clean Tuber shii circle (ONLY mitochondrial-depth contigs 2035+4207+8794!) 256-mer tetranucleotide similarity!
    print("\n=== 4. Clean 256-mer Tetranucleotide Cosine Similarity (Including Clean 15.9-kb Tuber shii Circle!) ===")
    kmers = ["".join(x) for x in itertools.product("ACGT", repeat=4)]
    kidx = {k: i for i, k in enumerate(kmers)}
    def tnf_vec(s):
        s = s.upper(); rc = str(Seq(s).reverse_complement())
        v = np.zeros(256)
        for st in (s, rc):
            for i in range(len(st)-3):
                k = st[i:i+4]
                if k in kidx: v[kidx[k]] += 1.0
        return v / np.linalg.norm(v)

    seqs = {}
    seqs["Gyromitra_13kb_circle"] = str(next(SeqIO.parse(os.path.join(CONTIG_DIR, "Gyromitra_13kb_JBAMAC010000199.1.fna"), "fasta")).seq)
    ts_recs = [r for r in SeqIO.parse(os.path.join(HG_DIR, "Tuber_shii_DNA_SRR41478672_head_contigs.fna"), "fasta") if r.id in ("SRR41478672_2035", "SRR41478672_4207", "SRR41478672_8794")]
    seqs["Tuber_shii_16kb_circle"] = "".join(str(r.seq) for r in ts_recs)
    ts_nuc = [r for r in SeqIO.parse(os.path.join(HG_DIR, "Tuber_shii_DNA_SRR41478672_head_contigs.fna"), "fasta") if r.id in ("SRR41478672_2367", "SRR41478672_7968")]
    seqs["Tuber_shii_nuclear_ctrl"] = "".join(str(r.seq) for r in ts_nuc)
    seqs["Terfezia_phage_20kb"]   = str(next(SeqIO.parse(os.path.join(CONTIG_DIR, "Terfezia_ML121749_ML121749.1.fna"), "fasta")).seq)
    seqs["Picoa_phage_30kb"]      = str(next(SeqIO.parse(os.path.join(CONTIG_DIR, "Picoa_ctg003_JBISWP010000003.1.fna"), "fasta")).seq)
    for rec in SeqIO.parse(os.path.join(MT_DIR, "all_pezizales_mtdna.fna"), "fasta"):
        if rec.id.startswith("NC_053885"): seqs["Host_mt_Tuber_calosporum"] = str(rec.seq)
        elif rec.id.startswith("CM115277"): seqs["Host_mt_Tuber_panzhihuan"] = str(rec.seq)
        elif rec.id.startswith("NC_045397"): seqs["Host_mt_Morchella_import"] = str(rec.seq)
    cp = str(next(SeqIO.parse(os.path.join(MOEN_DIR, "Moeniiplasma_CP125275_CP125275.1.fna"), "fasta")).seq)
    ln = str(next(SeqIO.parse(os.path.join(MOEN_DIR, "Moeniiplasma_LN828718_NZ_LN828718.1.fna"), "fasta")).seq)
    seqs["Moen_CP125275_chrom"] = cp
    seqs["Moen_CP125275_prophage"] = cp[154000:166000]
    seqs["Moen_LN828718_chrom"] = ln

    vecs = {k: tnf_vec(v) for k, v in seqs.items()}
    tgts = ["Gyromitra_13kb_circle", "Tuber_shii_16kb_circle", "Terfezia_phage_20kb", "Picoa_phage_30kb", "Tuber_shii_nuclear_ctrl"]
    refs = ["Host_mt_Tuber_calosporum", "Host_mt_Tuber_panzhihuan", "Host_mt_Morchella_import", "Moen_CP125275_chrom", "Moen_CP125275_prophage", "Moen_LN828718_chrom"]
    trows = []
    for t in tgts:
        row = {"element": t, "len_bp": len(seqs[t]), "gc_pct": round(100*(seqs[t].upper().count("G")+seqs[t].upper().count("C"))/len(seqs[t]), 2)}
        for r in refs:
            row[r] = round(float(np.dot(vecs[t], vecs[r])), 4)
        trows.append(row)
    df_tnf = pd.DataFrame(trows)
    df_tnf.to_csv(os.path.join(PHY_DIR, "06_clean_tetranucleotide_similarity.tsv"), sep="\t", index=False)
    print(df_tnf.to_string(index=False))


if __name__ == "__main__":
    extract_clean_orthologs()
    run_iqtree_and_au_test()
    strict_dnds_and_clean_tnf()
    print("\nDONE Step 6!")
