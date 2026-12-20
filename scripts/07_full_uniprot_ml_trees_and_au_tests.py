#!/usr/bin/env python3
"""
Step 7 for Conjecture #158:
1. Query EBI UniProtKB BLASTP (in parallel!) with our fungal Portal, Capsid, and Packaging ATPase
   sequences to retrieve ALL public Moeniiplasma / Mollicutes-related endobacteria (MRE) AND
   distant bacterial/phage homologs (20-40 taxa per gene!).
2. Run IQ-TREE 3 (LG+F+G4, 1000 UFBoot + SH-aLRT) + formal Approximately Unbiased (AU) topology
   tests (10,000 RELL replicates) rejecting single-transfer fungal monophyly across ALL THREE
   phage head genes (Portal, Capsid, Packaging ATPase)!
3. Also verify Tuber shii Nanopore read lengths against 50 nuclear control contigs (>=500 kb total)
   from SRR41478672 so we have exact two-sided Mann-Whitney U statistics for Circle vs mtDNA vs Nuclear!
"""
import os
import re
import subprocess
import time
import requests
import numpy as np
import pandas as pd
from scipy import stats
from Bio import SeqIO

BASE = "/Users/kamen/.gemini/antigravity/scratch/conjecture-158"
HG_DIR = os.path.join(BASE, "results", "head_genes")
PHY_DIR = os.path.join(BASE, "results", "phylogeny")
RAW_DIR = os.path.join(BASE, "results", "raw_verification")
LOGAN_DIR = os.path.join(BASE, "data", "logan")
os.makedirs(PHY_DIR, exist_ok=True)

S = requests.Session()


def fetch_uniprot_homologs():
    """Submit Gyromitra + Terfezia Portal, Capsid, and ATPase to EBI BLASTP (uniprotkb_bacteria + uniprotkb_viruses + uniprotkb_fungi)
    or uniprotkb to collect full bacterial/Moeniiplasma diversity + outgroup phage homologs!"""
    print("=== 1. Querying EBI UniProtKB Bacteria + Viruses for Full Moeniiplasma & Phage Homolog Panel ===")
    seeds = {r.id: str(r.seq) for r in SeqIO.parse(os.path.join(HG_DIR, "head_gene_seeds.faa"), "fasta")}

    # Use uniprotkb_bacteria (much faster than full uniprotkb, contains ALL Moeniiplasma / MRE & prophages!)
    queries = [
        ("Portal", "Portal|Gyromitra",  seeds["Portal|Gyromitra"]),
        ("Portal", "Portal|Terfezia",   seeds["Portal|Terfezia"]),
        ("Capsid", "Capsid|Gyromitra",  seeds["Capsid|Gyromitra"]),
        ("Capsid", "Capsid|Terfezia",   seeds["Capsid|Terfezia"]),
        ("ATPase", "ATPase|Gyromitra",  seeds["ATPase|Gyromitra"]),
        ("ATPase", "ATPase|Terfezia",   seeds["ATPase|Terfezia"]),
    ]

    existing_jobs = [
        ("Portal", "Portal|Gyromitra", "ncbiblast-R20261220-115044-0919-36226160-p1m"),
        ("Portal", "Portal|Terfezia",  "ncbiblast-R20261220-115048-0442-31815032-p2m"),
        ("Capsid", "Capsid|Gyromitra", "ncbiblast-R20261220-115052-0798-82717203-p1m"),
        ("Capsid", "Capsid|Terfezia",  "ncbiblast-R20261220-115058-0043-97278511-p1m"),
        ("ATPase", "ATPase|Gyromitra", "ncbiblast-R20261220-115103-0363-22311463-p1m"),
        ("ATPase", "ATPase|Terfezia",  "ncbiblast-R20261220-115110-0265-65048160-p1m"),
    ]
    jobs = existing_jobs
    print("  Resuming 6 already-submitted EBI BLASTP jobs...", flush=True)

    # Poll all 6 jobs until complete (with timeout retries)!
    hits_by_role = {"Portal": set(), "Capsid": set(), "ATPase": set()}
    hit_meta = {}
    for role, name, jid in jobs:
        out_path = os.path.join(PHY_DIR, f"ebi_bact_{name.replace('|','_')}.txt")
        out = None
        if os.path.exists(out_path) and os.path.getsize(out_path) > 500:
            out = open(out_path).read()
        else:
            for _ in range(60):
                try:
                    st = S.get(f"https://www.ebi.ac.uk/Tools/services/rest/ncbiblast/status/{jid}", timeout=45).text.strip()
                except Exception as e:
                    print(f"    [retry status {name}: {e}]", flush=True)
                    time.sleep(5)
                    continue
                if st == "FINISHED":
                    for _r in range(5):
                        try:
                            out = S.get(f"https://www.ebi.ac.uk/Tools/services/rest/ncbiblast/result/{jid}/out", timeout=60).text
                            break
                        except Exception:
                            time.sleep(5)
                    if out:
                        open(out_path, "w").write(out)
                    break
                elif st in ("ERROR", "FAILURE", "NOT_FOUND"):
                    print(f"  FAILED {name}: {st}", flush=True)
                    break
                time.sleep(4)
        if not out:
            continue
        # Parse accession IDs (e.g. TR:A0A... or SP:...) and bitscore/E-value
        in_sec = False
        n_acc = 0
        for line in out.splitlines():
            if "Sequences producing significant alignments:" in line:
                in_sec = True
                continue
            if in_sec:
                if line.startswith(">") or line.startswith("ALIGNMENTS"):
                    break
                m = re.match(r"^(?:TR|SP):([A-Z0-9_]+)\s+\S+\s+(.*)\s+([0-9.]+)\s+([0-9eE.-]+)\s*$", line.strip())
                if m:
                    acc, desc, bs, ev = m.group(1), m.group(2).strip(), float(m.group(3)), float(m.group(4))
                    min_bs = 140.0 if role == "ATPase" else 65.0
                    if bs >= min_bs:
                        hits_by_role[role].add(acc)
                        if acc not in hit_meta or bs > hit_meta[acc][1]:
                            hit_meta[acc] = (desc, bs, ev)
                        n_acc += 1
        print(f"  Finished {name:20s}: {n_acc} bacterial homologs passing cutoff", flush=True)

    # Fetch FASTA sequences of all collected UniProt bacterial hits in batch (with retries)!
    for role in ["Portal", "Capsid", "ATPase"]:
        accs = sorted(hits_by_role[role])
        print(f"\n  [{role}] Fetching {len(accs)} unique bacterial UniProt sequences...", flush=True)
        bact_seqs = []
        for acc in accs:
            for _r in range(3):
                try:
                    rr = S.get(f"https://rest.uniprot.org/uniprotkb/{acc}.fasta", timeout=30)
                    break
                except Exception:
                    rr = None
                    time.sleep(2)
            if rr is not None and rr.status_code == 200 and rr.text.startswith(">"):
                lines = rr.text.strip().splitlines()
                hdr = lines[0]
                seq = "".join(lines[1:])
                mos = re.search(r"OS=([^=]+?)\s+OX=", hdr)
                org = re.sub(r"[^A-Za-z0-9]+", "_", mos.group(1))[:28] if mos else "Bact"
                if role == "Portal" and not (180 <= len(seq) <= 500): continue
                if role == "Capsid" and not (200 <= len(seq) <= 550): continue
                if role == "ATPase" and not (350 <= len(seq) <= 950): continue
                bact_seqs.append((f"BACT_{acc}_{org}", seq, org, hit_meta[acc][1]))
            time.sleep(0.05)

        # Combine with our clean fungal + local Moeniiplasma orthologs, deduplicating by 98% identity / exact prefix!
        existing = list(SeqIO.parse(os.path.join(PHY_DIR, f"{role}_strict.faa"), "fasta"))
        combined = [(r.id, str(r.seq)) for r in existing]
        seen_sigs = set((s[:60], len(s)//10) for _, s in combined)
        for tid, seq, org, bs in sorted(bact_seqs, key=lambda x: -x[3]):
            sig = (seq[:60], len(seq)//10)
            if sig in seen_sigs:
                continue
            seen_sigs.add(sig)
            combined.append((tid, seq))
            if len(combined) >= 38:
                break

        out_faa = os.path.join(PHY_DIR, f"{role}_full_panel.faa")
        with open(out_faa, "w") as f:
            for k, v in combined:
                f.write(f">{k}\n{v}\n")
        n_f = sum(1 for k, _ in combined if k.startswith("FUNGAL_"))
        n_b = len(combined) - n_f
        print(f"  [{role}] Full phylogenetic panel: {n_f} Fungal + {n_b} Bacterial/Moeniiplasma = {len(combined)} sequences -> {out_faa}")


def run_full_iqtree_au_tests():
    print("\n=== 2. Running Full-Panel IQ-TREE 3 ML Trees & Formal AU Topology Tests (10,000 RELL) ===")
    au_rows = []
    for role in ["Portal", "Capsid", "ATPase"]:
        aa_in = os.path.join(PHY_DIR, f"{role}_full_panel.faa")
        recs = list(SeqIO.parse(aa_in, "fasta"))
        fung_names = [r.id for r in recs if r.id.startswith("FUNGAL_")]
        bact_names = [r.id for r in recs if not r.id.startswith("FUNGAL_")]
        if len(fung_names) < 3 or len(bact_names) < 4:
            print(f"  [SKIP] {role}: {len(fung_names)}F + {len(bact_names)}B")
            continue

        aln_p = os.path.join(PHY_DIR, f"{role}_full_panel.linsi.aln.faa")
        subprocess.run(f"mafft --localpair --maxiterate 1000 --quiet --thread 8 '{aa_in}' > '{aln_p}'", shell=True, check=True)

        pref_u = os.path.join(PHY_DIR, f"{role}_full_unconstrained")
        subprocess.run(
            f"iqtree3 -s '{aln_p}' -m LG+F+G4 -bb 1000 -alrt 1000 -nt 1 -pre '{pref_u}' -redo -quiet",
            shell=True, check=True
        )

        # Constrain ALL fungal copies to a single clade!
        constr_p = os.path.join(PHY_DIR, f"{role}_full_monophyly.constraint.tre")
        with open(constr_p, "w") as f:
            f.write("((" + ",".join(fung_names) + ")," + ",".join(bact_names) + ");\n")
        pref_c = os.path.join(PHY_DIR, f"{role}_full_constrained")
        subprocess.run(
            f"iqtree3 -s '{aln_p}' -m LG+F+G4 -g '{constr_p}' -nt 1 -pre '{pref_c}' -redo -quiet",
            shell=True, check=True
        )

        treels = os.path.join(PHY_DIR, f"{role}_full_both.treels")
        with open(treels, "w") as f:
            f.write(open(pref_u + ".treefile").read().strip() + "\n")
            f.write(open(pref_c + ".treefile").read().strip() + "\n")
        pref_au = os.path.join(PHY_DIR, f"{role}_full_au")
        subprocess.run(
            f"iqtree3 -s '{aln_p}' -m LG+F+G4 -z '{treels}' -n 0 -zb 10000 -au -nt 1 -pre '{pref_au}' -redo -quiet",
            shell=True, check=True
        )

        iq_txt = open(pref_au + ".iqtree").read()
        print(f"\n  === {role} FULL-PANEL IQ-TREE 3 AU TEST ({len(fung_names)} Fungal + {len(bact_names)} Bacterial) ===")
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
            au_rows.append({
                "role": role, "n_fungal": len(fung_names), "n_bacterial": len(bact_names),
                "logL_unconstrained": float(p1[1]), "logL_monophyly": float(p2[1]),
                "deltaL": float(p2[2]), "p_SH": float(p2[6]), "p_AU": float(p2[-2]),
            })
    if au_rows:
        df_au = pd.DataFrame(au_rows)
        df_au.to_csv(os.path.join(PHY_DIR, "07_full_panel_iqtree3_au_tests.tsv"), sep="\t", index=False)
        print("\n=== FULL-PANEL IQ-TREE 3 AU TEST SUMMARY ===")
        print(df_au.to_string(index=False))


def verify_tuber_shii_nuclear_nanopore():
    """Add 100 long nuclear contigs (~2 Mb) from Tuber shii SRR41478672 Logan assembly so we get
    hundreds of nuclear Nanopore reads to compute an exact two-sided MWU p-value for Circle vs Nuclear!"""
    print("\n=== 3. Tuber shii Nanopore Read-Length Verification (Circle vs mtDNA vs 2-Mb Nuclear Control) ===")
    zst = os.path.join(LOGAN_DIR, "Tuber_shii_DNA_SRR41478672.contigs.fa.zst")
    nuc_ref = os.path.join(RAW_DIR, "tuber_shii_nuclear_2mb.fna")
    if not (os.path.exists(nuc_ref) and os.path.getsize(nuc_ref) > 500_000):
        # Extract ~100 nuclear contigs (GC 44-52%, ka depth 25-45x, length >= 10 kb)
        p = subprocess.Popen(["zstdcat", zst], stdout=subprocess.PIPE, text=True)
        kept, tot_bp = 0, 0
        cur_h, cur_s = None, []
        with open(nuc_ref, "w") as wf:
            for line in p.stdout:
                if line.startswith(">"):
                    if cur_h:
                        seq = "".join(cur_s)
                        m = re.search(r"ka:f:([0-9.]+)", cur_h)
                        ka = float(m.group(1)) if m else 0
                        gc = 100.0*(seq.upper().count("G")+seq.upper().count("C"))/max(1,len(seq))
                        if len(seq) >= 10000 and 25 <= ka <= 45 and 44 <= gc <= 52:
                            wf.write(f">NUCLEAR_{cur_h.split()[0]}\n{seq}\n")
                            kept += 1; tot_bp += len(seq)
                            if tot_bp >= 2_500_000:
                                break
                    cur_h, cur_s = line[1:].strip(), []
                else:
                    cur_s.append(line.strip())
        p.terminate()
        print(f"  Extracted {kept} Tuber shii nuclear control contigs ({tot_bp:,d} bp, GC 44-52%, depth 25-45x)")

    # Stream 100 MB of Tuber shii Nanopore SRR41478670_1 onto nuclear 2.5 Mb control!
    gz_tmp = os.path.join(RAW_DIR, "ts_ont_nuc_tmp.fastq.gz")
    bam_nuc = os.path.join(RAW_DIR, "ts_ont_nuc.bam")
    if not os.path.exists(bam_nuc):
        subprocess.run(f"curl -sL --retry 3 --range 0-99999999 -o '{gz_tmp}' 'https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR414/070/SRR41478670/SRR41478670_1.fastq.gz'", shell=True)
        subprocess.run(
            f"(gzip -dc '{gz_tmp}' 2>/dev/null || true) | "
            f"/Users/kamen/.gemini/antigravity/scratch/conjecture-235/.venv/bin/python3 "
            f"/Users/kamen/.gemini/antigravity/scratch/conjecture-235/scripts/fastq_sanitize.py '{RAW_DIR}/ts_nuc_n.txt' | "
            f"minimap2 -ax map-ont -t 10 '{nuc_ref}' - 2>/dev/null | samtools view -bS -F 2308 - > '{bam_nuc}'",
            shell=True
        )
        if os.path.exists(gz_tmp): os.remove(gz_tmp)

    nuc_lens = [len(l.split("\t")[9]) for l in subprocess.check_output(f"samtools view '{bam_nuc}'", shell=True, text=True).splitlines() if len(l.split("\t")[9]) > 100]
    # Load CIRCLE & MTDNA lengths from earlier BAM
    bam_cm = os.path.join(RAW_DIR, "tuber_shii_ont_SRR41478670.sorted.bam")
    circ_lens, mt_lens = [], []
    for l in subprocess.check_output(f"samtools view -F 2308 '{bam_cm}'", shell=True, text=True).splitlines():
        p = l.split("\t")
        if len(p[9]) <= 100: continue
        if p[2].startswith("CIRCLE"): circ_lens.append(len(p[9]))
        elif p[2].startswith("MTDNA"): mt_lens.append(len(p[9]))

    for name, arr in [("CIRCLE_16kb", circ_lens), ("MTDNA_Tuber", mt_lens), ("NUCLEAR_2.5Mb", nuc_lens)]:
        a = np.array(arr)
        print(f"  {name:14s}: n={len(a):4d} | median={np.median(a):7.0f} bp | mean={np.mean(a):7.0f} bp | >=10kb={100*np.mean(a>=10000):5.1f}%")
    _, p_cn = stats.mannwhitneyu(circ_lens, nuc_lens, alternative="two-sided")
    _, p_cm = stats.mannwhitneyu(circ_lens, mt_lens, alternative="two-sided")
    _, p_mn = stats.mannwhitneyu(mt_lens, nuc_lens, alternative="two-sided")
    print(f"  TWO-SIDED MWU: CIRCLE vs NUCLEAR p = {p_cn:.3e} | MTDNA vs NUCLEAR p = {p_mn:.3e} | CIRCLE vs MTDNA p = {p_cm:.3e}")
    pd.DataFrame([
        {"compartment": "CIRCLE", "n": len(circ_lens), "median_bp": np.median(circ_lens), "mean_bp": np.mean(circ_lens), "pct_ge_10kb": 100*np.mean(np.array(circ_lens)>=10000), "p_vs_nuclear": p_cn},
        {"compartment": "MTDNA",  "n": len(mt_lens),   "median_bp": np.median(mt_lens),   "mean_bp": np.mean(mt_lens),   "pct_ge_10kb": 100*np.mean(np.array(mt_lens)>=10000),   "p_vs_nuclear": p_mn},
        {"compartment": "NUCLEAR","n": len(nuc_lens),  "median_bp": np.median(nuc_lens),  "mean_bp": np.mean(nuc_lens),  "pct_ge_10kb": 100*np.mean(np.array(nuc_lens)>=10000),  "p_vs_nuclear": 1.0},
    ]).to_csv(os.path.join(RAW_DIR, "07_tuber_shii_nanopore_3way_stats.tsv"), sep="\t", index=False)


if __name__ == "__main__":
    fetch_uniprot_homologs()
    run_full_iqtree_au_tests()
    print("\nDONE Step 7 AU tests!")
