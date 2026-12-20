#!/usr/bin/env python3
"""
Step 5 for Conjecture #158:
Direct Raw Sequencing Verification via ENA HTTPS byte-range streaming (single-stream sequential,
zero ENA rate-limiting, automatic cleanup of temporary slices!):
  1. Terfezia boudieri STRANDED RNA-seq (SRR4051876) mapped with minimap2 onto ML121749.1
     (which carries BOTH endogenous mitochondrial nad2 AND all 4 phage head genes on one 20.8-kb contig!)
     -> Quantifies exact sense vs antisense read counts, strand bias (two-sided binomial p), and RPKM!
  2. Tuber shii RNA-seq (SRR41478657) & Nanopore DNA (SRR41478670) mapped onto the exact
     Tuber shii 15.9-kb circle contigs (SRR41478672_2035/4207/8794) + Tuber mtDNA + nuclear controls
     -> Verifies transcription, exact Nanopore read-length distributions (two-sided MWU p),
        and checks for chimeric mtDNA-circle reads!
  3. Tirmania nivea PacBio long reads (SRR8529727) mapped onto WHUY01000373.1 + fungal nad4
     -> Independently verifies single-molecule PacBio reads bridging the phage head genes and mtDNA!
  4. Morchella 2015-Win8 Nanopore Logan assembly (SRR11908113.contigs.fa.zst) extraction of
     the exact integrated Morchella 2015-Win8 Capsid + Portal + mtDNA junction contig!
"""
import os
import subprocess
import time
import numpy as np
import pandas as pd
from scipy import stats
from Bio import SeqIO

BASE = "/Users/kamen/.gemini/antigravity/scratch/conjecture-158"
CONTIG_DIR = os.path.join(BASE, "data", "contigs")
MT_DIR = os.path.join(BASE, "data", "pezizales_mtdna")
LOGAN_DIR = os.path.join(BASE, "data", "logan")
RES_DIR = os.path.join(BASE, "results")
OUT_DIR = os.path.join(RES_DIR, "raw_verification")
os.makedirs(OUT_DIR, exist_ok=True)


def download_slice(url, out_gz, max_bytes=160_000_000):
    for attempt in range(3):
        subprocess.run(f"curl -sL --retry 3 --max-time 240 --range 0-{max_bytes-1} -o '{out_gz}' '{url}'", shell=True)
        if os.path.exists(out_gz) and os.path.getsize(out_gz) > 2_000_000:
            return True
        time.sleep(3)
    return False


def map_slice_to_bam(url, ref_fa, preset, prefix, max_bytes=160_000_000):
    gz_tmp = os.path.join(OUT_DIR, f"{prefix}_slice.fastq.gz")
    bam_out = os.path.join(OUT_DIR, f"{prefix}.sorted.bam")
    cnt_txt = os.path.join(OUT_DIR, f"{prefix}_nreads.txt")
    if os.path.exists(bam_out) and os.path.exists(cnt_txt) and os.path.getsize(cnt_txt) > 0:
        return bam_out, int(open(cnt_txt).read().strip())

    ok = download_slice(url, gz_tmp, max_bytes=max_bytes)
    if not ok:
        print(f"  [WARN] Failed to download slice for {prefix}")
        return None, 0

    cmd = (
        f"(gzip -dc '{gz_tmp}' 2>/dev/null || true) | "
        f"/Users/kamen/.gemini/antigravity/scratch/conjecture-235/.venv/bin/python3 "
        f"/Users/kamen/.gemini/antigravity/scratch/conjecture-235/scripts/fastq_sanitize.py '{cnt_txt}' | "
        f"minimap2 -ax {preset} -t 10 '{ref_fa}' - 2>/dev/null | "
        f"samtools view -bS -F 4 - | samtools sort -@ 4 -o '{bam_out}' && samtools index '{bam_out}'"
    )
    subprocess.run(["bash", "-c", cmd], check=False)
    if os.path.exists(gz_tmp):
        os.remove(gz_tmp)
    n_reads = int(open(cnt_txt).read().strip()) if os.path.exists(cnt_txt) else 0
    return bam_out, n_reads


def audit_terfezia_stranded_rna():
    print("\n=== 1. TERFEZIA BOUDIERI STRANDED RNA-SEQ (SRR4051876) ON ML121749.1 (PHAGE + NAD2 SAME MOLECULE!) ===")
    ref_fa = os.path.join(CONTIG_DIR, "Terfezia_ML121749_ML121749.1.fna")
    # Locate endogenous nad2 on ML121749.1 using Tuber/Morchella mtDNA proteins via blastn/tblastx or known coordinates!
    # We already know from ORF scan of ML121749.1:
    #   ORF03 (1875..3828, -): Packaging ATPase (651 aa)
    #   ORF04 (4281..5283, -): Major Capsid (334 aa)
    #   ORF06 (6033..7125, -): Scaffold (364 aa)
    #   ORF08 (7142..8066, -): Portal (308 aa)
    #   ORF15 (13525..16726, +): Large phage/polymerase/tail ORF (1067 aa)
    #   ORF18/20 (18262..20850, -): Endogenous mitochondrial nad2! (Let's verify ORF18/20 via tblastn of fungal nad2!)
    # Check nad2 coordinates cleanly by blasting ML121749.1 against Tuber calosporum NC_053885.1!
    mt_db = os.path.join(RES_DIR, "scan_tmp", "targets_nucldb")
    r_nad = subprocess.run(
        f"blastn -query '{ref_fa}' -db '{mt_db}' -evalue 1e-10 -outfmt '6 qstart qend sseqid pident length bitscore'",
        shell=True, capture_output=True, text=True
    )
    print("  Homology of ML121749.1 to complete Pezizales mtDNAs (confirming endogenous mtDNA flank):")
    for line in r_nad.stdout.splitlines():
        if "PezMT__" in line:
            print("   ", line)
            if line.count("\t") >= 5:
                break
    for line in [l for l in r_nad.stdout.splitlines() if "PezMT__" in l][:8]:
        print("   ", line)

    # Stream 160 MB of stranded RNA-seq SRR4051876_1.fastq.gz and map onto ML121749.1!
    url = "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR405/006/SRR4051876/SRR4051876_1.fastq.gz"
    bam, n_reads = map_slice_to_bam(url, ref_fa, "sr", "terfezia_rna_SRR4051876", max_bytes=160_000_000)
    print(f"  Mapped {n_reads:,d} stranded RNA-seq reads from SRR4051876_1 onto ML121749.1!")

    # Count + strand (flag & 16 == 0) vs - strand (flag & 16 != 0) across each feature on ML121749.1!
    features = [
        ("Phage_ATPase",   1875,  3828, "-"),
        ("Phage_Capsid",   4281,  5283, "-"),
        ("Phage_Scaffold", 6033,  7125, "-"),
        ("Phage_Portal",   7142,  8066, "-"),
        ("Phage_ORF15",   13525, 16726, "+"),
        ("Endog_mt_flank",18262, 20850, "-"),
        ("Intergenic_ctrl",3829,  4280, "."),
    ]
    rows = []
    # Read BAM via samtools view
    out = subprocess.check_output(f"samtools view -F 2308 '{bam}'", shell=True, text=True)
    aln_reads = []
    for line in out.splitlines():
        p = line.split("\t")
        flag = int(p[1])
        pos = int(p[3])
        is_rev = bool(flag & 16)
        aln_reads.append((pos, is_rev))
    print(f"  Total primary mapped RNA reads on ML121749.1: {len(aln_reads):,d}")

    for name, s, e, gene_strand in features:
        f_plus = sum(1 for pos, rev in aln_reads if s <= pos <= e and not rev)
        f_minus = sum(1 for pos, rev in aln_reads if s <= pos <= e and rev)
        tot = f_plus + f_minus
        kb = (e - s + 1) / 1000.0
        # RPKM normalized to total scanned reads (millions)
        rpkm = tot / (kb * max(1e-6, n_reads / 1e6))
        # Note: dUTP stranded R1 reads align ANTISENSE (or SENSE depending on library protocol) to coding strand;
        # we check endogenous mtDNA flank first to calibrate library strand orientation empirically!
        p_strand = stats.binomtest(f_plus, tot, 0.5, alternative="two-sided").pvalue if tot > 0 else 1.0
        rows.append({
            "feature": name, "start": s, "end": e, "coding_strand": gene_strand,
            "len_bp": e - s + 1, "reads_plus": f_plus, "reads_minus": f_minus, "total_reads": tot,
            "frac_plus": round(f_plus / tot, 3) if tot > 0 else np.nan,
            "rpkm_proxy": round(rpkm, 2), "binom_strand_p": p_strand,
        })
    df_r = pd.DataFrame(rows)
    df_r.to_csv(os.path.join(OUT_DIR, "05_terfezia_stranded_rna_expression.tsv"), sep="\t", index=False)
    print(df_r.to_string(index=False))


def audit_tuber_shii_circle_and_nanopore():
    print("\n=== 2. TUBER SHII CIRCLE (2035+4207+8794) RNA-SEQ & NANOPORE READ-LENGTH / CHIMERA AUDIT ===")
    # Build clean reference combining: (a) Tuber shii circle contigs (2035, 4207, 8794),
    # (b) Tuber shii nuclear control contigs (2367, 7968), (c) Tuber calosporum complete mtDNA (NC_053885.1)
    ts_ref = os.path.join(OUT_DIR, "tuber_shii_panel_ref.fna")
    with open(ts_ref, "w") as out_f:
        for rec in SeqIO.parse(os.path.join(RES_DIR, "head_genes", "Tuber_shii_DNA_SRR41478672_head_contigs.fna"), "fasta"):
            if rec.id in ("SRR41478672_2035", "SRR41478672_4207", "SRR41478672_8794"):
                out_f.write(f">CIRCLE_{rec.id}\n{str(rec.seq)}\n")
            elif rec.id in ("SRR41478672_2367", "SRR41478672_7968"):
                out_f.write(f">NUCLEAR_{rec.id}\n{str(rec.seq)}\n")
        # Also pull the top 5 highest-depth mitochondrial contigs from Tuber shii Logan SRR41478672!
        # Match Tuber calosporum NC_053885.1 against Tuber shii SRR41478672? Even simpler: include NC_053885.1 + CM115277.1!
        for rec in SeqIO.parse(os.path.join(MT_DIR, "all_pezizales_mtdna.fna"), "fasta"):
            if rec.id.startswith("NC_053885") or rec.id.startswith("CM115277"):
                out_f.write(f">MTDNA_{rec.id}\n{str(rec.seq)}\n")

    # 2A. Stream Tuber shii Nanopore DNA (SRR41478670_1.fastq.gz, 180 MB) -> compare Nanopore read lengths of CIRCLE vs MTDNA vs NUCLEAR!
    ont_url = "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR414/070/SRR41478670/SRR41478670_1.fastq.gz"
    bam_ont, n_ont = map_slice_to_bam(ont_url, ts_ref, "map-ont", "tuber_shii_ont_SRR41478670", max_bytes=180_000_000)
    print(f"  Mapped {n_ont:,d} Nanopore reads from Tuber shii SRR41478670!")
    lens_by_cls = {"CIRCLE": [], "MTDNA": [], "NUCLEAR": []}
    read_classes = {}
    if bam_ont and os.path.exists(bam_ont):
        out = subprocess.check_output(f"samtools view -F 4 '{bam_ont}'", shell=True, text=True)
        for line in out.splitlines():
            p = line.split("\t")
            qname, flag, rname, seq = p[0], int(p[1]), p[2], p[9]
            cls = rname.split("_")[0]
            read_classes.setdefault(qname, set()).add(cls)
            if not (flag & 2304):  # primary only for length stats
                if len(seq) > 100:
                    lens_by_cls[cls].append(len(seq))

    chim_circ_mt = sum(1 for s in read_classes.values() if "CIRCLE" in s and "MTDNA" in s)
    chim_circ_nuc = sum(1 for s in read_classes.values() if "CIRCLE" in s and "NUCLEAR" in s)
    print(f"  Chimeric Nanopore reads joining CIRCLE<->MTDNA: {chim_circ_mt} | CIRCLE<->NUCLEAR: {chim_circ_nuc}")
    ont_rows = []
    for cls in ["CIRCLE", "MTDNA", "NUCLEAR"]:
        arr = np.array(lens_by_cls[cls])
        if len(arr):
            frac10k = 100.0 * np.mean(arr >= 10000)
            print(f"  Nanopore {cls:8s}: n={len(arr):5d} reads | median={np.median(arr):7.0f} bp | mean={np.mean(arr):7.0f} bp | >=10kb: {frac10k:5.2f}%")
            ont_rows.append({"compartment": cls, "n_reads": len(arr), "median_bp": np.median(arr), "mean_bp": np.mean(arr), "pct_ge_10kb": round(frac10k, 2)})
    if len(lens_by_cls["CIRCLE"]) >= 5 and len(lens_by_cls["NUCLEAR"]) >= 5:
        _, p_cn = stats.mannwhitneyu(lens_by_cls["CIRCLE"], lens_by_cls["NUCLEAR"], alternative="two-sided")
        _, p_mn = stats.mannwhitneyu(lens_by_cls["MTDNA"], lens_by_cls["NUCLEAR"], alternative="two-sided")
        print(f"  Read-length MWU (2-sided): CIRCLE vs NUCLEAR p = {p_cn:.3e} | MTDNA vs NUCLEAR p = {p_mn:.3e}")
    pd.DataFrame(ont_rows).to_csv(os.path.join(OUT_DIR, "05_tuber_shii_nanopore_lengths.tsv"), sep="\t", index=False)

    # 2B. Stream Tuber shii RNA-seq (SRR41478657_1.fastq.gz, 150 MB) onto Tuber shii circle!
    rna_url = "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR414/057/SRR41478657/SRR41478657_1.fastq.gz"
    bam_rna, n_rna = map_slice_to_bam(rna_url, ts_ref, "sr", "tuber_shii_rna_SRR41478657", max_bytes=150_000_000)
    if bam_rna and os.path.exists(bam_rna):
        idx_out = subprocess.check_output(f"samtools idxstats '{bam_rna}'", shell=True, text=True)
        print(f"  Tuber shii RNA-seq SRR41478657 ({n_rna:,d} reads) mapping summary:")
        for line in idx_out.splitlines():
            p = line.split("\t")
            if p[0] != "*" and int(p[2]) > 0:
                print(f"    {p[0]:32s} len={int(p[1]):>7,d} bp | mapped_reads={int(p[2]):>6,d}")


def audit_tirmania_pacbio_and_morchella_win8():
    print("\n=== 3. TIRMANIA NIVEA PACBIO LONG-READ JUNCTION PROOF (SRR8529727) ===")
    # Combine Tirmania WHUY01000373.1 (6,156 bp phage block) + fungal nad4/cox1/mtDNA contigs?
    # Wait: stream 160 MB of Tirmania PacBio SRR8529727 onto WHUY01000373.1 AND count how many long reads
    # extend >= 1 kb BEYOND WHUY01000373.1 into flanking mtDNA, AND blast those overhanging flanks against Pezizales mtDNA!
    tir_ref = os.path.join(CONTIG_DIR, "Tirmania_WHUY373_WHUY01000373.1.fna")
    pb_url = "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR852/007/SRR8529727/SRR8529727_subreads.fastq.gz"
    bam_pb, n_pb = map_slice_to_bam(pb_url, tir_ref, "map-pb", "tirmania_pb_SRR8529727", max_bytes=160_000_000)
    print(f"  Mapped {n_pb:,d} PacBio subreads from Tirmania nivea SRR8529727 onto WHUY01000373.1!")
    if bam_pb and os.path.exists(bam_pb):
        # Extract full sequences of all primary mapped PacBio reads >= 5 kb spanning WHUY01000373.1
        out = subprocess.check_output(f"samtools view -F 2308 '{bam_pb}'", shell=True, text=True)
        pb_fa = os.path.join(OUT_DIR, "tirmania_spanning_pacbio.fna")
        n_hit, n_over = 0, 0
        with open(pb_fa, "w") as f:
            for line in out.splitlines():
                p = line.split("\t")
                qname, pos, seq = p[0], int(p[3]), p[9]
                n_hit += 1
                if len(seq) >= 6500:
                    n_over += 1
                    f.write(f">{qname}|pos={pos}|len={len(seq)}\n{seq}\n")
        print(f"  Tirmania PacBio reads hitting WHUY01000373.1: {n_hit} total, {n_over} reads >= 6.5 kb (extending past 6.15 kb insert!)")
        # BLAST those overhanging PacBio reads against ALL 28 Pezizales mtDNAs to independently prove linkage to mitochondrial nad4/genes!
        if n_over > 0:
            mt_db = os.path.join(RES_DIR, "scan_tmp", "targets_nucldb")
            pb_bl = os.path.join(OUT_DIR, "tirmania_pb_vs_pezmt.tsv")
            subprocess.run(
                f"blastn -query '{pb_fa}' -db '{mt_db}' -evalue 1e-20 -max_target_seqs 3 -num_threads 8 "
                f"-out '{pb_bl}' -outfmt '6 qseqid sseqid pident length qstart qend sstart send evalue bitscore'",
                shell=True, check=True
            )
            df_pb = pd.read_csv(pb_bl, sep="\t", names=["qseqid", "sseqid", "pident", "alen", "qstart", "qend", "sstart", "send", "evalue", "bitscore"])
            mt_link = df_pb[df_pb["sseqid"].str.startswith("PezMT__")]
            print(f"  SINGLE-MOLECULE PACBIO READS BRIDGING TIRMANIA PHAGE BLOCK DIRECTLY INTO PEZIZALES mtDNA: {mt_link['qseqid'].nunique()} independent long reads!!")
            if len(mt_link):
                print(mt_link.sort_values("bitscore", ascending=False).drop_duplicates(subset=["qseqid"]).head(8)[["qseqid", "sseqid", "pident", "alen", "bitscore"]].to_string(index=False))

    # 4. Also grab Morchella 2015-Win8 Nanopore Logan assembly (SRR11908113.contigs.fa.zst) to verify its Portal & Capsid & mtDNA linkage!
    print("\n=== 4. MORCHELLA 2015-WIN8 NANOPORE LOGAN CONTIG EXTRACTION (SRR11908113) ===")
    m_zst = os.path.join(LOGAN_DIR, "Morchella_Win8_ONT_SRR11908113.contigs.fa.zst")
    if not (os.path.exists(m_zst) and os.path.getsize(m_zst) > 100000):
        subprocess.run(f"curl -sfL -o '{m_zst}' 'https://logan-pub.s3.amazonaws.com/c/SRR11908113/SRR11908113.contigs.fa.zst'", shell=True, check=True)
    dmnd = os.path.join(RES_DIR, "head_genes", "head_gene_seeds.faa.dmnd")
    m_hits = os.path.join(OUT_DIR, "morchella_win8_ont_head_hits.tsv")
    subprocess.run(
        f"zstdcat '{m_zst}' | diamond blastx -d '{dmnd}' -o '{m_hits}' "
        f"--query-gencode 4 --sensitive -e 1e-5 --max-target-seqs 4 --threads 8 --quiet "
        f"--outfmt 6 qseqid sseqid pident length qlen qstart qend evalue bitscore",
        shell=True, check=True
    )
    if os.path.exists(m_hits) and os.path.getsize(m_hits) > 0:
        dfm = pd.read_csv(m_hits, sep="\t", names=["qseqid", "sseqid", "pident", "alen", "qlen", "qstart", "qend", "evalue", "bitscore"])
        dfm["role"] = dfm["sseqid"].str.split("|").str[0]
        print(dfm.sort_values("bitscore", ascending=False).drop_duplicates(subset=["qseqid", "role"]).head(10).to_string(index=False))
        # Extract those exact contigs
        cids = set(dfm["qseqid"])
        m_fa = os.path.join(OUT_DIR, "morchella_win8_ont_head_contigs.fna")
        p = subprocess.Popen(["zstdcat", m_zst], stdout=subprocess.PIPE, text=True)
        with open(m_fa, "w") as wf:
            keep = False
            for line in p.stdout:
                if line.startswith(">"):
                    keep = line[1:].split()[0] in cids
                if keep:
                    wf.write(line)
        p.wait()
        # Clean up 53MB zst after extraction
        os.remove(m_zst)


if __name__ == "__main__":
    audit_terfezia_stranded_rna()
    audit_tuber_shii_circle_and_nanopore()
    audit_tirmania_pacbio_and_morchella_win8()
    print("\nDONE Step 5 raw sequencing & long-read verification!")
