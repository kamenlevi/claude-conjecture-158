#!/usr/bin/env python3
"""R13 (fixer): script the two analyses whose numbers were previously only archived outputs.

(1) Tirmania PacBio read SRR8529727.23354 (7,900 bp) vs the 18 T. calosporum mitochondrial proteins: blastx (genetic code 4),
    to reproduce the nad4 alignment (read positions 663-1,630; 50.3% identity; E = 1.65e-56) quoted in the paper.
(2) Terfezia RNA-library contigs (Logan, SRR4051876) vs the contig ML121749.1: blastn of every RNA contig, to reproduce the number
    of contigs aligned (38), their identity and the fraction of the 20,850-bp contig they cover.

Both read only files already in the project (results/raw_verification, data/logan).  Run:  nice -n 15 python3 -I audit/fixer/r13_adhoc_reruns.py
Outputs: audit/fixer/r13_pacbio_blastx.tsv  r13_rna_contigs_vs_ML121749.tsv  (stdout in r13_adhoc_reruns.out)
"""
import subprocess, shutil
from pathlib import Path
import pandas as pd

FIX = Path(__file__).resolve().parent
BASE = FIX.parents[1]
RAW = BASE / "results" / "raw_verification"
TMP = FIX / "tmp"; TMP.mkdir(exist_ok=True)

# ---- (1) blastx
prot = RAW / "tuber_calosporum_mt_prots.faa"
db = TMP / "tcal_mt_prots"
subprocess.run(["makeblastdb", "-in", str(prot), "-dbtype", "prot", "-out", str(db)], check=True, stdout=subprocess.DEVNULL)
cols = "qseqid sseqid pident length qstart qend evalue bitscore"
out = subprocess.run(["blastx", "-query", str(RAW / "tirmania_spanning_pacbio.fna"), "-db", str(db), "-query_gencode", "4", "-evalue", "1e-5",
                      "-outfmt", "6 " + cols], check=True, capture_output=True, text=True).stdout
rows = [l.split("\t") for l in out.strip().splitlines()]
bx = pd.DataFrame(rows, columns=cols.split())
for c in ("pident", "length", "qstart", "qend", "evalue", "bitscore"): bx[c] = pd.to_numeric(bx[c])
bx["sseqid"] = bx["sseqid"].str.extract(r"\[gene=([^\]]+)\]")[0].fillna(bx["sseqid"])
bx = bx.sort_values("evalue"); bx.to_csv(FIX / "r13_pacbio_blastx.tsv", sep="\t", index=False)
print("=== (1) PacBio read vs 18 T. calosporum mt proteins ===")
print("plain BLASTX (genetic code 4):"); print(bx.head(6).to_string(index=False))
# frameshift-aware DIAMOND blastx (-F 15), the setting that reproduces the first-analysis alignment; PacBio CLR reads carry many indels
dm = TMP / "tcal_dmnd"
subprocess.run(["diamond", "makedb", "--in", str(prot), "-d", str(dm), "--quiet"], check=True)
o = subprocess.run(["diamond", "blastx", "-q", str(RAW / "tirmania_spanning_pacbio.fna"), "-d", str(dm), "-F", "15", "--query-gencode", "4", "-e", "1e-5",
                    "--sensitive", "-k", "3", "--threads", "2", "--quiet", "-f", "6", "qseqid", "sseqid", "pident", "length", "qstart", "qend", "evalue", "bitscore"],
                   check=True, capture_output=True, text=True).stdout
dd = pd.DataFrame([l.split("\t") for l in o.strip().splitlines()], columns=["qseqid", "sseqid", "pident", "length", "qstart", "qend", "evalue", "bitscore"])
for c in ("pident", "length", "qstart", "qend", "evalue", "bitscore"): dd[c] = pd.to_numeric(dd[c])
dd.to_csv(FIX / "r13_pacbio_diamond_F15.tsv", sep="\t", index=False)
print("DIAMOND blastx -F 15 (frameshift-aware), genetic code 4:"); print(dd.to_string(index=False))
arch = pd.read_csv(RAW / "tirmania_pb_vs_mtprots.tsv", sep="\t", header=None).iloc[0]
print(f"first-analysis archived row: id {arch[2]}, aln {arch[3]} aa, read {arch[4]}-{arch[5]}, E {arch[6]}, bits {arch[7]}")

# ---- (2) RNA contigs vs ML121749.1
zst = BASE / "data" / "logan" / "Terfezia_RNA_SRR4051876.contigs.fa.zst"
fa = TMP / "Terfezia_RNA_SRR4051876.contigs.fa"
if not fa.exists():
    if shutil.which("zstd"):
        subprocess.run(["zstd", "-d", "-q", "-f", str(zst), "-o", str(fa)], check=True)
    else:
        import zstandard
        with open(zst, "rb") as fi, open(fa, "wb") as fo: zstandard.ZstdDecompressor().copy_stream(fi, fo)
ref = BASE / "data" / "contigs" / "Terfezia_ML121749_ML121749.1.fna"
cols2 = "qseqid sseqid pident length qstart qend sstart send evalue bitscore"
out = subprocess.run(["blastn", "-task", "megablast", "-query", str(fa), "-subject", str(ref), "-evalue", "1e-10", "-outfmt", "6 " + cols2],
                     check=True, capture_output=True, text=True).stdout
rn = pd.DataFrame([l.split("\t") for l in out.strip().splitlines()], columns=cols2.split())
for c in ("pident", "length", "qstart", "qend", "sstart", "send", "evalue", "bitscore"): rn[c] = pd.to_numeric(rn[c])
rn.to_csv(FIX / "r13_rna_contigs_vs_ML121749.tsv", sep="\t", index=False)
L = sum(len(l.strip()) for l in ref.read_text().splitlines() if not l.startswith(">"))
cov = [False] * L
for r in rn.itertuples():
    a, b = sorted((r.sstart, r.send))
    for i in range(a - 1, b): cov[i] = True
best = rn.sort_values("bitscore", ascending=False).drop_duplicates("qseqid")
print("\n=== (2) Terfezia Logan RNA contigs vs ML121749.1 ===")
print(f"alignments {len(rn)}; distinct RNA contigs aligned {rn.qseqid.nunique()}; contigs with best hit at 100.000% identity {(best.pident >= 99.999).sum()}")
print(f"identity range of best hits {best.pident.min():.3f}-{best.pident.max():.3f}; reference length {L}; covered {sum(cov)} bp = {100 * sum(cov) / L:.1f}%")
arch2 = pd.read_csv(RAW / "terfezia_logan_rna_vs_ML121749.tsv", sep="\t", header=None)
print(f"archived first-analysis table: {len(arch2)} rows, {arch2[0].nunique()} contigs, {(arch2[2] >= 99.999).sum()} rows at 100%")
