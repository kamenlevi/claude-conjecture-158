#!/usr/bin/env python3
"""R16 (fixer): what the Morchella 2015-Win8 contig SRR11908123_149 is and is not shown to be.

The first analysis took "intact" portal, capsid and ATPase ORFs from this 14.4-kb Logan unitig.  The conjecture page reports an 18.0-kb head-gene
insert in the 2015-Win8 mitochondrial genome whose capsid and portal match Moeniiplasma proteins at 32% and 39% identity, with read depth like
mtDNA and 7-10 times that of nuclear DNA.  This script (a) blastp's the three Win8 ORFs against all 1,414 Moeniiplasma CDS and (b) compares
the unitig's Logan k-mer abundance (header field ka:f) with the other Win8 head-gene unitigs.

Run: nice -n 15 python3 -I audit/fixer/r16_win8_check.py     Output: audit/fixer/r16_win8_check.tsv (stdout in r16_win8_check.out)
"""
import re, subprocess
from pathlib import Path
import pandas as pd
from Bio import SeqIO

FIX = Path(__file__).resolve().parent; BASE = FIX.parents[1]; RES = BASE / "results"; TMP = FIX / "tmp"; TMP.mkdir(exist_ok=True)
orfs = {r.id: str(r.seq).rstrip("*") for r in SeqIO.parse(RES / "head_genes/all_fungal_candidate_orfs.faa", "fasta")}
inv = pd.read_csv(RES / "head_genes/04_fungal_head_gene_inventory.tsv", sep="\t")
w = inv[inv.species.str.contains("Win8") & inv.oid.isin(orfs)]
qfa = TMP / "win8_orfs.faa"; qfa.write_text("".join(f">{r.role}|{r.contig}\n{orfs[r.oid]}\n" for r in w.itertuples()))
db = TMP / "moen_all_prot"
subprocess.run(["makeblastdb", "-in", str(RES / "scan_tmp/moeniiplasma_all_cds.faa"), "-dbtype", "prot", "-out", str(db), "-logfile", "/dev/null"], check=True, stdout=subprocess.DEVNULL)
o = subprocess.run(["blastp", "-query", str(qfa), "-db", str(db), "-evalue", "1e-5", "-outfmt", "6 qseqid sseqid pident length qlen evalue bitscore", "-max_target_seqs", "5"],
                   check=True, capture_output=True, text=True).stdout
B = pd.DataFrame([l.split("\t") for l in o.strip().splitlines()], columns="qseqid sseqid pident length qlen evalue bitscore".split())
for c in ("pident", "length", "qlen", "evalue", "bitscore"): B[c] = pd.to_numeric(B[c])
B = B.sort_values("bitscore", ascending=False).drop_duplicates("qseqid")
B["role"] = B.qseqid.str.split("|").str[0]; B["sseqid"] = B.sseqid.str.split("|").str[1]
# unitig abundance
heads = [(r.id, r.description) for r in SeqIO.parse(RES / "head_genes/Morchella_Win8_DNA_SRR11908123_head_contigs.fna", "fasta")]
ab = {i: float(re.search(r"ka:f:([\d.]+)", d).group(1)) for i, d in heads}
ctg = "SRR11908123_149"; others = [v for k, v in ab.items() if k != ctg]
B["contig_ka"] = ab[ctg]; B["other_win8_unitigs_median_ka"] = float(pd.Series(others).median()); B["ratio"] = ab[ctg] / float(pd.Series(others).median())
B.to_csv(FIX / "r16_win8_check.tsv", sep="\t", index=False)
print(B[["role", "sseqid", "pident", "length", "evalue", "bitscore"]].to_string(index=False))
print(f"\nunitig {ctg}: k-mer abundance {ab[ctg]}; other Win8 head-gene unitigs {others}; ratio to their median {B.ratio.iloc[0]:.1f}")
print("contig length (bp):", sum(len(r.seq) for r in SeqIO.parse(RES / "head_genes/Morchella_Win8_DNA_SRR11908123_head_contigs.fna", "fasta") if r.id == ctg))
