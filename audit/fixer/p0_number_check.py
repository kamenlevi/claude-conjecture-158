#!/usr/bin/env python3
"""Phase 0 (fixer): read-only cross-check of numbers that the #158 manuscript quotes against the
output files that are supposed to hold them. Writes nothing except stdout (captured to p0_number_check.out).
Run: python3 -I audit/fixer/p0_number_check.py   (from the project root)"""
import os, re, glob, sys
import numpy as np, pandas as pd
from Bio import SeqIO

BASE = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
R = lambda *p: os.path.join(BASE, *p)

def hdr(t): print(f"\n=== {t} ===")

hdr("TableS1 vs manuscript (Fisher p)")
s1 = pd.read_csv(R("tables", "TableS1_Moeniiplasma_Prophage_vs_Housekeeping_Enrichment.tsv"), sep="\t")
print(s1[["genome","prophage_hits","prophage_total","core_housekeeping_hits","core_housekeeping_total",
          "all_nonprophage_hits","all_nonprophage_total","fisher_p_vs_core","fisher_p_vs_nonprophage"]].to_string(index=False))
print("manuscript quotes: CP125275 3.73e-15 / 1.83e-14 ; LN828718 1.49e-6 / 1.78e-6")

hdr("07b cargo table (TableS3)")
c = pd.read_csv(R("results", "07b_morchella_moeniiplasma_cargo_tga.tsv"), sep="\t")
print("rows", len(c), "| TGA", c.n_TGA_Trp.sum(), "TGG", c.n_TGG_Trp.sum(),
      f"| TGA% {100*c.n_TGA_Trp.sum()/(c.n_TGA_Trp.sum()+c.n_TGG_Trp.sum()):.1f}",
      "| shattered YES", (c.shattered_by_nuclear_code == "YES").sum())
print("rows with orf_aa_code4 == 0:", (c.orf_aa_code4 == 0).sum())
print("species counts:", c.species.value_counts().to_dict())
print("max pident/bitscore:", c.pident.max(), c.bitscore.max())
print(c.sort_values("bitscore", ascending=False).head(4)[["species","s1","s2","product","pident","bitscore","orf_aa_code4"]].to_string(index=False))

hdr("Head-gene inventory: TGA/TGG over INTACT rows (Fig 1B left bar)")
inv = pd.read_csv(R("results", "head_genes", "04_fungal_head_gene_inventory.tsv"), sep="\t")
ii = inv[inv.status == "INTACT"]
print("INTACT rows:", len(ii), "| species included:", sorted(ii.species.unique()))
print("TGA", ii.n_tga.sum(), "TGG", ii.n_tgg.sum(), f"-> {100*ii.n_tga.sum()/(ii.n_tga.sum()+ii.n_tgg.sum()):.1f}% (manuscript: 112/133 = 84.2%)")
for sp in sorted(ii.species.unique()):
    s = ii[ii.species == sp]; print(f"   {sp:20s} TGA {s.n_tga.sum():3d} TGG {s.n_tgg.sum():3d}")
print("INTACT rows excluding Morchella_Win8: TGA", ii[ii.species!="Morchella_Win8"].n_tga.sum(), "TGG", ii[ii.species!="Morchella_Win8"].n_tgg.sum())

hdr("dN/dS (TableS2b) medians & ranges vs manuscript")
d = pd.read_csv(R("results", "phylogeny", "06_strict_dnds_table4.tsv"), sep="\t")
for role in ["Portal","Capsid","ATPase"]:
    for pt in ["Fungal-Fungal","Fungal-Moen","Moen-Moen"]:
        v = d[(d.role==role)&(d.pair_type==pt)].dN_dS.dropna()
        if len(v): print(f"{role:7s}{pt:14s} n={len(v):3d} median={v.median():.3f} min={v.min():.3f} max={v.max():.3f}  dS_med={d[(d.role==role)&(d.pair_type==pt)].dS.median():.3f}")
print("pairs with dS >= 2.5 (JC cap region):", (d.dS>=2.5).sum(), "of", len(d))
tga = d[d.role.isin(["Portal","Capsid"])].groupby("role")[["tga_at_W","tot_W"]].agg(["mean","max"]); print(tga)
print("ATPase Terfezia-Picoa / Gyromitra-Moen rows:")
at = d[d.role=="ATPase"]
print(at[at.seq1.str.contains("Terfezia")&at.seq2.str.contains("Picoa") | at.seq2.str.contains("Terfezia")&at.seq1.str.contains("Picoa")][["seq1","seq2","dN","dS","dN_dS"]].to_string(index=False))
print(at[(at.seq1.str.contains("Gyromitra")|at.seq2.str.contains("Gyromitra")) & (at.pair_type=="Fungal-Moen")][["seq1","seq2","dN","dS","dN_dS"]].head(8).to_string(index=False))

hdr("AU tests: TableS4 vs iqtree files (full panel)")
au = pd.read_csv(R("results", "phylogeny", "07c_full_mre_au_tests.tsv"), sep="\t"); print(au.to_string(index=False))
for role in ["Portal","Capsid","ATPase"]:
    for pref in ["mre_au","nm_au"]:
        f = R("results","phylogeny",f"{role}_{pref}.iqtree")
        if os.path.exists(f):
            lines=[l.rstrip() for l in open(f).read().splitlines() if re.match(r"^\s+[12]\s+-", l)]
            print(role, pref, "->", " || ".join(" ".join(l.split()) for l in lines))
print("n seqs in panels:")
for role in ["Portal","Capsid","ATPase"]:
    ids=[r.id for r in SeqIO.parse(R("results","phylogeny",f"{role}_mre_full.faa"),"fasta")]
    print(f"  {role}: fungal={sum(i.startswith('FUNGAL_') for i in ids)} MRE={sum(not i.startswith('FUNGAL_') for i in ids)} :: {[i for i in ids if i.startswith('FUNGAL_')]}")

hdr("Counts: Pezizales mtDNAs, MRE genomes, Moeniiplasma genome length, tblastn hits")
pz=list(SeqIO.parse(R("data","pezizales_mtdna","all_pezizales_mtdna.fna"),"fasta"))
print("Pezizales mtDNA records:", len(pz), "total bp", sum(len(r.seq) for r in pz), "max", max(len(r.seq) for r in pz))
print("MRE .fna genomes in all_mre_ncbi:", len(glob.glob(R("data","moeniiplasma","all_mre_ncbi","*.fna"))))
tot=0
for f in glob.glob(R("data","moeniiplasma","Moeniiplasma_*.fna")):
    L=sum(len(r.seq) for r in SeqIO.parse(f,"fasta")); tot+=L; print("  ",os.path.basename(f),L)
print("  sum of the two complete chromosomes:", tot, "(manuscript says 1.26 Mb)")
print("07c tblastn hits:", sum(1 for _ in open(R("results","phylogeny","07c_seeds_vs_all_mre_tblastn.tsv"))), "(manuscript: 265)")

hdr("Tuber shii references actually used for 'host mtDNA'")
ref=R("results","raw_verification","tuber_shii_panel_ref.fna")
tt={}
for r in SeqIO.parse(ref,"fasta"):
    cls=r.id.split("_")[0]; tt.setdefault(cls,[]).append((r.id,len(r.seq)))
for k,v in tt.items(): print(k, sum(x[1] for x in v), v)
nuc=R("results","raw_verification","tuber_shii_nuclear_2mb.fna")
print("nuclear control fasta total bp:", sum(len(r.seq) for r in SeqIO.parse(nuc,"fasta")))
hc=R("results","head_genes","Tuber_shii_DNA_SRR41478672_head_contigs.fna")
for r in SeqIO.parse(hc,"fasta"):
    if r.id in ("SRR41478672_2035","SRR41478672_4207","SRR41478672_8794","SRR41478672_2367","SRR41478672_7968"):
        print("  ", r.description[:100], len(r.seq))

hdr("Euphorbia hits in 02 output")
h=pd.read_csv(R("results","02_moeniiplasma_vs_all_mtdna_hits.tsv"),sep="\t")
e=h[h.sseqid.str.startswith("Euphorbia")]
print("Euphorbia rows:", len(e), "| >=50 bits:", (e.bitscore>=50).sum(), "| >=45 bits:", (e.bitscore>=45).sum())
print(e.sort_values("bitscore",ascending=False).head(5)[["locus_tag","product","pident","alen","bitscore"]].to_string(index=False))
eu_fna=sum(len(r.seq) for r in SeqIO.parse(R("data","contigs","Euphorbia_plant_mt_OY755230.1.fna"),"fasta")); print("Euphorbia mt length:", eu_fna)

hdr("RNA-seq Logan contigs vs ML121749.1 (Fig 3C)")
rn=pd.read_csv(R("results","raw_verification","terfezia_logan_rna_vs_ML121749.tsv"),sep="\t",header=None)
print("rows",len(rn),"pident==100:",(rn[2]==100).sum(), "| ML121749 length:", sum(len(r.seq) for r in SeqIO.parse(R("data","contigs","Terfezia_ML121749_ML121749.1.fna"),"fasta")))
print("stranded raw-read RNA mapping (05) total reads on all ML121749 features:", pd.read_csv(R("results","raw_verification","05_terfezia_stranded_rna_expression.tsv"),sep="\t").total_reads.sum())
for fn in ["terfezia_rna_SRR4051876_nreads.txt","tirmania_pb_SRR8529727_nreads.txt","tuber_shii_ont_SRR41478670_nreads.txt","ts_nuc_n.txt"]:
    print("  nreads", fn, open(R("results","raw_verification",fn)).read().strip())
