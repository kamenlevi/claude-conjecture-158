#!/usr/bin/env python3
"""AUDIT a01: recompute TableS1 2x2 tables under alternative filters and windows."""
import os, re, sys
import pandas as pd
from scipy import stats
from Bio import SeqIO

BASE = __import__("os").path.dirname(__import__("os").path.dirname(__import__("os").path.abspath(__file__)))
RES = os.path.join(BASE, "results"); MOEN = os.path.join(BASE, "data", "moeniiplasma")

core_cell_re = re.compile(
    r"ribosom|tRNA|ligase|synthetase|DNA polymerase|RNA polymerase|gyrase|topoisomerase|"
    r"chaperon|GroEL|DnaK|DnaJ|GrpE|FtsZ|SecA|SecY|SecE|Ffh|RecA|UvrA|UvrB|UvrC|MutS|MutL|"
    r"ATP synthase|glyceraldehyde|enolase|pyruvate|phosphoglycerate|triosephosphate|aldolase|"
    r"elongation factor|translation initiation|sigma factor|thioredoxin|ribosomal", re.I)

df = pd.read_csv(os.path.join(RES, "02_moeniiplasma_vs_all_mtdna_hits.tsv"), sep="\t")
print("genomes in hits file:", df["genome"].unique())
print("total rows:", len(df), " targets:", df["sseqid"].str.split("__").str[0].nunique())

GEN = [("Moeniiplasma_CP125275_CP125275.1.gb","Moeniiplasma_CP125275",[(154000,166000),(207000,211000)]),
       ("Moeniiplasma_LN828718_NZ_LN828718.1.gb","Moeniiplasma_LN828718",[(269000,287000)])]

def cds_table(gb):
    rows=[]
    for rec in SeqIO.parse(os.path.join(MOEN, gb), "genbank"):
        for f in rec.features:
            if f.type!="CDS" or "translation" not in f.qualifiers: continue
            rows.append(dict(lt=f.qualifiers.get("locus_tag",[""])[0],
                             s=int(f.location.start), e=int(f.location.end),
                             pr=f.qualifiers.get("product",["hypothetical protein"])[0],
                             aa=len(f.qualifiers["translation"][0])))
    return pd.DataFrame(rows)

def fisher(a,A,b,B):
    return stats.fisher_exact([[a,A-a],[b,B-b]], alternative="two-sided")[1]

for gb,gid,wins in GEN:
    print("\n" + "="*100); print(gid, "windows", wins)
    d = cds_table(gb)
    hf = df[(~df["sseqid"].str.startswith("Euphorbia")) & (df["genome"]==gid)].copy()
    hf["qcov"] = hf["alen"]/hf["qlen"]
    filters = {
      "AS-PUBLISHED (bs>=50,E<=1e-6, AND cov>=0.25 or bs>=80)":
          set(hf[(hf.bitscore>=50)&(hf.evalue<=1e-6)&((hf.qcov>=0.25)|(hf.bitscore>=80))]["locus_tag"]),
      "bs>=50 only (E<=1e-6)": set(hf[(hf.bitscore>=50)&(hf.evalue<=1e-6)]["locus_tag"]),
      "bs>=50, no E cut":      set(hf[(hf.bitscore>=50)]["locus_tag"]),
      "bs>=40 (E<=1e-5 native)": set(hf[(hf.bitscore>=40)]["locus_tag"]),
      "bs>=80 only":           set(hf[(hf.bitscore>=80)]["locus_tag"]),
    }
    for fname, tags in filters.items():
        d["hit"] = d["lt"].isin(tags)
        d["in_pp"] = [any(w0<=s<=w1 for w0,w1 in wins) for s in d["s"]]
        d["is_core"] = [bool(core_cell_re.search(p)) and not ip for p,ip in zip(d["pr"],d["in_pp"])]
        pp_h,pp_t = int((d.in_pp&d.hit).sum()), int(d.in_pp.sum())
        co_h,co_t = int((d.is_core&d.hit).sum()), int(d.is_core.sum())
        re_h,re_t = int(((~d.in_pp)&d.hit).sum()), int((~d.in_pp).sum())
        print(f"  {fname:56s} prophage {pp_h:2d}/{pp_t:3d}  core {co_h:2d}/{co_t:3d} (p={fisher(pp_h,pp_t,co_h,co_t):.2e})  nonpp {re_h:3d}/{re_t:3d} (p={fisher(pp_h,pp_t,re_h,re_t):.2e})")
        if co_h:
            print("     CORE GENES WITH HITS:")
            for _,r in d[d.is_core&d.hit].iterrows():
                sub = hf[hf.locus_tag==r["lt"]].sort_values("bitscore",ascending=False)
                if len(sub)==0:
                    print(f"       {r["lt"]!r} @{r["s"]} {r["pr"][:60]!r}  <no matching hit rows>"); continue
                print(f"       {r["lt"]} @{r["s"]} {r["pr"][:60]!r} bs={sub.bitscore.max():.0f} cov={sub.qcov.max():.2f} tgt={sub.sseqid.iloc[0][:46]}")

print("\n\n### DIAGNOSTIC: CDS lacking locus_tag (collapse to '' key) ###")
for gb,gid,wins in GEN:
    n_nolt=0; tot=0
    for rec in SeqIO.parse(os.path.join(MOEN, gb), "genbank"):
        for f in rec.features:
            if f.type!="CDS" or "translation" not in f.qualifiers: continue
            tot+=1
            if "locus_tag" not in f.qualifiers: n_nolt+=1
    print(f"  {gid}: {n_nolt}/{tot} CDS have NO locus_tag qualifier")
print("\n### locus_tag values present in hits file per genome ###")
for gid in df.genome.unique():
    v=df[df.genome==gid]["locus_tag"]
    print(f"  {gid}: {v.nunique()} unique, examples {sorted(set(v))[:5]}")
