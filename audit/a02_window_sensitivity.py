#!/usr/bin/env python3
"""AUDIT a02: are the prophage windows cherry-picked? Walk every CDS in and around them."""
import os, re
import pandas as pd
from scipy import stats
from Bio import SeqIO
BASE=__import__("os").path.dirname(__import__("os").path.dirname(__import__("os").path.abspath(__file__)))
RES=os.path.join(BASE,"results"); MOEN=os.path.join(BASE,"data","moeniiplasma")
core_cell_re = re.compile(r"ribosom|tRNA|ligase|synthetase|DNA polymerase|RNA polymerase|gyrase|topoisomerase|chaperon|GroEL|DnaK|DnaJ|GrpE|FtsZ|SecA|SecY|SecE|Ffh|RecA|UvrA|UvrB|UvrC|MutS|MutL|ATP synthase|glyceraldehyde|enolase|pyruvate|phosphoglycerate|triosephosphate|aldolase|elongation factor|translation initiation|sigma factor|thioredoxin|ribosomal", re.I)
df=pd.read_csv(os.path.join(RES,"02_moeniiplasma_vs_all_mtdna_hits.tsv"),sep="\t")
df["qcov"]=df["alen"]/df["qlen"]

def cds(gb):
    rows=[]
    for rec in SeqIO.parse(os.path.join(MOEN,gb),"genbank"):
        for f in rec.features:
            if f.type!="CDS" or "translation" not in f.qualifiers: continue
            rows.append(dict(lt=f.qualifiers.get("locus_tag",[""])[0],s=int(f.location.start),e=int(f.location.end),
                             pr=f.qualifiers.get("product",["hypothetical protein"])[0],aa=len(f.qualifiers["translation"][0])))
    return pd.DataFrame(rows).sort_values("s").reset_index(drop=True)

def fisher(a,A,b,B): return stats.fisher_exact([[a,A-a],[b,B-b]],alternative="two-sided")[1]

for gb,gid,wins,pad in [("Moeniiplasma_CP125275_CP125275.1.gb","Moeniiplasma_CP125275",[(154000,166000),(207000,211000)],8000),
                        ("Moeniiplasma_LN828718_NZ_LN828718.1.gb","Moeniiplasma_LN828718",[(269000,287000)],8000)]:
    d=cds(gb)
    hf=df[(~df.sseqid.str.startswith("Euphorbia"))&(df.genome==gid)]
    strong=set(hf[(hf.bitscore>=50)&(hf.evalue<=1e-6)&((hf.qcov>=0.25)|(hf.bitscore>=80))]["locus_tag"])
    any50=set(hf[(hf.bitscore>=50)&(hf.evalue<=1e-6)]["locus_tag"])
    d["strong"]=d["lt"].isin(strong); d["any50"]=d["lt"].isin(any50)
    print("\n"+"="*110); print(f"### {gid}: CDS WALK around declared windows (pad {pad} bp) ###")
    for w0,w1 in wins:
        sub=d[(d["s"]>=w0-pad)&(d["s"]<=w1+pad)]
        print(f"\n--- window {w0}-{w1} (showing {w0-pad}-{w1+pad}) ---")
        for _,r in sub.iterrows():
            mark = "IN " if w0<=r["s"]<=w1 else "out"
            h = "HIT*" if r["strong"] else ("hit " if r["any50"] else "    ")
            bs = hf[hf.locus_tag==r["lt"]].bitscore.max()
            print(f"  {mark} {h} {r['s']:7d}-{r['e']:7d} {r['aa']:4d}aa bs={('%.0f'%bs) if bs==bs else '-':>5s} {r['lt']:16s} {r['pr'][:66]}")
    # per-window hit counts
    print("\n  per-window strong-hit counts:")
    for w0,w1 in wins:
        m=(d["s"]>=w0)&(d["s"]<=w1)
        print(f"    {w0}-{w1}: {int((m&d["strong"]).sum())}/{int(m.sum())} strong, {int((m&d["any50"]).sum())}/{int(m.sum())} any50")
    # shifted / resized windows
    print("\n  WINDOW PERTURBATIONS (prophage vs core, strong filter):")
    core_mask_base=[bool(core_cell_re.search(p)) for p in d["pr"]]
    variants={"as published":wins}
    if len(wins)==2:
        variants["only 154-166k (drop 207-211k)"]=[wins[0]]
        variants["only 207-211k"]=[wins[1]]
        variants["widened 150-170k + 203-215k"]=[(150000,170000),(203000,215000)]
        variants["narrowed 156-164k + 208-210k"]=[(156000,164000),(208000,210000)]
        variants["shifted +10kb"]=[(164000,176000),(217000,221000)]
        variants["shifted -10kb"]=[(144000,156000),(197000,201000)]
    else:
        variants["widened 265-291k"]=[(265000,291000)]
        variants["narrowed 272-284k"]=[(272000,284000)]
        variants["shifted +10kb"]=[(279000,297000)]
        variants["shifted -10kb"]=[(259000,277000)]
    for name,ws in variants.items():
        inpp=[any(w0<=s<=w1 for w0,w1 in ws) for s in d["s"]]
        iscore=[c and not ip for c,ip in zip(core_mask_base,inpp)]
        pp_h=int(sum(a and b for a,b in zip(inpp,d["strong"]))); pp_t=int(sum(inpp))
        co_h=int(sum(a and b for a,b in zip(iscore,d["strong"]))); co_t=int(sum(iscore))
        re_h=int(sum((not a) and b for a,b in zip(inpp,d["strong"]))); re_t=int(sum(not a for a in inpp))
        p1=fisher(pp_h,pp_t,co_h,co_t) if pp_t and co_t else float('nan')
        p2=fisher(pp_h,pp_t,re_h,re_t) if pp_t and re_t else float('nan')
        print(f"    {name:36s} pp {pp_h:2d}/{pp_t:3d} ({100*pp_h/max(pp_t,1):5.1f}%)  core {co_h}/{co_t:3d}  p_core={p1:.2e}  nonpp {re_h:3d}/{re_t:3d}  p_nonpp={p2:.2e}")
