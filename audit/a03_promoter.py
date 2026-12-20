#!/usr/bin/env python3
"""AUDIT a03: promoter motif TTCTATAAGTAA - full MRE count + GC-matched / Markov background."""
import os, glob, math, random
from Bio import SeqIO
from Bio.Seq import Seq
from scipy import stats
BASE=__import__("os").path.dirname(__import__("os").path.dirname(__import__("os").path.abspath(__file__)))
M="TTCTATAAGTAA"; MRC=str(Seq(M).reverse_complement())

def load(paths):
    out=[]
    for p in paths:
        for r in SeqIO.parse(p,"fasta"): out.append(str(r.seq).upper())
    return out

def count(seqs, motif=M):
    rc=str(Seq(motif).reverse_complement()); n=0; L=0; gc=0; comp={b:0 for b in "ACGT"}
    for s in seqs:
        L+=len(s); gc+=s.count("G")+s.count("C")
        for b in "ACGT": comp[b]+=s.count(b)
        n+=s.count(motif)
        if rc!=motif: n+=s.count(rc)
    return n,L,100*gc/max(L,1),comp

def exp_iid(comp,L,motif=M):
    tot=sum(comp.values()); f={b:comp[b]/tot for b in "ACGT"}
    p=1.0
    for b in motif: p*=f[b]
    rc=str(Seq(motif).reverse_complement()); prc=1.0
    for b in rc: prc*=f[b]
    return (p+prc)*max(L-11,0)

import numpy as np
_LUT=np.full(256,-1,dtype=np.int8)
for i,b in enumerate("ACGT"): _LUT[ord(b)]=i
def exp_markov1(seqs, motif=M, order=1):
    # 1st-order Markov expected count (both strands); dinucleotide counts via numpy bincount
    di=np.zeros(16,dtype=np.int64); L=0
    for s in seqs:
        L+=len(s)
        a=_LUT[np.frombuffer(s.encode(),dtype=np.uint8)]
        x=a[:-1].astype(np.int16); y=a[1:].astype(np.int16)
        ok=(x>=0)&(y>=0)
        di+=np.bincount((x[ok]*4+y[ok]),minlength=16)
    di=di.reshape(4,4).astype(float)
    rowsum=di.sum(axis=1); mono=rowsum/rowsum.sum()
    tr=di/rowsum[:,None]
    ix={b:i for i,b in enumerate("ACGT")}
    def pm(mot):
        p=mono[ix[mot[0]]]
        for i in range(len(mot)-1): p*=tr[ix[mot[i]],ix[mot[i+1]]]
        return p
    rc=str(Seq(motif).reverse_complement())
    return (pm(motif)+pm(rc))*max(L-11,0)

sets={
 "Moeniiplasma 2 complete chromosomes": sorted(glob.glob(f"{BASE}/data/moeniiplasma/*.fna")),
 "ALL MRE NCBI genomes (all_mre_ncbi)": sorted(glob.glob(f"{BASE}/data/moeniiplasma/all_mre_ncbi/*.fna")),
 "T. shii nuclear 2.5 Mb": [f"{BASE}/results/raw_verification/tuber_shii_nuclear_2mb.fna"],
 "28 Pezizales mitogenomes": [f"{BASE}/data/pezizales_mtdna/all_pezizales_mtdna.fna"],
 "Gyromitra 13.3 kb circle": [f"{BASE}/data/contigs/Gyromitra_13kb_JBAMAC010000199.1.fna"],
}
print(f"{'dataset':40s} {'len(Mb)':>8s} {'GC%':>6s} {'obs':>5s} {'E[iid]':>8s} {'E[MM1]':>8s} {'P(obs|E_MM1)':>13s}")
res={}
for name,paths in sets.items():
    paths=[p for p in paths if os.path.exists(p)]
    if not paths: print(f"{name:40s}  MISSING"); continue
    seqs=load(paths); n,L,gc,comp=count(seqs)
    ei=exp_iid(comp,L); em=exp_markov1(seqs)
    # Poisson tail
    if n==0: pv=math.exp(-em)
    else: pv=1-stats.poisson.cdf(n-1,em)
    res[name]=(n,L,gc,ei,em,pv)
    print(f"{name:40s} {L/1e6:8.3f} {gc:6.1f} {n:5d} {ei:8.2f} {em:8.2f} {pv:13.3g}")

# Tuber shii circle from panel_ref
pr=f"{BASE}/results/raw_verification/tuber_shii_panel_ref.fna"
if os.path.exists(pr):
    print("\n--- tuber_shii_panel_ref.fna records ---")
    circ=[];mt=[]
    for r in SeqIO.parse(pr,"fasta"):
        s=str(r.seq).upper()
        print(f"   {r.id:30s} {len(s):8d} bp  GC {100*(s.count('G')+s.count('C'))/len(s):.1f}  motif={s.count(M)+s.count(MRC)}")
        (circ if r.id.upper().startswith("CIRCLE") else mt).append(s)
    for lbl,ss in [("CIRCLE recs",circ),("other recs (mtDNA panel)",mt)]:
        if ss:
            n,L,gc,comp=count(ss); em=exp_markov1(ss)
            print(f"   {lbl}: obs={n} len={L} GC={gc:.1f} E[MM1]={em:.3f}")

print("\n--- motif-family counts across ALL MRE genomes (sanity: is the 9-mer core present?) ---")
allm=load([p for p in sorted(glob.glob(f"{BASE}/data/moeniiplasma/all_mre_ncbi/*.fna"))])
for mot in ["TATAAGTAA","ATATAAGTA","TATAAGTA","TTCTATAAGTAA"]:
    n,L,gc,comp=count(allm,mot); em=exp_markov1(allm,mot)
    print(f"   {mot:14s} obs={n:5d}  E[MM1]={em:8.2f}  len={L/1e6:.2f} Mb GC={gc:.1f}")
