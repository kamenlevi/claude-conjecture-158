#!/usr/bin/env python3
"""AUDIT a04: recompute the true ML121749.1 ORF coordinates used in TableS2a, compare to Fig3C boxes."""
import os
from Bio import SeqIO
BASE=__import__("os").path.dirname(__import__("os").path.dirname(__import__("os").path.abspath(__file__)))
fa=os.path.join(BASE,"data","contigs","Terfezia_ML121749_ML121749.1.fna")
rec=next(SeqIO.parse(fa,"fasta")); seq=rec.seq; L=len(seq)
store={}; idx=0
for strand,s in [(+1,seq),(-1,seq.reverse_complement())]:
    for fr in range(3):
        tr=str(s[fr:L-((L-fr)%3)].translate(table=4)); pos=0
        for seg in tr.split("*"):
            if len(seg)>=90:
                m=seg.find("M")
                if m>=0 and len(seg)-m>=90: aa=seg[m:]; aa_s=pos+m
                else: aa=seg; aa_s=pos
                nt_s=fr+aa_s*3; nt_e=nt_s+len(aa)*3
                store[f"Terfezia_boudieri__{idx}"]=(strand,fr,nt_s,nt_e,len(aa))
                idx+=1
            pos+=len(seg)+1
print(f"ML121749.1 length {L}; total ORFs>=90aa: {idx}\n")
inv={"Terfezia_boudieri__31":"Portal(308aa)","Terfezia_boudieri__26":"Scaffold(364aa)",
     "Terfezia_boudieri__27":"Capsid(334aa)","Terfezia_boudieri__28":"ATPase(651aa)"}
print(f"{'oid':26s} {'role(TableS2a)':18s} {'strand':>6s} {'aa':>5s} {'fwd_start':>9s} {'fwd_end':>9s}   kb")
for oid,role in inv.items():
    if oid not in store: print(f"{oid:26s} MISSING"); continue
    strand,fr,ns,ne,naa=store[oid]
    # convert reverse-strand coords back to forward-contig coords
    if strand==1: f0,f1=ns,ne
    else: f0,f1=L-ne,L-ns
    print(f"{oid:26s} {role:18s} {strand:>6d} {naa:5d} {f0:9d} {f1:9d}   {f0/1000:.2f}-{f1/1000:.2f}")
print("\nScript-04 hard-coded SEED slices (forward coords):")
for k,(a,b) in {"Portal":(7142,8066),"Scaffold":(6033,7125),"Capsid":(4281,5283),"ATPase":(1875,3828)}.items():
    print(f"  {k:9s} {a:6d}-{b:6d}  = {a/1000:.2f}-{b/1000:.2f} kb   ({(b-a)//3} aa)")
print("\nFig3C hard-coded gene_boxes (kb):")
for a,b,l in [(2.04,3.99,"Packaging ATPase 651aa"),(4.30,5.30,"Capsid 334aa"),(5.45,6.55,"Scaffold 364aa"),(7.14,8.07,"Portal 308aa")]:
    print(f"  {l:26s} {a:.2f}-{b:.2f} kb  (span {1000*(b-a):.0f} bp = {1000*(b-a)/3:.0f} aa)")
