#!/usr/bin/env python3
"""R17 (fixer): a native-gene baseline for the TGA share of Trp codons in the two Morchella mitogenomes that carry the 'cargo' loci.

The cargo-ORF comparison (r2_cargo_orfs.py) gives TGA = 36/53 Trp codons.  Without a baseline from the mitogenome's own genes this number cannot say
whether the cargo is unusual.  Here every six-frame stop-to-stop segment of >= 250 codons (code 4) in QB326773.1 and MN542893.2 is taken as a proxy for
native protein-coding sequence (mostly nad/cox/cob/atp genes and intron ORFs; no annotation was used) and the TGA share of its TGA+TGG codons is counted.

Run: nice -n 15 python3 -I audit/fixer/r17_native_tga.py     Output: audit/fixer/r17_native_tga.tsv (stdout in r17_native_tga.out)
"""
import re
from pathlib import Path
import pandas as pd
from Bio import SeqIO

FIX = Path(__file__).resolve().parent; BASE = FIX.parents[1]
want = {"QB326773.1": "M. galilaea", "MN542893.2": "M. crassipes"}
rows = []
for rec in SeqIO.parse(BASE / "data/pezizales_mtdna/all_pezizales_mtdna.fna", "fasta"):
    acc = rec.id
    if acc not in want: continue
    nseg = tga = tgg = 0
    for strand, s in (("+", rec.seq), ("-", rec.seq.reverse_complement())):
        S = str(s).upper()
        for f in range(3):
            cod = [S[i:i + 3] for i in range(f, len(S) - 2, 3)]
            seg = []
            for c in cod + ["TAA"]:
                if c in ("TAA", "TAG"):
                    if len(seg) >= 250:
                        nseg += 1; tga += seg.count("TGA"); tgg += seg.count("TGG")
                    seg = []
                else:
                    seg.append(c)
    rows.append(dict(accession=acc, species=want[acc], segments_ge250_codons=nseg, TGA=tga, TGG=tgg, TGA_share=round(tga / max(tga + tgg, 1), 3)))
T = pd.DataFrame(rows); T.to_csv(FIX / "r17_native_tga.tsv", sep="\t", index=False)
print(T.to_string(index=False))
print("pooled TGA share: %d/%d = %.3f" % (T.TGA.sum(), T.TGA.sum() + T.TGG.sum(), T.TGA.sum() / (T.TGA.sum() + T.TGG.sum())))
