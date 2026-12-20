#!/usr/bin/env python3
"""R4 (fixer): classify every FASTA in data/moeniiplasma/all_mre_ncbi/ and write a manifest of which are
genuine Mollicutes / Moeniiplasma / MRE assemblies.  Supersedes the '26 MRE genomes / 461 Mb' denominators.

Rule: a file is KEPT iff EVERY record header names Mycoplasmataceae, Mollicutes, Moeniiplasma or 'endosymbiont DhMRE'.
Run:  nice -n 10 python3 -I audit/fixer/r4_filter_mre.py
Outputs: audit/fixer/mre_genome_manifest.tsv (+ stdout summary in r4_filter_mre.out)
"""
import re, glob, os
from pathlib import Path
import pandas as pd
from Bio import SeqIO

BASE = Path(__file__).resolve().parents[2]
OUT = Path(__file__).resolve().parent
KEEP_RE = re.compile(r"Mycoplasmataceae|Mollicutes|Mycoplasma|Moeniiplasma|endosymbiont DhMRE", re.I)

rows = []
for f in sorted(glob.glob(str(BASE / "data/moeniiplasma/all_mre_ncbi/*.fna"))):
    n = L = gc = 0
    heads = []
    for r in SeqIO.parse(f, "fasta"):
        s = str(r.seq).upper()
        n += 1; L += len(s); gc += s.count("G") + s.count("C")
        heads.append(r.description)
    all_match = all(KEEP_RE.search(h) for h in heads)
    first = heads[0]
    # organism = header text after the accession, up to a contig/chromosome/scaffold descriptor
    org = re.sub(r"^\S+\s+", "", first)
    org = re.sub(r"\s+(unplaced genomic scaffold|isolate|strain|Contig_|contig|NODE_|chromosome|genome assembly|whole genome).*$", "", org)
    org = org.replace("MAG: ", "")
    rows.append({"file": os.path.basename(f), "accession": Path(f).stem, "n_records": n, "length_bp": L,
                 "gc_pct": round(100 * gc / L, 2), "organism_from_header": org, "first_header": first[:120],
                 "all_headers_mollicutes_mre": all_match,
                 "kept": "KEEP_MRE" if all_match else "EXCLUDE_not_mollicute"})
m = pd.DataFrame(rows)
m.to_csv(OUT / "mre_genome_manifest.tsv", sep="\t", index=False)
pd.set_option("display.width", 220, "display.max_colwidth", 60)
print(m[["file", "n_records", "length_bp", "gc_pct", "organism_from_header", "kept"]].to_string(index=False))
k, x = m[m.kept == "KEEP_MRE"], m[m.kept != "KEEP_MRE"]
print(f"\nTOTAL files {len(m)}  ({m.length_bp.sum():,} bp, {m.length_bp.sum()/1e6:.1f} Mb)")
print(f"KEPT   {len(k)} files, {k.n_records.sum()} records, {k.length_bp.sum():,} bp ({k.length_bp.sum()/1e6:.2f} Mb)")
print(f"EXCLUDED {len(x)} files, {x.length_bp.sum():,} bp ({x.length_bp.sum()/1e6:.1f} Mb)")
print("Excluded organisms:", sorted(set(x.organism_from_header)))
print("\nKept by source:", {"GCA_ MAGs": int(k.accession.str.startswith("GCA_").sum()),
                             "NUCC_ complete chromosomes": int(k.accession.str.startswith("NUCC_").sum())})
