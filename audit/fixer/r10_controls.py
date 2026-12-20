#!/usr/bin/env python3
"""R10 (fixer): controls a re-verifier could ask for on the Table S1 census and on the Pfam role scan.

A. Decoy tblastn.  Every Moeniiplasma CDS protein is reversed (and, separately, shuffled with a fixed seed) and searched with
   exactly the census command (tblastn -db_gencode 4, E<=1e-5, max_target_seqs 100) against the census target database
   (results/scan_tmp/targets_nucldb).  Decoy hits are counted with the census filters.  A decoy rate near 0 means the real hits are
   not composition artefacts of AT-rich proteins against AT-rich mtDNA.
B. Length-matched null for core CDS.  Core housekeeping CDS had 0 hits.  Hit probability depends on protein length, so the expected number
   of core hits is recomputed from the hit rate of non-core CDS within length quartiles (all CDS of both chromosomes pooled and per
   chromosome): E = sum_q n_core(q) * rate_noncore(q); P(0 core hits) = exp(-E).
C. Positive controls for the capsid/scaffold part of the Pfam scan: phi29 major capsid (P13849, gp8) and scaffold (P13848, gp7) are fetched
   from UniProt and run through the same hmmscan panel as r6, to show whether the panel can detect a phi29-type capsid at all.

Run:  nice -n 15 python3 -I audit/fixer/r10_controls.py
Outputs (audit/fixer/): r10_decoy_summary.tsv  r10_length_matched.tsv  r10_phi29_control_hits.tsv  (decoy raw hits in audit/fixer/tmp/, git-ignored)
"""
import random, subprocess, sys, urllib.request
from pathlib import Path
import numpy as np
import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

FIX = Path(__file__).resolve().parent
BASE = FIX.parents[1]
TMP = FIX / "tmp"; TMP.mkdir(exist_ok=True)

# reuse the classification code of r1 (everything before the table-building loop)
src = (FIX / "r1_tableS1.py").read_text()
src = src[: src.index("main_rows, filt_rows, win_rows, loci_rows")]
ns = {"__file__": str(FIX / "r1_tableS1.py")}
exec(compile(src, "r1_tableS1_helpers", "exec"), ns)
GENOMES, cds_table, tags, counts, hits, core_cell_re = ns["GENOMES"], ns["cds_table"], ns["tags"], ns["counts"], ns["hits"], ns["core_cell_re"]

# ---------------------------------------------------------------- A. decoys
qfa = BASE / "results" / "scan_tmp" / "moeniiplasma_all_cds.faa"
db = BASE / "results" / "scan_tmp" / "targets_nucldb"
recs = list(SeqIO.parse(qfa, "fasta"))
rng = random.Random(20261220)


def decoy(kind):
    out = []
    for r in recs:
        s = str(r.seq).rstrip("*")
        if kind == "reversed":
            d = s[::-1]
        else:
            l = list(s); rng.shuffle(l); d = "".join(l)
        out.append(SeqRecord(Seq(d), id=r.id, description=""))
    return out


cols = ["qseqid", "sseqid", "pident", "alen", "qlen", "qstart", "qend", "sstart", "send", "evalue", "bitscore"]
summ = []
for kind in ("real", "reversed", "shuffled"):
    tsv = TMP / f"decoy_{kind}_tblastn.tsv"
    if kind == "real":
        hf_all = hits.copy()                                  # the census hits (results/02_*.tsv), Euphorbia already removed
    else:
        qd = TMP / f"decoy_{kind}.faa"; SeqIO.write(decoy(kind), qd, "fasta")
        if not tsv.exists():
            subprocess.run(["tblastn", "-query", str(qd), "-db", str(db), "-db_gencode", "4", "-evalue", "1e-5", "-max_target_seqs", "100",
                            "-num_threads", "3", "-outfmt", "6 qseqid sseqid pident length qlen qstart qend sstart send evalue bitscore",
                            "-out", str(tsv)], check=True)
        hf_all = pd.read_csv(tsv, sep="\t", names=cols)
        hf_all["genome"] = hf_all.qseqid.str.split("|").str[0]; hf_all["locus_tag"] = hf_all.qseqid.str.split("|").str[1]
        hf_all["qcov"] = hf_all["alen"] / hf_all["qlen"]
        hf_all = hf_all[~hf_all.sseqid.str.startswith("Euphorbia")]
    for gb, gid, glbl, wins in GENOMES:
        d = cds_table(gb); hf = hf_all[hf_all.genome == gid]
        for filt in ("published", "bs50"):
            inpp, core, hit, c = counts(d, tags(hf, filt), wins)
            summ.append(dict(query_set=kind, genome=glbl, filter=filt, window_hits=c[0], window_total=c[1], core_hits=c[2], core_total=c[3],
                             other_hits=c[4], other_total=c[5], all_cds_with_hit=int(hit.sum()), all_cds=len(d)))
S = pd.DataFrame(summ); S.to_csv(FIX / "r10_decoy_summary.tsv", sep="\t", index=False)
print("=== A. decoy tblastn (same command, same filters) ===")
print(S.to_string(index=False))

# ---------------------------------------------------------------- B. length-matched null
rows = []
allcds = []
for gb, gid, glbl, wins in GENOMES:
    d = cds_table(gb); hf = hits[hits.genome == gid]
    for filt in ("published", "bs50"):
        inpp, core, hit, c = counts(d, tags(hf, filt), wins)
        t = d.copy(); t["core"] = core.values; t["win"] = inpp.values; t["hit"] = hit.values; t["filter"] = filt; t["genome"] = glbl
        allcds.append(t)
A = pd.concat(allcds)
for filt in ("published", "bs50"):
    for scope in ("pooled", "CP125275.1", "NZ_LN828718.1"):
        t = A[A["filter"] == filt]
        if scope != "pooled": t = t[t.genome.str.contains(scope.split(".")[0])]
        edges = np.quantile(t.aa, [0, .25, .5, .75, 1]); edges[-1] += 1
        t = t.assign(q=pd.cut(t.aa, edges, right=False, labels=False, include_lowest=True))
        for refname, ref in (("all non-core CDS", t[~t.core]), ("non-core CDS outside windows", t[(~t.core) & (~t.win)])):
            E = 0.0
            for q, g in t[t.core].groupby("q"):
                r = ref[ref.q == q]; E += len(g) * r.hit.mean()
            rows.append(dict(filter=filt, scope=scope, reference=refname, n_core=int(t.core.sum()), core_hits=int(t[t.core].hit.sum()),
                             core_median_aa=float(t[t.core].aa.median()), noncore_median_aa=float(t[~t.core].aa.median()),
                             expected_core_hits_length_matched=round(E, 2), p_zero_core_hits=float(np.exp(-E))))
L = pd.DataFrame(rows); L.to_csv(FIX / "r10_length_matched.tsv", sep="\t", index=False)
print("\n=== B. length-matched expectation for core CDS ===")
print(L.to_string(index=False))

# ---------------------------------------------------------------- C. phi29 capsid/scaffold positive controls
fa = TMP / "phi29_capsid_scaffold.faa"
if not fa.exists():
    txt = ""
    for acc in ("P13849", "P13848"):
        txt += urllib.request.urlopen(f"https://rest.uniprot.org/uniprotkb/{acc}.fasta", timeout=60).read().decode()
    fa.write_text(txt)
panel = TMP / "pfam_panel.hmm"
tbl = TMP / "phi29_ctrl.domtblout"
subprocess.run(["hmmscan", "--cpu", "2", "-Z", "25000", "-E", "10", "--domtblout", str(tbl), "-o", "/dev/null", str(panel), str(fa)], check=True)
rr = []
for ln in tbl.read_text().splitlines():
    if ln.startswith("#"): continue
    f = ln.split(None, 22)
    rr.append(dict(query=f[3], pfam=f[1], pfam_name=f[0], seq_evalue=float(f[6]), seq_score=float(f[7])))
R = pd.DataFrame(rr).sort_values(["query", "seq_evalue"]).groupby("query").head(3)
R.to_csv(FIX / "r10_phi29_control_hits.tsv", sep="\t", index=False)
print("\n=== C. phi29 capsid (P13849) and scaffold (P13848) through the Pfam role panel ===")
print(R.to_string(index=False))

# ---------------------------------------------------------------- D. Gyromitra circle: does any ORF hit the phi29 capsid family?
# The conjecture page reports that the Gyromitra capsid protein matches a phi29 Pfam capsid family (E = 4e-29).  All six-frame code-4 ORFs
# (>= 80 aa between stops) of JBAMAC010000199.1 are scanned against the same 1,061-HMM panel, which contains Phi29_MCP (PF25622).
rec = next(SeqIO.parse(BASE / "data" / "contigs" / "Gyromitra_13kb_JBAMAC010000199.1.fna", "fasta"))
segs = []
for strand, s in (("+", rec.seq), ("-", rec.seq.reverse_complement())):
    for f in range(3):
        p = str(s[f:len(s) - ((len(s) - f) % 3)].translate(table=4)); pos = 0
        for seg in p.split("*"):
            if len(seg) >= 80: segs.append((f"gyro_orf_{strand}{f}_{pos}_{len(seg)}", seg))
            pos += len(seg) + 1
gfa = TMP / "gyromitra_orfs.faa"; gfa.write_text("".join(f">{n}\n{s}\n" for n, s in segs))
gtbl = TMP / "gyromitra_orfs.domtblout"
subprocess.run(["hmmscan", "--cpu", "2", "-Z", "25000", "-E", "1e-3", "--domtblout", str(gtbl), "-o", "/dev/null", str(panel), str(gfa)], check=True)
gr = []
for ln in gtbl.read_text().splitlines():
    if ln.startswith("#"): continue
    f = ln.split(None, 22); gr.append(dict(orf=f[3], pfam=f[1], pfam_name=f[0], seq_evalue=float(f[6]), seq_score=float(f[7])))
G = pd.DataFrame(gr, columns=["orf", "pfam", "pfam_name", "seq_evalue", "seq_score"])
G.to_csv(FIX / "r10_gyromitra_orf_scan.tsv", sep="\t", index=False)
print("\n=== D. Gyromitra circle: %d six-frame code-4 ORFs >= 80 aa scanned against the 1,061-HMM panel (E <= 1e-3) ===" % len(segs))
print(G.sort_values("seq_evalue").head(8).to_string(index=False) if len(G) else "no hit")
print("ORFs with any hit:", G.orf.nunique(), "; hits to PF25622 (Phi29_MCP):", int((G.pfam.str.startswith("PF25622")).sum()))
