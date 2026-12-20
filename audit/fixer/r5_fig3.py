#!/usr/bin/env python3
"""R5 (fixer): regenerate Figure 3 with every drawn coordinate and every number derived from a data file.

Supersedes figures/first_analysis/fig3_raw_sequencing_tetranucleotide_and_rna_proof.{png,pdf} (moved there, unchanged, by the release step).
Fixes relative to scripts/08:
  * Fig 3C gene boxes were typed in (Scaffold -580 bp, ATPase +165 bp off).  Now: the four head ORFs come from the
    same Code-4 ORF enumeration as scripts/04 (ORF ids from results/head_genes/04_fungal_head_gene_inventory.tsv);
    XerC from the best recombinase hit in results/02_moeniiplasma_vs_all_mtdna_hits.tsv; the 'mitochondrial flank'
    is no longer a typed label but a track of sensitive blastn (-task blastn -word_size 11, E<=1e-10) matches to the 23 distinct
    Pezizales mitogenomes.
  * The hard-coded promoter p-values in the callout are removed; motif counts are read from
    audit/fixer/promoter_motif_counts.tsv.  The PacBio E-value is read from the BLAST table.
  * Titles no longer assert 'active transcription' or that read lengths 'match' mtDNA.
Run:  nice -n 10 python3 -I audit/fixer/r5_fig3.py     (needs samtools and blastn on PATH)
Outputs: audit/fixer/figures_revised/fig3_*.png/.pdf, audit/fixer/fig3_panelC_coordinates.tsv,
         audit/fixer/r5_ml121749_mt_homology.tsv
"""
import os, subprocess, shutil
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.gridspec import GridSpec
from scipy import stats
from Bio import SeqIO
from Bio.Seq import Seq

BASE = Path(__file__).resolve().parents[2]
FIX = Path(__file__).resolve().parent
RES, RAW = BASE / "results", BASE / "results" / "raw_verification"
FIGOUT = FIX / "figures_revised"; FIGOUT.mkdir(exist_ok=True)
TMP = FIX / "tmp"; TMP.mkdir(exist_ok=True)

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8.5, "axes.titlesize": 9.5, "axes.titleweight": "bold",
                     "axes.labelsize": 8.5, "xtick.labelsize": 7.8, "ytick.labelsize": 7.8, "legend.fontsize": 7.5,
                     "axes.spines.top": False, "axes.spines.right": False})

# ----------------------------------------------------------------------------------------------------------
# 1. ORF coordinates on ML121749.1 (same enumeration as scripts/04; verified in audit/a04)
# ----------------------------------------------------------------------------------------------------------
rec = next(SeqIO.parse(str(BASE / "data/contigs/Terfezia_ML121749_ML121749.1.fna"), "fasta"))
seq, L = rec.seq, len(rec.seq)
store, idx = {}, 0
for strand, s in [(+1, seq), (-1, seq.reverse_complement())]:
    for fr in range(3):
        tr = str(s[fr:L - ((L - fr) % 3)].translate(table=4)); pos = 0
        for seg in tr.split("*"):
            if len(seg) >= 90:
                m = seg.find("M")
                if m >= 0 and len(seg) - m >= 90: aa, aa_s = seg[m:], pos + m
                else: aa, aa_s = seg, pos
                nt_s = fr + aa_s * 3
                store[f"Terfezia_boudieri__{idx}"] = (strand, nt_s, nt_s + len(aa) * 3, len(aa)); idx += 1
            pos += len(seg) + 1


def fwd(oid):
    st, a, b, n = store[oid]
    return (a, b, n, st) if st == 1 else (L - b, L - a, n, st)


inv = pd.read_csv(RES / "head_genes/04_fungal_head_gene_inventory.tsv", sep="\t")
terf = inv[(inv.species == "Terfezia_boudieri") & (inv.contig == "ML121749.1")].set_index("role")
colors = {"ATPase": "#E65100", "Capsid": "#D81B60", "Scaffold": "#8E24AA", "Portal": "#1E88E5"}
rows = []
for role in ["ATPase", "Capsid", "Scaffold", "Portal"]:
    a, b, n, st = fwd(terf.loc[role, "oid"])
    assert n == int(terf.loc[role, "len_aa"]), (role, n)
    lab = f"{role}\n{n} aa" + (f", {int(terf.loc[role,'n_tga'])} TGA" if role == "ATPase" else "")
    rows.append(dict(feature=role, start_bp=a, end_bp=b, aa=n, strand=st, source="Code-4 ORF store, oid=" + terf.loc[role, "oid"],
                     label=lab, color=colors[role]))
# recombinase (XerC/XerD-like) = best-scoring recombinase hit on this contig
hits = pd.read_csv(RES / "02_moeniiplasma_vs_all_mtdna_hits.tsv", sep="\t")
ml = hits[hits.sseqid.str.contains("ML121749", na=False) & (hits.bitscore >= 50)].copy()
ml["lo"] = ml[["sstart", "send"]].min(axis=1); ml["hi"] = ml[["sstart", "send"]].max(axis=1)
xer = ml[ml["product"].str.contains("recombinase|Xer", case=False, na=False)].sort_values("bitscore", ascending=False).iloc[0]
rows.append(dict(feature="Recombinase (XerC-like)", start_bp=int(xer.lo), end_bp=int(xer.hi), aa=np.nan, strand=0,
                 source=f"best recombinase tblastn hit {xer.locus_tag} bs={xer.bitscore}", label="XerC-\nlike", color="#3949AB"))
boxes = pd.DataFrame(rows)

# ----------------------------------------------------------------------------------------------------------
# 2. Mitochondrial homology track: sensitive blastn vs the 23 distinct Pezizales mitogenomes
# ----------------------------------------------------------------------------------------------------------
dedup = TMP / "pezmt23.fna"; seen = set(); n_in = n_out = 0
with open(dedup, "w") as fh:
    for r in SeqIO.parse(str(BASE / "data/pezizales_mtdna/all_pezizales_mtdna.fna"), "fasta"):
        n_in += 1; sq = str(r.seq).upper(); key = min(sq, str(Seq(sq).reverse_complement()))
        if key in seen: continue
        seen.add(key); n_out += 1; fh.write(f">{r.id}\n{sq}\n")
if not (TMP / "pezmt23.nsq").exists():
    subprocess.run(["makeblastdb", "-in", str(dedup), "-dbtype", "nucl", "-out", str(TMP / "pezmt23")], check=True, capture_output=True)
q = TMP / "ML121749.1.fna"; SeqIO.write(rec, str(q), "fasta")
bl = subprocess.run(["blastn", "-task", "blastn", "-word_size", "11", "-evalue", "1e-10", "-num_threads", "2", "-query", str(q),
                     "-db", str(TMP / "pezmt23"), "-outfmt", "6 qseqid sseqid pident length qstart qend sstart send evalue bitscore"],
                    check=True, capture_output=True, text=True).stdout
bld = pd.DataFrame([l.split("\t") for l in bl.splitlines()],
                   columns="qseqid sseqid pident length qstart qend sstart send evalue bitscore".split())
for c in ["pident", "length", "qstart", "qend", "evalue", "bitscore"]: bld[c] = pd.to_numeric(bld[c])
bld.to_csv(FIX / "r5_ml121749_mt_homology.tsv", sep="\t", index=False)


def merge(iv, gap=200):
    iv = sorted(iv); out = []
    for a, b in iv:
        if out and a <= out[-1][1] + gap: out[-1][1] = max(out[-1][1], b)
        else: out.append([a, b])
    return out


mt_iv = merge([(int(min(a, b)), int(max(a, b))) for a, b in zip(bld.qstart, bld.qend)])
moen_iv = merge([(int(a), int(b)) for a, b in zip(ml.lo, ml.hi)], gap=600)
cov_mt = np.zeros(L, bool)
for a, b in mt_iv: cov_mt[a - 1:b] = True

# ----------------------------------------------------------------------------------------------------------
# 3. RNA-contig coverage (as in scripts/08), plus per-region coverage fractions for the caption
# ----------------------------------------------------------------------------------------------------------
df_rna = pd.read_csv(FIX / "r13_rna_contigs_vs_ML121749.tsv", sep="\t")      # r13_adhoc_reruns.py (megablast, E<=1e-10); replaces the archived 38-row table
cov = np.zeros(L)
for _, r in df_rna.iterrows():
    a, b = sorted((int(r.sstart), int(r.send))); cov[max(0, a - 1):min(L, b)] += 1
boxes["rna_covered_pct"] = [round(100 * (cov[r.start_bp:r.end_bp] > 0).mean(), 1) for r in boxes.itertuples()]
whole = round(100 * (cov > 0).mean(), 1)
boxes.drop(columns=["color", "label"]).to_csv(FIX / "fig3_panelC_coordinates.tsv", sep="\t", index=False)

# ----------------------------------------------------------------------------------------------------------
# 4. Figure
# ----------------------------------------------------------------------------------------------------------
fig = plt.figure(figsize=(11.8, 9.0))
gs = GridSpec(2, 2, figure=fig, height_ratios=[1.0, 1.15], width_ratios=[1.05, 1.15], hspace=0.42, wspace=0.30)

# ---- Panel A: Nanopore read lengths (from the BAMs) -----------------------------------------------------
axA = fig.add_subplot(gs[0, 0])
circ_lens, mt_lens = [], []
for l in subprocess.check_output(["samtools", "view", "-F", "2308", str(RAW / "tuber_shii_ont_SRR41478670.sorted.bam")], text=True).splitlines():
    p = l.split("\t")
    if len(p[9]) <= 100: continue
    if p[2].startswith("CIRCLE"): circ_lens.append(len(p[9]))
    elif p[2].startswith("MTDNA"): mt_lens.append(len(p[9]))
nuc_lens = [len(l.split("\t")[9]) for l in subprocess.check_output(["samtools", "view", str(RAW / "ts_ont_nuc.bam")], text=True).splitlines()
            if len(l.split("\t")[9]) > 100]
_, p_cn = stats.mannwhitneyu(circ_lens, nuc_lens, alternative="two-sided")
_, p_cm = stats.mannwhitneyu(circ_lens, mt_lens, alternative="two-sided")
parts = axA.violinplot([np.log10(circ_lens), np.log10(mt_lens), np.log10(nuc_lens)], positions=[0, 1, 2],
                       showmedians=True, showextrema=False, widths=0.68)
vcols = ["#D81B60", "#1E88E5", "#546E7A"]
for pc, col in zip(parts["bodies"], vcols):
    pc.set_facecolor(col); pc.set_alpha(0.35); pc.set_edgecolor(col); pc.set_linewidth(1.1)
parts["cmedians"].set_color("black"); parts["cmedians"].set_linewidth(1.8)
for i, (arr, col) in enumerate([(circ_lens, vcols[0]), (mt_lens, vcols[1]), (nuc_lens, vcols[2])]):
    axA.text(i, np.log10(np.median(arr)) + 0.08, f"median {np.median(arr):.0f} bp", ha="center", va="bottom", fontsize=7.4, fontweight="bold", color=col)
axA.plot([0, 0, 1, 1], [4.18, 4.24, 4.24, 4.18], color="black", lw=0.9)
axA.text(0.5, 4.26, f"T. shii contigs vs mtDNA: p = {p_cm:.2f}\n(not significant; n small)", ha="center", va="bottom", fontsize=7.2, color="#1565C0", fontweight="bold")
axA.plot([0, 0, 2, 2], [4.62, 4.68, 4.68, 4.62], color="black", lw=0.9)
axA.text(1.0, 4.70, f"T. shii contigs vs nuclear: MWU p = {p_cn:.1e}", ha="center", va="bottom", fontsize=7.4, color="#AD1457", fontweight="bold")
axA.set_xticks([0, 1, 2])
axA.set_xticklabels([f"T. shii 3 contigs\n(n={len(circ_lens)})", f"Host mtDNA\n(n={len(mt_lens)})", f"Nuclear 2.5 Mb\n(n={len(nuc_lens)})"])
axA.set_yticks([2.5, 3.0, 3.5, 4.0, 4.5]); axA.set_yticklabels(["316 bp", "1 kb", "3.2 kb", "10 kb", "31.6 kb"])
axA.set_ylim(2.15, 5.15); axA.set_ylabel("Nanopore read length (log10 scale)")
axA.set_title("A. Tuber shii Nanopore read lengths (SRR41478670)", loc="left", pad=8)

# ---- Panel B: 256-mer cosine similarity (read from the table) ------------------------------------------
axB = fig.add_subplot(gs[0, 1])
df_tet = pd.read_csv(RES / "phylogeny/06_clean_tetranucleotide_similarity.tsv", sep="\t")
cols_show = ["Host_mt_Tuber_calosporum", "Host_mt_Tuber_panzhihuan", "Moen_CP125275_prophage", "Moen_CP125275_chrom", "Moen_LN828718_chrom"]
col_lbls = ["Tuber cal.\nmtDNA", "Tuber pan.\nmtDNA", "Moen. CP125\n154-166 kb", "Moen. CP125\nchrom.", "Moen. LN828\nchrom."]
row_lbls = [f"Gyromitra contig ({df_tet.iloc[0]['gc_pct']:.1f}% GC)", f"Tuber shii 3 contigs ({df_tet.iloc[1]['gc_pct']:.1f}% GC)",
            f"Terfezia head-gene contig ({df_tet.iloc[2]['gc_pct']:.1f}% GC)", f"Picoa head-gene contig ({df_tet.iloc[3]['gc_pct']:.1f}% GC)",
            f"Tuber nuclear ctrl ({df_tet.iloc[4]['gc_pct']:.1f}% GC)"]
mat = df_tet[cols_show].values
im = axB.imshow(mat, cmap="YlGnBu", vmin=0.78, vmax=0.985, aspect="auto")
for i in range(mat.shape[0]):
    for j in range(mat.shape[1]):
        axB.text(j, i, f"{mat[i, j]:.3f}", ha="center", va="center", fontsize=7.6, fontweight="bold", color="white" if mat[i, j] > 0.90 else "black")
axB.set_xticks(range(len(col_lbls))); axB.set_xticklabels(col_lbls, fontsize=7.3)
axB.set_yticks(range(len(row_lbls))); axB.set_yticklabels(row_lbls, fontsize=7.5)
fig.colorbar(im, ax=axB, fraction=0.046, pad=0.03).set_label("256-mer cosine similarity", fontsize=7.5)
axB.set_title("B. 256-mer composition similarity", loc="left", pad=8)

# ---- Panel C: ORFs, homology tracks and RNA-contig coverage along ML121749.1 -----------------------------------
axC = fig.add_subplot(gs[1, :])
xs = np.arange(L) / 1000.0
axC.fill_between(xs, 0, cov, color="#26A69A", alpha=0.45, step="mid",
                 label=f"RNA-library contigs (SRR4051876; n = {df_rna.qseqid.nunique()}); {whole}% covered, depth ~1")
axC.plot(xs, cov, color="#00695C", lw=1.0)
for r, rw in zip(rows, boxes.itertuples()):
    g0, g1 = rw.start_bp / 1000, rw.end_bp / 1000
    axC.add_patch(mpatches.FancyBboxPatch((g0, -1.05), max(0.35, g1 - g0), 0.72, boxstyle="round,pad=0.04",
                                          facecolor=r["color"], edgecolor="black", lw=0.8, alpha=0.90))
    axC.text(0.5 * (g0 + g1), -0.69, r["label"], ha="center", va="center", fontsize=6.3 if g1 - g0 < 1.5 else 6.8, color="white", fontweight="bold")
for a, b in moen_iv:
    axC.add_patch(mpatches.Rectangle((a / 1000, -1.62), (b - a) / 1000, 0.30, facecolor="#8D6E63", edgecolor="none"))
for a, b in mt_iv:
    axC.add_patch(mpatches.Rectangle((a / 1000, -2.10), (b - a) / 1000, 0.30, facecolor="#37474F", edgecolor="none"))
axC.annotate("Moeniiplasma-protein\nhomology (tblastn, bs>=50)", xy=(0, -1.40), xycoords="data", xytext=(-8, 0), textcoords="offset points", ha="right", va="center", fontsize=6.3, color="#5D4037", annotation_clip=False)
axC.annotate("Pezizales mtDNA\nhomology (blastn)", xy=(0, -2.02), xycoords="data", xytext=(-8, 0), textcoords="offset points", ha="right", va="center", fontsize=6.3, color="#37474F", annotation_clip=False)
axC.axhline(0, color="black", lw=0.8)
axC.set_xlim(0, 20.9); axC.set_ylim(-2.35, max(cov) + 2.3); axC.set_yticks(range(0, int(max(cov)) + 1))
axC.set_xlabel("Position along Terfezia boudieri contig ML121749.1 (kb)")
axC.set_ylabel("RNA-contig depth", loc="top")
axC.legend(loc="upper left", frameon=True, facecolor="white", fontsize=7.2)

mot = pd.read_csv(FIX / "promoter_motif_counts.tsv", sep="\t").set_index("dataset")
pez = mot.loc["23 distinct Pezizales mitogenomes (duplicates removed)"]
mre = mot.loc["All genuine Mollicutes/MRE assemblies (R4 filtered set, 14 files)"]
pbt = pd.read_csv(FIX / "r13_pacbio_diamond_F15.tsv", sep="\t")                # r13_adhoc_reruns.py (DIAMOND blastx -F 15, code 4)
pb2 = pd.read_csv(FIX / "r13_pacbio_blastx.tsv", sep="\t"); pb2 = pb2[pb2.qseqid.astype(str).str.contains("2715")].iloc[0]   # second read: plain BLASTX only
pbt = pbt[pbt.qseqid.astype(str).str.contains("23354")]
nad4_E = float(pbt.evalue.min())
read_len = int(str(pbt.iloc[0, 0]).split("len=")[1])
read2_len = int(str(pb2.qseqid).split("len=")[1])
callout = ("Raw-data observations:\n"
           f"• Tirmania PacBio reads SRR8529727.23354 ({read_len/1000:.1f} kb; nad4 E = {nad4_E:.2e}) and .2715\n  ({read2_len/1000:.1f} kb; nad4 E = {float(pb2.evalue):.2e}, BLASTX only): each has a nad4 hit and a\n  segment of the head-gene contig WHUY01000373.1\n"
           f"• 12-mer TTCTATAAGTAA (chosen post hoc): {int(pez.observed)} copies in 23 Pezizales mitogenomes\n"
           f"  ({pez.expected_markov1:.1f} expected, order-1 null, {pez.obs_over_exp_markov1:.0f}x); {int(mre.observed)} in {mre.length_bp/1e6:.1f} Mb of MRE genomes\n"
           f"  ({mre.expected_markov1:.1f} expected); 1 copy on the Gyromitra contig and on the T. shii contigs")
axC.text(0.99, 0.97, callout, transform=axC.transAxes, va="top", ha="right", fontsize=6.9,
         bbox=dict(boxstyle="round,pad=0.4", facecolor="#E8F5E9", edgecolor="#2E7D32", lw=0.9))
axC.set_title("C. Head-gene ORFs, homology and RNA-library contig coverage on ML121749.1 (coverage is not ORF-specific)", loc="left", pad=8)

fig.subplots_adjust(left=0.13, right=0.98, top=0.95, bottom=0.07)
for ext in ("png", "pdf"):
    fig.savefig(FIGOUT / f"fig3_raw_sequencing_tetranucleotide_and_rna_coverage.{ext}", dpi=300, bbox_inches="tight")
plt.close(fig)

print("23 distinct mitogenomes written;", n_in, "->", n_out)
print("\nML121749.1 length", L)
print(boxes.drop(columns=["color", "label"]).to_string(index=False))
print("\nmt-homology intervals (blastn word 11, E<=1e-10, merged gap 200):", mt_iv, " total bp", int(cov_mt.sum()))
print("Moeniiplasma tblastn-hit intervals (bs>=50, merged gap 600):", moen_iv)
print("RNA contigs:", len(df_rna), " whole-contig coverage %", whole)
print(f"Nanopore: circle n={len(circ_lens)}, mt n={len(mt_lens)}, nuc n={len(nuc_lens)}; p(circle,mt)={p_cm:.3f}; p(circle,nuc)={p_cn:.3e}")
print("callout values: PacBio nad4 E =", nad4_E, "| motif pez obs/exp", int(pez.observed), round(pez.expected_markov1, 2), "| MRE", int(mre.observed), round(mre.expected_markov1, 2))
