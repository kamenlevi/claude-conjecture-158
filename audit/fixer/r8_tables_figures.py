#!/usr/bin/env python3
"""R8 (fixer): rebuild the supplementary tables and Figures 1-2 from the revised, script-written inputs in audit/fixer/.

Supersedes scripts/08 (left untouched).  Reads:  TableS1_revised.tsv (r1), TableS2b_revised.tsv (r7), TableS3_revised.tsv (r2),
TableS4_revised.tsv + r3_families.tsv (r3), pfam_roles*.tsv (r6), promoter_motif_counts.tsv (r4b) and the original
results/ files for the head-gene inventory and the as-shipped AU tests.  Figure 3 is produced by r5_fig3.py.
Run:  nice -n 10 python3 -I audit/fixer/r8_tables_figures.py
Outputs: audit/fixer/tables_revised/*.tsv, audit/fixer/figures_revised/fig1_*.{png,pdf}, fig2_*.{png,pdf},
         audit/fixer/r8_numbers.tsv (every number quoted from these figures/tables, for the manuscript number manifest)
"""
import re
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.gridspec import GridSpec
from Bio import SeqIO, Phylo
from Bio.Seq import Seq

BASE = Path(__file__).resolve().parents[2]
FIX = Path(__file__).resolve().parent
RES = BASE / "results"; PHY = RES / "phylogeny"
TBL = FIX / "tables_revised"; TBL.mkdir(exist_ok=True)
FIG = FIX / "figures_revised"; FIG.mkdir(exist_ok=True)
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8.5, "axes.titlesize": 9.5, "axes.titleweight": "bold",
                     "axes.labelsize": 8.5, "xtick.labelsize": 7.8, "ytick.labelsize": 7.8, "legend.fontsize": 7.5,
                     "axes.spines.top": False, "axes.spines.right": False})
numbers = []          # (key, value, source)


def note(key, value, src): numbers.append({"key": key, "value": value, "source": src})


# ============================================================================ tables
s1 = pd.read_csv(FIX / "TableS1_revised.tsv", sep="\t"); s1.to_csv(TBL / "TableS1_revised.tsv", sep="\t", index=False)
for r in s1.itertuples():
    g = r.genome.split("(")[1].rstrip(")")
    note(f"S1.{g}.prophage", f"{r.prophage_hits}/{r.prophage_total}", "TableS1_revised.tsv")
    note(f"S1.{g}.core_published", f"{r.core_housekeeping_hits}/{r.core_housekeeping_total}", "TableS1_revised.tsv")
    note(f"S1.{g}.core_unfiltered", f"{r.core_housekeeping_hits_unfiltered}/{r.core_housekeeping_total}", "TableS1_revised.tsv")
    note(f"S1.{g}.p_core_published", f"{r.fisher_p_vs_core:.3g}", "TableS1_revised.tsv")
    note(f"S1.{g}.p_core_unfiltered", f"{r.fisher_p_vs_core_unfiltered:.3g}", "TableS1_revised.tsv")
    note(f"S1.{g}.nonprophage", f"{r.all_nonprophage_hits}/{r.all_nonprophage_total}", "TableS1_revised.tsv")
    note(f"S1.{g}.p_nonprophage_published", f"{r.fisher_p_vs_nonprophage:.3g}", "TableS1_revised.tsv")

inv = pd.read_csv(RES / "head_genes/04_fungal_head_gene_inventory.tsv", sep="\t")
s2a = inv.copy()
win8 = s2a.species == "Morchella_Win8"
s2a["status_as_shipped"] = s2a["status"]; s2a["kind_as_shipped"] = s2a["kind"]
s2a.loc[win8 & s2a.role.isin(["Portal", "Capsid", "ATPase"]), "status"] = "NOT_ORTHOLOGOUS(20-26%_id)"
s2a.loc[win8 & (s2a.role == "Scaffold"), "status"] = "NOT_ASSESSED(excluded_contig)"
s2a.loc[win8, "kind"] = "Unplaced_contig_SRR11908123_149"
s2a = s2a.rename(columns={"walker_a": "walker_a_motif_regex_only"})
s2a["status_definition"] = ("INTACT = ORF >= 70% of the reference length under Code 4 (no start-codon, stop-codon or motif requirement); "
                            "ABSENT = no DIAMOND hit at E<=1e-5 against the 8-sequence seed database (not demonstrated gene loss)")
s2a.to_csv(TBL / "TableS2a_revised.tsv", sep="\t", index=False)
ok = s2a[(s2a.status == "INTACT")]
head_tga, head_tgg = int(ok.n_tga.sum()), int(ok.n_tgg.sum())
shipped_ok = inv[inv.status == "INTACT"]
note("S2a.head_TGA_TGG_excl_Win8", f"{head_tga}/{head_tga+head_tgg}", "TableS2a_revised.tsv (INTACT rows, Win8 excluded)")
note("S2a.head_TGA_pct_excl_Win8", f"{100*head_tga/(head_tga+head_tgg):.1f}", "TableS2a_revised.tsv")
note("S2a.head_TGA_TGG_as_shipped_incl_Win8", f"{int(shipped_ok.n_tga.sum())}/{int(shipped_ok.n_tga.sum()+shipped_ok.n_tgg.sum())}", "results/head_genes/04_fungal_head_gene_inventory.tsv")
note("S2a.n_species_with_intact_head_ORFs_excl_Win8", int(ok.species.nunique()), "TableS2a_revised.tsv")
note("S2a.n_intact_rows_excl_Win8", len(ok), "TableS2a_revised.tsv")
wb = ok[ok.species == "Morchella_Win8"]  # empty by construction
# TGA under Code 1: is each INTACT Portal/Capsid/ATPase ORF truncated if TGA were a stop?  (CDS files from scripts/04; no Scaffold CDS file exists)
shat = []
for role in ["Portal", "Capsid", "ATPase"]:
    cds = {r.id.split("|")[1]: str(r.seq).upper() for r in SeqIO.parse(RES / f"head_genes/{role}_cds.fna", "fasta") if r.id.startswith("FUNGAL")}
    for r in ok[ok.role == role].itertuples():
        nt = cds.get(r.species)
        if nt is None: continue
        nt = nt[:len(nt) - len(nt) % 3]; aa1 = str(Seq(nt).translate(table=1)); frag = max(len(x) for x in aa1.split("*"))
        shat.append({"species": r.species, "role": role, "len_aa": len(nt) // 3, "n_TGA_codons": sum(nt[i:i + 3] == "TGA" for i in range(0, len(nt), 3)),
                     "longest_code1_fragment_aa": frag, "shattered_by_nuclear_code": bool(frag < 0.75 * (len(nt) // 3) and "TGA" in [nt[i:i + 3] for i in range(0, len(nt), 3)])})
shat = pd.DataFrame(shat); shat.to_csv(TBL / "head_gene_code1_truncation.tsv", sep="\t", index=False)
n_shat, n_shat_tot = int(shat.shattered_by_nuclear_code.sum()), len(shat)
note("head_ORFs_truncated_to_<75pct_under_code1", f"{n_shat}/{n_shat_tot}", "tables_revised/head_gene_code1_truncation.tsv (Portal/Capsid/ATPase INTACT ORFs, Win8 excluded)")

s2b = pd.read_csv(FIX / "TableS2b_revised.tsv", sep="\t"); s2b.to_csv(TBL / "TableS2b_revised.tsv", sep="\t", index=False)
s2b_sum = pd.read_csv(FIX / "TableS2b_summary.tsv", sep="\t"); s2b_sum.to_csv(TBL / "TableS2b_summary.tsv", sep="\t", index=False)
s3 = pd.read_csv(FIX / "TableS3_revised.tsv", sep="\t"); s3.to_csv(TBL / "TableS3_revised.tsv", sep="\t", index=False)
c_ok = s3[s3.orf_complete_start_stop]
note("S3.loci_total", len(s3), "TableS3_revised.tsv"); note("S3.loci_with_start_stop_ORF", len(c_ok), "TableS3_revised.tsv")
note("S3.TGA_total", int(c_ok.n_TGA_Trp.sum()), "TableS3_revised.tsv"); note("S3.TGG_total", int(c_ok.n_TGG_Trp.sum()), "TableS3_revised.tsv")
cargo_pct = 100 * c_ok.n_TGA_Trp.sum() / (c_ok.n_TGA_Trp.sum() + c_ok.n_TGG_Trp.sum())
note("S3.TGA_pct_of_Trp", f"{cargo_pct:.1f}", "TableS3_revised.tsv")
note("S3.shattered_YES", f"{int((c_ok.shattered_by_nuclear_code=='YES').sum())}/{len(c_ok)}", "TableS3_revised.tsv")
note("S3.weak_hits_bitscore_lt50", int(s3.weak_hit_bitscore_lt50.sum()), "TableS3_revised.tsv")

# Table S4: pruned (R3) + as-shipped panels labelled superseded
shipped_au = pd.read_csv(PHY / "07c_full_mre_au_tests.tsv", sep="\t"); shipped_au["panel"] = "SUPERSEDED_unpruned_6F_incl_Win8"
nm_rows = []
for role in ["Portal", "Capsid", "ATPase"]:
    f = PHY / f"{role}_nm_au.iqtree"
    if f.exists():
        txt = f.read_text().split("USER TREES", 1)[1]
        rows = [l.split() for l in txt.splitlines() if re.match(r"^\s+[12]\s+-?\d", l)]
        num = lambda t: [float(x) for x in t if re.match(r"^-?\d+(\.\d+)?([eE][+-]?\d+)?$", x)]
        n1, n2 = num(rows[0]), num(rows[1])
        nm_rows.append({"role": role, "n_fungal": 5, "n_mre": 4 if role == "Portal" else 8, "logL_unconstrained": n1[1], "logL_monophyly": n2[1],
                        "deltaL": n2[2], "bp_RELL": n2[3], "p_KH": n2[4], "p_SH": n2[5], "p_AU": n2[7], "panel": "SUPERSEDED_unpruned_excl_Win8 (no script produced these runs)"})
au_pr = pd.read_csv(FIX / "TableS4_revised.tsv", sep="\t")
au_pr["panel"] = np.where(au_pr["variant"] == "main", "R3_pruned_orthologs", "R3_pruned_orthologs_sensitivity_frag80")
au_all = pd.concat([au_pr, shipped_au, pd.DataFrame(nm_rows)], ignore_index=True)
au_all["note"] = ""
au_all.loc[au_all.panel.str.startswith("SUPERSEDED") & (au_all.role == "ATPase"), "note"] = "dL reflects forced monophyly across >=4 paralogous AAA+ families, not multiple transfers"
au_all.loc[au_all.panel.str.startswith("SUPERSEDED") & (au_all.role == "Capsid"), "note"] = "panel includes divergent paralogs and a fragment; see pruned rows"
au_all.loc[(au_all.role == "ATPase") & au_all.panel.str.startswith("R3"), "note"] = "no ATPase family has >=2 fungal lineages and >=2 MRE sequences after pruning (see r3_families.tsv); not testable"
au_all.to_csv(TBL / "TableS4_revised.tsv", sep="\t", index=False)
fam_df = pd.read_csv(FIX / "r3_families.tsv", sep="\t"); fam_df.to_csv(TBL / "TableS4b_orthology_families.tsv", sep="\t", index=False)
for r in au_pr.itertuples():
    note(f"S4.{r.family}.n", f"{r.n_fungal}F+{r.n_mre}M", "TableS4_revised.tsv"); note(f"S4.{r.family}.deltaL", f"{r.deltaL:.2f}", "TableS4_revised.tsv")
    note(f"S4.{r.family}.p_AU", f"{r.p_AU:.3g}", "TableS4_revised.tsv"); note(f"S4.{r.family}.logL_unconstrained", f"{r.logL_unconstrained:.2f}", "TableS4_revised.tsv")
for r in shipped_au.itertuples():
    note(f"S4.superseded.{r.role}.deltaL", f"{r.deltaL:.2f}", "results/phylogeny/07c_full_mre_au_tests.tsv"); note(f"S4.superseded.{r.role}.p_AU", f"{r.p_AU:.3g}", "results/phylogeny/07c_full_mre_au_tests.tsv")
for r in nm_rows:
    note(f"S4.superseded_exclWin8.{r['role']}.deltaL", f"{r['deltaL']:.2f}", f"results/phylogeny/{r['role']}_nm_au.iqtree"); note(f"S4.superseded_exclWin8.{r['role']}.p_AU", f"{r['p_AU']:.3g}", f"results/phylogeny/{r['role']}_nm_au.iqtree")
strict = pd.read_csv(PHY / "06_iqtree3_au_test_summary.tsv", sep="\t")
for r in strict.itertuples():
    note(f"strictAU.{r.role}.n", f"{r.n_fungal}F+{r.n_moen}M", "results/phylogeny/06_iqtree3_au_test_summary.tsv"); note(f"strictAU.{r.role}.deltaL", f"{r.deltaL:.4g}", "06_iqtree3_au_test_summary.tsv"); note(f"strictAU.{r.role}.p_AU", f"{r.p_AU:.3g}", "06_iqtree3_au_test_summary.tsv")
for r in fam_df[fam_df.variant == "main"].itertuples():
    note(f"S4b.{r.family}", f"{r.n_fungal}F+{r.n_mre}M median_id={r.median_pairwise_id}", "r3_families.tsv")

# R7 numbers
for r in s2b_sum[s2b_sum.pair_type == "ALL"].itertuples():
    note(f"S2b.{r.role}.n_pairs", r.n_pairs, "TableS2b_summary.tsv"); note(f"S2b.{r.role}.n_dS_saturated", r.n_dS_saturated, "TableS2b_summary.tsv")
    note(f"S2b.{r.role}.n_pS_at_cap", r.n_pS_at_cap, "TableS2b_summary.tsv"); note(f"S2b.{r.role}.median_pN", f"{r.median_pN:.3f}", "TableS2b_summary.tsv")
    note(f"S2b.{r.role}.median_pS", f"{r.median_pS:.3f}", "TableS2b_summary.tsv"); note(f"S2b.{r.role}.median_pN_over_pS", f"{r.median_pN_over_pS:.3f}", "TableS2b_summary.tsv")
    note(f"S2b.{r.role}.shipped_median_omega", f"{r.median_shipped_omega:.3f}", "TableS2b_summary.tsv")
    note(f"S2b.{r.role}.shipped_omega_range", f"{r.min_shipped_omega:.3f}-{r.max_shipped_omega:.3f}", "TableS2b_summary.tsv")
unsat = s2b[~s2b.dS_saturated]
for r in unsat.itertuples():
    note(f"S2b.unsaturated.{r.role}.{r.seq1.replace('FUNGAL_','')}-{r.seq2.replace('FUNGAL_','')}", f"omega={r.dN_dS_uncapped:.3f} dS={r.dS_uncapped:.3f} pN={r.pN:.3f} pS={r.pS:.3f}", "TableS2b_revised.tsv")
cap_fm = s2b[(s2b.role == "Capsid") & (s2b.pair_type == "Fungal-Moen")]
note("S2b.Capsid_fungal_MRE.pS_range", f"{cap_fm.pS.min():.3f}-{cap_fm.pS.max():.3f}", "TableS2b_revised.tsv")
note("S2b.Capsid_fungal_MRE.pN_range", f"{cap_fm.pN.min():.3f}-{cap_fm.pN.max():.3f}", "TableS2b_revised.tsv")
note("S2b.Capsid_fungal_MRE.n_pS_ge_0.75", int((cap_fm.pS >= 0.75).sum()), "TableS2b_revised.tsv")
note("S2b.total_dS_saturated", f"{int(s2b.dS_saturated.sum())}/{len(s2b)}", "TableS2b_revised.tsv")

# ============================================================================ Figure 1
pf = pd.read_csv(FIX / "pfam_roles.tsv", sep="\t")
fig = plt.figure(figsize=(12.2, 8.6))
gs = GridSpec(2, 2, figure=fig, height_ratios=[1.05, 1.2], width_ratios=[1.05, 1.15], hspace=0.42, wspace=0.42)
axA = fig.add_subplot(gs[0, 0])
genomes = [f"Moeniiplasma\nCP125275.1\n({int(s1.total_cds[0])} CDS)", f"Ca. Moeniiplasma\nNZ_LN828718.1\n({int(s1.total_cds[1])} CDS)"]
x = np.arange(2); w = 0.25
pp, re_, co = s1.prophage_pct.values, s1.all_nonprophage_pct.values, s1.core_housekeeping_pct.values
axA.bar(x - w, pp, w, label="Declared head-gene-block windows", color="#D95F02", edgecolor="black", lw=0.7)
axA.bar(x, re_, w, label="All CDS outside the windows", color="#7570B3", edgecolor="black", lw=0.7)
axA.bar(x + w, co, w, label="Core housekeeping CDS\n(coverage-filtered hits)", color="#1B9E77", edgecolor="black", lw=0.7)
for i, r in enumerate(s1.itertuples()):
    axA.text(x[i] - w, pp[i] + 1.8, f"{r.prophage_hits}/{r.prophage_total}\n({pp[i]:.1f}%)", ha="center", va="bottom", fontsize=7.5, fontweight="bold", color="#A63603")
    axA.text(x[i], re_[i] + 1.8, f"{r.all_nonprophage_hits}/{r.all_nonprophage_total}\n({re_[i]:.1f}%)", ha="center", va="bottom", fontsize=7.0, color="#4A4488")
    axA.text(x[i] + w + 0.04, co[i] + 1.8, f"{r.core_housekeeping_hits}/{r.core_housekeeping_total}\n[{r.core_housekeeping_hits_unfiltered}/{r.core_housekeeping_total}]",
             ha="center", va="bottom", fontsize=6.6, fontweight="bold", color="#0B6E4F")
    y_top = max(pp[i], 28) + 20
    axA.plot([x[i] - w, x[i] - w, x[i] + w, x[i] + w], [y_top - 2, y_top, y_top, y_top - 2], color="black", lw=0.9)
    axA.text(x[i], y_top + 1.2, f"Fisher p = {r.fisher_p_vs_core:.1e}\n[unfiltered {r.fisher_p_vs_core_unfiltered:.1e}]", ha="center", va="bottom", fontsize=6.8, fontweight="bold")
axA.set_xticks(x); axA.set_xticklabels(genomes)
axA.set_ylabel("% of Moeniiplasma CDS with a hit on focal contigs\nor in 28 Pezizales mitogenome records"); axA.set_ylim(0, 135)
axA.set_yticks([0, 20, 40, 60, 80])
axA.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.92, fontsize=6.6, title="[ ] = same test without the coverage filter", title_fontsize=6.3)
axA.set_title("A. Hits inside declared windows vs\ncore housekeeping CDS", loc="left", pad=8)

axB = fig.add_subplot(gs[0, 1])
n_head_species = int(ok.species.nunique())
cats = [f"Head-gene ORFs\n(Portal/Scaffold/Capsid/ATPase\nin {n_head_species} fungi)", f"Morchella mtDNA cargo\n({len(c_ok)} loci with a\nstart-to-stop ORF)"]
head_pct = 100 * head_tga / (head_tga + head_tgg)
axB.barh([0, 1], [head_pct, cargo_pct], height=0.45, color="#E7298A", edgecolor="black", lw=0.8, label="TGA (Trp in Code 4; stop in Code 1)")
axB.barh([0, 1], [100 - head_pct, 100 - cargo_pct], left=[head_pct, cargo_pct], height=0.45, color="#BDBDBD", edgecolor="black", lw=0.8, label="TGG (canonical Trp)")
axB.text(head_pct / 2, 0, f"{head_tga}/{head_tga+head_tgg} ({head_pct:.1f}% TGA)", ha="center", va="center", color="white", fontweight="bold", fontsize=8.0)
ct, cg = int(c_ok.n_TGA_Trp.sum()), int(c_ok.n_TGG_Trp.sum())
axB.text(cargo_pct / 2, 1, f"{ct}/{ct+cg} ({cargo_pct:.1f}% TGA)", ha="center", va="center", color="white", fontweight="bold", fontsize=8.0)
axB.text(101.5, 0, f"{n_shat}/{n_shat_tot} Portal/Capsid/\nATPase ORFs truncated\nto <75% under Code 1", va="center", ha="left", fontsize=6.8, color="#880E4F", fontweight="bold")
axB.text(101.5, 1, f"{int((c_ok.shattered_by_nuclear_code=='YES').sum())}/{len(c_ok)} truncated\nto <75% under Code 1", va="center", ha="left", fontsize=6.8, color="#880E4F", fontweight="bold")
axB.set_yticks([0, 1]); axB.set_yticklabels(cats, fontsize=7.4)
axB.set_xlabel("Tryptophan codons (%) in Morchella cargo ORFs / head-gene ORFs of five fungi"); axB.set_xlim(0, 135); axB.set_ylim(-0.6, 1.8)
axB.legend(loc="upper center", ncol=1, frameon=True, facecolor="white", fontsize=7.0)
axB.set_title("B. TGA and TGG among Trp codons (code 4)", loc="left", pad=8)

axC = fig.add_subplot(gs[1, :])
sp_order = [("Gyromitra_circle", "Gyromitra sp. (13,367-bp contig)"), ("Tuber_shii_circle", "Tuber shii (3 Logan contigs, 15.9 kb)"),
            ("Terfezia_boudieri", "Terfezia boudieri (contig ML121749.1)"), ("Picoa_sp", "Picoa sp. (contig JBISWP010000003.1)"),
            ("Tirmania_nivea", "Tirmania nivea (contig WHUY01000373.1)"), ("Pseudorhizina_sp", "Pseudorhizina sp. (contig JBAMAG010000634.1)"),
            ("Morchella_Win8", "Morchella 2015-Win8 (contig SRR11908123_149): EXCLUDED")]
roles = ["Portal", "Scaffold", "Capsid", "ATPase"]
grid = np.zeros((len(sp_order), len(roles))); lab = [["" for _ in roles] for _ in sp_order]
for i, (sk, _) in enumerate(sp_order):
    for j, role in enumerate(roles):
        r = s2a[(s2a.species == sk) & (s2a.role == role)].iloc[0]
        if sk == "Morchella_Win8":
            grid[i, j] = 3; lab[i][j] = "not orthologous\n(20-26% id)" if role != "Scaffold" else "no assessment"
        elif r.status == "ABSENT": grid[i, j] = 0; lab[i][j] = "no hit"
        elif r.status == "INTACT":
            grid[i, j] = 2; lab[i][j] = f"ORF >=70% ref.\n({int(r.len_aa)} aa, {int(r.n_tga)} TGA)" + ("\n+ Walker A regex" if (role == "ATPase" and bool(r.walker_a_motif_regex_only)) else "")
        else: grid[i, j] = 1; lab[i][j] = f"short ORF\n({int(r.len_aa)} aa)"
cmap = matplotlib.colors.ListedColormap(["#ECEFF1", "#FFE082", "#66BB6A", "#B0BEC5"])
axC.imshow(grid, cmap=cmap, aspect="auto", vmin=0, vmax=3)
for i in range(len(sp_order)):
    for j in range(len(roles)):
        axC.text(j, i, lab[i][j], ha="center", va="center", fontsize=7.2, color={0: "#546E7A", 1: "#6D4C41", 2: "#0D3B16", 3: "#37474F"}[grid[i, j]], fontweight="bold" if grid[i, j] == 2 else "normal")
axC.axhline(1.5, color="#1565C0", lw=2.0, ls="--"); axC.axhline(5.5, color="#546E7A", lw=1.6, ls=":")
axC.text(3.52, 0.5, "no mt\njunction\nfound", color="#1565C0", fontweight="bold", fontsize=8.0, va="center", ha="left")
axC.text(3.52, 3.5, "named\ncontigs", color="#BF360C", fontweight="bold", fontsize=8.0, va="center", ha="left")
axC.text(3.52, 6.0, "excluded\n(see text)", color="#37474F", fontweight="bold", fontsize=8.0, va="center", ha="left")
axC.set_xticks(range(4)); axC.set_xticklabels(["Portal\n(putative)", "Scaffold\n(putative)", "Major capsid\n(putative)", "AAA+ ATPase\n(putative packaging)"])
axC.set_yticks(range(len(sp_order))); axC.set_yticklabels([l for _, l in sp_order])
axC.set_xticks(np.arange(-0.5, 4, 1), minor=True); axC.set_yticks(np.arange(-0.5, len(sp_order), 1), minor=True)
axC.grid(which="minor", color="white", linestyle="-", linewidth=1.8); axC.tick_params(which="minor", bottom=False, left=False)
axC.set_title("C. Head-gene ORFs by length criterion (roles from Conjecture #158 and the first analysis; not confirmed by our Pfam scan, see text)", loc="left", pad=8)
fig.subplots_adjust(left=0.24, right=0.88, top=0.94, bottom=0.07)
for ext in ("png", "pdf"): fig.savefig(FIG / f"fig1_enrichment_and_head_gene_inventory.{ext}", dpi=300, bbox_inches="tight")
plt.close(fig)


# ============================================================================ Figure 2
def draw_tree(ax, tree_path, title, box):
    tree = Phylo.read(str(tree_path), "newick"); tree.ladderize()
    tips = tree.get_terminals(); yc = {t: i for i, t in enumerate(tips)}; depths = {}
    def cd(c, cur=0.0):
        bl = c.branch_length if c.branch_length is not None else 0.05
        depths[c] = cur + min(bl, 1.35)
        for ch in c.clades: cd(ch, depths[c])
    cd(tree.root); mx = max(depths.values())
    def gy(c): return yc[c] if c.is_terminal() else 0.5 * (min(gy(k) for k in c.clades) + max(gy(k) for k in c.clades))
    def dn(c):
        x0, y0 = depths[c], gy(c)
        if not c.is_terminal():
            ys = [gy(k) for k in c.clades]; ax.plot([x0, x0], [min(ys), max(ys)], color="#424242", lw=1.1)
            if c.name and "/" in str(c.name):
                try:
                    sh, uf = [float(v) for v in str(c.name).split("/")[:2]]
                    if uf >= 85 or sh >= 90: ax.text(x0 - 0.015 * mx, y0 + 0.14, f"{int(round(sh))}/{int(round(uf))}", fontsize=5.8, ha="right", va="bottom", color="#37474F", fontweight="bold")
                except Exception: pass
            for k in c.clades:
                fung = k.is_terminal() and str(k.name).startswith("FUNGAL_")
                ax.plot([x0, depths[k]], [gy(k), gy(k)], color="#D81B60" if fung else "#1E88E5" if k.is_terminal() else "#424242", lw=1.3 if k.is_terminal() else 1.1)
                dn(k)
        else:
            raw = str(c.name); fung = raw.startswith("FUNGAL_")
            l = raw.replace("Morchella_Win8", "Morchella_Win8 [non-orthologous, excluded]").replace("FUNGAL_", "").replace("MRE_NUCC_", "Moen ").replace("MRE_", "MRE ").replace("_", " ")
            ax.scatter([x0], [y0], s=24 if fung else 18, color="#AD1457" if fung else "#1565C0", zorder=5)
            ax.text(x0 + 0.025 * mx, y0, l[:44] + (".." if len(l) > 46 else ""), va="center", ha="left", fontsize=7.0, color="#AD1457" if fung else "#1565C0", fontweight="bold" if fung else "normal")
    dn(tree.root); ax.set_xlim(-0.08 * mx, mx * 2.02); ax.set_ylim(-2.7, len(tips) - 0.15); ax.axis("off")
    ax.set_title(title, loc="left", fontsize=8.6, fontweight="bold", pad=4)
    ax.text(0.02, 0.01, box, transform=ax.transAxes, fontsize=6.9, fontweight="bold", bbox=dict(boxstyle="round,pad=0.28", facecolor="#FFF8E1", edgecolor="#F9A825", lw=0.8))


fig = plt.figure(figsize=(12.4, 9.0))
gs = GridSpec(2, 3, figure=fig, height_ratios=[0.95, 1.3], hspace=0.36, wspace=0.28)
axA = fig.add_subplot(gs[0, :2])
rcol = {"Portal": "#1E88E5", "Capsid": "#D81B60", "ATPase": "#E65100"}; mk = {"Fungal-Fungal": "o", "Fungal-Moen": "s", "Moen-Moen": "^"}
axA.axvspan(0.5523, 0.8, color="#FFCDD2", alpha=0.55, lw=0); axA.axvline(0.5523, color="#C62828", lw=1.0, ls="--")
axA.plot([0, 0.75], [0, 0.75], color="#B71C1C", lw=1.0, ls=":")
for r in s2b.itertuples():
    axA.scatter(r.pS, r.pN, marker=mk[r.pair_type], s=42, color=rcol[r.role], edgecolor="white", lw=0.6, alpha=0.9 if r.same_orthology_family or r.role != "ATPase" else 0.45, zorder=4)
for r in unsat.itertuples():
    axA.annotate(f"{r.role} {r.seq1.replace('FUNGAL_','').split('_')[0]}-{r.seq2.replace('FUNGAL_','').split('_')[0]}\n$\\omega$={r.dN_dS_uncapped:.2f}, dS={r.dS_uncapped:.2f}", (r.pS, r.pN), xytext=(-70, 18), textcoords="offset points", fontsize=6.6, arrowprops=dict(arrowstyle="-", color="#555", lw=0.6))
axA.text(0.557, 0.015, "synonymous sites saturated\n(pS > 0.552, i.e. Jukes-Cantor dS > 1)", fontsize=7.0, color="#B71C1C", va="bottom", ha="left")
axA.set_xlim(0.0, 0.8); axA.set_ylim(0.0, 0.75); axA.set_xlabel("pS (proportion of synonymous sites differing)"); axA.set_ylabel("pN (proportion of non-synonymous\nsites differing)")
h = [plt.Line2D([], [], marker="o", ls="", color=c, label=k) for k, c in rcol.items()] + [plt.Line2D([], [], marker=m, ls="", color="grey", label=k) for k, m in mk.items() if k != "Moen-Moen"] + [plt.Line2D([], [], ls=":", color="#B71C1C", label="pN = pS")]
axA.legend(handles=h, loc="upper left", ncol=2, frameon=True, facecolor="white", fontsize=6.9, title="faded ATPase = cross-family (paralog) pair", title_fontsize=6.6)
axA.set_title(f"A. {int(s2b.dS_saturated.sum())} of {len(s2b)} pairs have saturated synonymous sites: omega is not estimable", loc="left", pad=8)

axB = fig.add_subplot(gs[0, 2])
ordr = [("Portal", "Portal_fam1", "5F+4M"), ("Capsid", "Capsid_fam1", "5F+4M"), ("Capsid", "Capsid_frag80_fam1", "4F+4M")]
labs, vals, pvs = [], [], []
for role, fm, nn in ordr:
    r = au_pr[au_pr.family == fm].iloc[0]; labs.append(f"{role}\n{nn}"); vals.append(r.deltaL); pvs.append(r.p_AU)
yy = np.arange(len(labs))[::-1] + 1
axB.barh(yy, vals, height=0.5, color=["#1E88E5", "#D81B60", "#F48FB1"], edgecolor="black", lw=0.7)
pfmt = lambda p_: "<1e-4 (bound)" if p_ < 1e-4 else f"{p_:.1e}"
for y_, v_, p_ in zip(yy, vals, pvs): axB.text(v_ * 1.06, y_, f"$\\Delta$lnL={v_:.1f}\np$_{{AU}}$={pfmt(p_)}", va="center", fontsize=6.8, fontweight="bold")
axB.barh([0], [0.0001], color="white"); axB.text(2.0, 0, "ATPase: not testable\n(4 paralogous families;\nno family has 2 fungal\nlineages + 2 MRE)", va="center", fontsize=6.8, color="#E65100", fontweight="bold")
sup = {"Portal": shipped_au[shipped_au.role == "Portal"].deltaL.iloc[0], "Capsid": shipped_au[shipped_au.role == "Capsid"].deltaL.iloc[0], "ATPase": shipped_au[shipped_au.role == "ATPase"].deltaL.iloc[0]}
axB.set_yticks(list(yy) + [0]); axB.set_yticklabels(labs + ["ATPase"]); axB.set_xscale("log"); axB.set_xlim(1, 900); axB.set_ylim(-0.6, 3.6)
axB.set_xlabel("$\\Delta$lnL of forced fungal monophyly (log)")
axB.set_title("B. AU test, orthology-pruned panels", loc="left", pad=8)

trees = [("Portal", "C", "Portal_fam1", "Portal (5F+4M, pruned)"), ("Capsid", "D", "Capsid_fam1", "Capsid (5F+4M, pruned)")]
for idx, (role, letter, fm, ttl) in enumerate(trees):
    r = au_pr[au_pr.family == fm].iloc[0]
    draw_tree(fig.add_subplot(gs[1, idx]), FIX / "r3" / f"{fm}_unconstrained.treefile", f"{letter}. {ttl}",
              f"Fungal monophyly rejected:\n$\\Delta$lnL = {r.deltaL:.1f}, p$_{{AU}}$ = {pfmt(r.p_AU)}")
draw_tree(fig.add_subplot(gs[1, 2]), PHY / "ATPase_mre_unconstrained.treefile", "E. ATPase (unpruned panel, as shipped)",
          "Panel spans 4 AAA+ families at a 40%-identity\nsingle-linkage cut (Table S4b); not an\northolog tree, so no AU claim")
fig.legend(handles=[mpatches.Patch(color="#D81B60", label="Fungal head-gene sequences"), mpatches.Patch(color="#1565C0", label="Moeniiplasma / MRE endobacterial sequences")],
           loc="lower center", ncol=2, frameon=True, facecolor="white", bbox_to_anchor=(0.5, 0.005))
fig.subplots_adjust(left=0.07, right=0.98, top=0.94, bottom=0.08)
for ext in ("png", "pdf"): fig.savefig(FIG / f"fig2_saturation_and_pruned_phylogenies.{ext}", dpi=300, bbox_inches="tight")
plt.close(fig)

pd.DataFrame(numbers).to_csv(FIX / "r8_numbers.tsv", sep="\t", index=False)
print("tables:", sorted(p.name for p in TBL.glob("*.tsv")))
print("figures:", sorted(p.name for p in FIG.glob("*")))
print(pd.DataFrame(numbers).to_string(index=False, max_colwidth=70))
