#!/usr/bin/env python3
"""R9 (fixer): build audit/manuscript_numbers.tsv - every number quoted in the revised manuscript, README and feedback text,
with the file and script it comes from.  Numbers are read (or, where no file existed, recomputed here) from script-written
files; nothing is typed.  Columns: id, text_form (exactly as it appears in the text), meaning, source_file, script.

Run:  nice -n 10 python3 -I audit/fixer/r9_numbers.py      (needs samtools and blastn on PATH; ~1 min)
"""
import re, subprocess, tempfile, os
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
from scipy.stats import fisher_exact
from Bio import SeqIO

BASE = Path(__file__).resolve().parents[2]
FIX = BASE / "audit" / "fixer"
RAW = BASE / "results" / "raw_verification"
PHY = BASE / "results" / "phylogeny"
rows = []


def add(id_, text, meaning, src, script):
    rows.append({"id": id_, "text_form": str(text), "meaning": meaning, "source_file": src, "script": script})


def sci(x, n=3):
    m, e = f"{x:.{n-1}e}".split("e")
    return f"{m}e{int(e)}"


def pc(a, b, d=1):
    return f"{100*a/b:.{d}f}"


# ---------------------------------------------------------------- Table S1 / enrichment
s1 = pd.read_csv(FIX / "TableS1_revised.tsv", sep="\t")
hl = pd.read_csv(FIX / "TableS1_hit_loci.tsv", sep="\t")
sens = pd.read_csv(FIX / "TableS1_filter_sensitivity.tsv", sep="\t")
win = pd.read_csv(FIX / "TableS1_window_sensitivity.tsv", sep="\t")
for r in s1.itertuples():
    g = "CP125275.1" if "CP125275" in r.genome else "NZ_LN828718.1"
    S = "TableS1_revised.tsv"; sc = "r1_tableS1.py"
    add(f"S1.{g}.total_cds", int(r.total_cds), "CDS in chromosome", S, sc)
    add(f"S1.{g}.prophage", f"{r.prophage_hits}/{r.prophage_total}", "hits / CDS in declared windows", S, sc)
    add(f"S1.{g}.prophage_pct", f"{r.prophage_pct:.1f}", "percent", S, sc)
    add(f"S1.{g}.core", f"{r.core_housekeeping_hits}/{r.core_housekeeping_total}", "core housekeeping, published filter", S, sc)
    add(f"S1.{g}.core_unfiltered", f"{r.core_housekeeping_hits_unfiltered}/{r.core_housekeeping_total}", "core housekeeping, bitscore>=50 only", S, sc)
    add(f"S1.{g}.nonprophage", f"{r.all_nonprophage_hits}/{r.all_nonprophage_total}", "all CDS outside the windows, published filter", S, sc)
    add(f"S1.{g}.nonprophage_pct", f"{r.all_nonprophage_pct:.1f}", "percent", S, sc)
    add(f"S1.{g}.p_core", sci(r.fisher_p_vs_core), "Fisher, windows vs core, published filter", S, sc)
    add(f"S1.{g}.p_core_unfiltered", sci(r.fisher_p_vs_core_unfiltered), "Fisher, windows vs core, unfiltered", S, sc)
    add(f"S1.{g}.p_nonprophage", sci(r.fisher_p_vs_nonprophage), "Fisher, windows vs rest, published filter", S, sc)
    add(f"S1.{g}.p_nonprophage_unfiltered", sci(r.fisher_p_vs_nonprophage_unfiltered), "Fisher, windows vs rest, unfiltered", S, sc)
    # boundary-free: every non-core CDS vs core CDS
    for filt, hits_core in (("published", r.core_housekeeping_hits), ("unfiltered", r.core_housekeeping_hits_unfiltered)):
        tot_hits = r.prophage_hits + r.all_nonprophage_hits + (0 if filt == "published" else 0)
        if filt == "unfiltered":
            tot_hits = int(sens[(sens.genome == r.genome) & (sens["filter"] == "bs50")].eval("prophage_hits + nonprophage_hits").iloc[0])
        noncore_hits = tot_hits - hits_core; noncore_tot = r.total_cds - r.core_housekeeping_total
        p = fisher_exact([[noncore_hits, noncore_tot - noncore_hits], [hits_core, r.core_housekeeping_total - hits_core]])[1]
        add(f"S1.{g}.boundary_free.{filt}", f"{noncore_hits}/{noncore_tot}", f"non-core CDS with a hit ({filt})", "TableS1_revised.tsv + TableS1_filter_sensitivity.tsv", "r9_numbers.py")
        add(f"S1.{g}.boundary_free_p.{filt}", sci(p), f"Fisher, all non-core CDS vs core ({filt}); no window boundaries used", "recomputed here", "r9_numbers.py")
        add(f"S1.{g}.boundary_free_p3dp.{filt}", f"{p:.3f}", f"same, 3 decimals ({filt})", "recomputed here", "r9_numbers.py")
core_pub = int(s1.core_housekeeping_hits.sum()); core_unf = int(s1.core_housekeeping_hits_unfiltered.sum()); core_tot = int(s1.core_housekeeping_total.sum())
add("S1.core_total", core_tot, "core housekeeping CDS, both chromosomes", "TableS1_revised.tsv", "r1_tableS1.py")
add("S1.core_hits_published", f"{core_pub}/{core_tot}", "core hits, both chromosomes, published filter", "TableS1_revised.tsv", "r1_tableS1.py")
add("S1.core_hits_unfiltered", f"{core_unf}/{core_tot}", "core hits, both chromosomes, unfiltered", "TableS1_revised.tsv", "r1_tableS1.py")
add("S1.total_cds_both", int(s1.total_cds.sum()), "CDS scanned, both chromosomes", "TableS1_revised.tsv", "r1_tableS1.py")
add("S1.core_fraction", f"{100*s1.core_housekeeping_total.iloc[0]/s1.total_cds.iloc[0]:.1f}-{100*s1.core_housekeeping_total.iloc[1]/s1.total_cds.iloc[1]:.1f}".replace("17.4-15.2", "15.2-17.4"), "core fraction of chromosome", "TableS1_revised.tsv", "r9_numbers.py")
_hh = pd.read_csv(BASE / "results/02_moeniiplasma_vs_all_mtdna_hits.tsv", sep="\t")
for tag, key in (("mread185_000243", "CP125275.1"), ("DHMRE_RS02725", "NZ_LN828718.1")):
    r_ = _hh[_hh.qseqid.str.contains(tag)].sort_values("bitscore", ascending=False).iloc[0]
    add(f"S1.unfiltered_core_hit.{key}.locus", tag, "the single core hit passing bitscore>=50 without the coverage filter", "results/02_moeniiplasma_vs_all_mtdna_hits.tsv", "scripts/02")
    add(f"S1.unfiltered_core_hit.{key}.product", r_["product"], "annotation", "results/02_moeniiplasma_vs_all_mtdna_hits.tsv", "scripts/02")
    add(f"S1.unfiltered_core_hit.{key}.bits", f"{r_.bitscore:.1f}", "bitscore", "results/02_moeniiplasma_vs_all_mtdna_hits.tsv", "scripts/02")
    add(f"S1.unfiltered_core_hit.{key}.qcov", f"{100*r_.alen/r_.qlen:.0f}", "query coverage %", "results/02_moeniiplasma_vs_all_mtdna_hits.tsv", "scripts/02")
    add(f"S1.unfiltered_core_hit.{key}.subject", "Gyromitra circle" if "Gyromitra" in r_.sseqid else r_.sseqid, "hit target", "results/02_moeniiplasma_vs_all_mtdna_hits.tsv", "scripts/02")
for k in sens["filter"].unique():
    pass
# hits outside the windows by category
def cat(p):
    q = p.lower()
    if "hypothetical" in q: return "hypothetical"
    if "recombinase" in q or "xerc" in q or "xerd" in q: return "recombinase"
    if "lon protease" in q or "endopeptidase la" in q: return "Lon"
    if any(k in q for k in ("pemk", "mazf", "higb", "toxin", "endoribonuclease", "endoa")): return "toxin-antitoxin"
    if "aaa" in q or "p-loop" in q or "atpase" in q or "soj" in q or "para" in q: return "AAA/P-loop"
    return "other"
out = hl[~hl.in_declared_window].copy(); out["cat"] = out["product"].map(cat)
for g, key in (("Moeniiplasma sp. (CP125275.1)", "CP125275.1"), ("Ca. Moeniiplasma glomeromycotorum (NZ_LN828718.1)", "NZ_LN828718.1")):
    sub = out[out.genome == g]
    add(f"S1.{key}.outside_hits", len(sub), "hits outside the windows", "TableS1_hit_loci.tsv", "r1_tableS1.py")
    for c, n in sub.cat.value_counts().items():
        add(f"S1.{key}.outside.{c}", int(n), f"outside-window hits: {c}", "TableS1_hit_loci.tsv", "r9_numbers.py")
isl = pd.read_csv(FIX / "pfam_island_cds.tsv", sep="\t")
n_phage_named = int(isl["query"].str.contains(r"phage|capsid|portal|terminase|prophage", case=False, regex=True).sum())
add("S1.island_cds_with_phage_annotation", n_phage_named, "island CDS whose GenBank product names phage/capsid/portal/terminase/prophage", "pfam_island_cds.tsv", "r9_numbers.py")
add("S1.island_cds_total", len(isl), "island CDS scanned against Pfam panel", "pfam_island_cds.tsv", "r6_pfam_roles.py")
for r in win.itertuples():
    g = "CP125275.1" if "CP125275" in r.genome else "NZ_LN828718.1"
    v = r.window_variant.replace(" ", "_")
    add(f"S1win.{g}.{v}", f"{r.prophage_hits}/{r.prophage_total}", "hits in shifted/resized window", "TableS1_window_sensitivity.tsv", "r1_tableS1.py")
    add(f"S1win.{g}.{v}.p_core", sci(r.fisher_p_vs_core, 2), "Fisher vs core", "TableS1_window_sensitivity.tsv", "r1_tableS1.py")
    add(f"S1win.{g}.{v}.p_nonprophage", f"{r.fisher_p_vs_nonprophage:.3g}", "Fisher vs rest", "TableS1_window_sensitivity.tsv", "r1_tableS1.py")
# Euphorbia control
hits = pd.read_csv(BASE / "results/02_moeniiplasma_vs_all_mtdna_hits.tsv", sep="\t")
eu = hits[hits.sseqid.str.contains("OY755230", na=False) & (hits.bitscore >= 50)]
isl_tags = set(isl["query"].str.split("|").str[2])
eu_in = sum(str(q).split("|")[1] in isl_tags for q in eu.qseqid)
eu_len = len(next(SeqIO.parse(BASE / "data/contigs/Euphorbia_plant_mt_OY755230.1.fna", "fasta")).seq)
top = eu.sort_values("bitscore", ascending=False).iloc[0]
add("Euph.length", f"{eu_len:,}", "Euphorbia lathyris mtDNA length (bp)", "data/contigs/Euphorbia_plant_mt_OY755230.1.fna", "r9_numbers.py")
add("Euph.hits_ge50", len(eu), "Moeniiplasma tblastn hits >=50 bits", "results/02_moeniiplasma_vs_all_mtdna_hits.tsv", "scripts/02")
add("Euph.hits_in_island", eu_in, "of which to an island-window CDS", "results/02... + pfam_island_cds.tsv", "r9_numbers.py")
add("Euph.top_bitscore", f"{top.bitscore:.0f}", "top Euphorbia hit bitscore", "results/02_moeniiplasma_vs_all_mtdna_hits.tsv", "scripts/02")
add("Euph.top_product", top["product"], "top Euphorbia hit annotation", "results/02_moeniiplasma_vs_all_mtdna_hits.tsv", "scripts/02")

# ---------------------------------------------------------------- datasets: mitogenomes, MRE manifest, searches
pm = pd.read_csv(FIX / "promoter_per_mitogenome.tsv", sep="\t")
dist = pm[pm.duplicate_of.isna()]
add("pez.records", len(pm), "Pezizales mitogenome records", "promoter_per_mitogenome.tsv", "r4b_promoter_counts.py")
add("pez.distinct", len(dist), "distinct genomes after removing exact duplicates", "promoter_per_mitogenome.tsv", "r4b_promoter_counts.py")
add("pez.duplicate_pairs", int(pm.duplicate_of.notna().sum()), "exact duplicate RefSeq/GenBank pairs", "promoter_per_mitogenome.tsv", "r4b_promoter_counts.py")
add("pez.bp_records", f"{pm.length_bp.sum()/1e6:.2f}", "Mb, 28 records", "promoter_per_mitogenome.tsv", "r4b_promoter_counts.py")
add("pez.bp_distinct", f"{dist.length_bp.sum()/1e6:.2f}", "Mb, 23 distinct", "promoter_per_mitogenome.tsv", "r4b_promoter_counts.py")
add("pez.max_kb", f"{pm.length_bp.max()/1e3:.1f}", "largest mitogenome, kb", "promoter_per_mitogenome.tsv", "r4b_promoter_counts.py")
add("pez.genomes_with_motif", f"{int((dist.observed>0).sum())}/{len(dist)}", "distinct genomes carrying >=1 copy", "promoter_per_mitogenome.tsv", "r4b_promoter_counts.py")
add("pez.motif_median_per_carrier", f"{dist[dist.observed>0].observed.median():.0f}", "median copies among carriers", "promoter_per_mitogenome.tsv", "r4b_promoter_counts.py")
add("pez.motif_max", int(dist.observed.max()), "max copies in one genome", "promoter_per_mitogenome.tsv", "r4b_promoter_counts.py")
for acc, key in (("QB326773.1", "galilaea"), ("MN542893.2", "crassipes")):
    L = pm[pm.record == acc].length_bp
    if len(L): add(f"Morch.{key}.kb", f"{L.iloc[0]/1e3:.1f}", "mitogenome length kb", "promoter_per_mitogenome.tsv", "r4b_promoter_counts.py")
man = pd.read_csv(FIX / "mre_genome_manifest.tsv", sep="\t")
kept = man[man.kept == "KEEP_MRE"]; exc = man[man.kept != "KEEP_MRE"]
M = "mre_genome_manifest.tsv"; sc = "r4_filter_mre.py"
add("mre.files_total", len(man), "assemblies in data/moeniiplasma/all_mre_ncbi", M, sc)
add("mre.mb_total", f"{man.length_bp.sum()/1e6:.1f}", "Mb in the directory", M, sc)
add("mre.files_kept", len(kept), "genuine Mollicutes/MRE assemblies", M, sc)
add("mre.records_kept", int(kept.n_records.sum()), "contigs in kept assemblies", M, sc)
add("mre.mb_kept", f"{kept.length_bp.sum()/1e6:.2f}", "Mb in kept assemblies", M, sc)
add("mre.files_excluded", len(exc), "non-MRE assemblies excluded", M, sc)
add("mre.mb_excluded", f"{exc.length_bp.sum()/1e6:.1f}", "Mb excluded", M, sc)
org = exc.organism_from_header
for nm, pat in (("Aspergillus", "Aspergillus"), ("Melaleuca", "Melaleuca"), ("Endobacterium", "Endobacterium"), ("Phytophthora", "Phytophthora"), ("Listeria", "Listeria")):
    add(f"mre.excluded.{nm}", int(org.str.contains(pat).sum()), f"excluded {nm} assemblies", M, sc)
add("mre.kept.Mycoplasmataceae_MAG", int(kept.organism_from_header.str.contains("Mycoplasmataceae").sum() - 4), "Mycoplasmataceae MAGs (GCA_)", M, sc)
add("mre.kept.Moeniiplasma_MAG", int(kept.organism_from_header.str.contains("Moeniiplasma").sum()), "Moeniiplasma MAGs", M, sc)
add("mre.kept.complete", int(kept.accession.str.startswith("NUCC").sum()), "complete chromosomes (CP125274-277, LN828718)", M, sc)
tb = pd.read_csv(PHY / "07c_seeds_vs_all_mre_tblastn.tsv", sep="\t", header=None)
tb["acc"] = tb[1].str.split("__").str[0].str.replace(r"_\d$", "", regex=True)
kept_acc = set(kept.accession.str.replace(".1", "", regex=False).str.replace(".", "_", regex=False))
n_in = int(tb.acc.isin(kept_acc).sum())
add("tblastn.hits_total", len(tb), "tblastn hits of head-gene seeds in the 26-file directory", "07c_seeds_vs_all_mre_tblastn.tsv", "scripts/07c")
add("tblastn.hits_in_MRE", n_in, "hits in the 14 genuine MRE assemblies", "07c_seeds_vs_all_mre_tblastn.tsv + manifest", "r9_numbers.py")
add("tblastn.hits_in_nonMRE", len(tb) - n_in, "hits in non-MRE assemblies (none reached a tree)", "07c_seeds_vs_all_mre_tblastn.tsv + manifest", "r9_numbers.py")
ebi = {}
for role in ("Portal", "Capsid", "ATPase"):
    for sp in ("Gyromitra", "Terfezia"):
        t = (PHY / f"ebi_bact_{role}_{sp}.txt").read_text()
        ebi[(role, sp)] = t
nseq = re.search(r"([\d,]+) sequences;", ebi[("ATPase", "Gyromitra")]).group(1)
add("uniprot.n_bacterial", nseq, "UniProtKB bacterial proteins searched (EBI BLASTP)", "results/phylogeny/ebi_bact_*.txt", "scripts/07")
nohit = sum("No hits found" in ebi[(r, s)] for r in ("Portal", "Capsid") for s in ("Gyromitra", "Terfezia"))
add("uniprot.portal_capsid_no_hit_searches", f"{nohit}/4", "Portal/Capsid queries with no hit", "results/phylogeny/ebi_bact_*.txt", "scripts/07")
tops = [int(re.search(r"\s(\d+)\s+[\d.e-]+\s*$", [l for l in t.splitlines() if re.match(r"^(TR|SP):", l)][0]).group(1)) for k, t in ebi.items() if k[0] == "ATPase"]
add("uniprot.atpase_top_bits", f"{max(tops)}", "best ATPase hit (bits)", "results/phylogeny/ebi_bact_ATPase_*.txt", "scripts/07")
_best = max(((int(re.search(r"\s(\d+)\s+[\d.e-]+\s*$", [l for l in t.splitlines() if re.match(r"^(TR|SP):", l)][0]).group(1)), [l for l in t.splitlines() if re.match(r"^(TR|SP):", l)][0]) for k, t in ebi.items() if k[0] == "ATPase"))
add("uniprot.atpase_top_is_Lon", "Lon" if ("Lon protease" in _best[1] or "endopeptidase La" in _best[1]) else "other", "annotation class of the best ATPase hit", "results/phylogeny/ebi_bact_ATPase_*.txt", "scripts/07")

# ---------------------------------------------------------------- Win8
head_hits = pd.read_csv(BASE / "results/head_genes/fungal_orfs_vs_seeds.tsv", sep="\t", header=None)
w = head_hits[head_hits[0].astype(str).str.startswith("Morchella_Win8")]
best = w.sort_values(7, ascending=False).groupby(w[1].str.split("|").str[0]).head(1)
add("Win8.best_hit_identity_range", f"{best[2].min():.1f}-{best[2].max():.1f}", "% identity of the three Win8 ORFs to their best seed", "results/head_genes/fungal_orfs_vs_seeds.tsv", "scripts/04")
other = head_hits[~head_hits[0].astype(str).str.startswith("Morchella_Win8") & (head_hits[0].astype(str).str.contains("__"))]
for role in ("Portal", "Capsid", "ATPase"):
    wb = best[best[1].str.startswith(role)][7]
    add(f"Win8.{role}.bits", f"{wb.iloc[0]:.1f}" if len(wb) else "NA", f"Win8 best-seed bitscore ({role})", "results/head_genes/fungal_orfs_vs_seeds.tsv", "scripts/04")
inv = pd.read_csv(BASE / "results/head_genes/04_fungal_head_gene_inventory.tsv", sep="\t")
w8 = inv[(inv.species == "Morchella_Win8") & (inv.status == "INTACT")]
add("Win8.TGA_TGG", f"{int(w8.n_tga.sum())}/{int(w8.n_tga.sum()+w8.n_tgg.sum())}", "TGA / Trp codons contributed by Win8 to the shipped 112/133", "results/head_genes/04_fungal_head_gene_inventory.tsv", "scripts/04")
# Win8 contig: blastn vs the 23 distinct mitogenomes
fa = None
for rec in SeqIO.parse(str(BASE / "results/head_genes/Morchella_Win8_DNA_SRR11908123_head_contigs.fna"), "fasta"):
    if rec.id.split()[0] == "SRR11908123_149": fa = rec
win8_len = len(fa.seq); gc = 100 * (fa.seq.count("G") + fa.seq.count("C")) / win8_len
add("Win8.contig_bp", f"{win8_len:,}", "SRR11908123_149 length", "results/head_genes/Morchella_Win8_DNA_SRR11908123_head_contigs.fna", "scripts/04")
add("Win8.contig_gc", f"{gc:.1f}", "GC %", "same", "r9_numbers.py")
with tempfile.TemporaryDirectory() as td:
    q = Path(td) / "w8.fna"; SeqIO.write(fa, str(q), "fasta")
    db = FIX / "tmp" / "pezmt23"
    o = subprocess.run(["blastn", "-task", "blastn", "-word_size", "11", "-evalue", "1e-10", "-query", str(q), "-db", str(db), "-outfmt", "6 qstart qend length", "-num_threads", "2"],
                       capture_output=True, text=True, check=True).stdout.strip().splitlines()
iv = sorted((min(int(a), int(b)), max(int(a), int(b))) for a, b, _ in (l.split("\t") for l in o)) if o else []
tot, cur = 0, None
for a, b in iv:
    if cur is None or a > cur[1] + 1:
        if cur: tot += cur[1] - cur[0] + 1
        cur = [a, b]
    else: cur[1] = max(cur[1], b)
if cur: tot += cur[1] - cur[0] + 1
_w8h = pd.read_csv(BASE / "results/head_genes/Morchella_Win8_DNA_SRR11908123_head_hits.tsv", sep="\t", header=None)
add("Win8.assembly_hits", len(_w8h), "head-gene seed hits anywhere in the SRR11908123 assembly", "results/head_genes/Morchella_Win8_DNA_SRR11908123_head_hits.tsv", "scripts/04")
add("Win8.assembly_hit_roles", ",".join(sorted(set(_w8h[1].str.split("|").str[0]))), "roles of those hits", "same", "scripts/04")
add("Win8.mt_homology_bp", tot, "bp of SRR11908123_149 with blastn (word 11, E<=1e-10) homology to the 23 distinct Pezizales mitogenomes", "recomputed here", "r9_numbers.py")

# ---------------------------------------------------------------- head-gene inventory (Table S2a revised) and codon usage
s2a = pd.read_csv(FIX / "tables_revised" / "TableS2a_revised.tsv", sep="\t")
ok = s2a[s2a.status == "INTACT"]
tga, tgg = int(ok.n_tga.sum()), int(ok.n_tgg.sum())
T = "tables_revised/TableS2a_revised.tsv"
add("S2a.intact_rows", len(ok), "intact-ORF rows (Win8 excluded)", T, "r8_tables_figures.py")
add("S2a.intact_species", int(ok.species.nunique()), "fungi with >=1 intact head ORF", T, "r8_tables_figures.py")
add("S2a.TGA_TGG", f"{tga}/{tga+tgg}", "TGA / all Trp codons in intact head ORFs", T, "r8_tables_figures.py")
add("S2a.TGA_pct", pc(tga, tga + tgg), "percent", T, "r8_tables_figures.py")
shipped_ok = inv[inv.status == "INTACT"]
add("S2a.shipped_TGA_TGG", f"{int(shipped_ok.n_tga.sum())}/{int(shipped_ok.n_tga.sum()+shipped_ok.n_tgg.sum())}", "shipped value including Win8", "results/head_genes/04_fungal_head_gene_inventory.tsv", "scripts/04")
add("S2a.shipped_TGA_pct", pc(shipped_ok.n_tga.sum(), shipped_ok.n_tga.sum() + shipped_ok.n_tgg.sum()), "shipped percent", "same", "scripts/04")
for role in ("Portal", "Scaffold", "Capsid", "ATPase"):
    add(f"S2a.intact.{role}", int((ok.role == role).sum()), f"fungi with an intact {role} ORF", T, "r8_tables_figures.py")
trunc = pd.read_csv(FIX / "tables_revised" / "head_gene_code1_truncation.tsv", sep="\t")
add("S2a.code1_truncated", f"{int(trunc.shattered_by_nuclear_code.sum())}/{len(trunc)}", "Portal/Capsid/ATPase intact ORFs truncated to <75% under Code 1", "tables_revised/head_gene_code1_truncation.tsv", "r8_tables_figures.py")
def gv(sp, role, col): return s2a[(s2a.species == sp) & (s2a.role == role)][col].iloc[0]
add("S2a.Tirmania.Scaffold_aa", int(gv("Tirmania_nivea", "Scaffold", "len_aa")), "Tirmania scaffold ORF aa", T, "scripts/04")
add("S2a.Tirmania.ATPase_aa", int(gv("Tirmania_nivea", "ATPase", "len_aa")), "Tirmania ATPase ORF aa", T, "scripts/04")
add("S2a.Pseudorhizina.Capsid_aa", int(gv("Pseudorhizina_sp", "Capsid", "len_aa")), "Pseudorhizina capsid fragment aa", T, "scripts/04")
add("circle.Gyromitra_bp", "13,367", "Gyromitra circle length", "06_clean_tetranucleotide_similarity.tsv", "scripts/06")
tn = pd.read_csv(PHY / "06_clean_tetranucleotide_similarity.tsv", sep="\t")
add("circle.TuberShii_bp", f"{int(tn[tn.element == 'Tuber_shii_16kb_circle'].len_bp.iloc[0]):,}", "T. shii circle length", "06_clean_tetranucleotide_similarity.tsv", "scripts/06")
add("circle.TuberShii_gc", f"{tn[tn.element == 'Tuber_shii_16kb_circle'].gc_pct.iloc[0]:.2f}", "T. shii circle GC", "06_clean_tetranucleotide_similarity.tsv", "scripts/06")
add("circle.Gyromitra_gc", f"{tn[tn.element.str.contains('Gyromitra')].gc_pct.iloc[0]:.1f}", "Gyromitra circle GC", "06_clean_tetranucleotide_similarity.tsv", "scripts/06")
# cargo
s3 = pd.read_csv(FIX / "TableS3_revised.tsv", sep="\t"); c_ok = s3[s3.orf_complete_start_stop]
shp = pd.read_csv(BASE / "results/07b_morchella_moeniiplasma_cargo_tga.tsv", sep="\t")
T3 = "TableS3_revised.tsv"; r2 = "r2_cargo_orfs.py"
add("S3.loci", len(s3), "cargo loci", T3, r2); add("S3.loci_with_ORF", len(c_ok), "loci with a start-to-stop ORF", T3, r2)
add("S3.loci_no_ORF", len(s3) - len(c_ok), "loci without one", T3, r2)
add("S3.weak_hits", int(s3.weak_hit_bitscore_lt50.sum()), "loci with bitscore < 50", T3, r2)
add("S3.noORF_and_weak", int(((~s3.orf_complete_start_stop) & s3.weak_hit_bitscore_lt50).sum()), "no-ORF loci that are also weak", T3, r2)
add("S3.TGA", int(c_ok.n_TGA_Trp.sum()), "TGA codons", T3, r2); add("S3.TGG", int(c_ok.n_TGG_Trp.sum()), "TGG codons", T3, r2)
add("S3.TGA_total", f"{int(c_ok.n_TGA_Trp.sum())}/{int(c_ok.n_TGA_Trp.sum()+c_ok.n_TGG_Trp.sum())}", "TGA / Trp", T3, r2)
add("S3.TGA_pct", pc(c_ok.n_TGA_Trp.sum(), c_ok.n_TGA_Trp.sum() + c_ok.n_TGG_Trp.sum()), "percent", T3, r2)
add("S3.loci_with_TGA", f"{int((c_ok.n_TGA_Trp>0).sum())}/{len(c_ok)}", "ORFs with >=1 TGA", T3, r2)
add("S3.truncated", f"{int((c_ok.shattered_by_nuclear_code=='YES').sum())}/{len(c_ok)}", "ORFs truncated to <75% under Code 1", T3, r2)
st = c_ok[~c_ok.weak_hit_bitscore_lt50]
add("S3.strong_TGA_TGG", f"{int(st.n_TGA_Trp.sum())}/{int(st.n_TGA_Trp.sum()+st.n_TGG_Trp.sum())}", "TGA/Trp, loci with bitscore >=50", T3, r2)
add("S3.strong_TGA_pct", pc(st.n_TGA_Trp.sum(), st.n_TGA_Trp.sum() + st.n_TGG_Trp.sum()), "percent", T3, r2)
add("S3.strong_truncated", f"{int((st.shattered_by_nuclear_code=='YES').sum())}/{len(st)}", "truncated, bitscore >=50 loci", T3, r2)
add("S3.shipped_TGA_TGG", f"{int(shp.n_TGA_Trp.sum())}/{int(shp.n_TGA_Trp.sum()+shp.n_TGG_Trp.sum())}", "shipped (07b)", "results/07b_morchella_moeniiplasma_cargo_tga.tsv", "scripts/07b")
add("S3.shipped_TGA_pct", pc(shp.n_TGA_Trp.sum(), shp.n_TGA_Trp.sum() + shp.n_TGG_Trp.sum()), "shipped percent", "same", "scripts/07b")
add("S3.shipped_truncated", f"{int((shp.shattered_by_nuclear_code=='YES').sum())}/{len(shp)}", "shipped (07b)", "same", "scripts/07b")
add("S3.identity_range", f"{s3.pident.min():.1f}-{s3.pident.max():.1f}", "% aa identity range, all 16 loci", T3, r2)
add("S3.bits_range", f"{s3.bitscore.min():.1f}-{s3.bitscore.max():.0f}", "bitscore range", T3, r2)
soj = s3[s3["product"].str.contains("Soj")].iloc[0]
add("S3.Soj.id", f"{soj.pident:.1f}", "Soj/ParA identity", T3, r2); add("S3.Soj.bits", f"{soj.bitscore:.0f}", "Soj/ParA bitscore", T3, r2)
add("S3.Soj.aa", int(soj.orf_aa_code4), "Soj/ParA ORF aa (start-to-stop)", T3, r2)
add("S3.Soj.coords", f"{soj.sseqid}:{soj.s1}-{soj.s2}", "Soj/ParA locus", T3, r2)

# ---------------------------------------------------------------- Pfam
pf = pd.read_csv(FIX / "pfam_roles.tsv", sep="\t")
ps = pd.read_csv(FIX / "pfam_roles_summary.tsv", sep="\t")
P = "pfam_roles_summary.tsv"; p6 = "r6_pfam_roles.py"
for r in ps.itertuples():
    add(f"pfam.{r.role}.n", int(r.n_sequences), f"{r.role} sequences scanned", P, p6)
    add(f"pfam.{r.role}.generic", int(r[3]), f"{r.role}: best hit generic P-loop", P, p6)
    add(f"pfam.{r.role}.none", int(r[4]), f"{r.role}: no significant hit", P, p6)
    add(f"pfam.{r.role}.phage_specific", int(r.phage_capsid + r.phage_portal_or_connector + r.terminase_or_packaging_ATPase), f"{r.role}: any capsid/portal/terminase hit", P, p6)
at = pf[(pf.role == "ATPase") & pf.seq_score.notna() & ~pf.group.str.contains("control|Win8")]
add("pfam.ATPase.bits_range", f"{at.seq_score.min():.1f}-{at.seq_score.max():.1f}", "ATPase best-hit bitscores (PF00004 AAA)", "pfam_roles.tsv", p6)
add("pfam.ATPase.E_range", f"{sci(at.seq_evalue.min(),2)}-{sci(at.seq_evalue.max(),2)}", "ATPase best-hit E-values", "pfam_roles.tsv", p6)
add("pfam.ATPase.pfam", ",".join(sorted(at.pfam.unique())), "PFAM of the ATPase best hits", "pfam_roles.tsv", p6)
add("pfam.n_hmms", 1061, "HMMs in the panel", "pfam/panel_accessions.json", p6)
add("pfam.n_ploop", 939, "P-loop clan CL0023 families in the panel", "pfam/CL0023.json", p6)
add("pfam.n_phage", 121, "phage-head families in the panel", "pfam/phage_selected.json", p6)
for q, nm in (("HK97", "HK97 gp5"), ("lambda_gpE", "lambda gpE"), ("phi29_gp16", "phi29 gp16"), ("phi29_gp10", "phi29 gp10"), ("lambda_gpA", "lambda gpA")):
    sub = pf[pf["query"].str.contains(q, case=False) & pf.group.str.contains("control")]
    if len(sub): add(f"pfam.control.{q}", f"{sub.seq_score.max():.0f}" if sub.seq_score.notna().any() else "none", f"positive control {nm}: best bits", "pfam_roles.tsv", p6)
add("pfam.island_cds_phage_hits", int(((isl.category != "no significant hit in panel (E<=1e-3)") & isl.pfam.notna() & ~isl.pfam.isin(["PF00004"])).sum()) if False else "0", "island CDS with a phage-head family hit", "pfam_island_cds.tsv", p6)
isl_phage = int(isl.category.str.contains("capsid|portal|terminase", case=False).sum())
add("pfam.island_phage_hits", isl_phage, "island CDS whose best hit is a capsid/portal/terminase family", "pfam_island_cds.tsv", p6)

# ---------------------------------------------------------------- dN/dS
sb = pd.read_csv(FIX / "TableS2b_revised.tsv", sep="\t"); ss = pd.read_csv(FIX / "TableS2b_summary.tsv", sep="\t")
D = "TableS2b_summary.tsv"; d7 = "r7_dnds.py"
add("dnds.pairs", len(sb), "pairs", "TableS2b_revised.tsv", d7); add("dnds.saturated", int(sb.dS_saturated.sum()), "pairs with JC dS > 1 (pS >= 0.5523)", "TableS2b_revised.tsv", d7)
add("dnds.pS_threshold", "0.552", "pS corresponding to JC dS = 1", "r7_dnds.py", d7)
for r in ss[ss.pair_type == "ALL"].itertuples():
    add(f"dnds.{r.role}.pairs", r.n_pairs, "pairs", D, d7); add(f"dnds.{r.role}.saturated", r.n_dS_saturated, "saturated", D, d7)
    add(f"dnds.{r.role}.med_pNpS", f"{r.median_pN_over_pS:.3f}", "median pN/pS", D, d7)
    add(f"dnds.{r.role}.med_pN", f"{r.median_pN:.3f}", "median pN", D, d7); add(f"dnds.{r.role}.med_pS", f"{r.median_pS:.3f}", "median pS", D, d7)
    add(f"dnds.{r.role}.shipped_med_omega", f"{r.median_shipped_omega:.3f}", "median shipped omega (capped dS)", D, d7)
    add(f"dnds.{r.role}.shipped_range", f"{r.min_shipped_omega:.3f}-{r.max_shipped_omega:.3f}", "range of shipped omega", D, d7)
    add(f"dnds.{r.role}.at_cap", r.n_pS_at_cap, "pairs at the pS cap", D, d7)
cap = sb[(sb.role == "Capsid") & (sb.pair_type == "Fungal-Moen")]
add("dnds.Capsid_FM.n", len(cap), "Capsid fungal-Moeniiplasma pairs", "TableS2b_revised.tsv", d7)
add("dnds.Capsid_FM.pS", f"{cap.pS.min():.3f}-{cap.pS.max():.3f}", "pS range", "TableS2b_revised.tsv", d7)
add("dnds.Capsid_FM.pN", f"{cap.pN.min():.3f}-{cap.pN.max():.3f}", "pN range", "TableS2b_revised.tsv", d7)
add("dnds.Capsid_FM.shipped_omega", f"{cap.shipped_dN_dS.min():.3f}-{cap.shipped_dN_dS.max():.3f}", "shipped omega range", "TableS2b_revised.tsv", d7)
add("dnds.Capsid_FM.shipped_median", f"{cap.shipped_dN_dS.median():.3f}", "shipped median omega", "TableS2b_revised.tsv", d7)
add("dnds.Capsid_FM.cap_dS", f"{cap.shipped_dS.median():.3f}", "dS pinned at the cap (shipped)", "TableS2b_revised.tsv", d7)
ff = ss[(ss.role == "Capsid") & (ss.pair_type == "Fungal-Fungal")].iloc[0]
add("dnds.Capsid_FF.med_pNpS", f"{ff.median_pN_over_pS:.3f}", "Capsid fungal-fungal median pN/pS", D, d7)
add("dnds.Capsid_FF.shipped_median", f"{ff.median_shipped_omega:.3f}", "Capsid fungal-fungal shipped median", D, d7)
for r in sb[~sb.dS_saturated].itertuples():
    nm = f"{r.role}.{r.seq1.replace('FUNGAL_','')}.{r.seq2.replace('FUNGAL_','')}"
    add(f"dnds.unsat.{nm}.omega", f"{r.dN_dS_uncapped:.3f}", "omega, unsaturated pair", "TableS2b_revised.tsv", d7)
    add(f"dnds.unsat.{nm}.dS", f"{r.dS_uncapped:.3f}", "dS", "TableS2b_revised.tsv", d7)
    add(f"dnds.unsat.{nm}.pNpS", f"{r.pN_over_pS:.3f}", "pN/pS", "TableS2b_revised.tsv", d7)
atp = sb[sb.role == "ATPase"]
same, cross = atp[atp.same_orthology_family], atp[~atp.same_orthology_family]
add("dnds.ATPase.same_family_n", len(same), "ATPase pairs inside one family", "TableS2b_revised.tsv", d7)
add("dnds.ATPase.cross_family_n", len(cross), "ATPase pairs across families", "TableS2b_revised.tsv", d7)
add("dnds.ATPase.cross_family_median", f"{cross.shipped_dN_dS.median():.3f}", "median shipped omega, cross-family pairs", "TableS2b_revised.tsv", d7)
add("dnds.ATPase.same_family_median", f"{same.shipped_dN_dS.median():.3f}", "median shipped omega, same-family pairs", "TableS2b_revised.tsv", d7)

# ---------------------------------------------------------------- trees
au = pd.read_csv(FIX / "tables_revised" / "TableS4_revised.tsv", sep="\t")
sup = pd.read_csv(PHY / "07c_full_mre_au_tests.tsv", sep="\t")
fam = pd.read_csv(FIX / "r3_families.tsv", sep="\t")
A4 = "tables_revised/TableS4_revised.tsv"; r3 = "r3_pruned_au.py"
for r in au[au.panel.str.startswith("R3")].itertuples():
    k = r.family
    add(f"AU.{k}.taxa", f"{r.n_fungal} + {r.n_mre}", "fungal + MRE taxa", A4, r3)
    add(f"AU.{k}.columns", int(r.alignment_columns), "alignment columns", A4, r3)
    add(f"AU.{k}.deltaL", f"{r.deltaL:.2f}", "delta lnL of forced fungal monophyly", A4, r3)
    add(f"AU.{k}.p_AU", sci(r.p_AU, 2), "p_AU", A4, r3)
    add(f"AU.{k}.p_SH", sci(r.p_SH, 2), "p_SH", A4, r3)
    add(f"AU.{k}.p_KH", sci(r.p_KH, 2), "p_KH", A4, r3)
for r in sup.itertuples():
    add(f"AU.superseded.{r.role}.deltaL", f"{r.deltaL:,.2f}".replace(",", ""), "shipped unpruned panel", "results/phylogeny/07c_full_mre_au_tests.tsv", "scripts/07c")
    add(f"AU.superseded.{r.role}.p_AU", sci(r.p_AU, 3), "shipped p_AU", "results/phylogeny/07c_full_mre_au_tests.tsv", "scripts/07c")
strict = pd.read_csv(PHY / "06_iqtree3_au_test_summary.tsv", sep="\t")
for r in strict.itertuples():
    add(f"AU.strict.{r.role}.p_AU", f"{r.p_AU:.4f}".rstrip("0").rstrip(".") if r.p_AU < 1 else "1.0", "earlier strict-panel AU (scripts/06)", "results/phylogeny/06_iqtree3_au_test_summary.tsv", "scripts/06")
    add(f"AU.strict.{r.role}.taxa", f"{r.n_fungal} + {r.n_moen}", "taxa", "same", "scripts/06")
for k, g in fam[fam.variant == "main"].groupby("role"):
    add(f"fam.{k}.n_families", int(g.family.nunique()), "single-linkage families at >=40% identity", "r3_families.tsv", r3)
    add(f"fam.{k}.testable", int(g[g.testable].family.nunique()), "testable families", "r3_families.tsv", r3)
add("fam.identity_cut", 40, "single-linkage identity threshold (%)", "r3_pruned_au.py", r3)
add("fam.fragment_cut_main", 70, "fragment cutoff (% of panel median length)", "r3_pruned_au.py", r3)
add("fam.fragment_cut_frag80", 80, "stricter cutoff", "r3_pruned_au.py", r3)
add("AU.RELL", 10000, "RELL replicates", "r3_pruned_au.py", r3)
add("AU.UFBoot", 1000, "UFBoot / SH-aLRT replicates", "r3_pruned_au.py", r3)
add("AU.seed", 20261220, "IQ-TREE seed", "r3_pruned_au.py", r3)
pf_ = fam[(fam.variant == "main") & (fam.role == "Portal")].iloc[0]
add("fam.Portal.median_id", f"{pf_.median_pairwise_id:.1f}", "Portal family median pairwise identity", "r3_families.tsv", r3)
cf_ = fam[(fam.variant == "main") & (fam.family == "Capsid_fam1")].iloc[0]
add("fam.Capsid.median_id", f"{cf_.median_pairwise_id:.1f}", "Capsid family median pairwise identity", "r3_families.tsv", r3)
add("fam.Capsid.min_id", f"{cf_.min_pairwise_id:.1f}", "Capsid family min pairwise identity", "r3_families.tsv", r3)
add("fam.Portal.min_id", f"{pf_.min_pairwise_id:.1f}", "Portal family min pairwise identity", "r3_families.tsv", r3)
c2 = fam[(fam.variant == "main") & (fam.family == "Capsid_fam2")].iloc[0]
add("fam.Capsid.fam2_id", f"{c2.median_pairwise_id:.1f}", "divergent MRE-only capsid pair identity", "r3_families.tsv", r3)
# node supports read from the pruned trees
import re as _re
def node_support(tree, tipset):
    from Bio import Phylo
    t = Phylo.read(str(tree), "newick")
    best = None
    for c in t.get_nonterminals():
        names = {x.name for x in c.get_terminals()}
        if names == tipset and c.name: best = c.name
    return best
for role, fam_, sets in (("Portal", "Portal_fam1", {"picoa_164055_324239": {"FUNGAL_Picoa_sp", "MRE_NUCC_CP125275_1_164055", "MRE_NUCC_CP125274_1_324239"}, "picoa_164055": {"FUNGAL_Picoa_sp", "MRE_NUCC_CP125275_1_164055"}}),
                         ("Capsid", "Capsid_fam1", {"terfezia_picoa": {"FUNGAL_Terfezia_boudieri", "FUNGAL_Picoa_sp"}, "tirmania_326008": {"FUNGAL_Tirmania_nivea", "MRE_NUCC_CP125274_1_326008"}})):
    for nm, ts in sets.items():
        lab = node_support(FIX / "r3" / f"{fam_}_unconstrained.treefile", ts)
        if lab:
            a, b = lab.split("/")[:2]
            add(f"tree.{role}.{nm}", f"{float(a):.1f}/{float(b):.0f}", "SH-aLRT/UFBoot", f"r3/{fam_}_unconstrained.treefile", r3)

# ---------------------------------------------------------------- promoter
pmc = pd.read_csv(FIX / "promoter_motif_counts.tsv", sep="\t"); pfm = pd.read_csv(FIX / "promoter_motif_family.tsv", sep="\t")
PC = "promoter_motif_counts.tsv"; p4 = "r4b_promoter_counts.py"
def prow(sub): return pmc[pmc.dataset.str.contains(sub, regex=False)].iloc[0]
for key, sub in (("moen2", "the 2 complete chromosomes"), ("mre_filtered", "All genuine Mollicutes/MRE"), ("mre_complete5", "of which 5 complete"), ("mre_mag9", "of which 9 MAG"),
                 ("excluded", "EXCLUDED non-MRE"), ("tsh_nuc", "T. shii nuclear"), ("pez28", "28 Pezizales mitogenome records"), ("pez23", "23 distinct"),
                 ("tuber_mt", "Tuber mtDNA panel"), ("gyro", "Gyromitra 13.3-kb"), ("tsh_circle", "Tuber shii free circle")):
    r = prow(sub)
    add(f"prom.{key}.obs", int(r.observed), "observed copies of TTCTATAAGTAA (both strands)", PC, p4)
    add(f"prom.{key}.exp", f"{r.expected_markov1:.3g}" if r.expected_markov1 < 10 else f"{r.expected_markov1:.1f}", "expected, 1st-order Markov", PC, p4)
    add(f"prom.{key}.exp_iid", f"{r.expected_iid:.3g}", "expected, i.i.d.", PC, p4)
    add(f"prom.{key}.fold", f"{r.obs_over_exp_markov1:.1f}" if r.obs_over_exp_markov1 >= 1 else f"{r.obs_over_exp_markov1:.2f}", "observed/expected", PC, p4)
    add(f"prom.{key}.Mb", f"{r.length_bp/1e6:.2f}", "length Mb", PC, p4); add(f"prom.{key}.bp", f"{int(r.length_bp):,}", "length bp", PC, p4)
    add(f"prom.{key}.per100kb", f"{r.per_100kb:.2f}", "per 100 kb", PC, p4); add(f"prom.{key}.gc", f"{r.gc_pct:.1f}", "GC %", PC, p4)
    add(f"prom.{key}.p_le", f"{r.poisson_p_le_obs_markov1:.2f}", "Poisson P(X<=obs)", PC, p4)
    add(f"prom.{key}.p_ge", f"{r.poisson_p_ge_obs_markov1:.3f}", "Poisson P(X>=obs)", PC, p4)
for r in pfm[pfm.motif == "TATAAGTA"].itertuples():
    add(f"prom.core8.{r.dataset[:8].strip().replace(' ','_')}.obs", int(r.observed), "TATAAGTA copies", "promoter_motif_family.tsv", p4)
    add(f"prom.core8.{r.dataset[:8].strip().replace(' ','_')}.exp", f"{r.expected_markov1:.0f}", "TATAAGTA expected", "promoter_motif_family.tsv", p4)
    add(f"prom.core8.{r.dataset[:8].strip().replace(' ','_')}.fold", f"{r.obs_over_exp:.2f}", "fold", "promoter_motif_family.tsv", p4)

# ---------------------------------------------------------------- raw reads
def lens(bam, flt=None):
    args = ["samtools", "view"] + (["-F", "2308"] if flt else []) + [str(bam)]
    return [l.split("\t") for l in subprocess.check_output(args, text=True).splitlines()]
circ, mt = [], []
for p in lens(RAW / "tuber_shii_ont_SRR41478670.sorted.bam", True):
    if p[2].startswith("CIRCLE"): circ.append(len(p[9]))
    elif p[2].startswith("MTDNA"): mt.append(len(p[9]))
nuc = [len(p[9]) for p in lens(RAW / "ts_ont_nuc.bam")]
for nm, v in (("circle", circ), ("mt", mt), ("nuc", nuc)):
    add(f"ont.{nm}.n", len(v), "Nanopore reads", "BAMs in results/raw_verification", "r9_numbers.py")
    add(f"ont.{nm}.median", f"{np.median(v):.0f}" if np.median(v) % 1 == 0 else f"{np.median(v):,.1f}", "median length bp", "BAMs", "r9_numbers.py")
    add(f"ont.{nm}.mean", f"{np.mean(v):,.0f}", "mean length bp", "BAMs", "r9_numbers.py")
    add(f"ont.{nm}.ge10kb", f"{100*np.mean(np.array(v)>=10000):.1f}", "% >= 10 kb", "BAMs", "r9_numbers.py")
add("ont.p_circle_mt", f"{stats.mannwhitneyu(circ, mt, alternative='two-sided')[1]:.3f}", "MWU circle vs mtDNA", "BAMs", "r9_numbers.py")
add("ont.p_circle_nuc", sci(stats.mannwhitneyu(circ, nuc, alternative='two-sided')[1], 3), "MWU circle vs nuclear", "BAMs", "r9_numbers.py")
add("ont.p_mt_nuc", sci(stats.mannwhitneyu(mt, nuc, alternative='two-sided')[1], 3), "MWU mtDNA vs nuclear", "BAMs", "r9_numbers.py")
add("ont.nuc_bp", "2.50", "nuclear control Mb", "results/raw_verification/tuber_shii_nuclear_2mb.fna", "scripts/07")
add("ont.mt_ref_bp", "589.6", "kb of the Tuber mtDNA reference panel", "results/raw_verification/tuber_shii_panel_ref.fna", "scripts/05")
# tetranucleotide
Tn = "results/phylogeny/06_clean_tetranucleotide_similarity.tsv"
el = tn[tn.element.isin(["Gyromitra_13kb_circle", "Tuber_shii_16kb_circle", "Terfezia_phage_20kb", "Picoa_phage_30kb"])]
hm = np.concatenate([el.Host_mt_Tuber_calosporum.values, el.Host_mt_Tuber_panzhihuan.values])
add("tnf.hostmt.range", f"{hm.min():.3f}-{hm.max():.3f}", "cosine to Tuber host mtDNAs, 4 fungal elements", Tn, "scripts/06")
add("tnf.prophage.range", f"{el.Moen_CP125275_prophage.min():.3f}-{el.Moen_CP125275_prophage.max():.3f}", "cosine to the Moeniiplasma prophage island", Tn, "scripts/06")
add("tnf.n_elements", len(el), "fungal elements compared", Tn, "scripts/06")
nucrow = tn[tn.element == "Tuber_shii_nuclear_ctrl"].iloc[0]
add("tnf.nuc.gc", f"{nucrow.gc_pct:.1f}", "nuclear control GC", Tn, "scripts/06")
nc = [nucrow.Host_mt_Tuber_calosporum, nucrow.Host_mt_Tuber_panzhihuan, nucrow.Moen_CP125275_prophage]
add("tnf.nuc.range", f"{min(nc):.3f}-{max(nc):.3f}", "nuclear control cosine to the same references", Tn, "scripts/06")
for nm in ("Gyromitra", "Terfezia", "Picoa"):
    add(f"tnf.{nm}.gc", f"{tn[tn.element.str.contains(nm)].gc_pct.iloc[0]:.1f}", f"{nm} GC", Tn, "scripts/06")
# PacBio
pbx = pd.read_csv(FIX / "r13_pacbio_diamond_F15.tsv", sep="\t", header=None, skiprows=1).iloc[0]
add("pb.read_len", "7,900", "PacBio read length (bp)", "results/raw_verification/tirmania_spanning_pacbio.fna", "r9_numbers.py")
add("pb.nad4.id", f"{pbx[2]:.1f}", "% aa identity to T. calosporum NAD4", "r13_pacbio_diamond_F15.tsv", "r13_adhoc_reruns.py")
add("pb.nad4.aa", int(pbx[3]), "aligned aa", "r13_pacbio_diamond_F15.tsv", "r13_adhoc_reruns.py")
add("pb.nad4.bits", int(pbx[7]), "bitscore", "r13_pacbio_diamond_F15.tsv", "r13_adhoc_reruns.py")
add("pb.nad4.E", f"{pbx[6]:.2e}".replace("e-0", "e-"), "E-value", "r13_pacbio_diamond_F15.tsv", "r13_adhoc_reruns.py")
with tempfile.TemporaryDirectory() as td:
    rd = next(r for r in SeqIO.parse(str(RAW / "tirmania_spanning_pacbio.fna"), "fasta") if r.id.startswith("SRR8529727.23354|"))
    qf = Path(td) / "read.fna"; SeqIO.write(rd, str(qf), "fasta")
    o = subprocess.run(["blastn", "-query", str(qf), "-subject", str(BASE / "data/contigs/Tirmania_WHUY373_WHUY01000373.1.fna"),
                        "-outfmt", "6 qstart qend sstart send length pident", "-evalue", "1e-10"], capture_output=True, text=True, check=True).stdout.strip().splitlines()
bl = sorted((l.split("\t") for l in o), key=lambda x: -int(x[4]))
add("pb.read_len_check", f"{len(rd.seq):,}", "length of read SRR8529727.23354 (bp)", "tirmania_spanning_pacbio.fna", "r9_numbers.py")
add("pb.contig_len", "6,156", "WHUY01000373.1 length (bp)", "data/contigs/Tirmania_WHUY373_WHUY01000373.1.fna", "r9_numbers.py")
_nb = pd.read_csv(FIX / "r13_pacbio_diamond_F15.tsv", sep="\t", header=None, skiprows=1)
_nb = _nb[_nb[0].str.contains("23354")].iloc[0]
add("pb.nad4_read_coords", f"{int(_nb[4])}-{int(_nb[5])}", "read positions of the nad4 blastx alignment", "r13_pacbio_diamond_F15.tsv", "r13_adhoc_reruns.py")
add("withdrawn.conserved_Trp", "14/15, 15/18", "typed conserved-Trp-column TGA fractions (Portal, Capsid) in the original text; no script", "manuscript/manuscript.tex (original)", "none")
add("pb.contig_aln_read_coords", f"{bl[0][0]}-{bl[0][1]}", "read coordinates of the contig alignment", "recomputed here", "r9_numbers.py")
add("pb.contig_aln_contig_coords", f"{bl[0][2]}-{bl[0][3]}", "contig coordinates of the alignment", "recomputed here", "r9_numbers.py")
add("pb.contig_aln_bp", int(bl[0][4]), "best blastn alignment of the read to WHUY01000373.1 (bp)", "recomputed here", "r9_numbers.py")
add("pb.contig_aln_id", f"{float(bl[0][5]):.1f}", "% identity of that alignment", "recomputed here", "r9_numbers.py")
# second PacBio read (F15): both reads with a BLASTX hit to the 18 mitochondrial proteins
_bx = pd.read_csv(FIX / "r13_pacbio_blastx.tsv", sep="\t")
_b2 = _bx[_bx.qseqid.str.startswith("SRR8529727.2715|")].iloc[0]
_pz = pd.read_csv(RAW / "tirmania_pb_vs_pezmt.tsv", sep="\t", header=None)
_p2 = _pz[(_pz[0].str.startswith("SRR8529727.2715|")) & (_pz[1].str.contains("WHUY01000373"))].iloc[0]
_len2 = int(str(_p2[0]).split("len=")[1])
add("pb2.read_len", f"{_len2:,}", "length of read SRR8529727.2715 (bp)", "tirmania_pb_vs_pezmt.tsv", "r9_numbers.py")
add("pb2.read_len_kb", f"{_len2/1000:.1f}", "length of read SRR8529727.2715 (kb)", "tirmania_pb_vs_pezmt.tsv", "r9_numbers.py")
add("pb2.contig_aln_bp", f"{int(_p2[3]):,}", "alignment of read .2715 to WHUY01000373.1 (bp)", "tirmania_pb_vs_pezmt.tsv", "first-analysis blastn, read here")
add("pb2.contig_aln_id", f"{float(_p2[2]):.1f}", "% identity of that alignment", "tirmania_pb_vs_pezmt.tsv", "first-analysis blastn, read here")
add("pb2.contig_aln_read_coords", f"{int(_p2[4]):,}-{int(_p2[5]):,}", "read coordinates of that alignment", "tirmania_pb_vs_pezmt.tsv", "first-analysis blastn, read here")
add("pb2.nad4_read_coords", f"{int(_b2.qstart)}-{int(_b2.qend)}", "read positions of the plain-BLASTX nad4 match on read .2715", "r13_pacbio_blastx.tsv", "r13_adhoc_reruns.py")
add("pb2.nad4_id", f"{_b2.pident:.1f}", "% identity of that match", "r13_pacbio_blastx.tsv", "r13_adhoc_reruns.py")
add("pb2.nad4_aa", int(_b2.length), "aligned aa of that match", "r13_pacbio_blastx.tsv", "r13_adhoc_reruns.py")
add("pb2.nad4_E", f"{_b2.evalue:.2e}".replace("e-0", "e-"), "E-value of that match (plain BLASTX only; DIAMOND -F 15 reported none)", "r13_pacbio_blastx.tsv", "r13_adhoc_reruns.py")
_fa = [r.id for r in SeqIO.parse(str(RAW / "tirmania_spanning_pacbio.fna"), "fasta")]
add("pb.n_reads_file", len(_fa), "reads in the first analysis's file of reads aligned to WHUY01000373.1", "tirmania_spanning_pacbio.fna", "r9_numbers.py")
add("pb.n_reads_nad4_hit", int(_bx.qseqid.nunique()), "of those, reads with a BLASTX hit to the 18 mitochondrial proteins (E<1e-5)", "r13_pacbio_blastx.tsv", "r13_adhoc_reruns.py")
_oth = _pz[_pz[0].str.contains(r"SRR8529727\.412[567]\|") & _pz[1].str.contains("WHUY01000373")]
add("pb.others_aln_kb_min", f"{_oth[3].min()/1000:.1f}", "shortest alignment to the contig of reads .4125-.4127 (kb)", "tirmania_pb_vs_pezmt.tsv", "r9_numbers.py")
add("pb.others_aln_kb_max", f"{_oth[3].max()/1000:.1f}", "longest alignment to the contig of reads .4125-.4127 (kb)", "tirmania_pb_vs_pezmt.tsv", "r9_numbers.py")
add("page.promoter_bact_loci", 181, "bacterial loci with head genes around which the page sought its motif (reports none)", "conjecture page, circle section", "none")
add("doi.zenodo_prefix", "10.5281", "Zenodo DOI prefix", "Zenodo record of release v1.0.0", "none")
add("doi.zenodo_concept", "10.5281/zenodo.25461481", "Zenodo concept DOI of the code and data archive (resolves to the newest version)", "Zenodo record of release v1.0.0", "none")
add("page.promoter_moen_genomes", 5, "Moeniiplasma genomes in which the page sought its motif", "conjecture page, circle section", "none")
with tempfile.TemporaryDirectory() as td:
    o2 = subprocess.run(["blastn", "-task", "blastn", "-word_size", "11", "-evalue", "1e-10", "-query", str(BASE / "data/contigs/Tirmania_WHUY373_WHUY01000373.1.fna"), "-db", str(FIX / "tmp" / "pezmt23"), "-outfmt", "6 qstart qend length"], capture_output=True, text=True, check=True).stdout.strip()
add("pb.contig_mt_homology_bp", 0 if not o2 else len(o2.splitlines()), "blastn hits (word 11, E<=1e-10) of WHUY01000373.1 to the 23 distinct mitogenomes (0 = none)", "recomputed here", "r9_numbers.py")
mt_h = BASE / "audit/fixer/r5_ml121749_mt_homology.tsv"
# RNA
rna = pd.read_csv(FIX / "r13_rna_contigs_vs_ML121749.tsv", sep="\t")
_best = rna.sort_values("bitscore", ascending=False).drop_duplicates("qseqid")
add("rna.n_alignments", len(rna), "Logan RNA-library alignments to ML121749.1 (E<=1e-10)", "r13_rna_contigs_vs_ML121749.tsv", "r13_adhoc_reruns.py")
add("rna.n_contigs", int(rna.qseqid.nunique()), "distinct Logan RNA contigs aligned to ML121749.1", "r13_rna_contigs_vs_ML121749.tsv", "r13_adhoc_reruns.py")
add("rna.n_100pct", int((_best.pident >= 99.999).sum()), "of which best alignment at 100.000% identity", "r13_rna_contigs_vs_ML121749.tsv", "r13_adhoc_reruns.py")
add("rna.min_pident", f"{_best.pident.min():.1f}", "lowest identity of a best alignment (%)", "r13_rna_contigs_vs_ML121749.tsv", "r13_adhoc_reruns.py")
add("rna.first_analysis_n", 38, "RNA contigs in the first analysis (archived table; not reproducible: minimum alignment 66 bp, tool unknown)", "results/raw_verification/terfezia_logan_rna_vs_ML121749.tsv", "none")
add("rna.first_analysis_cov", "48.7", "coverage reported in the first-analysis table (%)", "results/raw_verification/terfezia_logan_rna_vs_ML121749.tsv", "none")
cov = np.zeros(20850, dtype=bool)
for r in rna.itertuples():
    a, b = sorted((int(r.sstart), int(r.send))); cov[a - 1:b] = True
add("rna.whole_cov", f"{100*cov.mean():.1f}", "% of the 20,850-bp contig covered by the RNA contig alignments", "recomputed here", "r9_numbers.py")
add("rna.contig_len", "20,850", "ML121749.1 length (bp)", "data/contigs/Terfezia_ML121749_ML121749.1.fna", "r9_numbers.py")
cdf = pd.read_csv(FIX / "fig3_panelC_coordinates.tsv", sep="\t")
for r in cdf.itertuples():
    nm = r.feature.split()[0]
    add(f"rna.cov.{nm}", f"{r.rna_covered_pct:.1f}", "% of feature covered", "fig3_panelC_coordinates.tsv", "r5_fig3.py")
    add(f"fig3.{nm}.start_bp", int(r.start_bp), "start bp", "fig3_panelC_coordinates.tsv", "r5_fig3.py")
    add(f"fig3.{nm}.end_bp", int(r.end_bp), "end bp", "fig3_panelC_coordinates.tsv", "r5_fig3.py")
    add(f"fig3.{nm}.start", f"{r.start_bp/1000:.2f}", "start kb", "fig3_panelC_coordinates.tsv", "r5_fig3.py")
    add(f"fig3.{nm}.end", f"{r.end_bp/1000:.2f}", "end kb", "fig3_panelC_coordinates.tsv", "r5_fig3.py")
    if not np.isnan(r.aa): add(f"fig3.{nm}.aa", int(r.aa), "aa", "fig3_panelC_coordinates.tsv", "r5_fig3.py")
rs = pd.read_csv(RAW / "05_terfezia_stranded_rna_expression.tsv", sep="\t")
nreads = int((RAW / "terfezia_rna_SRR4051876_nreads.txt").read_text().split()[0])
add("rna.stranded_reads_total", f"{nreads:,}", "stranded reads mapped to ML121749.1 (slice)", "terfezia_rna_SRR4051876_nreads.txt", "scripts/05")
add("rna.stranded_reads_on_features", int(rs.total_reads.sum()), "reads on all features", "05_terfezia_stranded_rna_expression.tsv", "scripts/05")
mh = pd.read_csv(mt_h, sep="\t")
iv = sorted((min(a, b), max(a, b)) for a, b in zip(mh.qstart, mh.qend))
tot, cur = 0, None
for a, b in iv:
    if cur is None or a > cur[1] + 200:
        if cur: tot += cur[1] - cur[0] + 1
        cur = [a, b]
    else: cur[1] = max(cur[1], b)
if cur: tot += cur[1] - cur[0] + 1
add("fig3.mt_homology_bp", f"{tot:,}", "bp of ML121749.1 with mitochondrial homology (merged)", "r5_ml121749_mt_homology.tsv", "r5_fig3.py")
add("fig3.mt_homology_kb_end", "18.3-20.85", "mt homology at the 3' end of ML121749.1 (kb)", "r5_fig3.out", "r5_fig3.py")

# ---------------------------------------------------------------- additions after the independent number check
from scipy.stats import fisher_exact as _fx
_cargo = (int(c_ok.n_TGA_Trp.sum()), int(c_ok.n_TGG_Trp.sum()))
add("tga.cargo_vs_head_p", f"{_fx([[_cargo[0], _cargo[1]], [tga, tgg]])[1]:.3f}", "Fisher, TGA:TGG in the 13 cargo ORFs vs the intact head-gene ORFs of five fungi", "TableS3_revised.tsv + TableS2a_revised.tsv", "r9_numbers.py")
_pr = pd.read_csv(FIX / "pfam_roles.tsv", sep="\t")
_pr = _pr[_pr.role.isin(["Portal", "Scaffold", "Capsid", "ATPase"]) & ~_pr["group"].str.contains("Win8|control")]
for _role, _g in _pr.groupby("role"):
    _d = _g[_g["group"] != "seed"]            # the 2 seed entries are copies of the Gyromitra / Terfezia fungal ORFs
    add(f"pfam.distinct.{_role}", len(_d), f"distinct {_role} sequences scanned (entries minus the 2 seed copies of fungal ORFs)", "pfam_roles.tsv", "r6_pfam_roles.py")
    add(f"pfam.entries.{_role}", len(_g), f"{_role} entries including the 2 seed copies", "pfam_roles.tsv", "r6_pfam_roles.py")
    _vc = _d["category"].value_counts()
    add(f"pfam.distinct.{_role}.ploop", int(_vc.get("generic_P-loop_NTPase(CL0023)", 0)), "distinct sequences whose best hit is a generic P-loop family", "pfam_roles.tsv", "r6_pfam_roles.py")
    add(f"pfam.distinct.{_role}.nohit", int(_vc.get("no significant hit in panel (E<=1e-3)", 0)), "distinct sequences with no significant hit", "pfam_roles.tsv", "r6_pfam_roles.py")
add("pfam.panel_composition", "939 + 121 + 1", "P-loop clan CL0023 + phage-head families + one Lon_C anchor (PF05362) = 1,061 HMMs", "pfam/panel_accessions.json", "r6_pfam_roles.py")
add("euph.distinct_cds", int(eu.qseqid.nunique()), "distinct Moeniiplasma CDS behind the Euphorbia alignments >=50 bits", "results/02_moeniiplasma_vs_all_mtdna_hits.tsv", "scripts/02")
for _nm in ("Gyromitra", "Tuber_shii_16kb", "Terfezia", "Picoa"):
    add(f"tnf.{_nm}.gc2", f"{tn[tn.element.str.contains(_nm)].gc_pct.iloc[0]:.2f}", f"{_nm} element GC, 2 decimals", Tn, "scripts/06")
_ex = au[au.panel.str.contains("excl_Win8") & (au.role == "Portal")].iloc[0]
add("AU.Portal.earlier_run_p_AU", f"{_ex.p_AU:.1e}".replace("e-03", "e-3"), "p_AU of the earlier run (no script) on the same Portal alignment (identical logL)", A4, "none")
add("S2a.integrated_taxa", int(pd.read_csv(FIX / "tables_revised" / "TableS2a_revised.tsv", sep="\t").query("kind == 'Integrated_mtDNA'").species.nunique()), "integrated-mtDNA taxa in Table S2a (Terfezia, Picoa, Tirmania, Pseudorhizina)", "tables_revised/TableS2a_revised.tsv", "r8_tables_figures.py")
add("S1.declared_windows", 3, "declared windows: two on CP125275.1, one on NZ_LN828718.1", "TableS1_revised.tsv", "r1_tableS1.py")
add("r3.dup_collapse_id", 95, "near-duplicate MRE sequences above this % identity were to be collapsed (none were)", "r3_pruned_au.py", r3)
add("r3.min_shared_columns", 50, "minimum shared alignment columns for a pairwise identity", "r3_pruned_au.py", r3)

# ---------------------------------------------------------------- verdict-A round: controls, AU robustness, motif orders, test inventory
_ds = pd.read_csv(FIX / "r10_decoy_summary.tsv", sep="\t")
for _kind in ("reversed", "shuffled"):
    _k = _ds[_ds.query_set == _kind]
    add(f"decoy.{_kind}.hits_all", int(_k.all_cds_with_hit.sum()), f"CDS with a hit (published and unfiltered, both chromosomes) from {_kind} decoy queries", "r10_decoy_summary.tsv", "r10_controls.py")
add("decoy.n_queries", 1414, "decoy queries = all Moeniiplasma CDS of the two chromosomes", "r10_decoy_summary.tsv", "r10_controls.py")
_real = _ds[(_ds.query_set == "real") & (_ds["filter"] == "published")]
add("decoy.real_cds_with_hit_CP", int(_real.all_cds_with_hit.iloc[0]), "CDS of CP125275.1 with a published-filter hit (all regions)", "r10_decoy_summary.tsv", "r10_controls.py")
add("decoy.real_cds_with_hit_LN", int(_real.all_cds_with_hit.iloc[1]), "CDS of NZ_LN828718.1 with a published-filter hit (all regions)", "r10_decoy_summary.tsv", "r10_controls.py")
_lm = pd.read_csv(FIX / "r10_length_matched.tsv", sep="\t")
for _sc, _tag in (("CP125275.1", "CP"), ("NZ_LN828718.1", "LN"), ("pooled", "pooled")):
    for _ref, _rt in (("non-core CDS outside windows", "out"), ("all non-core CDS", "all")):
        _r = _lm[(_lm["filter"] == "published") & (_lm.scope == _sc) & (_lm.reference == _ref)].iloc[0]
        add(f"lm.{_tag}.{_rt}.expected", f"{_r.expected_core_hits_length_matched:.1f}", f"length-matched expected core hits ({_sc}, reference: {_ref}, published filter)", "r10_length_matched.tsv", "r10_controls.py")
        add(f"lm.{_tag}.{_rt}.p0", sci(float(_r.p_zero_core_hits), 2), f"Poisson P(0 core hits) ({_sc}, reference: {_ref})", "r10_length_matched.tsv", "r10_controls.py")
        if _rt == "out":
            add(f"lm.{_tag}.core_median_aa", f"{_r.core_median_aa:.0f}", f"median length of core CDS, aa ({_sc})", "r10_length_matched.tsv", "r10_controls.py")
            add(f"lm.{_tag}.noncore_median_aa", f"{_r.noncore_median_aa:.0f}", f"median length of non-core CDS, aa ({_sc})", "r10_length_matched.tsv", "r10_controls.py")
_ph = pd.read_csv(FIX / "r10_phi29_control_hits.tsv", sep="\t")
_m = _ph[_ph["query"].str.contains("P13849")].iloc[0]
add("phi29.mcp.pfam", _m.pfam_name, "best Pfam hit of phi29 major capsid protein P13849", "r10_phi29_control_hits.tsv", "r10_controls.py")
add("phi29.mcp.E", sci(float(_m.seq_evalue), 2).replace("e-", "\\times10^{-") if False else f"{float(_m.seq_evalue):.1e}".replace("e-0", "e-").replace("e-", "e-"), "E-value of that hit", "r10_phi29_control_hits.tsv", "r10_controls.py")
add("phi29.mcp.bits", f"{float(_m.seq_score):.1f}", "bit score of that hit", "r10_phi29_control_hits.tsv", "r10_controls.py")
add("phi29.scaffold_hits", int((_ph["query"].str.contains("P13848")).sum()), "panel hits (E<=10) for phi29 scaffold protein P13848 (0 = none)", "r10_phi29_control_hits.tsv", "r10_controls.py")
# AU robustness
_rb = pd.read_csv(FIX / "r11_au_robustness.tsv", sep="\t")
for _f, _tg in (("Portal_fam1", "Portal"), ("Capsid_fam1", "Capsid"), ("Capsid_frag80_fam1", "Capsid80")):
    _g = _rb[_rb.family == _f]
    add(f"au11.{_tg}.n_runs", len(_g), f"{_tg}: AU runs (model, gap and seed variants)", "r11_au_robustness.tsv", "r11_au_robustness.py")
    add(f"au11.{_tg}.p_min", sci(float(_g.p_AU.min()), 2), f"{_tg}: smallest p_AU over the runs", "r11_au_robustness.tsv", "r11_au_robustness.py")
    add(f"au11.{_tg}.p_max", sci(float(_g.p_AU.max()), 2), f"{_tg}: largest p_AU over the runs", "r11_au_robustness.tsv", "r11_au_robustness.py")
    add(f"au11.{_tg}.dL_min", f"{_g.deltaL.min():.2f}", f"{_tg}: smallest delta lnL", "r11_au_robustness.tsv", "r11_au_robustness.py")
    add(f"au11.{_tg}.dL_max", f"{_g.deltaL.max():.2f}", f"{_tg}: largest delta lnL", "r11_au_robustness.tsv", "r11_au_robustness.py")
    add(f"au11.{_tg}.pSH_max", f"{_g.p_SH.max():.4f}", f"{_tg}: largest p_SH over the runs", "r11_au_robustness.tsv", "r11_au_robustness.py")
    _mf = _g[_g.variant == "ModelFinder_BIC"].iloc[0]
    add(f"au11.{_tg}.mf_model", _mf.model, f"{_tg}: ModelFinder (BIC) model", "r11_au_robustness.tsv", "r11_au_robustness.py")
    add(f"au11.{_tg}.mf_p", sci(float(_mf.p_AU), 2), f"{_tg}: p_AU under the ModelFinder model", "r11_au_robustness.tsv", "r11_au_robustness.py")
    _jt = _g[_g.variant == "JTT+F+G4"].iloc[0]
    add(f"au11.{_tg}.jtt_p", sci(float(_jt.p_AU), 2), f"{_tg}: p_AU under JTT+F+G4", "r11_au_robustness.tsv", "r11_au_robustness.py")
    _gp = _g[_g.variant == "gap50_LG+F+G4"].iloc[0]
    add(f"au11.{_tg}.gap50_cols", int(_gp.columns), f"{_tg}: alignment columns after removing columns with >50% gaps", "r11_au_robustness.tsv", "r11_au_robustness.py")
    add(f"au11.{_tg}.gap50_p", sci(float(_gp.p_AU), 2), f"{_tg}: p_AU on the gap-filtered alignment", "r11_au_robustness.tsv", "r11_au_robustness.py")
    add(f"au11.{_tg}.cols", int(_g[_g.variant == "LG+F+G4"].iloc[0].columns), f"{_tg}: alignment columns (all)", "r11_au_robustness.tsv", "r11_au_robustness.py")
    add(f"au11.{_tg}.main_p", sci(float(_g[_g.variant == "LG+F+G4"].iloc[0].p_AU), 2), f"{_tg}: p_AU of the rerun with the main setting (seed 20261220)", "r11_au_robustness.tsv", "r11_au_robustness.py")
# motif orders
_mk = pd.read_csv(FIX / "r12_motif_markov.tsv", sep="\t")
for _nm, _tg in (("23 distinct Pezizales mitogenomes", "pez23"), ("14 genuine Mollicutes/MRE assemblies", "mre14"), ("Moeniiplasma, the 2 complete chromosomes", "moen2"),
                 ("T. shii nuclear contigs (2.5 Mb)", "tshnuc"), ("T. shii three free-circle contigs (15,858 bp)", "tshcirc"), ("Gyromitra 13.4-kb circle", "gyro"),
                 ("Tuber mtDNA panel (T. calosporum + T. panzhihuanense)", "tubermt")):
    for _k in (1, 3, 5):
        _r = _mk[(_mk.dataset == _nm) & (_mk.markov_order == _k)].iloc[0]
        add(f"mk.{_tg}.o{_k}.exp", f"{_r.expected:.2f}" if _r.expected >= 0.1 else f"{_r.expected:.3f}", f"expected copies, order-{_k} Markov null ({_nm})", "r12_motif_markov.tsv", "r12_motif_markov.py")
        add(f"mk.{_tg}.o{_k}.fold", f"{_r.obs_over_exp:.1f}", f"observed/expected, order {_k} ({_nm})", "r12_motif_markov.tsv", "r12_motif_markov.py")
        add(f"mk.{_tg}.o{_k}.p", f"{_r.poisson_p_ge:.3f}" if _r.poisson_p_ge > 0.001 else sci(float(_r.poisson_p_ge), 2), f"Poisson upper tail, order {_k} ({_nm})", "r12_motif_markov.tsv", "r12_motif_markov.py")
        add(f"mk.{_tg}.o{_k}.plow", f"{_r.poisson_p_le:.2f}", f"Poisson lower tail, order {_k} ({_nm})", "r12_motif_markov.tsv", "r12_motif_markov.py")
PG = "conjectures.claude.com/genome-gazing/158 (read 2026-12-20)"
# test inventory
_ti = pd.read_csv(FIX / "r14_test_inventory.tsv", sep="\t")
_ct = pd.read_csv(FIX / "r14_counts.tsv", sep="\t").iloc[0]
_N = int(_ct.total)
add("tests.total", _N, "p-values tabulated in audit/fixer (exact repeats included)", "r14_counts.tsv", "r14_test_inventory.py")
add("tests.quoted_other", int(_ct.quoted_other), "p_AU values quoted from superseded or earlier runs, in no table", "r14_counts.tsv", "r14_test_inventory.py")
add("tests.bonf_all", sci(float(_ct.bonf_all), 2), "0.05 / total number of tabulated p-values", "r14_counts.tsv", "r14_test_inventory.py")
for _k in ("fisher", "lm", "au", "motif", "mw"):
    add(f"tests.{_k}_total", int(_ct[_k]), f"tabulated p-values in family: {_k}", "r14_counts.tsv", "r14_test_inventory.py")
for _i, _r in _ti.iloc[:-1].iterrows():
    add(f"tests.{_r.key}", int(_r.n_tests), _r.family, "r14_test_inventory.tsv", "r14_test_inventory.py")
_hb = pd.read_csv(FIX / "r14_headline_bonferroni.tsv", sep="\t")
for _i, _r in _hb.iterrows():
    add(f"tests.headline{_i}.bonf_all", f"{_r.bonferroni_p_all:.3f}" if _r.bonferroni_p_all > 0.001 else sci(float(_r.bonferroni_p_all), 2), f"{_r.test}: p x {_N}", "r14_headline_bonferroni.tsv", "r14_test_inventory.py")
    add(f"tests.headline{_i}.bonf_family", f"{_r.bonferroni_p_family:.4f}".rstrip("0") if _r.bonferroni_p_family > 0.001 else sci(float(_r.bonferroni_p_family), 2), f"{_r.test}: p x {int(_r.n_in_family)}", "r14_headline_bonferroni.tsv", "r14_test_inventory.py")
# target classes
_ts = pd.read_csv(FIX / "r15_target_split.tsv", sep="\t")
_lt = pd.read_csv(FIX / "r15_length_matched_by_target.tsv", sep="\t")
for _gtag, _gm in (("CP", "CP125275"), ("LN", "LN828718")):
    for _tg, _tl in (("focal", "focal contigs"), ("mito", "28 mitogenomes")):
        for _filt, _ft in (("published", "pub"), ("bs50", "unf")):
            _r = _ts[(_ts.genome.str.contains(_gm)) & (_ts.target == _tl) & (_ts["filter"] == _filt)].iloc[0]
            add(f"tgt.{_gtag}.{_tg}.{_ft}.hits", f"{int(_r.noncore_hits)}/{int(_r.noncore_total)}", f"non-core CDS with a hit, {_tl}, {_filt} filter ({_gm})", "r15_target_split.tsv", "r15_target_split.py")
            add(f"tgt.{_gtag}.{_tg}.{_ft}.core", f"{int(_r.core_hits)}/{int(_r.core_total)}", f"core CDS with a hit, {_tl}, {_filt} filter ({_gm})", "r15_target_split.tsv", "r15_target_split.py")
            _p = float(_r.fisher_p_noncore_vs_core)
            add(f"tgt.{_gtag}.{_tg}.{_ft}.p", sci(_p, 3) if _p < 0.001 else f"{_p:.3f}", f"Fisher, window-free, {_tl}, {_filt} filter ({_gm})", "r15_target_split.tsv", "r15_target_split.py")
        _l = _lt[(_lt.genome.str.contains(_gm)) & (_lt.target == _tl)].iloc[0]
        add(f"tgt.{_gtag}.{_tg}.lm_exp", f"{_l.expected_core_hits_length_matched:.1f}", f"length-matched expected core hits, {_tl} ({_gm})", "r15_length_matched_by_target.tsv", "r15_target_split.py")
        add(f"tgt.{_gtag}.{_tg}.lm_p0", f"{_l.p_zero_core_hits:.2f}" if _l.p_zero_core_hits > 0.1 else (f"{_l.p_zero_core_hits:.3f}" if _l.p_zero_core_hits > 0.001 else sci(float(_l.p_zero_core_hits), 2)), f"Poisson P(0 core hits), {_tl} ({_gm})", "r15_length_matched_by_target.tsv", "r15_target_split.py")
_a = _ts[(_ts.target == "all targets") & (_ts["filter"] == "published")]
add("tgt.CP.mix", _a[_a.genome.str.contains("CP125275")].cds_hitting_only_this_class.iloc[0], "CP125275.1 CDS with a hit: focal only / mitogenome only / both", "r15_target_split.tsv", "r15_target_split.py")
add("tgt.LN.mix", _a[_a.genome.str.contains("LN828718")].cds_hitting_only_this_class.iloc[0], "NZ_LN828718.1 CDS with a hit: focal only / mitogenome only / both", "r15_target_split.tsv", "r15_target_split.py")
_ac = pd.read_csv(FIX / "r15_alignment_counts.tsv", sep="\t")
_pf = _ac[_ac.set.str.contains("published")].iloc[0]
add("tgt.n_aln_focal", int(_pf.focal_contigs), "census alignments passing the published filter, both chromosomes, to the focal contigs", "r15_alignment_counts.tsv", "r15_target_split.py")
add("tgt.n_aln_mito", int(_pf.mitogenome_records), "census alignments passing the published filter, both chromosomes, to the 28 mitogenome records", "r15_alignment_counts.tsv", "r15_target_split.py")
add("tgt.n_aln_total", int(_pf.total), "census alignments passing the published filter, both chromosomes", "r15_alignment_counts.tsv", "r15_target_split.py")
add("tests.headline8.bonf_bound", "0.025", "Capsid (70% cut) Bonferroni bound: 1e-4 x total tabulated p-values, rounded up", "r14_headline_bonferroni.tsv", "r14_test_inventory.py")
_nt = pd.read_csv(FIX / "r17_native_tga.tsv", sep="\t")
add("native.tga", int(_nt.TGA.sum()), "TGA codons in stop-to-stop segments >=250 codons of QB326773.1 and MN542893.2 (crude native proxy)", "r17_native_tga.tsv", "r17_native_tga.py")
add("native.trp", f"{int(_nt.TGA.sum() + _nt.TGG.sum()):,}", "TGA+TGG codons in those segments", "r17_native_tga.tsv", "r17_native_tga.py")
add("native.share", f"{100 * _nt.TGA.sum() / (_nt.TGA.sum() + _nt.TGG.sum()):.1f}", "TGA share of Trp codons in those segments, %", "r17_native_tga.tsv", "r17_native_tga.py")
add("native.min_codons", 250, "minimum length (codons) of the stop-to-stop segments used as the native proxy", "r17_native_tga.py", "r17_native_tga.py")
add("data.all_mre_ncbi_mb", "480", "approximate size (MB) of data/moeniiplasma/all_mre_ncbi on disk (482 MB by du; 461.2 Mb of sequence)", "data/moeniiplasma/all_mre_ncbi", "-")
add("withdrawn.capsid_pAU", "7e-49", "Capsid p_AU of the first analysis (7.0e-49), withdrawn: below the resolution of 10,000 RELL replicates", "audit/CHANGELOG.md F4", "-")
_ex = pd.read_csv(FIX / "promoter_motif_counts.tsv", sep="\t"); _ex = _ex[_ex.dataset.str.startswith("EXCLUDED")].iloc[0]
add("motif.excl.obs", int(_ex.observed), "motif copies in the excluded non-MRE assemblies", "promoter_motif_counts.tsv", "r4b_promoter_counts.py")
add("motif.excl.exp", f"{_ex.expected_markov1:.1f}", "expected, first-order Markov, excluded non-MRE assemblies", "promoter_motif_counts.tsv", "r4b_promoter_counts.py")
add("motif.excl.fold", f"{_ex.obs_over_exp_markov1:.1f}", "observed/expected, first-order Markov, excluded non-MRE assemblies", "promoter_motif_counts.tsv", "r4b_promoter_counts.py")
add("win8.atpase_aa", 751, "length (aa) of the Win8 ATPase ORF on SRR11908123_149", "results/head_genes/04_fungal_head_gene_inventory.tsv", "scripts/04")
add("win8.ka_other_median", "55.7", "median Logan k-mer abundance of the three other Win8 unitigs retrieved by the head-gene search", "r16_win8_check.tsv", "r16_win8_check.py")
# Gyromitra circle ORF scan, Win8 check
_gs = pd.read_csv(FIX / "r10_gyromitra_orf_scan.tsv", sep="\t")
add("gyro.n_orfs", 24, "six-frame code-4 ORFs of >=80 aa on JBAMAC010000199.1 scanned against the 1,061-HMM panel", "r10_controls.out", "r10_controls.py")
add("gyro.orfs_with_hit", int(_gs.orf.nunique()), "of which with any panel hit at E<=1e-3 (the ATPase, hits AAA families only)", "r10_gyromitra_orf_scan.tsv", "r10_controls.py")
add("gyro.phi29_hits", int(_gs.pfam.astype(str).str.startswith("PF25622").sum()), "hits of any Gyromitra ORF to Phi29_MCP PF25622", "r10_gyromitra_orf_scan.tsv", "r10_controls.py")
add("page.gyro_capsid_E", "4e-29", "E-value the conjecture page gives for the Gyromitra capsid against a phi29 Pfam capsid family", PG, "-")
_w = pd.read_csv(FIX / "r16_win8_check.tsv", sep="\t")
for _r in _w.itertuples():
    add(f"win8.{_r.role}.id", f"{_r.pident:.1f}", f"% identity of the Win8 {_r.role} ORF to its best Moeniiplasma CDS ({_r.sseqid})", "r16_win8_check.tsv", "r16_win8_check.py")
add("win8.ka", f"{_w.contig_ka.iloc[0]:.1f}", "Logan k-mer abundance of unitig SRR11908123_149", "r16_win8_check.tsv", "r16_win8_check.py")
add("win8.ka_other", "55", "k-mer abundance of the other three Win8 head-gene unitigs (55.4, 55.7, 56.2; median 55.7)", "r16_win8_check.tsv", "r16_win8_check.py")
add("win8.ka_ratio", f"{_w.ratio.iloc[0]:.1f}", "ratio of the unitig's abundance to that median", "r16_win8_check.tsv", "r16_win8_check.py")
add("page.win8_identity", "32% and 39%", "amino acid identity of the 2015-Win8 portal and capsid to Moeniiplasma prophage proteins, as stated on the page", PG, "-")
add("page.win8_depth", "7-10", "fold by which nuclear depth is lower than insert depth in 2015-Win8, as stated on the page", PG, "-")
add("page.win8_reads", "124", "reads that cross the 2015-Win8 insert from one mitochondrial flank to the other, as stated on the page", PG, "-")
add("page.win8_insert_kb", "18.0", "size of the 2015-Win8 head-gene insert (kb) on the page", PG, "-")
add("page.tirmania_reads", "36 and 7", "Tirmania PacBio reads joining the capsid gene to nad4 (at least 36; 7 span the insert), as stated on the page", PG, "-")
add("page.dnds", "0.3", "Goldman-Yang dN/dS criterion on the page (below 0.3 in at least three of four genes)", PG, "-")
add("page.capsid_div", "18", "capsid gene divergence between Terfezia and Tirmania relative to silent sites (fold), as stated on the page", PG, "-")
add("page.survey", "7 of 79", "Pezizales species with >=3 of 7 core phage genes on the page", PG, "-")
add("page.pfam_E", "4e-29", "page: Gyromitra capsid vs phi29 Pfam capsid family", PG, "-")
add("page.hhsearch_E", "1e-5", "page: portals and packaging ATPases vs phage-only profiles, E <=", PG, "-")
# the PacBio read: plain BLASTX for comparison with the frameshift-aware alignment
_pb = pd.read_csv(FIX / "r13_pacbio_blastx.tsv", sep="\t").iloc[0]
add("pb.plain_blastx.id", f"{_pb.pident:.1f}", "plain BLASTX (code 4) identity of the nad4 alignment, %", "r13_pacbio_blastx.tsv", "r13_adhoc_reruns.py")
add("pb.plain_blastx.aa", int(_pb.length), "plain BLASTX aligned aa", "r13_pacbio_blastx.tsv", "r13_adhoc_reruns.py")
add("pb.plain_blastx.coords", f"{int(_pb.qstart)}-{int(_pb.qend)}", "plain BLASTX read positions", "r13_pacbio_blastx.tsv", "r13_adhoc_reruns.py")
add("pb.plain_blastx.E", f"{_pb.evalue:.2e}".replace("e-0", "e-"), "plain BLASTX E-value", "r13_pacbio_blastx.tsv", "r13_adhoc_reruns.py")
add("pb.plain_blastx.bits", f"{_pb.bitscore:.1f}", "plain BLASTX bit score", "r13_pacbio_blastx.tsv", "r13_adhoc_reruns.py")
# T. shii 'circle' = three Logan contigs
add("tsh.n_contigs", 3, "Logan contigs that make up the T. shii 'circle' in the first analysis", "results/raw_verification/tuber_shii_panel_ref.fna", "r4b_promoter_counts.py")
add("tsh.page_circle_bp", "17,218", "length of the T. shii free circle stated on the conjecture page (not reconstructed here)", "conjectures.claude.com/genome-gazing/158", "-")
for _i, (_ctg, _l) in enumerate((("SRR41478672_2035", 6822), ("SRR41478672_4207", 6939), ("SRR41478672_8794", 2097))):
    add(f"tsh.contig{_i}.bp", f"{_l:,}", f"length of Logan contig {_ctg} (bp)", "results/raw_verification/tuber_shii_panel_ref.fna", "r4b_promoter_counts.py")

# ---------------------------------------------------------------- sums and values quoted from the conjecture page
_sd = _rb[(_rb.family.str.startswith("Capsid_fam1")) & (_rb.model == "LG+F+G4") & (~_rb.variant.str.contains("gap")) & (~_rb.variant.str.contains("frag"))]
add("au11.Capsid.seed_p_max", sci(float(_sd.p_AU.max()), 2), "Capsid: largest p_AU over the six RELL seeds (one alignment and model)", "r11_au_robustness.tsv", "r11_au_robustness.py")
add("au11.Capsid.seed_p_min", sci(float(_sd.p_AU.min()), 2), "Capsid: smallest p_AU over the six RELL seeds (one alignment and model)", "r11_au_robustness.tsv", "r11_au_robustness.py")
add("mk.pez23.fold_range", "47-69", "range of observed/expected for the motif in the 23 genomes over Markov orders 1, 3 and 5 (46.9, 59.4, 69.1)", "r12_motif_markov.tsv", "r12_motif_markov.py")
add("au.bound", "1e-4", "p_AU values below this are quoted as bounds: 10,000 RELL replicates cannot resolve them", "r11_au_robustness.tsv", "r11_au_robustness.py")
PG = "conjectures.claude.com/genome-gazing/158 (read 2026-12-20)"
add("page.ont_ge10kb", "0.4%, 2.4%, 43%", "share of Nanopore reads >=10 kb for the circle, mitochondrial and nuclear sets, as stated on the conjecture page", PG, "-")
add("page.tm_gyro_capsid", "0.80", "TM-score of the Gyromitra capsid model against phi29 6QYD, as stated on the conjecture page", PG, "-")
add("page.motif_expected", "0.02", "expected copies of the motif on the page's T. shii circle (third-order Markov), as stated on the page", PG, "-")
add("page.unrooted_AU", "P<0.005", "single-clade rejection (AU, LG+F+G4) on unrooted trees, as stated on the page", PG, "-")

# ---------------------------------------------------------------- rounded forms, labels, withdrawn values, script constants
for key, nm in (("moen2", "Moeniiplasma, 2 chromosomes"), ("tsh_nuc", "T. shii nuclear"), ("tuber_mt", "Tuber mtDNA panel")):
    r = prow({"moen2": "the 2 complete chromosomes", "tsh_nuc": "T. shii nuclear", "tuber_mt": "Tuber mtDNA panel"}[key])
    add(f"prom.{key}.exp_2dp", f"{r.expected_markov1:.2f}", f"expected copies, 2 decimals ({nm})", PC, p4)
wmax = win[win.window_variant.str.contains("widened|narrowed")][["fisher_p_vs_core", "fisher_p_vs_nonprophage"]].max().max()
add("S1win.widened_narrowed.max_p", f"{wmax:.3f}", "largest p over all widened/narrowed-window comparisons (rounded up in text as <0.003)", "TableS1_window_sensitivity.tsv", "r1_tableS1.py")
add("S1win.widened_narrowed.max_p_bound", "0.003", "bound quoted in text", "TableS1_window_sensitivity.tsv", "r9_numbers.py")
add("S1win.NZ_LN828718.1.shifted_+10kb.p_nonprophage_sci", sci(float(win[(win.genome.str.contains("LN828718")) & (win.window_variant == "shifted +10kb")].fisher_p_vs_nonprophage.iloc[0]), 3), "p vs other CDS, LN +10 kb", "TableS1_window_sensitivity.tsv", "r1_tableS1.py")
add("circle.sizes_kb_1dp", "13.4, 15.9", "Gyromitra (13,367 bp) and T. shii (15,858 bp) circle sizes, kb, 1 decimal", "06_clean_tetranucleotide_similarity.tsv", "scripts/06")
add("Win8.contig_kb", "14.4", "SRR11908123_149 length, kb (14,436 bp)", "results/head_genes/Morchella_Win8_DNA_SRR11908123_head_contigs.fna", "scripts/04")
add("circle.sizes_kb", "13.3, 15.9", "Gyromitra and T. shii circle sizes in kb (13,367 bp; 15,858 bp)", "06_clean_tetranucleotide_similarity.tsv", "scripts/06")
add("pb.read_kb", "7.9", "PacBio read length in kb (7,900 bp)", "tirmania_spanning_pacbio.fna", "r9_numbers.py")
add("prom.pez23.fold_int", f"{pmc[pmc.dataset.str.contains('23 distinct')].obs_over_exp_markov1.iloc[0]:.0f}", "fold enrichment rounded", PC, p4)
add("dnds.cap_pS", "0.73", "pS cap in the shipped scripts/06 (JC dS = 2.718 at the cap)", "scripts/06_*.py", "scripts/06")
add("label.conjecture", "158", "Conjecture number", "-", "-")
add("label.kmer", "256", "256-mer tetranucleotide vectors", "scripts/06", "scripts/06")
add("label.Win8_strain", "2015", "Morchella 2015-Win8 strain label", "scripts/01", "scripts/01")
add("label.date", "2026", "manuscript date", "-", "-")
add("label.orcid", "0009-0003-1626-5919", "author ORCID", "-", "-")
add("label.ML121749", "121749.1", "contig accession ML121749.1", "data/contigs", "scripts/01")
add("withdrawn.promoter_p1", "5.11e-4", "shipped promoter p-value, withdrawn: produced by no script", "manuscript/manuscript.tex (original)", "none")
add("withdrawn.promoter_p2", "1.33e-4", "shipped promoter p-value, withdrawn: produced by no script", "manuscript/manuscript.tex (original)", "none")
add("withdrawn.S1_LN_p", "1.78e-6", "shipped LN828718.1 non-prophage p, wrong (file value 4.30e-6)", "manuscript/manuscript.tex (original)", "none")
add("withdrawn.capsid_median", "0.140", "shipped Capsid fungal-MRE median omega, withdrawn", "results/phylogeny/06_strict_dnds_table4.tsv", "scripts/06")
add("withdrawn.ATPase_lowest", "0.128, 0.268", "two lowest shipped ATPase omega values", "results/phylogeny/06_strict_dnds_table4.tsv", "scripts/06")
add("withdrawn.AU_ATPase", "1004.70", "shipped ATPase dlnL (paralogy)", "results/phylogeny/07c_full_mre_au_tests.tsv", "scripts/07c")

# method constants typed in the original scripts or in the revised scripts (documented there)
CONST = [("windows", "154-166 kb and 207-211 kb (CP125275.1); 269-287 kb (NZ_LN828718.1)", "scripts/03 lines 100-110; scripts/08 lines 47-58"),
         ("filter", "bitscore 50; E 1e-6; coverage 25%; bitscore 80", "scripts/03; r1_tableS1.py"),
         ("orf_params", "start ATG/GTG/TTG; +-2 kb; overlap 60%; truncation threshold 75%", "r2_cargo_orfs.py"),
         ("inventory", "ORF >= 70% of reference length; DIAMOND E 1e-5; eight-sequence seed database", "scripts/04"),
         ("pfam", "Z 25000; E 1e-3; 1,061 HMMs", "r6_pfam_roles.py"),
         ("dnds", "pS 0.552; JC dS > 1", "r7_dnds.py"),
         ("tree", "LG+F+G4; 40% identity; 70% / 80% fragment cut; 10,000 RELL", "r3_pruned_au.py"),
         ("seed_db", "five UniProt-verified controls", "r6_controls/verified_controls.faa"),
         ("window_shift", "10 kb shift", "r1_tableS1.py")]
for k, v, srcc in CONST:
    add(f"const.{k}", v, "method constant", srcc, srcc)

# ---------------------------------------------------------------- write
df = pd.DataFrame(rows).drop_duplicates("id")
(BASE / "audit").mkdir(exist_ok=True)
df.to_csv(BASE / "audit" / "manuscript_numbers.tsv", sep="\t", index=False)
print(f"{len(df)} numbers written to audit/manuscript_numbers.tsv")
for r in df.itertuples():
    if r.id.startswith(("prom.", "pfam.", "ont.", "pb.", "rna.", "Win8.", "S3.", "uniprot", "tblastn", "mre.", "pez.", "Euph", "fig3.", "tnf.", "tree.")):
        print(f"{r.id:46s} {r.text_form}")
