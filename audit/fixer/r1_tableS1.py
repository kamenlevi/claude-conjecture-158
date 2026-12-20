#!/usr/bin/env python3
"""R1 (fixer): Table S1 with both the published (coverage-filtered) and the unfiltered hit definitions,
plus filter-sensitivity, window-perturbation and hit-locus listings.

Supersedes tables/first_analysis/TableS1_*.tsv (moved there, unchanged, by the release step).  Based on audit/a01_recompute_tableS1.py and
audit/a02_window_sensitivity.py, with project-relative paths.

Run (from anywhere):  nice -n 10 python3 -I audit/fixer/r1_tableS1.py
Outputs (audit/fixer/):  TableS1_revised.tsv  TableS1_filter_sensitivity.tsv
                         TableS1_window_sensitivity.tsv  TableS1_hit_loci.tsv
"""
import os, re
from pathlib import Path
import pandas as pd
from scipy import stats
from Bio import SeqIO

BASE = Path(__file__).resolve().parents[2]
OUT = Path(__file__).resolve().parent
RES, MOEN = BASE / "results", BASE / "data" / "moeniiplasma"

core_cell_re = re.compile(
    r"ribosom|tRNA|ligase|synthetase|DNA polymerase|RNA polymerase|gyrase|topoisomerase|"
    r"chaperon|GroEL|DnaK|DnaJ|GrpE|FtsZ|SecA|SecY|SecE|Ffh|RecA|UvrA|UvrB|UvrC|MutS|MutL|"
    r"ATP synthase|glyceraldehyde|enolase|pyruvate|phosphoglycerate|triosephosphate|aldolase|"
    r"elongation factor|translation initiation|sigma factor|thioredoxin|ribosomal", re.I)

GENOMES = [
    ("Moeniiplasma_CP125275_CP125275.1.gb", "Moeniiplasma_CP125275", "Moeniiplasma sp. (CP125275.1)",
     [(154000, 166000), (207000, 211000)]),
    ("Moeniiplasma_LN828718_NZ_LN828718.1.gb", "Moeniiplasma_LN828718",
     "Ca. Moeniiplasma glomeromycotorum (NZ_LN828718.1)", [(269000, 287000)]),
]

hits = pd.read_csv(RES / "02_moeniiplasma_vs_all_mtdna_hits.tsv", sep="\t")
hits["qcov"] = hits["alen"] / hits["qlen"]
hits = hits[~hits["sseqid"].str.startswith("Euphorbia")]   # Euphorbia is analysed separately: the conjecture page says it carries portal and major-head genes, so it is not a negative control


def fisher(a, A, b, B):
    return stats.fisher_exact([[a, A - a], [b, B - b]], alternative="two-sided")[1]


def cds_table(gb):
    rows = []
    for rec in SeqIO.parse(str(MOEN / gb), "genbank"):
        for f in rec.features:
            if f.type != "CDS" or "translation" not in f.qualifiers:
                continue
            rows.append(dict(lt=f.qualifiers.get("locus_tag", [""])[0], s=int(f.location.start), e=int(f.location.end),
                             pr=f.qualifiers.get("product", ["hypothetical"])[0],
                             aa=len(f.qualifiers["translation"][0])))
    return pd.DataFrame(rows).sort_values("s").reset_index(drop=True)


def tags(hf, kind):
    """locus tags that count as hits under filter `kind`."""
    if kind == "published":      # bs>=50 & E<=1e-6 & (cov>=0.25 | bs>=80)   (scripts/08)
        m = (hf.bitscore >= 50) & (hf.evalue <= 1e-6) & ((hf.qcov >= 0.25) | (hf.bitscore >= 80))
    elif kind == "bs50":         # bs>=50 & E<=1e-6, no coverage requirement
        m = (hf.bitscore >= 50) & (hf.evalue <= 1e-6)
    elif kind == "bs50_noE":
        m = hf.bitscore >= 50
    elif kind == "bs40":
        m = hf.bitscore >= 40
    elif kind == "bs80":
        m = hf.bitscore >= 80
    else:
        raise ValueError(kind)
    return set(hf[m]["locus_tag"])


def counts(d, hit_tags, wins):
    inpp = pd.Series([any(w0 <= s <= w1 for w0, w1 in wins) for s in d["s"]])
    hit = d["lt"].isin(hit_tags)
    core = pd.Series([bool(core_cell_re.search(p)) for p in d["pr"]]) & ~inpp
    pp_h, pp_t = int((inpp & hit).sum()), int(inpp.sum())
    co_h, co_t = int((core & hit).sum()), int(core.sum())
    re_h, re_t = int(((~inpp) & hit).sum()), int((~inpp).sum())
    return inpp, core, hit, (pp_h, pp_t, co_h, co_t, re_h, re_t)


main_rows, filt_rows, win_rows, loci_rows = [], [], [], []
for gb, gid, glbl, wins in GENOMES:
    d = cds_table(gb)
    hf = hits[hits["genome"] == gid]
    # ---- main table: published filter vs unfiltered (bs>=50, E<=1e-6) -------------------------------
    inpp, core, hit_pub, c_pub = counts(d, tags(hf, "published"), wins)
    _, _, hit_unf, c_unf = counts(d, tags(hf, "bs50"), wins)
    pp_h, pp_t, co_h, co_t, re_h, re_t = c_pub
    upp_h, upp_t, uco_h, uco_t, ure_h, ure_t = c_unf
    unf_core_loci = ";".join(sorted(set(d[core & hit_unf]["lt"])))
    main_rows.append({
        "genome": glbl, "total_cds": len(d),
        "prophage_hits": pp_h, "prophage_total": pp_t, "prophage_pct": round(100 * pp_h / pp_t, 1),
        "core_housekeeping_hits": co_h, "core_housekeeping_total": co_t, "core_housekeeping_pct": round(100 * co_h / co_t, 1),
        "all_nonprophage_hits": re_h, "all_nonprophage_total": re_t, "all_nonprophage_pct": round(100 * re_h / re_t, 1),
        "fisher_p_vs_core": fisher(pp_h, pp_t, co_h, co_t), "fisher_p_vs_nonprophage": fisher(pp_h, pp_t, re_h, re_t),
        "prophage_hits_unfiltered": upp_h, "core_housekeeping_hits_unfiltered": uco_h,
        "core_housekeeping_pct_unfiltered": round(100 * uco_h / uco_t, 1),
        "all_nonprophage_hits_unfiltered": ure_h,
        "fisher_p_vs_core_unfiltered": fisher(upp_h, upp_t, uco_h, uco_t),
        "fisher_p_vs_nonprophage_unfiltered": fisher(upp_h, upp_t, ure_h, ure_t),
        "core_loci_hit_unfiltered": unf_core_loci,
        "window_definition": ";".join(f"{a}-{b}" for a, b in wins),
    })
    # ---- filter sensitivity ------------------------------------------------------------------------
    for kind in ["published", "bs50", "bs50_noE", "bs40", "bs80"]:
        _, _, _, c = counts(d, tags(hf, kind), wins)
        filt_rows.append({"genome": glbl, "filter": kind, "prophage_hits": c[0], "prophage_total": c[1],
                          "core_hits": c[2], "core_total": c[3], "nonprophage_hits": c[4], "nonprophage_total": c[5],
                          "fisher_p_vs_core": fisher(c[0], c[1], c[2], c[3]),
                          "fisher_p_vs_nonprophage": fisher(c[0], c[1], c[4], c[5])})
    # ---- window perturbation (published filter) ----------------------------------------------------
    if len(wins) == 2:
        variants = {"as published": wins, "only 154-166k": [wins[0]], "only 207-211k": [wins[1]],
                    "widened 150-170k + 203-215k": [(150000, 170000), (203000, 215000)],
                    "narrowed 156-164k + 208-210k": [(156000, 164000), (208000, 210000)],
                    "shifted +10kb": [(164000, 176000), (217000, 221000)],
                    "shifted -10kb": [(144000, 156000), (197000, 201000)]}
    else:
        variants = {"as published": wins, "widened 265-291k": [(265000, 291000)],
                    "narrowed 272-284k": [(272000, 284000)], "shifted +10kb": [(279000, 297000)],
                    "shifted -10kb": [(259000, 277000)]}
    pubtags = tags(hf, "published")
    for name, ws in variants.items():
        _, _, _, c = counts(d, pubtags, ws)
        win_rows.append({"genome": glbl, "window_variant": name, "prophage_hits": c[0], "prophage_total": c[1],
                         "prophage_pct": round(100 * c[0] / max(c[1], 1), 1), "core_hits": c[2], "core_total": c[3],
                         "nonprophage_hits": c[4], "nonprophage_total": c[5],
                         "fisher_p_vs_core": fisher(c[0], c[1], c[2], c[3]) if c[1] and c[3] else float("nan"),
                         "fisher_p_vs_nonprophage": fisher(c[0], c[1], c[4], c[5]) if c[1] and c[5] else float("nan")})
    # ---- every hit locus (published filter) with its annotation -----------------------------------------
    best = hf.sort_values("bitscore", ascending=False).groupby("locus_tag").first()
    for _, r in d[d["lt"].isin(pubtags)].iterrows():
        loci_rows.append({"genome": glbl, "locus_tag": r["lt"], "start": r["s"], "end": r["e"], "aa": r["aa"],
                          "in_declared_window": any(w0 <= r["s"] <= w1 for w0, w1 in wins),
                          "product": r["pr"], "best_bitscore": round(float(best.loc[r["lt"], "bitscore"]), 1)})

main = pd.DataFrame(main_rows)
main.to_csv(OUT / "TableS1_revised.tsv", sep="\t", index=False)
pd.DataFrame(filt_rows).to_csv(OUT / "TableS1_filter_sensitivity.tsv", sep="\t", index=False)
pd.DataFrame(win_rows).to_csv(OUT / "TableS1_window_sensitivity.tsv", sep="\t", index=False)
loci = pd.DataFrame(loci_rows)
loci.to_csv(OUT / "TableS1_hit_loci.tsv", sep="\t", index=False)

# ---- reproduce the shipped Table S1 as a regression check --------------------------------------------
_orig_name = "TableS1_Moeniiplasma_Prophage_vs_Housekeeping_Enrichment.tsv"      # first-analysis table; moved to tables/first_analysis/ by scaffold/release_prep.py
_orig_path = BASE / "tables" / _orig_name
orig = pd.read_csv(_orig_path if _orig_path.exists() else BASE / "tables" / "first_analysis" / _orig_name, sep="\t")
ok = True
for col in orig.columns:
    if col == "genome":
        continue
    a, b = orig[col].values, main[col].values
    same = all(abs(float(x) - float(y)) <= 1e-12 * max(1, abs(float(x))) for x, y in zip(a, b))
    ok &= same
    if not same:
        print(f"MISMATCH vs shipped TableS1 in column {col}: shipped={list(a)} recomputed={list(b)}")
print("REGRESSION: recomputed 'published' columns equal shipped Table S1 ->", ok)

pd.set_option("display.width", 250, "display.max_columns", 40, "display.max_colwidth", 70)
print("\n### TableS1_revised (key columns)")
print(main[["genome", "prophage_hits", "prophage_total", "core_housekeeping_hits", "core_housekeeping_total",
            "fisher_p_vs_core", "all_nonprophage_hits", "all_nonprophage_total", "fisher_p_vs_nonprophage",
            "core_housekeeping_hits_unfiltered", "fisher_p_vs_core_unfiltered",
            "fisher_p_vs_nonprophage_unfiltered", "core_loci_hit_unfiltered"]].to_string(index=False))
print("\n### filter sensitivity"); print(pd.DataFrame(filt_rows).to_string(index=False, float_format=lambda x: f"{x:.3g}"))
print("\n### window sensitivity"); print(pd.DataFrame(win_rows).to_string(index=False, float_format=lambda x: f"{x:.3g}"))
tot_core = int(main["core_housekeeping_total"].sum())
print(f"\nBoundary-free core-housekeeping tally: published filter {int(main['core_housekeeping_hits'].sum())}/{tot_core}; "
      f"unfiltered (bs>=50) {int(main['core_housekeeping_hits_unfiltered'].sum())}/{tot_core}")
print("\n### hit loci outside the declared windows (published filter): annotation census")
out_loci = loci[~loci["in_declared_window"]]
for g, sub in out_loci.groupby("genome"):
    print(g, len(sub), "hits outside window;", int(sub["product"].str.contains("hypothetical", case=False).sum()), "annotated 'hypothetical'")
    print(sub["product"].value_counts().to_string())
print("\n### hit loci inside the declared windows")
print(loci[loci["in_declared_window"]][["genome", "locus_tag", "start", "aa", "product", "best_bitscore"]].to_string(index=False))
