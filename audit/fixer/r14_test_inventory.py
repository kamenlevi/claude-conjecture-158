#!/usr/bin/env python3
"""R14 (fixer): inventory of every hypothesis test whose p-value is tabulated in audit/fixer, by family, and the Bonferroni threshold for each
headline test against (a) its own family and (b) the whole inventory.  No multiple-testing correction is applied anywhere in the analysis;
this script only states how many tests there were, so that a reader can apply one.

Counting rules.  A "tabulated p-value" is one p-value in one of the output TSVs listed below.  Many are repeats of one hypothesis under another
filter, window, model or seed, and some are exact repeats of another entry; the number of distinct values was not counted (so the total is a ceiling, not a count of independent tests).  p_AU values below 1e-4 are
treated as the bound 1e-4 (10,000 RELL replicates cannot resolve them), so a Bonferroni-adjusted value for such a test is an upper bound.
Six p_AU values quoted in the paper from superseded or earlier unscripted runs are not in any TSV and are listed in `quoted_other`.

Run:  python3 -I audit/fixer/r14_test_inventory.py
Output: audit/fixer/r14_test_inventory.tsv, r14_headline_bonferroni.tsv, r14_counts.tsv (stdout in r14_test_inventory.out)
"""
from pathlib import Path
import numpy as np, pandas as pd

FIX = Path(__file__).resolve().parent
rd = lambda n: pd.read_csv(FIX / n, sep="\t")

S1, FS, WS = rd("TableS1_revised.tsv"), rd("TableS1_filter_sensitivity.tsv"), rd("TableS1_window_sensitivity.tsv")
AU, RB = rd("TableS4_revised.tsv"), rd("r11_au_robustness.tsv")
PM, MK = rd("promoter_motif_counts.tsv"), rd("r12_motif_markov.tsv")
TS, LMT, LM = rd("r15_target_split.tsv"), rd("r15_length_matched_by_target.tsv"), rd("r10_length_matched.tsv")

fam = []
def add(key, family, n, pmin, note): fam.append(dict(key=key, family=family, n_tests=int(n), smallest_p=pmin, note=note))
pc = [c for c in S1.columns if c.startswith("fisher_p")]
n_s1 = int(S1[pc].notna().sum().sum())
n_fs = int(FS[["fisher_p_vs_core", "fisher_p_vs_nonprophage"]].notna().sum().sum())
n_ws = int(WS[["fisher_p_vs_core", "fisher_p_vs_nonprophage"]].notna().sum().sum())
add("fisher_main", "Fisher, census main table (2 chromosomes x 2 comparisons x 2 filters)", n_s1, float(S1[pc].min().min()), "TableS1_revised.tsv")
add("fisher_wf", "Fisher, census window-free (non-core vs core; 2 chromosomes x 2 filters)", 4, 2.90e-4, "r15_target_split.tsv rows 'all targets'")
add("fisher_filter", "Fisher, census filter sensitivity (5 filters x 2 chromosomes x 2 comparisons)", n_fs, float(FS[["fisher_p_vs_core", "fisher_p_vs_nonprophage"]].min().min()), "TableS1_filter_sensitivity.tsv")
add("fisher_window", "Fisher, census window perturbation (12 window variants x 2 comparisons)", n_ws, float(WS[["fisher_p_vs_core", "fisher_p_vs_nonprophage"]].min().min()), "TableS1_window_sensitivity.tsv")
add("fisher_tga", "Fisher, TGA fraction of cargo ORFs vs head-gene ORFs", 1, 0.011, "r2_cargo_orfs.py")
add("fisher_target", "Fisher, window-free census by target class (2 chromosomes x 3 classes x 2 filters)", len(TS), float(TS.fisher_p_noncore_vs_core.min()), "r15_target_split.tsv")
add("lm", "Length-matched Poisson null for core CDS (r10: 3 scopes x 2 references x 2 filters; r15: 2 chromosomes x 3 target classes)", len(LM) + len(LMT), float(min(LM.p_zero_core_hits.min(), LMT.p_zero_core_hits.min())), "r10_length_matched.tsv, r15_length_matched_by_target.tsv")
add("au_main", "AU/KH/SH on pruned panels (3 testable families x 3 tests)", 9, float(AU.p_AU.min()), "TableS4_revised.tsv (superseded unpruned tests not counted)")
add("au_rob", "AU/KH/SH robustness reruns (27 runs x 3 tests)", 3 * len(RB), float(RB.p_AU.min()), "r11_au_robustness.tsv")
add("motif1", "Poisson tails, motif counts, first-order null (11 datasets x 2 tails)", 2 * len(PM), float(PM.poisson_p_ge_obs_markov1.min()), "promoter_motif_counts.tsv")
add("motif135", "Poisson tails, motif counts, orders 1/3/5 (7 datasets x 3 orders x 2 tails)", 2 * len(MK), float(MK.poisson_p_ge.min()), "r12_motif_markov.tsv")
add("mw", "Mann-Whitney, Nanopore read lengths (circle vs mt, circle vs nuclear, mt vs nuclear)", 3, 1.45e-31, "r5_fig3.py, r9_numbers.py")
F = pd.DataFrame(fam); N = int(F.n_tests.sum())
quoted_other = 6                            # superseded Portal/Capsid/ATPase p_AU (3) and earlier runs: Portal 1.8e-3, Capsid 0.0668, ATPase 1.0
F.loc[len(F)] = dict(key="total", family="TOTAL tabulated p-values", n_tests=N, smallest_p=float(F.smallest_p.min()), note=f"many entries repeat one hypothesis under another filter, window, model or seed, and some repeat another entry exactly (the number of distinct values was not counted); {quoted_other} further p_AU values quoted from superseded or earlier runs are not in any table")
F.to_csv(FIX / "r14_test_inventory.tsv", sep="\t", index=False)
cnt = dict(total=N, quoted_other=quoted_other,
           fisher=int(F[F.key.str.startswith("fisher")].n_tests.sum()), lm=int(F[F.key == "lm"].n_tests.iloc[0]),
           au=int(F[F.key.str.startswith("au_")].n_tests.sum()), motif=int(F[F.key.str.startswith("motif")].n_tests.sum()), mw=3, bonf_all=0.05 / N)
pd.DataFrame([cnt]).to_csv(FIX / "r14_counts.tsv", sep="\t", index=False)

# headline tests: own family (number of tests in the family) and the whole inventory; p_AU below 1e-4 enters as the bound 1e-4
head = [
    ("Census, windows vs core, CP125275.1 (descriptive: windows drawn around the hits)", 3.73e-15, 8, False),
    ("Census, windows vs core, NZ_LN828718.1 (descriptive)", 1.49e-6, 8, False),
    ("Census, window-free, CP125275.1", 2.90e-4, 2, False),
    ("Census, window-free, NZ_LN828718.1", 1.41e-2, 2, False),
    ("Census, window-free, 28 mitogenomes only, CP125275.1", float(TS[(TS.target == "28 mitogenomes") & (TS["filter"] == "published") & TS.genome.str.contains("CP125275")].fisher_p_noncore_vs_core.iloc[0]), 2, False),
    ("Census, window-free, 28 mitogenomes only, NZ_LN828718.1", float(TS[(TS.target == "28 mitogenomes") & (TS["filter"] == "published") & TS.genome.str.contains("LN828718")].fisher_p_noncore_vs_core.iloc[0]), 2, False),
    ("TGA cargo vs head ORFs", 0.011, 1, False),
    ("AU Portal (pruned)", 8.8e-4, 3, False),
    ("AU Capsid (pruned, 70% cut), p_AU < 1e-4 taken as 1e-4", 1e-4, 3, True),
    ("AU Capsid (pruned, 80% cut)", 1.3e-4, 3, False),
]
H = []
for name, p, nf, bound in head:
    H.append(dict(test=name, p=p, is_upper_bound=bound, n_in_family=nf, bonferroni_p_family=min(1.0, p * nf), bonferroni_p_all=min(1.0, p * N),
                  passes_005_family=p * nf < 0.05, passes_005_all=p * N < 0.05))
H = pd.DataFrame(H); H.to_csv(FIX / "r14_headline_bonferroni.tsv", sep="\t", index=False)
pd.set_option("display.width", 250, "display.max_colwidth", 110)
print(F.drop(columns=["key"]).to_string(index=False, float_format=lambda x: f"{x:.3g}")); print(f"\nTOTAL = {N}; Bonferroni threshold 0.05/N = {0.05 / N:.2e}\n")
print(H.to_string(index=False, float_format=lambda x: f"{x:.3g}"))
