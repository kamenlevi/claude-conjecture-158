#!/usr/bin/env python3
"""R7 (fixer): Nei-Gojobori dN/dS under Genetic Code 4 WITHOUT the Jukes-Cantor cap, with pN, pS and saturation flags.

The site-counting / path-averaging code is copied unchanged from scripts/06 (strict_dnds_and_clean_tnf), which the review
found correct; the only change is that the cap min(p, 0.73) is removed.  A 'regression' check reproduces the shipped
06_strict_dnds_table4.tsv (dN, dS, dN_dS to 4 decimals) from the capped formula before the uncapped columns are written.
codeml/yn00 (PAML) is not installed on this machine, so no codon-model (M0) estimate is given: pairwise omega is reported
only as a descriptive statistic and marked saturated when dS >= 1 (pS >= 0.5525) or undefined (pS >= 0.75).
Run:  nice -n 15 python3 -I audit/fixer/r7_dnds.py
Outputs: audit/fixer/TableS2b_revised.tsv, audit/fixer/TableS2b_summary.tsv
"""
import itertools
from pathlib import Path
import numpy as np, pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq

BASE = Path(__file__).resolve().parents[2]
FIX = Path(__file__).resolve().parent
PHY = BASE / "results" / "phylogeny"
bases = "ACGT"


def trans4(cod):
    if len(cod) != 3 or any(b not in "ACGT" for b in cod): return None
    return str(Seq(cod).translate(table=4))


sense_sites = {}
for c in ["".join(x) for x in itertools.product(bases, repeat=3)]:
    aa0 = trans4(c)
    if aa0 == "*": continue
    s_cnt = n_cnt = 0.0
    for pos in range(3):
        syn = nonsyn = valid = 0
        for b in bases:
            if b == c[pos]: continue
            aa2 = trans4(c[:pos] + b + c[pos + 1:])
            if aa2 == "*": continue
            valid += 1
            if aa2 == aa0: syn += 1
            else: nonsyn += 1
        if valid > 0:
            s_cnt += syn / valid; n_cnt += nonsyn / valid
    sense_sites[c] = (s_cnt, n_cnt)

jc = lambda p: -0.75 * np.log(1.0 - 4.0 * p / 3.0)          # Jukes-Cantor distance, undefined for p >= 0.75
PS_SAT = 0.75 * (1 - np.exp(-4.0 / 3.0))                      # pS at which JC dS = 1.0  (0.5525)

# ATPase families from R3 (same-family pairs are orthologous candidates; cross-family pairs are paralogs)
fam = pd.read_csv(FIX / "r3_families.tsv", sep="\t"); fam = fam[fam.variant == "main"]
member_fam = {}
for r in fam.itertuples():
    for m in r.members.split(";"): member_fam[(r.role, m.replace("FUNGAL_", "").replace("MRE_", ""))] = r.family


def family_of(role, name):
    n = name.replace("FUNGAL_", "")
    if role == "ATPase" and n.startswith("MOEN_Moeniiplasma_LN828718_DHMRE_RS01765"): return "ATPase_fam1"   # = MRE_NUCC_LN828718_1_275332
    if role == "Portal" and n.startswith("MOEN_Moeniiplasma_CP125275_mread185_00019"): return "Portal_fam1"   # = ...CP125275_1_164055
    if role == "Capsid" and n.startswith("MOEN_Moeniiplasma_CP125275_mread185_00019"): return "Capsid_fam1"   # = ...CP125275_1_162092
    return member_fam.get((role, n), "dropped_or_unassigned")


rows = []
for role in ["Portal", "Capsid", "ATPase"]:
    recs = {r.id: str(r.seq).upper() for r in SeqIO.parse(PHY / f"{role}_strict_cds.fna", "fasta")}
    aln_aa = {r.id: str(r.seq) for r in SeqIO.parse(PHY / f"{role}_strict_cds.aln.faa", "fasta")}
    caln = {}
    for k, aas in aln_aa.items():
        nt, ci, cl = recs[k], 0, []
        for ch in aas:
            if ch == "-": cl.append("---")
            else: cl.append(nt[ci * 3:ci * 3 + 3] if ci * 3 + 3 <= len(nt) else "---"); ci += 1
        caln[k] = cl
    keys = sorted(caln)
    for i in range(len(keys)):
        for j in range(i + 1, len(keys)):
            k1, k2 = keys[i], keys[j]
            S_tot = N_tot = Sd = Nd = 0.0; n_cod = tga_w = tot_w = 0
            for c1, c2 in zip(caln[k1], caln[k2]):
                if c1 not in sense_sites or c2 not in sense_sites: continue
                n_cod += 1
                S_tot += 0.5 * (sense_sites[c1][0] + sense_sites[c2][0]); N_tot += 0.5 * (sense_sites[c1][1] + sense_sites[c2][1])
                a1, a2 = trans4(c1), trans4(c2)
                if a1 == "W" and a2 == "W":
                    tot_w += 1
                    if c1 == "TGA" or c2 == "TGA": tga_w += 1
                if c1 == c2: continue
                diffs = [p for p in range(3) if c1[p] != c2[p]]
                if len(diffs) == 1:
                    if a1 == a2: Sd += 1.0
                    else: Nd += 1.0
                else:
                    p_sd = p_nd = 0.0; vp = 0
                    for path in itertools.permutations(diffs):
                        cur = c1; ok = True; s_t = n_t = 0.0
                        for idx in path:
                            nxt = cur[:idx] + c2[idx] + cur[idx + 1:]
                            if trans4(nxt) == "*": ok = False; break
                            if trans4(nxt) == trans4(cur): s_t += 1.0
                            else: n_t += 1.0
                            cur = nxt
                        if ok: p_sd += s_t; p_nd += n_t; vp += 1
                    if vp > 0: Sd += p_sd / vp; Nd += p_nd / vp
            if n_cod < 80 or S_tot == 0 or N_tot == 0: continue
            pS, pN = Sd / S_tot, Nd / N_tot
            # shipped (capped) values, for the regression check
            dS_c = -0.75 * np.log(1.0 - 4.0 * min(pS, 0.73) / 3.0); dN_c = -0.75 * np.log(1.0 - 4.0 * min(pN, 0.73) / 3.0)
            om_c = dN_c / dS_c if dS_c > 0.005 else np.nan
            dS_u = jc(pS) if pS < 0.75 else np.nan; dN_u = jc(pN) if pN < 0.75 else np.nan
            om_u = dN_u / dS_u if (dS_u == dS_u and dN_u == dN_u and dS_u > 0.005) else np.nan
            pt = "Fungal-Fungal" if (k1.startswith("FUNGAL") and k2.startswith("FUNGAL")) else ("Moen-Moen" if (k1.startswith("MOEN") and k2.startswith("MOEN")) else "Fungal-Moen")
            f1, f2 = family_of(role, k1), family_of(role, k2)
            rows.append({"role": role, "seq1": k1, "seq2": k2, "pair_type": pt, "n_codons": n_cod,
                         "pN": pN, "pS": pS, "pN_over_pS": pN / pS if pS > 0 else np.nan,
                         "dN_uncapped": dN_u, "dS_uncapped": dS_u, "dN_dS_uncapped": om_u,
                         "dS_saturated": bool(pS >= PS_SAT), "pS_at_or_above_cap_0.73": bool(pS >= 0.73),
                         "shipped_dN": round(dN_c, 4), "shipped_dS": round(dS_c, 4), "shipped_dN_dS": round(om_c, 4),
                         "tga_at_W": tga_w, "tot_W": tot_w, "family1": f1, "family2": f2,
                         "same_orthology_family": bool(f1 == f2 and f1 != "dropped_or_unassigned")})
d = pd.DataFrame(rows)

# regression against the shipped table
old = pd.read_csv(PHY / "06_strict_dnds_table4.tsv", sep="\t")
m = old.merge(d, on=["role", "seq1", "seq2"], suffixes=("_old", ""))
ok = len(m) == len(old) and all(np.allclose(m[a], m["shipped_" + a], atol=1.5e-4, equal_nan=True) for a in ["dN", "dS", "dN_dS"])
print(f"REGRESSION: {len(m)}/{len(old)} pairs matched; capped dN, dS, dN_dS reproduce shipped Table S2b -> {ok}")
d.to_csv(FIX / "TableS2b_revised.tsv", sep="\t", index=False)

# summaries
summ = []
for (role, pt), g in d.groupby(["role", "pair_type"]):
    ex = g[~g.dS_saturated]
    summ.append({"role": role, "pair_type": pt, "n_pairs": len(g), "n_dS_saturated": int(g.dS_saturated.sum()), "n_pS_at_cap": int(g["pS_at_or_above_cap_0.73"].sum()),
                 "n_unsaturated": len(ex), "median_pN": g.pN.median(), "median_pS": g.pS.median(), "median_pN_over_pS": g.pN_over_pS.median(),
                 "min_shipped_omega": g.shipped_dN_dS.min(), "median_shipped_omega": g.shipped_dN_dS.median(), "max_shipped_omega": g.shipped_dN_dS.max(),
                 "median_omega_uncapped_defined": g.dN_dS_uncapped.median(), "median_omega_unsaturated_pairs": ex.dN_dS_uncapped.median() if len(ex) else np.nan})
for role, g in d.groupby("role"):
    ex = g[~g.dS_saturated]
    summ.append({"role": role, "pair_type": "ALL", "n_pairs": len(g), "n_dS_saturated": int(g.dS_saturated.sum()), "n_pS_at_cap": int(g["pS_at_or_above_cap_0.73"].sum()),
                 "n_unsaturated": len(ex), "median_pN": g.pN.median(), "median_pS": g.pS.median(), "median_pN_over_pS": g.pN_over_pS.median(),
                 "min_shipped_omega": g.shipped_dN_dS.min(), "median_shipped_omega": g.shipped_dN_dS.median(), "max_shipped_omega": g.shipped_dN_dS.max(),
                 "median_omega_uncapped_defined": g.dN_dS_uncapped.median(), "median_omega_unsaturated_pairs": ex.dN_dS_uncapped.median() if len(ex) else np.nan})
summ = pd.DataFrame(summ); summ.to_csv(FIX / "TableS2b_summary.tsv", sep="\t", index=False)
pd.set_option("display.width", 280, "display.max_columns", 40, "display.max_colwidth", 44)
print(f"JC dS=1 corresponds to pS = {PS_SAT:.4f}\n")
print(summ.to_string(index=False, float_format=lambda x: f"{x:.3f}"))
print("\nunsaturated pairs (dS<1):")
print(d[~d.dS_saturated][["role", "seq1", "seq2", "pair_type", "n_codons", "pN", "pS", "dN_uncapped", "dS_uncapped", "dN_dS_uncapped"]].to_string(index=False, float_format=lambda x: f"{x:.3f}"))
print("\nCapsid fungal-MRE pairs (shipped median 0.140):")
print(d[(d.role == "Capsid") & (d.pair_type == "Fungal-Moen")][["seq1", "pN", "pS", "pS_at_or_above_cap_0.73", "dN_uncapped", "dS_uncapped", "shipped_dS", "shipped_dN_dS"]].to_string(index=False, float_format=lambda x: f"{x:.4f}"))
print("\nATPase: omega by same-family flag")
print(d[d.role == "ATPase"].groupby("same_orthology_family").agg(n=("pN", "size"), med_pN=("pN", "median"), med_pS=("pS", "median"), med_shipped_omega=("shipped_dN_dS", "median")).to_string(float_format=lambda x: f"{x:.3f}"))
print("\nATPase shipped omegas sorted:", sorted(d[d.role == 'ATPase'].shipped_dN_dS.round(3).tolist()))
