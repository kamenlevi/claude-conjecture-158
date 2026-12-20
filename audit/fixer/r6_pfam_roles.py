#!/usr/bin/env python3
"""R6 (fixer): do the Portal / Scaffold / Capsid / "ATPase" sequences look like what they are called, by Pfam?

Query sequences: every fungal head-gene ORF in results/head_genes/04_fungal_head_gene_inventory.tsv (INTACT or not),
the Gyromitra/Terfezia seeds, the MRE/Moeniiplasma members of the Portal/Capsid/ATPase panels, and - for context - every
CDS of Moeniiplasma inside the declared island windows (CP125275.1 154-166 kb and 207-211 kb; LN828718.1 269-287 kb).

Profile panel (downloaded from the InterPro API, see pfam/fetch_hmms.sh; only accessions were sent, no sequences):
  * all 939 Pfam 39.0 members of clan CL0023 (P-loop NTPases)  -> the competing 'generic P-loop' hypothesis
  * 121 phage head families (portal, capsid, scaffold, terminase/packaging, connector ...) found by InterPro name search
This is NOT a scan of the whole of Pfam-A; sequences with their best hit elsewhere will show as 'no hit in panel'.
hmmscan is run with -Z 25000 (approximate size of Pfam-A) so E-values are comparable to a full-database scan.

Run:  nice -n 15 python3 -I audit/fixer/r6_pfam_roles.py
Outputs: audit/fixer/pfam_roles.tsv (best hits per sequence), pfam_roles_all_hits.tsv, pfam_roles_summary.tsv,
         pfam_island_cds.tsv
"""
import gzip, json, re, subprocess
from pathlib import Path
import numpy as np, pandas as pd
from Bio import SeqIO

BASE = Path(__file__).resolve().parents[2]
FIX = Path(__file__).resolve().parent
PF = FIX / "pfam"; TMP = FIX / "tmp"; TMP.mkdir(exist_ok=True)
RES = BASE / "results"

# ---------------------------------------------------------------- panel -------------------------------------------
acc = json.load(open(PF / "panel_accessions.json"))        # acc -> [group, name]
hmm_dir = PF / "hmms"
panel_hmm = TMP / "pfam_panel.hmm"
have = sorted(p.name[:-7] for p in hmm_dir.glob("PF*.hmm.gz"))
with open(panel_hmm, "wb") as out:
    for a in have:
        out.write(gzip.open(hmm_dir / f"{a}.hmm.gz", "rb").read())
missing = sorted(set(acc) - set(have))
subprocess.run(["hmmpress", "-f", str(panel_hmm)], check=True, capture_output=True)

TERM_ATPASE = {"PF03237", "PF03354", "PF04466", "PF05876", "PF05894", "PF06056", "PF11053",   # terminase-large / Gp16 / gpP-like ATPase families
               "PF20454", "PF20441", "PF17288", "PF17289", "PF22530"}                         # + terminase nuclease / RNase H-like domains (same protein)
PORTAL_RE = re.compile(r"portal|connector", re.I)
CAPSID_RE = re.compile(r"capsid|major head|head subunit|prohead", re.I)
SCAFF_RE = re.compile(r"scaffold", re.I)


def category(a):
    grp, name = acc[a]
    if a in TERM_ATPASE: return "terminase_or_packaging_ATPase"
    if grp == "phage_head":
        if PORTAL_RE.search(name): return "phage_portal_or_connector"
        if SCAFF_RE.search(name): return "phage_scaffold"
        if CAPSID_RE.search(name): return "phage_capsid"
        return "phage_other_head_tail"
    return "generic_P-loop_NTPase(CL0023)" if grp == "CL0023_Ploop" else "anchor_" + name


# ---------------------------------------------------------------- queries ------------------------------------------
orfs = {r.id: str(r.seq).rstrip("*") for r in SeqIO.parse(RES / "head_genes/all_fungal_candidate_orfs.faa", "fasta")}
inv = pd.read_csv(RES / "head_genes/04_fungal_head_gene_inventory.tsv", sep="\t")
q = {}        # id -> (role, group, seq)
for r in inv.itertuples():
    if r.oid in orfs:
        q[f"FUNGAL|{r.species}|{r.role}|{r.status}|{r.contig}"] = (r.role, "fungal_" + ("Win8_nonortholog" if "Win8" in r.species else r.status), orfs[r.oid])
for r in SeqIO.parse(RES / "head_genes/head_gene_seeds.faa", "fasta"):
    role, sp = r.id.split("|"); q[f"SEED|{sp}|{role}"] = (role, "seed", str(r.seq).rstrip("*"))
for role in ["Portal", "Capsid", "ATPase"]:
    for r in SeqIO.parse(RES / f"phylogeny/{role}_mre_full.faa", "fasta"):
        if r.id.startswith("MRE_"): q[f"PANEL|{r.id}|{role}"] = (role, "MRE_panel_member", str(r.seq).rstrip("*"))
# positive controls. (a) VERIFIED: UniProt entries whose names were read back from UniProt (r6_controls/verified_controls.faa);
# (b) the shipped data/moeniiplasma/phi29_outgroups.faa, whose accessions were NOT verified (P07530, labelled phi29 capsid gp8,
#     is chicken beta-crystallin B1 in UniProt), so (b) cannot count as a control.
for r in SeqIO.parse(FIX / "r6_controls/verified_controls.faa", "fasta"):
    _, nm, role, ac = r.id.split("|"); q[f"VERIFIED_CONTROL|{nm}|{ac}"] = (role, "positive_control_verified", str(r.seq).rstrip("*"))
for r in SeqIO.parse(BASE / "data/moeniiplasma/phi29_outgroups.faa", "fasta"):
    role = r.id.split("|")[0]; q[f"CONTROL|{r.id.split('|')[1]}|{role}"] = (role, "positive_control_phi29_family", str(r.seq).rstrip("*"))
# Moeniiplasma island CDS
win = {"CP125275": ("Moeniiplasma_CP125275_CP125275.1.gb", [(154000, 166000), (207000, 211000)]),
       "LN828718": ("Moeniiplasma_LN828718_NZ_LN828718.1.gb", [(269000, 287000)])}
for tag, (gb, wins) in win.items():
    for rec in SeqIO.parse(str(BASE / "data/moeniiplasma" / gb), "genbank"):
        for f in rec.features:
            if f.type != "CDS" or "translation" not in f.qualifiers: continue
            s = int(f.location.start)
            if any(a <= s <= b for a, b in wins):
                lt = f.qualifiers.get("locus_tag", [""])[0]
                q[f"ISLAND|{tag}|{lt}|{s}|{f.qualifiers.get('product', ['hypothetical'])[0]}"] = ("island_context", "Moeniiplasma_island_CDS", f.qualifiers["translation"][0].rstrip("*"))
qfa = TMP / "r6_queries.faa"
with open(qfa, "w") as fh:
    for k, (role, grp, sq) in q.items(): fh.write(f">{k.replace(' ', '_')}\n{sq}\n")

# ---------------------------------------------------------------- hmmscan ------------------------------------------
tbl = TMP / "r6_domtbl.txt"
subprocess.run(["hmmscan", "--cpu", "2", "-Z", "25000", "-E", "10", "--domtblout", str(tbl), "-o", "/dev/null", str(panel_hmm), str(qfa)], check=True)
rows = []
for line in open(tbl):
    if line.startswith("#"): continue
    f = line.split(None, 22)
    a = f[1].split(".")[0]
    rows.append(dict(query=f[3], qlen=int(f[5]), pfam=a, pfam_name=f[0], category=category(a), seq_evalue=float(f[6]), seq_score=float(f[7]),
                     dom_cevalue=float(f[11]), dom_score=float(f[13]), hmm_from=int(f[15]), hmm_to=int(f[16]), hmm_len=int(f[2]),
                     ali_from=int(f[17]), ali_to=int(f[18])))
hits = pd.DataFrame(rows)
hits["significant"] = hits.seq_evalue <= 1e-3      # report threshold of the main table; sub-threshold scores (E<=10) are kept for comparison
hits.to_csv(FIX / "pfam_roles_all_hits.tsv", sep="\t", index=False)

# per-sequence best hit by sequence score, and best per category
meta = pd.DataFrame([{"query": k.replace(" ", "_"), "role": v[0], "group": v[1], "len_aa": len(v[2])} for k, v in q.items()])
best = hits[hits.significant].sort_values("seq_score", ascending=False).groupby("query").first().reset_index()
bycat = hits.groupby(["query", "category"]).seq_score.max().unstack().fillna(0.0)
cat_cols = [c for c in ["terminase_or_packaging_ATPase", "generic_P-loop_NTPase(CL0023)", "phage_portal_or_connector", "phage_capsid", "phage_scaffold", "phage_other_head_tail"] if c in bycat.columns]
out = meta.merge(best[["query", "pfam", "pfam_name", "category", "seq_score", "seq_evalue"]], on="query", how="left")
out = out.merge(bycat[cat_cols].add_prefix("best_score_"), left_on="query", right_index=True, how="left").fillna({f"best_score_{c}": 0.0 for c in cat_cols})
out["category"] = out["category"].fillna("no significant hit in panel (E<=1e-3)")
out.to_csv(FIX / "pfam_roles.tsv", sep="\t", index=False)
out[out["group"] == "Moeniiplasma_island_CDS"].to_csv(FIX / "pfam_island_cds.tsv", sep="\t", index=False)

pd.set_option("display.width", 260, "display.max_colwidth", 70, "display.max_rows", 400)
non_island = out[out["group"] != "Moeniiplasma_island_CDS"]
print(f"panel: {len(have)} HMMs loaded of {len(acc)} requested; missing {len(missing)}: {missing[:20]}")
print(f"queries: {len(out)} ({len(non_island)} head-gene related + {len(out) - len(non_island)} island CDS)\n")
summ = []
for role in ["Portal", "Scaffold", "Capsid", "ATPase"]:
    sub = non_island[(non_island.role == role) & (~non_island.group.isin(["fungal_Win8_nonortholog", "positive_control_phi29_family", "positive_control_verified"]))]
    summ.append({"role": role, "n_sequences": len(sub),
                 **{c: int((sub.category == c).sum()) for c in sorted(set(out.category))}})
summ = pd.DataFrame(summ).fillna(0); summ.to_csv(FIX / "pfam_roles_summary.tsv", sep="\t", index=False)
print("best-hit category per role (Win8 excluded):"); print(summ.T.to_string()); print()
cols = ["query", "len_aa", "group", "pfam", "pfam_name", "category", "seq_score", "seq_evalue"] + [f"best_score_{c}" for c in cat_cols]
ctrl = non_island[non_island.group.isin(["positive_control_verified", "positive_control_phi29_family"])]
print("=== POSITIVE CONTROLS (verified UniProt phage proteins, then the shipped unverified outgroup file) ==="); print(ctrl[cols].to_string(index=False, float_format=lambda x: f"{x:.3g}")); print()
for role in ["Portal", "Scaffold", "Capsid", "ATPase"]:
    print(f"=== {role} ==="); print(non_island[(non_island.role == role) & (~non_island.group.isin(["positive_control_phi29_family", "positive_control_verified"]))][cols].to_string(index=False, float_format=lambda x: f"{x:.3g}")); print()
print("=== island CDS best hits (bs>=25 or any phage-head category) ===")
isl = out[out.group == "Moeniiplasma_island_CDS"]
print(isl[["query", "len_aa", "pfam", "pfam_name", "category", "seq_score", "seq_evalue"]].to_string(index=False, float_format=lambda x: f"{x:.3g}"))
