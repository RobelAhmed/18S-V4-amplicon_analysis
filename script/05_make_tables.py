"""Step 05: ASV tables with taxonomy, subset ID lists and microeukaryote summaries.
Usage: python 05_make_tables.py <analysis_dir> <sample> <host_genus>   (qiime2 env python: needs biom)

Subsets (same rules as the SRR39460041 run):
  host       = PR2 genus <host_genus> (e.g. Apis), or SILVA Mammalia
  unassigned = no PR2 hit (>= 90% identity, >= 80% coverage)
  nohost     = not host and not unassigned
  microeuk   = nohost, and not SILVA Embryophyta/Arthropoda/Annelida/Nematozoa/Mollusca/Vertebrata
  fungi      = microeuk and PR2 subdivision Fungi   (PICRUSt2 input)
"""
import os
import sys
import pandas as pd
import biom

an, S, HOST = sys.argv[1], sys.argv[2], sys.argv[3]
os.chdir(an)
RANKS = ["Domain", "Supergroup", "Division", "Subdivision", "Class", "Order", "Family", "Genus", "Species"]

tab = biom.load_table("exported/table/feature-table.biom").to_dataframe(dense=True)
tab.columns = [S]
seqs, _id = {}, None
for line in open("exported/seqs/dna-sequences.fasta"):
    line = line.strip()
    if line.startswith(">"):
        _id = line[1:].split()[0]
        seqs[_id] = ""
    elif line:
        seqs[_id] += line
pr2 = pd.read_csv("exported/tax-pr2/taxonomy.tsv", sep="\t", index_col=0)
silva = pd.read_csv("exported/tax-silva/taxonomy.tsv", sep="\t", index_col=0)


def split_pr2(t):
    """'d__Eukaryota;sgr__TSAR;...' -> list of 9 rank names (None where unresolved)."""
    if t == "Unassigned":
        return ["Unassigned"] + [None] * 8
    parts = [p.split("__", 1)[1] if "__" in p else p for p in t.split(";")]
    parts = [p if p else None for p in parts]
    return (parts + [None] * 9)[:9]


ranks = pd.DataFrame([split_pr2(t) for t in pr2.loc[tab.index, "Taxon"]], index=tab.index, columns=RANKS)
pr2_t = pr2.loc[tab.index, "Taxon"]
sil_t = silva.loc[tab.index, "Taxon"]

host = ranks["Genus"].eq(HOST) | sil_t.str.contains("Mammalia")
nonmicro_silva = sil_t.str.contains("Embryophyta|Arthropoda|Annelida|Nematozoa|Mollusca|Vertebrata")
unassigned = ranks["Domain"].eq("Unassigned")
nohost = ~host & ~unassigned
micro = ~(host | nonmicro_silva | unassigned)
fungi = micro & ranks["Subdivision"].eq("Fungi")

# Main table: one column per PR2 rank
out = tab.copy()
out["rel_abund_pct"] = (out[S] / out[S].sum() * 100).round(3)
out = out.join(ranks)
out["PR2_consensus"] = pr2.loc[tab.index, "Consensus"]
out["in_microeuk_subset"] = micro
out["sequence"] = [seqs[i] for i in tab.index]
out = out.sort_values(S, ascending=False)
out.index.name = "ASV_ID"
os.makedirs("results", exist_ok=True)
out.to_csv("results/ASV_table_PR2.tsv", sep="\t")

# PR2 and SILVA side by side
wt = pd.DataFrame({"reads": tab[S], "rel_abund_pct": out["rel_abund_pct"], "in_microeuk_subset": micro,
                   "PR2_taxonomy": pr2_t, "PR2_consensus": pr2.loc[tab.index, "Consensus"],
                   "SILVA_taxonomy": sil_t, "SILVA_confidence": silva.loc[tab.index, "Confidence"],
                   "sequence": [seqs[i] for i in tab.index]}).sort_values("reads", ascending=False)
wt.index.name = "ASV_ID"
wt.to_csv("results/ASV_table_with_taxonomy.tsv", sep="\t")

with open("results/ASV_sequences.fasta", "w") as f:
    for i in out.index:
        f.write(f">{i}\n{seqs[i]}\n")

# Feature-ID lists for QIIME filtering (step 06) and PICRUSt2 (step 08)
for name, mask in [("nohost", nohost), ("microeuk", micro), ("fungi", fungi)]:
    pd.Series(tab.index[mask], name="feature-id").to_csv(f"ids_{name}.tsv", sep="\t", index=False)

# Microeukaryote summaries by division / class / genus
m = out[out.in_microeuk_subset]
for rank in ["Division", "Class", "Genus"]:
    s = m.groupby(m[rank].fillna("Unresolved"))[S].sum().sort_values(ascending=False)
    pd.DataFrame({"taxon": s.index, "reads": s.values, "pct_of_microeuk": (s / s.sum() * 100).round(2).values}) \
        .to_csv(f"results/microeuk_PR2_{rank.lower()}.tsv", sep="\t", index=False)

# DADA2 read tracking
pd.read_csv("exported/stats/stats.tsv", sep="\t", comment="#").to_csv("results/dada2_stats.tsv", sep="\t", index=False)

n = lambda mask: f"{int(mask.sum())} ASVs, {int(tab[S][mask].sum())} reads"
print(f"all: {len(tab)} ASVs, {int(tab[S].sum())} reads")
print(f"host ({HOST} + Mammalia): {n(host)}")
print(f"PR2 unassigned: {n(unassigned)}")
print(f"host-removed (also unassigned removed): {n(nohost)}")
print(f"microeukaryotes: {n(micro)}")
print(f"fungi: {n(fungi)}")
