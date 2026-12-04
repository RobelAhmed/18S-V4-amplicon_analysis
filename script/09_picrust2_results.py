"""Step 09: collate PICRUSt2 outputs into picrust2/results/.
Usage: python 09_picrust2_results.py <picrust2_dir> <analysis_dir> <picrust2 default_files dir>
       (picrust2_fungi env python: needs dendropy)
"""
import os
import sys
import pandas as pd
import dendropy

pc, an, pdata = sys.argv[1:4]
os.chdir(pc)
os.makedirs("results", exist_ok=True)

# EC abundances with names (PICRUSt2's add_descriptions.py fails on the "EC:" prefix)
ec = pd.read_csv("EC_metagenome_out/pred_metagenome_unstrat.tsv.gz", sep="\t")
names = pd.read_csv(f"{pdata}/description_mapfiles/ec_level4_info.tsv.gz", sep="\t", header=None, index_col=0)[1]
ec.insert(1, "description", ec["function"].map(lambda f: names.get(f, names.get(f.replace("EC:", ""), ""))))
ec.sort_values(ec.columns[2], ascending=False).to_csv("results/EC_predicted_abundance.tsv.gz", sep="\t", index=False)

pd.read_csv("EC_metagenome_out/pred_metagenome_contrib.tsv.gz", sep="\t") \
    .to_csv("results/EC_contributions_per_ASV.tsv.gz", sep="\t", index=False)

pw = pd.read_csv("pathways_out/path_abun_unstrat_descrip.tsv.gz", sep="\t")
pw.sort_values(pw.columns[2], ascending=False).to_csv("results/MetaCyc_pathway_abundance.tsv.gz", sep="\t", index=False)

# Per-ASV NSTI, 18S copy number, closest reference genome (nearest reference tip in the placement tree)
mk = pd.read_csv("marker_predicted_and_nsti.tsv.gz", sep="\t", index_col=0)
asv = pd.read_csv("input/fungal_asv_table.tsv", sep="\t", index_col=0)
tax = pd.read_csv(f"{an}/results/ASV_table_PR2.tsv", sep="\t", index_col=0)
tree = dendropy.Tree.get(path="out.tre", schema="newick", preserve_underscores=True)
pdm = tree.phylogenetic_distance_matrix()
tips = {t.label: t for t in tree.taxon_namespace}
refs = [t for label, t in tips.items() if label not in asv.index]
closest = {a: min(refs, key=lambda r: pdm.distance(tips[a], r)).label for a in asv.index if a in tips}
out = pd.DataFrame({
    "reads": asv.iloc[:, 0],
    "PR2_class": tax.loc[asv.index, "Class"],
    "PR2_genus": tax.loc[asv.index, "Genus"],
    "18S_copies": mk.loc[asv.index, mk.columns[0]],
    "NSTI": mk.loc[asv.index, "metadata_NSTI"],
    "closest_reference_genome": pd.Series(closest),
}).sort_values("reads", ascending=False)
out.index.name = "ASV_ID"
out.to_csv("results/fungal_ASV_NSTI_closest_genome.tsv", sep="\t")

w = pd.read_csv("EC_metagenome_out/weighted_nsti.tsv.gz", sep="\t")
print("EC functions:", len(ec), "| pathways:", len(pw), "| fungal ASVs:", len(out))
print("weighted NSTI:", round(w.iloc[0, 1], 3), "| max NSTI:", out.NSTI.max())
