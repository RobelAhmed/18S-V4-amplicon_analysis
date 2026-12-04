"""Step 10: picrust2_functional_predictions.xlsx (same layout as robel_new_sample) and other .xlsx files.
Usage: python 10_picrust2_xlsx.py <picrust2_dir> <analysis_dir> <sample>   (needs pandas + openpyxl)
"""
import os
import sys
import pandas as pd

pc, an, S = sys.argv[1:4]
os.chdir(pc)


def with_rel(df):
    df = df.copy()
    df[S] = df[S].round(1)
    df[f"{S}_RelAbund_Pct"] = (df[S] / df[S].sum() * 100).round(3)
    return df.sort_values(f"{S}_RelAbund_Pct", ascending=False)


pw = pd.read_csv("results/MetaCyc_pathway_abundance.tsv.gz", sep="\t")
pw["description"] = pw["description"].str.replace("&beta;", "beta").str.replace("&alpha;", "alpha")
cov = pd.read_csv("pathways_out/path_cov_unstrat.tsv.gz", sep="\t")
cov = cov.merge(pw[["pathway", "description"]], on="pathway", how="left")[["pathway", "description", S]]
order = {p: i for i, p in enumerate(with_rel(pw)["pathway"])}  # same order as the abundance sheet
cov = cov.sort_values("pathway", key=lambda x: x.map(order)).reset_index(drop=True)
ec = pd.read_csv("results/EC_predicted_abundance.tsv.gz", sep="\t")

# No KEGG_Orthology_KO sheet: the PICRUSt2 fungal reference has EC predictions only.
with pd.ExcelWriter("results/picrust2_functional_predictions.xlsx", engine="openpyxl") as w:
    with_rel(pw).to_excel(w, sheet_name="MetaCyc_Pathway_Abundance", index=False)
    cov.to_excel(w, sheet_name="MetaCyc_Pathway_Coverage", index=False)
    with_rel(ec).to_excel(w, sheet_name="Enzyme_Commission_EC", index=False)

pd.read_csv("results/fungal_ASV_NSTI_closest_genome.tsv", sep="\t") \
    .to_excel("results/fungal_ASV_NSTI_closest_genome.xlsx", index=False)
pd.read_csv(f"{an}/results/ASV_table_PR2.tsv", sep="\t") \
    .to_excel(f"{an}/results/ASV_table_PR2.xlsx", index=False)
print("pathways", len(pw), "| coverage", len(cov), "| EC", len(ec))
