#!/bin/bash
# Step 08: PICRUSt2 functional prediction for the fungal ASVs (fungal 18S reference)
set -euo pipefail
source "$(dirname "$0")/config.sh"
export PATH=$PICRUST_BIN:$PATH
F=$PICRUST_DATA/fungi
M=$PICRUST_DATA/pathway_mapfiles
mkdir -p "$PC/input" "$PC/results"

# Inputs: fungal ASV sequences + counts (IDs from step 05)
$PY_QIIME - "$AN" "$PC" "$SAMPLE" <<'EOF'
import sys, pandas as pd
an, pc, S = sys.argv[1:4]
t = pd.read_csv(f"{an}/results/ASV_table_PR2.tsv", sep="\t")
ids = set(pd.read_csv(f"{an}/ids_fungi.tsv", sep="\t")["feature-id"])
f = t[t.ASV_ID.isin(ids)]
with open(f"{pc}/input/fungal_asvs.fasta", "w") as o:
    for _, r in f.iterrows():
        o.write(f">{r.ASV_ID}\n{r.sequence}\n")
f[["ASV_ID", S]].rename(columns={"ASV_ID": "#OTU ID"}).astype({S: int}) \
    .to_csv(f"{pc}/input/fungal_asv_table.tsv", sep="\t", index=False)
print(f"fungal ASVs: {len(f)}, reads: {int(f[S].sum())}")
EOF

cd "$PC"
rm -rf out.tre intermediate EC_metagenome_out pathways_out

# 1. Place ASVs into the fungal 18S reference tree (EPA-ng + GAPPA)
place_seqs.py -s input/fungal_asvs.fasta -r $F/fungi_18S -o out.tre -p $THREADS \
  --intermediate intermediate/place_seqs

# 2. Hidden-state prediction: 18S copy number (+ NSTI) and EC gene families
hsp.py -t out.tre --observed_trait_table $F/18S_counts.txt.gz -o marker_predicted_and_nsti.tsv.gz -m mp -n -p $THREADS
hsp.py -t out.tre --observed_trait_table $F/ec_18S_counts.txt.gz -o EC_predicted.tsv.gz -m mp -p $THREADS

# 3. Predicted EC metagenome (abundance normalised by 18S copy number)
metagenome_pipeline.py -i input/fungal_asv_table.tsv -m marker_predicted_and_nsti.tsv.gz \
  -f EC_predicted.tsv.gz -o EC_metagenome_out --strat_out --max_nsti 2

# 4. MetaCyc pathways (MinPath), fungus-specific map. The legacy EC->reaction map is
#    needed because the fungal EC table uses "EC:" prefixes.
pathway_pipeline.py -i EC_metagenome_out/pred_metagenome_unstrat.tsv.gz -o pathways_out \
  -m $M/metacyc_path2rxn_struc_filt_fungi.txt -r $M/ec_level4_to_metacyc_rxn.tsv \
  --coverage -p $THREADS

add_descriptions.py -i pathways_out/path_abun_unstrat.tsv.gz -m METACYC \
  -o pathways_out/path_abun_unstrat_descrip.tsv.gz
