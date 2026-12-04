#!/bin/bash
# Step 06: filtered tables (host-removed, microeukaryotes) and alpha diversity (no rarefaction)
set -euo pipefail
source "$(dirname "$0")/config.sh"
export PATH=$QIIME_BIN:$PATH
cd "$AN"

qiime feature-table filter-features --i-table table.qza --m-metadata-file ids_nohost.tsv   --o-filtered-table table-nohost.qza
qiime feature-table filter-features --i-table table.qza --m-metadata-file ids_microeuk.tsv --o-filtered-table table-microeuk.qza
qiime taxa barplot --i-table table-microeuk.qza --i-taxonomy taxonomy-pr2.qza \
  --m-metadata-file metadata.tsv --o-visualization barplot-microeuk-pr2.qzv

for t in table table-nohost table-microeuk; do
  for m in observed_features shannon simpson_e chao1; do
    qiime diversity alpha --i-table $t.qza --p-metric $m --o-alpha-diversity alpha_${t}_$m.qza
    rm -rf exported/alpha_${t}_$m
    qiime tools export --input-path alpha_${t}_$m.qza --output-path exported/alpha_${t}_$m
  done
  rm -rf exported/$t
  qiime tools export --input-path $t.qza --output-path exported/$t
done

# Collect into one table
$PY_QIIME - <<'EOF'
import pandas as pd
rows = []
for t in ["table", "table-nohost", "table-microeuk"]:
    r = {"table": t}
    for m in ["observed_features", "shannon", "simpson_e", "chao1"]:
        r[m] = pd.read_csv(f"exported/alpha_{t}_{m}/alpha-diversity.tsv", sep="\t", index_col=0).iloc[0, 0]
    rows.append(r)
d = pd.DataFrame(rows)
d.to_csv("results/alpha_diversity.tsv", sep="\t", index=False)
print(d.to_string(index=False))
EOF

cp barplot-pr2.qzv barplot-silva.qzv barplot-microeuk-pr2.qzv rep-seqs.qzv table.qzv trimmed.qzv results/
