#!/bin/bash
# Step 04: taxonomy with PR2 (main) and SILVA (cross-check)
# The PR2 vsearch search is slow: ~4 h for 1,037 ASVs on 8 cores.
set -euo pipefail
source "$(dirname "$0")/config.sh"
export PATH=$QIIME_BIN:$PATH
cd "$AN"

qiime feature-classifier classify-consensus-vsearch --i-query rep-seqs.qza \
  --i-reference-reads "$PR2_SEQS" --i-reference-taxonomy "$PR2_TAX" \
  --p-perc-identity 0.9 --p-query-cov 0.8 --p-maxaccepts 10 --p-min-consensus 0.51 \
  --p-threads $THREADS \
  --o-classification taxonomy-pr2.qza --o-search-results pr2-hits.qza

# read-orientation must be "same": with the default "auto" the classifier
# reverse-complemented these ASVs and called most of them bacterial mitochondria.
qiime feature-classifier classify-sklearn --i-reads rep-seqs.qza --i-classifier "$SILVA_CLF" \
  --p-read-orientation same --p-n-jobs 2 --o-classification taxonomy-silva.qza

for t in pr2 silva; do
  qiime taxa barplot --i-table table.qza --i-taxonomy taxonomy-$t.qza \
    --m-metadata-file metadata.tsv --o-visualization barplot-$t.qzv
  rm -rf exported/tax-$t
  qiime tools export --input-path taxonomy-$t.qza --output-path exported/tax-$t
done

echo "SILVA domains (expect almost all Eukaryota):"
cut -f2 exported/tax-silva/taxonomy.tsv | tail -n +2 | cut -d';' -f1 | sort | uniq -c
