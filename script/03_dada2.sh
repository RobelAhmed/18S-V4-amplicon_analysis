#!/bin/bash
# Step 03: DADA2 denoising -> ASV table and representative sequences (~5 min)
set -euo pipefail
source "$(dirname "$0")/config.sh"
export PATH=$QIIME_BIN:$PATH
cd "$AN"

qiime dada2 denoise-paired --i-demultiplexed-seqs trimmed.qza \
  --p-trunc-len-f $TRUNC_F --p-trunc-len-r $TRUNC_R \
  --p-max-ee-f 2 --p-max-ee-r 2 --p-trunc-q 2 --p-min-overlap 12 \
  --p-chimera-method consensus --p-n-threads $THREADS \
  --o-table table.qza --o-representative-sequences rep-seqs.qza --o-denoising-stats dada2-stats.qza

qiime feature-table summarize --i-table table.qza --m-sample-metadata-file metadata.tsv --o-visualization table.qzv
qiime feature-table tabulate-seqs --i-data rep-seqs.qza --o-visualization rep-seqs.qzv

qiime tools export --input-path table.qza       --output-path exported/table
qiime tools export --input-path rep-seqs.qza    --output-path exported/seqs
qiime tools export --input-path dada2-stats.qza --output-path exported/stats
cat exported/stats/stats.tsv
