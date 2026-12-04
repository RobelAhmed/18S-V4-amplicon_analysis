#!/bin/bash
# Step 02: import into QIIME 2 and remove primers with cutadapt
set -euo pipefail
source "$(dirname "$0")/config.sh"
export PATH=$QIIME_BIN:$PATH
mkdir -p "$PROJECT/raw_data" "$AN/exported" "$AN/results"

# QIIME needs real files ending in .fastq.gz (symlinks to the original names failed to import)
cp "$R1_RAW" "$PROJECT/raw_data/${SAMPLE}_R1.fastq.gz"
cp "$R2_RAW" "$PROJECT/raw_data/${SAMPLE}_R2.fastq.gz"

printf "sample-id\tforward-absolute-filepath\treverse-absolute-filepath\n%s\t%s\t%s\n" \
  "$SAMPLE" "$PROJECT/raw_data/${SAMPLE}_R1.fastq.gz" "$PROJECT/raw_data/${SAMPLE}_R2.fastq.gz" > "$AN/manifest.tsv"
printf "sample-id\tsource\n%s\t%s\n" "$SAMPLE" "$HOST_LABEL" > "$AN/metadata.tsv"

cd "$AN"
qiime tools import --type 'SampleData[PairedEndSequencesWithQuality]' \
  --input-path manifest.tsv --input-format PairedEndFastqManifestPhred33V2 --output-path demux.qza

qiime cutadapt trim-paired --i-demultiplexed-sequences demux.qza \
  --p-front-f $PRIMER_F --p-front-r $PRIMER_R \
  --p-discard-untrimmed --p-match-adapter-wildcards --p-cores $THREADS \
  --o-trimmed-sequences trimmed.qza --verbose > cutadapt.log
grep -E "Total read pairs|Pairs written" cutadapt.log

qiime demux summarize --i-data trimmed.qza --o-visualization trimmed.qzv
