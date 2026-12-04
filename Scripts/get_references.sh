#!/bin/bash
# One-time download of the reference databases into ref_db/ (~300 MB, 10-30 min).
#   PR2 v5.0.0      - built with RESCRIPt (same command as the original analysis)
#   SILVA 138 99%   - pre-trained naive Bayes classifier from QIIME 2 data resources
#                     (scikit-learn 1.4.2, matches QIIME 2 2025.7)
set -euo pipefail
source "$(dirname "$0")/config.sh"
export PATH=$QIIME_BIN:$PATH
mkdir -p "$REF_DB"

if [ ! -s "$PR2_SEQS" ] || [ ! -s "$PR2_TAX" ]; then
  echo "Downloading PR2 v5.0.0 ..."
  qiime rescript get-pr2-data --p-version 5.0.0 \
    --o-pr2-sequences "$PR2_SEQS" --o-pr2-taxonomy "$PR2_TAX"
else
  echo "PR2 already present"
fi

if [ ! -s "$SILVA_CLF" ]; then
  echo "Downloading SILVA 138 classifier (218 MB) ..."
  curl -L --fail -o "$SILVA_CLF.part" \
    https://data.qiime2.org/classifiers/sklearn-1.4.2/silva/silva-138-99-nb-classifier.qza
  mv "$SILVA_CLF.part" "$SILVA_CLF"
else
  echo "SILVA classifier already present"
fi

qiime tools peek "$PR2_SEQS"
qiime tools peek "$SILVA_CLF"
