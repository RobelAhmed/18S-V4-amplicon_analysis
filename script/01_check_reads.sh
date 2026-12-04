#!/bin/bash
# Step 01: sanity checks on the raw reads (pairing, primer orientation, quality profile)
set -euo pipefail
source "$(dirname "$0")/config.sh"

echo "Read pairs:"; zcat "$R1_RAW" | awk 'END{print NR/4}'

echo "Read IDs that differ between R1 and R2 (should be 0):"
paste <(zcat "$R1_RAW" | awk 'NR%4==1') <(zcat "$R2_RAW" | awk 'NR%4==1') | awk '$1!=$2{d++} END{print d+0}'

# Primer orientation: forward primer should be in R1, reverse primer in R2
# (IUPAC codes in the primers from config.sh are turned into regular expressions)
iupac_re() { echo "$1" | sed -e 's/R/[AG]/g; s/Y/[CT]/g; s/S/[CG]/g; s/W/[AT]/g; s/K/[GT]/g; s/M/[AC]/g' \
  -e 's/B/[CGT]/g; s/D/[AGT]/g; s/H/[ACT]/g; s/V/[ACG]/g; s/N/[ACGT]/g'; }
FWD_RE=$(iupac_re "$PRIMER_F"); REV_RE=$(iupac_re "$PRIMER_R")
echo "R1 with fwd primer: $(zcat "$R1_RAW" | awk 'NR%4==2' | cut -c1-35 | grep -cE "$FWD_RE")"
echo "R1 with rev primer: $(zcat "$R1_RAW" | awk 'NR%4==2' | cut -c1-35 | grep -cE "$REV_RE" || true)"
echo "R2 with rev primer: $(zcat "$R2_RAW" | awk 'NR%4==2' | cut -c1-35 | grep -cE "$REV_RE")"
echo "R2 with fwd primer: $(zcat "$R2_RAW" | awk 'NR%4==2' | cut -c1-35 | grep -cE "$FWD_RE" || true)"

# Per-position quality (first 20,000 reads): position, 25th percentile, median, mean
for f in "$R1_RAW" "$R2_RAW"; do
  echo "Quality profile: $f"
  zcat "$f" | awk 'NR%4==0 && NR<=80000' | $PY_QIIME -c "
import sys, statistics
qs = [l.rstrip() for l in sys.stdin]
for p in range(180, 300, 10):
    v = sorted(ord(q[p]) - 33 for q in qs if len(q) > p)
    print(p, v[len(v)//4], statistics.median(v), round(sum(v)/len(v), 1))"
done
