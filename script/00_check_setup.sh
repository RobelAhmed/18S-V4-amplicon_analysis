#!/bin/bash
# Step 00: check that software, reference databases and input files are in place.
# Prints OK / MISSING for each item and exits with an error if anything is missing.
set -uo pipefail
source "$(dirname "$0")/config.sh"
fail=0
ok()  { printf "  OK       %s\n" "$1"; }
bad() { printf "  MISSING  %s\n           -> %s\n" "$1" "$2"; fail=1; }

echo "Project folder: $PROJECT"
echo "Sample: $SAMPLE"

echo "Input reads"
for f in "$R1_RAW" "$R2_RAW"; do
  if [ -s "$f" ]; then ok "$f"; else bad "$f" "set R1_RAW / R2_RAW in pipeline/config.sh"; fi
done

echo "Software"
[ -x "$QIIME_BIN/qiime" ] && ok "QIIME 2 ($("$QIIME_BIN/qiime" info 2>/dev/null | grep -m1 'QIIME 2 release' | awk '{print $NF}'))" \
  || bad "QIIME 2 at $QIIME_BIN" "install the 'qiime2' environment (see README.md, Installation)"
"$PY_QIIME" -c "import biom, pandas" 2>/dev/null && ok "python: biom + pandas (qiime2 env)" \
  || bad "biom/pandas in $PY_QIIME" "the qiime2 environment is incomplete; reinstall it"
[ -x "$PICRUST_BIN/place_seqs.py" ] && ok "PICRUSt2 ($("$PY_PICRUST" -c 'import importlib.metadata as m;print(m.version("picrust2"))' 2>/dev/null))" \
  || bad "PICRUSt2 at $PICRUST_BIN" "install the 'picrust2_fungi' environment (see README.md, Installation)"
"$PY_PICRUST" -c "import dendropy, pandas" 2>/dev/null && ok "python: dendropy + pandas (picrust2 env)" \
  || bad "dendropy in $PY_PICRUST" "conda install -n picrust2_fungi -c conda-forge dendropy"
[ -d "$PICRUST_DATA/fungi" ] && ok "PICRUSt2 fungal reference" || bad "$PICRUST_DATA/fungi" "PICRUSt2 >= 2.6 is needed"
"$PY_XLSX" -c "import pandas, openpyxl" 2>/dev/null && ok "python: openpyxl ($PY_XLSX)" \
  || bad "a python with openpyxl" "conda install -n picrust2_fungi -c conda-forge openpyxl"
if "$RSCRIPT" -e 'for (p in c("ggplot2","dplyr","tidyr","scales")) stopifnot(requireNamespace(p, quietly=TRUE))' >/dev/null 2>&1; then
  ok "R + ggplot2/dplyr/tidyr/scales ($RSCRIPT)"
else
  bad "R with ggplot2, dplyr, tidyr, scales" "create the 'r-plots' environment (see README.md, Installation)"
fi

echo "Reference databases"
for f in "$PR2_SEQS" "$PR2_TAX" "$SILVA_CLF"; do
  if [ -s "$f" ]; then ok "$f"; else bad "$f" "run: bash pipeline/get_references.sh"; fi
done

echo "Resources"
free_gb=$(df -Pk "$PROJECT" | awk 'NR==2{printf "%d", $4/1048576}')
[ "$free_gb" -ge 5 ] && ok "free disk: ${free_gb} GB" || bad "free disk: ${free_gb} GB" "at least 5 GB recommended"
if command -v free >/dev/null; then
  mem_gb=$(free -g | awk '/^Mem:/{print $2}')
  [ "$mem_gb" -ge 12 ] && ok "RAM: ${mem_gb} GB" || bad "RAM: ${mem_gb} GB" "16 GB recommended (SILVA classification)"
fi

echo
if [ $fail -eq 0 ]; then echo "All checks passed."; else echo "Fix the MISSING items above, then run this check again."; exit 1; fi
