# Settings for the single-sample 18S rRNA V4 pipeline.
# Edit the block marked "EDIT FOR YOUR SAMPLE". Every value can also be overridden
# from the environment, e.g.  THREADS=4 ./run_all.sh

# Project folder = the folder that contains pipeline/ (found automatically)
PROJECT=${PROJECT:-"$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"}

# ------------------------------ EDIT FOR YOUR SAMPLE ------------------------------
SAMPLE=${SAMPLE:-Dorsata}                                   # short name, no spaces
R1_RAW=${R1_RAW:-"$PROJECT/Dorsata Forward Primer data.gz"} # forward reads (.fastq.gz)
R2_RAW=${R2_RAW:-"$PROJECT/Dorsata Reverse Primer Data.gz"} # reverse reads (.fastq.gz)
HOST_GENUS=${HOST_GENUS:-Apis}          # PR2 genus of the host, removed from subsets ("none" if no host)
HOST_LABEL=${HOST_LABEL:-Apis_dorsata}  # free text written to metadata.tsv

# DADA2 truncation lengths: choose from the step 01 quality profile (see README.md)
TRUNC_F=${TRUNC_F:-270}
TRUNC_R=${TRUNC_R:-240}

THREADS=${THREADS:-8}                   # CPU cores to use
# ----------------------------------------------------------------------------------

# Primers: TAReuk454FWD1 / TAReukREV3 (Stoeck et al. 2010). Change only if you used other primers.
PRIMER_F=${PRIMER_F:-CCAGCASCYGCGGTAATTCC}
PRIMER_R=${PRIMER_R:-ACTTTCGTTCTTGATYRA}

# Reference databases (downloaded by get_references.sh)
REF_DB=${REF_DB:-$PROJECT/ref_db}
PR2_SEQS=${PR2_SEQS:-$REF_DB/pr2_v5_seqs.qza}
PR2_TAX=${PR2_TAX:-$REF_DB/pr2_v5_tax.qza}
SILVA_CLF=${SILVA_CLF:-$REF_DB/silva-138-99-nb-classifier.qza}

# Software: conda environments created as in README.md. Interpreters are called by
# full path, so nothing needs to be activated.
CONDA=${CONDA:-$(conda info --base 2>/dev/null || echo "$HOME/miniconda3")}
QIIME_BIN=${QIIME_BIN:-$CONDA/envs/qiime2/bin}             # QIIME 2 2025.7 amplicon
PICRUST_BIN=${PICRUST_BIN:-$CONDA/envs/picrust2_fungi/bin} # PICRUSt2 2.6.4
PY_QIIME=$QIIME_BIN/python                                  # has pandas + biom
PY_PICRUST=$PICRUST_BIN/python                              # has pandas + dendropy
if [ -z "${RSCRIPT:-}" ]; then                              # R with ggplot2, dplyr, tidyr, scales
  if [ -x "$CONDA/envs/r-plots/bin/Rscript" ]; then RSCRIPT=$CONDA/envs/r-plots/bin/Rscript
  else RSCRIPT=$(command -v Rscript || echo Rscript); fi
fi
if [ -z "${PY_XLSX:-}" ]; then                              # any python with pandas + openpyxl
  for p in "$PY_PICRUST" "$PY_QIIME" "$CONDA/bin/python"; do
    if "$p" -c "import pandas, openpyxl" 2>/dev/null; then PY_XLSX=$p; break; fi
  done
  PY_XLSX=${PY_XLSX:-$PY_PICRUST}
fi
PICRUST_DATA=$("$PY_PICRUST" -c "import picrust2,os;print(os.path.dirname(picrust2.__file__))" 2>/dev/null)/default_files

# Output folders
AN=$PROJECT/analysis
PC=$PROJECT/picrust2
