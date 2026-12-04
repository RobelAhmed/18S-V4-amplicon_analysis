# 18S rRNA V4 amplicon pipeline 

Scripts used to analyse 18S rRNA V4 amplicon reads from a sample associated with the giant honey bee (*Apis dorsata*). The pipeline goes from raw paired-end reads to ASVs, taxonomy, host-filtered subsets, alpha diversity and composition plots. It then predicts functions for the fungal ASVs with PICRUSt2.

```
raw FASTQ (R1, R2)
  │ 00 check software, databases, inputs
  │ 01 check pairing, primer orientation, read quality
  │ 02 QIIME 2 import → cutadapt (primer removal)
  │ 03 DADA2 (filter, denoise, merge, remove chimeras) → ASV table + sequences
  │ 04 taxonomy: PR2 v5.0.0 (VSEARCH consensus) + SILVA 138 (naive Bayes, cross-check)
  │ 05 ASV tables with taxonomy, subset definitions
  │ 06 host-removed and microeukaryote tables + alpha diversity
  │ 07 composition barplots (R)
  │ 08 PICRUSt2 on fungal ASVs (placement → HSP → EC → MetaCyc pathways)
  │ 09 collate PICRUSt2 results
  │ 10 Excel workbooks
  └ 11 top-pathway plot (R)
```


## Software

| Tool | Version |
|---|---|
| QIIME 2 (amplicon distribution) | 2025.7 |
| cutadapt / DADA2 / VSEARCH | 5.1 / 1.30.0 / 2.22.1 |
| scikit-learn (SILVA classifier) | 1.4.2 |
| PICRUSt2 (EPA-ng 0.3.8, GAPPA 0.8.5, castor 1.8.8) | 2.6.4 |
| R / ggplot2 | 4.5.1 / 4.0.3 |

## Installation

With conda (Miniconda), create the three environments that `pipeline/config.sh` expects:

```bash
conda env create --name qiime2 --file https://raw.githubusercontent.com/qiime2/distributions/refs/heads/dev/2025.7/amplicon/released/qiime2-amplicon-ubuntu-latest-conda.yml
conda create -y -n picrust2_fungi -c conda-forge -c bioconda --strict-channel-priority picrust2=2.6.4 openpyxl
conda create -y -n r-plots -c conda-forge r-base r-ggplot2 r-dplyr r-tidyr r-scales
```



## License

MIT (see [`LICENSE`](LICENSE)).
