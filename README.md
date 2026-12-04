# 18S rRNA V4 amplicon pipeline (single sample)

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

## Key settings

| Step | Setting |
|---|---|
| Primers | TAReuk454FWD1 `CCAGCASCYGCGGTAATTCC`, TAReukREV3 `ACTTTCGTTCTTGATYRA` |
| cutadapt | read pairs without both primers are discarded |
| DADA2 | truncation 270 / 240, maxEE 2, truncQ 2, min. overlap 12, consensus chimera removal |
| PR2 v5.0.0 | VSEARCH consensus, identity ≥ 0.90, query coverage ≥ 0.80, maxaccepts 10, min. consensus 0.51 |
| SILVA 138 99% | naive Bayes classifier, `--p-read-orientation same` |
| Host removal | PR2 genus *Apis* or SILVA Mammalia; PR2-unassigned ASVs also removed |
| Microeukaryotes | host-removed, minus SILVA Embryophyta, Arthropoda, Annelida, Nematozoa, Mollusca, Vertebrata |
| PICRUSt2 | fungal 18S reference, maximum-parsimony HSP, `--max_nsti 2`, fungal MetaCyc map, `--coverage` |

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

If your environments are elsewhere, change the software paths in `pipeline/config.sh`.

## How to use

1. Clone or download this repository and put your two read files (`.fastq.gz`) in its top folder.
2. Install the software and download the reference databases:
   `bash pipeline/get_references.sh` (PR2 v5.0.0 and the SILVA 138 classifier, about 1 GB).
3. Edit the "EDIT FOR YOUR SAMPLE" block in `pipeline/config.sh`: sample name, read file names, host genus, truncation lengths and threads.
4. Check the setup, then run everything:
   ```bash
   bash pipeline/run_all.sh 0 0   # check software, databases and inputs
   bash pipeline/run_all.sh       # all steps (about 4–5 h; PR2 search is the slowest)
   bash pipeline/run_all.sh 5     # re-run from step 5 onward
   ```

Outputs go to `analysis/` (QIIME 2 artifacts; tables and plots in `analysis/results/`) and `picrust2/` (results in `picrust2/results/`).

## Data

Raw reads are not included in this repository. <!-- Add the SRA/ENA accession here, e.g. "Raw reads: NCBI SRA BioProject PRJNAxxxxxx." -->

## References

- Bolyen E. et al. (2019) QIIME 2. *Nat Biotechnol* 37:852–857.
- Martin M. (2011) Cutadapt. *EMBnet.journal* 17:10–12.
- Callahan B.J. et al. (2016) DADA2. *Nat Methods* 13:581–583.
- Rognes T. et al. (2016) VSEARCH. *PeerJ* 4:e2584.
- Guillou L. et al. (2013) The Protist Ribosomal Reference database (PR2). *Nucleic Acids Res* 41:D597–D604.
- Quast C. et al. (2013) The SILVA ribosomal RNA gene database project. *Nucleic Acids Res* 41:D590–D596.
- Robeson M.S. et al. (2021) RESCRIPt. *PLoS Comput Biol* 17:e1009581.
- Douglas G.M. et al. (2020) PICRUSt2. *Nat Biotechnol* 38:685–688.
- Stoeck T. et al. (2010) Multiple marker parallel tag environmental DNA sequencing (TAReuk primers). *Mol Ecol* 19:21–31.

## License

MIT (see [`LICENSE`](LICENSE)).
