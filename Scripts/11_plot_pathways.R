# Step 11: top 25 predicted MetaCyc pathways (PICRUSt2, fungal 18S ASVs)
# Usage: Rscript 11_plot_pathways.R <picrust2_dir>
suppressPackageStartupMessages({ library(ggplot2); library(dplyr) })
setwd(commandArgs(trailingOnly = TRUE)[1])

top_n <- 25
pw <- read.delim(gzfile("pathways_out/path_abun_unstrat_descrip.tsv.gz"), check.names = FALSE)
names(pw)[3] <- "abundance"
pw <- pw %>%
  mutate(rel = abundance / sum(abundance) * 100,
         description = gsub("&beta;", "beta", description),
         description = gsub("&alpha;", "alpha", description),
         label = paste0(description, " [", pathway, "]")) %>%
  arrange(desc(rel)) %>% head(top_n)

p <- ggplot(pw, aes(x = rel, y = reorder(label, rel))) +
  geom_col(fill = "#2c7fb8", width = 0.75) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(x = "Relative abundance (% of predicted pathway abundance)", y = NULL,
       title = paste("Top", top_n, "predicted MetaCyc pathways")) +
  theme_classic(base_size = 11) +
  theme(plot.title = element_text(face = "bold"), axis.text.y = element_text(size = 9))

ggsave("results/top_pathways.png", p, width = 10, height = 7.5, dpi = 300)
ggsave("results/top_pathways.pdf", p, width = 10, height = 7.5)
cat("Saved results/top_pathways.png/.pdf\n")
