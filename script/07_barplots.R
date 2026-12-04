# Step 07: stacked relative-abundance barplots from the PR2 ASV table
# Usage: Rscript 07_barplots.R <analysis/results dir> <sample>
suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(tidyr); library(scales)
})

args <- commandArgs(trailingOnly = TRUE)
setwd(args[1]); sample <- args[2]
tab <- read.delim("ASV_table_PR2.tsv", stringsAsFactors = FALSE, na.strings = "", check.names = FALSE)

ranks <- c("Domain","Supergroup","Division","Subdivision","Class","Order","Family","Genus","Species")

# Label for a rank: the name if present, otherwise "<lowest known rank> (unresolved)"
label_at <- function(df, rank) {
  idx <- match(rank, ranks)
  apply(df[, ranks[1:idx]], 1, function(r) {
    if (!is.na(r[idx])) return(gsub("_", " ", r[idx]))
    known <- r[!is.na(r)]
    if (length(known) == 0 || known[length(known)] == "Unassigned") return("Unassigned")
    paste0(gsub("_", " ", known[length(known)]), " (unresolved)")
  })
}

# Top N taxa + "Other" for one subset of ASVs
summarise_rank <- function(df, rank, group, top_n) {
  df$Taxon <- label_at(df, rank)
  s <- df %>% group_by(Taxon) %>% summarise(reads = sum(.data[[sample]]), .groups = "drop") %>%
    mutate(rel = reads / sum(reads)) %>% arrange(desc(rel))
  keep <- head(s$Taxon[s$Taxon != "Unassigned"], top_n)
  s %>% mutate(Taxon = ifelse(Taxon %in% keep | Taxon == "Unassigned", Taxon, "Other")) %>%
    group_by(Taxon) %>% summarise(rel = sum(rel), .groups = "drop") %>% mutate(Group = group)
}

pal <- c("#1f77b4","#ff7f0e","#2ca02c","#d62728","#9467bd","#8c564b","#e377c2","#17becf",
         "#bcbd22","#aec7e8","#ffbb78","#98df8a","#ff9896","#c5b0d5","#c49c94","#f7b6d2",
         "#9edae5","#dbdb8d","#393b79","#637939")

make_plot <- function(d, title, file, width) {
  ord <- d %>% filter(!Taxon %in% c("Other","Unassigned")) %>% group_by(Taxon) %>%
    summarise(m = max(rel)) %>% arrange(desc(m)) %>% pull(Taxon)
  lv <- c(ord, intersect(c("Other","Unassigned"), d$Taxon))
  d$Taxon <- factor(d$Taxon, levels = lv)
  cols <- setNames(c(pal[seq_along(ord)], "grey70", "grey40")[seq_along(lv)], lv)
  if ("Other" %in% lv) cols["Other"] <- "grey70"
  if ("Unassigned" %in% lv) cols["Unassigned"] <- "grey40"

  p <- ggplot(d, aes(x = Group, y = rel, fill = Taxon)) +
    geom_col(width = 0.7, colour = "white", linewidth = 0.2) +
    scale_y_continuous(labels = percent, expand = c(0, 0)) +
    scale_fill_manual(values = cols) +
    labs(x = NULL, y = "Relative abundance", fill = NULL, title = title,
         subtitle = paste(sample, "| 18S V4 | PR2 v5")) +
    theme_classic(base_size = 12) +
    theme(legend.text = element_text(size = 9), legend.key.size = unit(0.45, "cm"),
          plot.title = element_text(face = "bold"))
  ggsave(paste0(file, ".png"), p, width = width, height = 6, dpi = 300)
  ggsave(paste0(file, ".pdf"), p, width = width, height = 6)
}

micro <- tab %>% filter(in_microeuk_subset == "True")

d1 <- bind_rows(summarise_rank(tab,   "Division", "All reads", 12),
                summarise_rank(micro, "Division", "Microeukaryotes\n(host, plants, animals removed)", 12))
make_plot(d1, "Eukaryotic composition (Division)", "barplot_division", 7)
make_plot(summarise_rank(micro, "Class", "Microeukaryotes", 15),
          "Microeukaryote composition (Class)", "barplot_microeuk_class", 6)
make_plot(summarise_rank(micro, "Genus", "Microeukaryotes", 18),
          "Microeukaryote composition (Genus)", "barplot_microeuk_genus", 6.5)

cat("Saved barplot_*.png / .pdf in", getwd(), "\n")
