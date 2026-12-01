#!/usr/bin/env Rscript

library(dplyr)
library(ggplot2)
library(ggrastr)
library(ggrepel)
options("ggrastr.default.dpi" = 150)

# Genes to highlight in the plot
select_genes <- data.frame(
  ENSEMBL = c("ENSG00000100336", "ENSG00000076344", "ENSG00000204920"),
  SYMBOL = c("APOL4", "RGS11", "ZNF155")
)

# min_ref <- 100 # min limit of the plot axis
scores_rna_seq <- read.table("scores_rna_seq.tsv", sep = "\t", header = TRUE) |>
  filter(Assay.title == "polyA plus RNA-seq") |>
  select(ontology_curie, strand, biosample_name, biosample_type, biosample_life_stage, ENSEMBL, ends_with("rna_seq"), exon_starts, exon_ends)
scores_cage <- read.table("scores_cage.tsv", sep = "\t", header = TRUE) |>
  select(ontology_curie, biosample_name, biosample_type, ENSEMBL, ends_with("cage"))
scores <- inner_join(scores_rna_seq, scores_cage) # combine them

# Now add gene-level metadata information
rep_transcripts <- readRDS("../input/representative_transcripts.rds") |>
  as.data.frame() |>
  filter(ENSEMBL %in% scores$ENSEMBL) |>
  select(width, ENSEMBL) |>
  dplyr::rename(width_gene = width)
scores <- left_join(scores, rep_transcripts)

# Now, note, all exons were not scored, so lets get the length of the scored regions (based on exon-starts)
first_scored_exons <- scores |>
  pull(ref_mean_per_exon_rna_seq) |>
  strsplit(split = ",") |>
  lapply(FUN = \(x) min((which(!is.na(as.numeric(x))))))
last_scored_exons <- scores |>
  pull(ref_mean_per_exon_rna_seq) |>
  strsplit(split = ",") |>
  lapply(FUN = \(x) max((which(!is.na(as.numeric(x))))))
exon_starts <- scores |>
  pull(exon_starts) |>
  strsplit(split = ",")
exon_ends <- scores |>
  pull(exon_ends) |>
  strsplit(split = ",")
width_gene_scored <- purrr::pmap(.f = function(strand, first_scored, last_scored, strt, ed) {
  if (strand == "+") {
    scored_start <- as.integer(strt[first_scored])
    scored_end <- as.integer(ed[last_scored])
    scored_width <- abs(scored_end - scored_start)
  } else {
    scored_start <- as.integer(ed[first_scored])
    scored_end <- as.integer(strt[last_scored])
    scored_width <- abs(scored_start - scored_end)
  }
  return(scored_width)
}, list(scores$strand, first_scored_exons, last_scored_exons, exon_starts, exon_ends)) |>
  unlist()
scores["width_gene_scored"] <- width_gene_scored

# Now create a dataframe with genes that we want to highlight
scores_with_symbols <- inner_join(scores, select_genes, by = "ENSEMBL")

# First make alt vs ref for cage and RNA-seq
p_11 <- ggplot(scores, aes(x = ref_sum_cage, y = alt_sum_cage)) +
  rasterize(geom_point(size = 1, alpha = 0.5, shape = 19)) +
  geom_density_2d_filled(bins = 8, alpha = 0.6) +
  scale_fill_brewer(palette = "PuRd") +
  geom_point(
    data = scores_with_symbols,
    mapping = aes(x = ref_sum_cage, y = alt_sum_cage, color = SYMBOL),
    size = 2, shape = 19
  ) +
  scale_color_brewer(palette = "Set1") +
  scale_x_log10(limits = c(30, 3E4), labels = function(x) format(x, scientific = FALSE)) +
  scale_y_log10(limits = c(30, 3E4), labels = function(x) format(x, scientific = FALSE)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, color = "grey") +
  theme_bw() +
  theme(aspect.ratio = 1) +
  annotation_logticks() +
  ggtitle("Change in CAGE due to promoter shuffling")
p_12 <- ggplot(scores, aes(x = ref_exon_mean_rna_seq, y = alt_exon_mean_rna_seq)) +
  rasterize(geom_point(size = 1, alpha = 0.5)) +
  geom_density_2d_filled(bins = 8, alpha = 0.6) +
  scale_fill_brewer(palette = "PuRd") +
  geom_point(
    data = scores_with_symbols,
    mapping = aes(x = ref_exon_mean_rna_seq, y = alt_exon_mean_rna_seq, color = SYMBOL),
    size = 2, shape = 19
  ) +
  scale_color_brewer(palette = "Set1") +
  scale_x_log10(limits = c(0.003, 3E1), labels = function(x) format(x, scientific = FALSE)) +
  scale_y_log10(limits = c(0.003, 3E1), labels = function(x) format(x, scientific = FALSE)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, color = "grey") +
  theme_bw() +
  theme(aspect.ratio = 1) +
  annotation_logticks() +
  ggtitle("Change in RNA-SEQ due to promoter shuffling")
p_13 <- ggplot(slice_max(scores, by = ENSEMBL, order_by = ref_sum_cage, n = 1), aes(x = ref_sum_cage, y = alt_sum_cage, color = width_gene_scored)) +
  rasterize(geom_point(size = 1, alpha = 1)) +
  scale_color_distiller(
    palette = "YlGnBu",
    direction = 1,
    transform = "log10",
    name = "Gene size \n(scored region, bp)",
    labels = function(x) format(x, scientific = FALSE)
  ) +
  geom_point(
    data = slice_max(scores_with_symbols, by = ENSEMBL, order_by = ref_sum_cage, n = 1),
    mapping = aes(x = ref_sum_cage, y = alt_sum_cage),
    size = 4, color = "#a50f15", shape = 21, stroke = 1
  ) +
  geom_label_repel(
    data = slice_max(scores_with_symbols, by = ENSEMBL, order_by = ref_sum_cage, n = 1),
    mapping = aes(x = ref_sum_cage, y = alt_sum_cage, label = SYMBOL),
    size = 6, point.padding = 2, box.padding = 0.5, min.segment.length = 0, color = "#a50f15"
  ) +
  scale_x_log10(limits = c(30, 3E4), labels = function(x) format(x, scientific = FALSE)) +
  scale_y_log10(limits = c(30, 3E4), labels = function(x) format(x, scientific = FALSE)) +
  geom_abline(slope = 1, intercept = 0, linetype = 1, color = "grey") +
  annotate(geom = "text", x = 100, y = 100 * 1.5, label = "REF = ALT (no change)", angle = 45) +
  theme_bw() +
  theme(aspect.ratio = 1) +
  annotation_logticks() +
  labs(
    title = "Change in CAGE due to promoter shuffling",
    subtitle = "(1 top-expressing tissue per gene)"
  )
p_14 <- ggplot(slice_max(scores, by = ENSEMBL, order_by = ref_exon_mean_rna_seq, n = 1), aes(x = ref_exon_mean_rna_seq, y = alt_exon_mean_rna_seq, color = width_gene_scored)) +
  rasterize(geom_point(size = 1, alpha = 1)) +
  scale_color_distiller(palette = "YlGnBu",
    direction = 1,
    transform = "log10",
    name = "Gene size \n(scored region, bp)",
    labels = function(x) format(x, scientific = FALSE)) +
  geom_point(
    data = slice_max(scores_with_symbols, by = ENSEMBL, order_by = ref_exon_mean_rna_seq, n = 1),
    mapping = aes(x = ref_exon_mean_rna_seq, y = alt_exon_mean_rna_seq),
    size = 4, color = "#a50f15", shape = 21, stroke = 1
  ) +
  geom_label_repel(
    data = slice_max(scores_with_symbols, by = ENSEMBL, order_by = ref_exon_mean_rna_seq, n = 1),
    mapping = aes(x = ref_exon_mean_rna_seq, y = alt_exon_mean_rna_seq, label = SYMBOL),
    size = 6, point.padding = 2, box.padding = 0.5, min.segment.length = 0, color = "#a50f15"
  ) +
  scale_x_log10(limits = c(0.003, 3E1), labels = function(x) format(x, scientific = FALSE)) +
  scale_y_log10(limits = c(0.003, 3E1), labels = function(x) format(x, scientific = FALSE)) +
  geom_abline(slope = 1, intercept = 0, linetype = 1, color = "grey") +
  annotate(geom = "text", x = 0.01, y = 0.01 * 2, label = "REF = ALT (no change)", angle = 45) +
  theme_bw() +
  theme(aspect.ratio = 1) +
  annotation_logticks() +
  labs(
    title = "Change in RNA-seq due to promoter shuffling",
    subtitle = "(1 top-expressing tissue per gene)"
  )
ggsave(cowplot::plot_grid(p_11, p_12, p_13, p_14, ncol = 2), file = "plots/alt_vs_ref_with_metadata.pdf", width = 15, height = 15)

# Correlation between RNA-seq and CAGE in REF
p_1 <- ggplot(scores, aes(x = ref_sum_cage, y = ref_exon_mean_rna_seq)) +
  rasterize(geom_point(size = 1, alpha = 0.5)) +
  geom_density_2d_filled(bins = 8, alpha = 0.6) +
  scale_fill_brewer(palette = "PuRd") +
  scale_x_log10(limits = c(30, 3E4), labels = function(x) format(x, scientific = FALSE)) +
  scale_y_log10(limits = c(0.003, 3E1), labels = function(x) format(x, scientific = FALSE)) +
  geom_vline(xintercept = 500, linetype = 2, color = "grey") +
  geom_hline(yintercept = 0.1, linetype = 2, color = "grey") +
  # scale_x_log10(limits = c(min_ref, 1E5)) +
  # scale_y_log10(limits = c(min_ref, 1E5)) +
  theme_bw() +
  theme(aspect.ratio = 1) +
  annotation_logticks() +
  geom_smooth(method = "lm", formula = y ~ x, linetype = 1, color = "black") +
  ggtitle("Correlation between AG predicted CAGE & RNA-seq tracks (Ref allele)")

# Correlation between RNA-seq and CAGE in ALT
p_2 <- ggplot(scores, aes(x = alt_sum_cage, y = alt_exon_mean_rna_seq)) +
  rasterize(geom_point(size = 1, alpha = 0.5)) +
  geom_density_2d_filled(bins = 8, alpha = 0.6) +
  scale_fill_brewer(palette = "PuRd") +
  scale_x_log10(limits = c(30, 3E4), labels = function(x) format(x, scientific = FALSE)) +
  scale_y_log10(limits = c(0.003, 3E1), labels = function(x) format(x, scientific = FALSE)) +
  # scale_x_log10(limits = c(1, 1E5)) +
  # scale_y_log10(limits = c(1, 1E5)) +
  theme_bw() +
  theme(aspect.ratio = 1) +
  annotation_logticks() +
  geom_smooth(method = "lm", formula = y ~ x, linetype = 1, color = "black") +
  ggtitle("Correlation between AG predicted CAGE & RNA-seq tracks (Alt allele)")

scores_edited <- scores |>
  mutate(ratio_alt_ref_cage = alt_sum_cage / ref_sum_cage, ratio_alt_ref_rna_seq = alt_exon_mean_rna_seq / ref_exon_mean_rna_seq)
p_3 <- ggplot(scores_edited, aes(x = ratio_alt_ref_cage, y = ratio_alt_ref_rna_seq)) +
  rasterize(geom_point(size = 1, alpha = 0.5)) +
  geom_density_2d_filled(bins = 8, alpha = 0.6) +
  scale_fill_brewer(palette = "PuRd") +
  scale_x_log10(labels = function(x) format(x, scientific = FALSE)) +
  scale_y_log10(labels = function(x) format(x, scientific = FALSE)) +
  # scale_x_log10(limits = c(min_ref, 1E5)) +
  # scale_y_log10(limits = c(min_ref, 1E5)) +
  theme_bw() +
  theme(aspect.ratio = 1) +
  annotation_logticks() +
  ggtitle("Correlation between AG-predicted variant effect for CAGE & RNA-seq tracks")

# Correlation between change in RNA-seq and CAGE log2(ALT/REF) without low expressing
scores_edited <- scores_edited |>
  dplyr::filter(ref_sum_cage > 500 & ref_exon_mean_rna_seq > 0.1)
scores_edited_with_symbols <- inner_join(scores_edited, select_genes, by = "ENSEMBL")
p_4 <- ggplot(scores_edited, aes(x = ratio_alt_ref_cage, y = ratio_alt_ref_rna_seq)) +
  rasterize(geom_point(size = 1, alpha = 0.5)) +
  geom_density_2d_filled(bins = 8, alpha = 0.6) +
  scale_fill_brewer(palette = "PuRd") +
  scale_x_log10(breaks = c(0.0001, 0.001, 0.01, 0.1, 1, 10), labels = function(x) format(x, scientific = FALSE)) +
  scale_y_log10(breaks = c(0.0001, 0.001, 0.01, 0.1, 1, 10), labels = function(x) format(x, scientific = FALSE)) +
  # scale_x_log10(limits = c(min_ref, 1E5)) +
  # scale_y_log10(limits = c(min_ref, 1E5)) +
  theme_bw() +
  theme(aspect.ratio = 1) +
  labs(
    title = "Correlation between AG-predicted variant effect for CAGE & RNA-seq tracks",
    subtitle = "(Without low expressing conditions)"
  ) +
  annotation_logticks()

ggsave(cowplot::plot_grid(p_1, p_2, p_3, p_4, ncol = 2), file = "plots/cage_rna_seq_correlation.pdf", width = 15, height = 15)
# ggsave(cowplot::plot_grid(p_1, p_2, p_3, p_4, ncol = 2), file = "plots/cage_rna_seq_correlation.png", width = 15, height = 15)

p_5 <- ggplot(scores_edited, aes(x = ratio_alt_ref_cage, y = ratio_alt_ref_rna_seq)) +
  rasterize(geom_point(aes(color = biosample_name), size = 2, alpha = 0.5)) +
  scale_x_log10(labels = function(x) format(x, scientific = FALSE)) +
  scale_y_log10(labels = function(x) format(x, scientific = FALSE)) +
  theme_bw() +
  theme(aspect.ratio = 1, legend.position = "bottom") +
  labs(
    title = "Correlation between AG-predicted variant effect for CAGE & RNA-seq tracks",
    subtitle = "(Without low expressing conditions)"
  ) +
  annotation_logticks()
p_6 <- ggplot(scores_edited, aes(x = ratio_alt_ref_cage, y = ratio_alt_ref_rna_seq, color = width_gene)) +
  rasterize(geom_point(size = 2, alpha = 0.5)) +
  scale_color_distiller(palette = "RdBu", transform = "log10", name = "Gene size (bp)", labels = function(x) format(x, scientific = FALSE)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, color = "grey", linewidth = 1) +
  scale_x_log10(labels = function(x) format(x, scientific = FALSE)) +
  scale_y_log10(labels = function(x) format(x, scientific = FALSE)) +
  theme_bw() +
  theme(aspect.ratio = 1, legend.position = "bottom", legend.text = element_text(angle = 90, hjust = 1)) +
  labs(
    title = "Correlation between AG-predicted variant effect for CAGE & RNA-seq tracks",
    subtitle = "(Without low expressing conditions)"
  ) +
  annotation_logticks()
p_7 <- ggplot(scores_edited, aes(x = ratio_alt_ref_cage, y = ratio_alt_ref_rna_seq, color = width_gene_scored)) +
  rasterize(geom_point(size = 2, alpha = 0.5)) +
  scale_color_distiller(palette = "RdBu", transform = "log10", name = "Gene size (scored region, bp)", labels = function(x) format(x, scientific = FALSE)) +
  geom_point(
    data = slice_max(scores_edited_with_symbols, by = ENSEMBL, order_by = ref_sum_cage, n = 1),
    mapping = aes(x = ratio_alt_ref_cage, y = ratio_alt_ref_rna_seq),
    size = 4, color = "#a50f15", shape = 21, stroke = 1
  ) +
  geom_label_repel(
    data = slice_max(scores_edited_with_symbols, by = ENSEMBL, order_by = ref_sum_cage, n = 1),
    mapping = aes(x = ratio_alt_ref_cage, y = ratio_alt_ref_rna_seq, label = SYMBOL),
    size = 6, point.padding = 2, box.padding = 0.5, min.segment.length = 0, color = "#a50f15"
  ) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, color = "grey", linewidth = 1) +
  scale_x_log10(labels = function(x) format(x, scientific = FALSE)) +
  scale_y_log10(labels = function(x) format(x, scientific = FALSE)) +
  theme_bw() +
  theme(aspect.ratio = 1, legend.position = "bottom", legend.text = element_text(angle = 90, hjust = 1)) +
  labs(
    title = "Correlation between AG-predicted variant effect for CAGE & RNA-seq tracks",
    subtitle = "(Without low expressing conditions)"
  ) +
  annotation_logticks()
p_8 <- ggplot(scores_edited, aes(x = width_gene, y = width_gene_scored)) +
  rasterize(geom_point(size = 2, alpha = 0.5)) +
  scale_x_log10(labels = function(x) format(x, scientific = FALSE)) +
  scale_y_log10(labels = function(x) format(x, scientific = FALSE)) +
  theme_bw() +
  theme(aspect.ratio = 1) +
  labs(title = "Mismatch between actual Gene Size and the Size of Scored Region") +
  annotation_logticks()
scores_edited <- scores_edited |> arrange(ref_exon_mean_rna_seq)
p_9 <- ggplot(scores_edited, aes(x = ratio_alt_ref_cage, y = ratio_alt_ref_rna_seq)) +
  rasterize(geom_point(aes(color = ref_exon_mean_rna_seq), size = 2, alpha = 0.5)) +
  scale_color_distiller(palette = "RdYlBu", transform = "log10", name = "RNA-SEQ mean across exon (REF)", labels = function(x) format(x, scientific = FALSE)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, color = "grey", linewidth = 1) +
  scale_x_log10(labels = function(x) format(x, scientific = FALSE)) +
  scale_y_log10(labels = function(x) format(x, scientific = FALSE)) +
  theme_bw() +
  theme(aspect.ratio = 1, legend.position = "bottom") +
  labs(
    title = "Correlation between AG-predicted variant effect for CAGE & RNA-seq tracks",
    subtitle = "(Dependence on expression in REF allele)"
  ) +
  annotation_logticks()
scores_edited <- scores_edited |> arrange(ref_sum_cage)
p_10 <- ggplot(scores_edited, aes(x = ratio_alt_ref_cage, y = ratio_alt_ref_rna_seq)) +
  rasterize(geom_point(aes(color = ref_sum_cage), size = 2, alpha = 0.5)) +
  scale_color_distiller(palette = "RdYlBu", transform = "log10", name = "CAGE sum (REF)", labels = function(x) format(x, scientific = FALSE)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, color = "grey", linewidth = 1) +
  scale_x_log10(labels = function(x) format(x, scientific = FALSE)) +
  scale_y_log10(labels = function(x) format(x, scientific = FALSE)) +
  theme_bw() +
  theme(aspect.ratio = 1, legend.position = "bottom") +
  labs(
    title = "Correlation between AG-predicted variant effect for CAGE & RNA-seq tracks",
    subtitle = "(Dependence on CAGE signal in REF allele)"
  ) +
  annotation_logticks()
ggsave(cowplot::plot_grid(p_5, p_6, p_7, p_8, p_9, p_10, ncol = 2), file = "plots/cage_rna_seq_correlation_with_other_metadata.pdf", width = 15, height = 30)
# ggsave(cowplot::plot_grid(p_5, p_6, p_7, p_8, ncol = 2), file = "plots/cage_rna_seq_correlation_with_other_metadata.png", width = 15, height = 20)
