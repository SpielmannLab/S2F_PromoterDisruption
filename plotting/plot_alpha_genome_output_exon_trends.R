#!/usr/bin/env Rscript
# Do this in genomics env in local machine

library(dplyr)
library(ggplot2)
library(ggrastr)
library(RColorBrewer)
options("ggrastr.default.dpi" = 300)

# min_ref <- 100 # min limit of the plot axis
scores_rna_seq <- read.table("scores_rna_seq.tsv", sep = "\t", header = TRUE) |>
  filter(Assay.title == "polyA plus RNA-seq") |>
  select(ontology_curie, variant_id, strand, biosample_name, biosample_type, biosample_life_stage, ENSEMBL, ends_with("rna_seq"), exon_starts, exon_ends)
scores_cage <- read.table("scores_cage.tsv", sep = "\t", header = TRUE) |>
  select(ontology_curie, variant_id, biosample_name, biosample_type, ENSEMBL, ends_with("cage"))
scores <- inner_join(scores_rna_seq, scores_cage, by = join_by(ontology_curie, variant_id, biosample_name, biosample_type, ENSEMBL)) # combine them
  # dplyr::filter(ref_sum_cage > 500 & ref_exon_mean_rna_seq > 0.1) |>
  # slice_max(by = ENSEMBL, order_by = ref_sum_cage, n = 1)
# Add the range where mutation was performed, so these exons can be removed as needed
scores <- scores |>
  mutate(variant_range = gsub(variant_id, pattern = "\\(.*\\)", replacement = "")) |>
  mutate(variant_start = gsub(variant_range, pattern = "-.*", replacement = "")) |>
  mutate(variant_start = gsub(variant_start, pattern = ".*:", replacement = "")) |>
  mutate(variant_end = gsub(variant_range, pattern = ".*-", replacement = ""))

# Now add gene-level metadata information
rep_transcripts <- readRDS("../input/representative_transcripts.rds") |>
  as.data.frame() |>
  filter(ENSEMBL %in% scores$ENSEMBL) |>
  select(width, ENSEMBL, strand) |>
  dplyr::rename(width_gene = width)
scores <- left_join(scores, rep_transcripts)

# for each exon, in each ENSEMBL-ontology combinations, calculate the ratio
score_exon_wise <- purrr::pmap(
  .l = list(scores$ref_mean_per_exon_rna_seq,
    scores$alt_mean_per_exon_rna_seq,
    scores$exon_starts,
    scores$exon_ends,
    scores$ENSEMBL,
    scores$ontology_curie,
    scores$variant_start,
    scores$variant_end
  ),
  .f = function(ref_exon_string, alt_exon_string, exon_start_string, exon_end_string, ENSEMBL, ontology_curie, variant_start, variant_end) {
    ref_scores <- ref_exon_string |>
      strsplit(split = ",") |>
      unlist() |>
      as.numeric()
    alt_scores <- alt_exon_string |>
      strsplit(split = ",") |>
      unlist() |>
      as.numeric()
    exon_starts <- exon_start_string |>
      strsplit(split = ",") |>
      unlist() |>
      as.numeric()
    exon_ends <- exon_end_string |>
      strsplit(split = ",") |>
      unlist() |>
      as.numeric()
    exon_number <- seq_along(exon_starts)
    exon_centers <- rowMeans(cbind(exon_starts, exon_ends), na.rm = TRUE)
    exon_dists <- abs(exon_centers - exon_centers[1])
    df <- NULL
    # Sometimes, the number of exons do not match. Just remove them. # TODO - figure out what the problem is
    tryCatch(expr = {
      df <- data.frame(
        exon_ref_score = ref_scores,
        exon_alt_score = alt_scores,
        exon_number = exon_number,
        exon_start = exon_starts,
        exon_end = exon_ends,
        exon_dist = exon_dists,
        ENSEMBL = ENSEMBL,
        ontology_curie = ontology_curie,
        variant_start = as.numeric(variant_start),
        variant_end = as.numeric(variant_end)
      )}, error = function(e) {
        print(paste0("Some unscored exons in ", ENSEMBL))
        # print(e)
      })
    return(df)
  }
) |>
  do.call(what = rbind)

# Now, summarize across_tissues
ratio_exon_wise <- summarize(score_exon_wise,
  exon_ref_score_mean = mean(exon_ref_score),
  exon_alt_score_mean = mean(exon_alt_score),
  exon_start = unique(exon_start),
  exon_end = unique(exon_end),
  exon_dist = unique(exon_dist),
  variant_start = unique(variant_start),
  variant_end = unique(variant_end),
  .by = c(ENSEMBL, exon_number)
) |>
  mutate(ratio_alt_ref_per_exon_avg = exon_alt_score_mean/exon_ref_score_mean)

# Now classify exons that were affected by the variant from those that did not
ratio_exonic <- ratio_exon_wise |>
  mutate(exon_varied = case_when(
    sign(exon_start-variant_start)*sign(exon_start - variant_end) <= 0 ~ TRUE,
    sign(exon_end-variant_start)*sign(exon_end - variant_end) <= 0 ~ TRUE,
    TRUE ~ FALSE
  )) |>
  select(ratio_alt_ref_per_exon_avg, exon_number, ENSEMBL, exon_varied, exon_dist) |>
  na.omit(ratio_exon_wise) |>
  dplyr::mutate(exon_number_binned = cut(exon_number,
    breaks = c(0, 1, 2, 3, 5, 10, 30, 50, 100, Inf),
    labels = paste0("Exon", c("1", "2", "3", "4-5", "6-10", "11-29", "30-49", "50-99", ">99"))
  )) |>
  dplyr::mutate(exon_dist_binned = cut(exon_dist,
    breaks = c(-0.1, 300, 1000, 3000, 10000, 30000, 100000, 300000, Inf),
    labels = c("300bp", "1kb", "3kb", "10kb", "30kb", "100kb", "300kb", ">300kb")
  ))

ratio_cage <- scores |>
  summarize(ref_sum_cage_avg = mean(ref_sum_cage),
    alt_sum_cage_avg = mean(alt_sum_cage),
    .by = c(ENSEMBL)
  ) |>
  dplyr::mutate(ratio_alt_ref_per_exon_avg = alt_sum_cage_avg / ref_sum_cage_avg) |>
  mutate(exon_number_binned = "TSS", exon_number = -1, exon_varied = TRUE, exon_dist = -1, exon_dist_binned = "TSS")
ratio_cagic <- select(ratio_cage, ratio_alt_ref_per_exon_avg, exon_number_binned, exon_number, exon_varied, ENSEMBL, exon_dist, exon_dist_binned)
# filter cage to only those genes that are present in rna-seq too. 
ratio_cagic <- dplyr::filter(ratio_cagic, ENSEMBL %in% ratio_exonic$ENSEMBL)
ratios <- rbind(ratio_exonic, ratio_cagic) |>
  mutate(exon_number_binned = relevel(exon_number_binned, "TSS")) |>
  mutate(exon_dist_binned = relevel(exon_dist_binned, "TSS"))

# Now plot exon-number-dependence of effect size
count_data <- function (y){
  df <- data.frame(y = min(y) - 0.2, label = length(y))
  return(df)
}
p_1 <- ggplot(ratios, aes(x = exon_number_binned, y = ratio_alt_ref_per_exon_avg)) +
  geom_violin(scale = "width", draw_quantiles = c(0.01, 0.5, 0.99), fill = "grey") +
  stat_summary(fun.data = count_data, geom = "text") + 
  # scale_fill_manual(values = c("#bdbdbd", brewer.pal(n = 9, name = "YlGnBu")), name =  "Exon_Number") +
  scale_y_log10(breaks = c(1E-3, 1E-2, 1E-1, 1E0, 1E1), labels = function(x) format(x, scientific = FALSE)) +
  theme_bw() +
  theme(aspect.ratio = 0.7) +
  labs(
    title = "Underestimated effect-size by Alpha Genome at distal exons",
    x = "TSS (CAGE) or Exon Number (RNA-SEQ)",
    y = "Ratio ALT/REF mean predicted",
  )
### Now, do the same plot, but seggregated for exons
# First remove entries with less than 10 datapoints
ratios_select <- ratios |>
  group_by(exon_number_binned, exon_varied) |>
  filter(n() > 10) |>
  ungroup()
p_1a <- ggplot(ratios_select, aes(x = exon_number_binned, y = ratio_alt_ref_per_exon_avg, fill = factor(exon_varied))) +
  geom_violin(scale = "width", draw_quantiles = c(0.01, 0.5, 0.99)) +
  stat_summary(fun.data = count_data, geom = "text", position = position_dodge(1)) +
  scale_fill_manual(values = c("#1b9e77", "#7570b3"), breaks = c(TRUE, FALSE), name =  "Exon_Number") +
  scale_y_log10(breaks = c(1E-3, 1E-2, 1E-1, 1E0, 1E1), labels = function(x) format(x, scientific = FALSE)) +
  theme_bw() +
  theme(aspect.ratio = 0.7, legend.position = "bottom") +
  labs(
    title = "Underestimated effect-size by Alpha Genome at distal exons",
    x = "TSS (CAGE) or Exon Number (RNA-SEQ)",
    y = "Ratio ALT/REF mean predicted",
  )
### Now, do the same plot, but seggregated for exons
# First remove entries with less than 10 datapoints
ratios_select <- ratios |>
  group_by(exon_dist_binned, exon_varied) |>
  filter(n() > 10) |>
  ungroup()
p_1b <- ggplot(ratios_select, aes(x = exon_dist_binned, y = ratio_alt_ref_per_exon_avg, fill = factor(exon_varied))) +
  geom_violin(scale = "width", draw_quantiles = c(0.01, 0.5, 0.99)) +
  stat_summary(fun.data = count_data, geom = "text", position = position_dodge(1)) +
  scale_fill_manual(values = c("#1b9e77", "#7570b3"), breaks = c(TRUE, FALSE), name =  "Exon dist (from first exon)") +
  scale_y_log10(breaks = c(1E-3, 1E-2, 1E-1, 1E0, 1E1), labels = function(x) format(x, scientific = FALSE)) +
  theme_bw() +
  theme(aspect.ratio = 0.7) +
  labs(
    title = "Underestimated effect-size by Alpha Genome at distal exons",
    x = "TSS (CAGE) or Exon Number (RNA-SEQ)",
    y = "Ratio ALT/REF mean predicted",
  )
ggsave(cowplot::plot_grid(p_1,p_1a, p_1b, ncol = 2), file = "plots/Exon_dependent_prediction_of_alpha_genome.pdf", width = 10, height = 10)

# Make a similar plot, but with correlations
ratios_matched <- inner_join(
  x = ratio_exon_wise,
  y = select(ratio_cage, -exon_number, -exon_number_binned),
  by = c("ENSEMBL", "ontology_curie"),
  suffix = c("_RNASEQ", "_CAGE")
) |>
  arrange(exon_number)

# Genes to highlight in the plot
select_genes <- data.frame(
  ENSEMBL = c("ENSG00000100336", "ENSG00000076344", "ENSG00000204920"),
  SYMBOL = c("APOL4", "RGS11", "ZNF155")
)
ratios_matched_with_symbol <- inner_join(ratios_matched, select_genes, by = "ENSEMBL")

p_2 <- ggplot(ratios_matched, aes(x = ratio_alt_ref_per_exon_CAGE, y = ratio_alt_ref_per_exon_RNASEQ, color = exon_number)) +
  rasterize(geom_point(size = 1, alpha = 0.2)) +
  geom_point(
    data = ratios_matched_with_symbol,
    mapping = aes(x = ratio_alt_ref_per_exon_CAGE, y = ratio_alt_ref_per_exon_RNASEQ, shape = SYMBOL, fill = exon_number),
    size = 1, color = "black",
  ) +
  scale_x_log10(labels = function(x) format(x, scientific = FALSE)) +
  scale_y_log10(labels = function(x) format(x, scientific = FALSE)) +
  scale_shape_manual(values = c(21, 22, 23)) +
  scale_color_distiller(palette = "RdBu", transform = "log10", limit = c(1, 50)) +
  scale_fill_distiller(palette = "RdBu", transform = "log10", limit = c(1, 50)) +
  geom_abline(slope = 1, intercept = 0, linetype = 1, color = "grey") +
  theme_bw() +
  theme(aspect.ratio = 1) +
  labs(
    title = "Correlation between AG variant effect for CAGE & RNA-seq",
    subtitle = "(Per Exon, Without low expressing conditions)"
  ) +
  annotation_logticks()
p_3 <- ggplot(
  filter(ratios_matched, exon_number == 1),
  aes(x = ratio_alt_ref_per_exon_CAGE, y = ratio_alt_ref_per_exon_RNASEQ)
) +
  rasterize(geom_point(size = 1, alpha = 0.2, color = "darkgrey")) +
  scale_x_log10(labels = function(x) format(x, scientific = FALSE)) +
  scale_y_log10(labels = function(x) format(x, scientific = FALSE)) +
  theme_bw() +
  theme(aspect.ratio = 1) +
  labs(
    title = "Correlation between AG variant effect for CAGE & RNA-seq",
    subtitle = "(Exon 1 only, Without low expressing conditions)"
  ) +
  annotation_logticks()
ggsave(cowplot::plot_grid(p_2, p_3, ncol = 2), file = "plots/cage_rna_seq_correlation_exon_number_dependence.pdf", width = 13, height = 6)
# ggsave(cowplot::plot_grid(p_2, p_3, ncol = 2), file = "plots/cage_rna_seq_correlation_exon_number_dependence.png", width = 13, height = 6)

## Now, make a violin plot of only downstream exons that were untouched
# start with the ratios
last_exon_varied <- ratios |>
  filter(exon_varied == TRUE) |>
  slice_max(order_by = exon_number, by = ENSEMBL) |>
  select(ENSEMBL, exon_dist) |>
  setNames(c("ENSEMBL", "dist_of_last_exon_varied"))
ratio_distal_exons <- ratios |>
  filter(!exon_varied) |>
  select(ratio_alt_ref_per_exon_avg, exon_number, ENSEMBL, exon_varied, exon_dist) |>
  left_join(last_exon_varied, by = "ENSEMBL") |>
  mutate(dist_from_last_exon_varied = exon_dist - dist_of_last_exon_varied) |>
  dplyr::mutate(dist_from_last_exon_varied_binned = cut(dist_from_last_exon_varied,
    # breaks = c(0, 300, 1000, 3000, 10000, 30000, 100000, 300000, Inf),
    # labels = c("300bp", "1kb", "3kb", "10kb", "30kb", "100kb", "300kb", ">300kb")
    breaks = c(0, 300, 1000, 10000, 25000, 50000, 75000, 100000, Inf),
    labels = c("0-300bp", "0.3-1kb", "1-2.5kb", "2.5-5kb", "5-10kb", "10-30kb", "30-100kb", ">300kb")
  ))
labels_used <- c("0-300bp", "0.3-1kb", "1-2.5kb", "2.5-5kb", "5-10kb", "10-30kb", "30-100kb", ">300kb")
stat_testings <- purrr::map(.f = \(x) c(labels_used[x], labels_used[x+1]), .x = seq_along(labels_used[-1]))

p_violin <- ggplot(ratio_distal_exons, aes(dist_from_last_exon_varied_binned, y = ratio_alt_ref_per_exon_avg)) +
  geom_violin(fill = "grey", draw_quantiles = c(0.5), scale = "area") +
  scale_y_continuous(limits = c(-0.05,1), oob = scales::squish) +
  stat_compare_means(comparisons = stat_testings,
    method = "wilcox",
    method.args = list(alternative = "less")
  ) +
  stat_summary(fun.data = count_data, geom = "text" ) +
  theme_bw() +
  theme(aspect.ratio = 0.7) +
  labs(
    title = "Underestimated effect-size by Alpha Genome at distal exons",
    x = "Distance of downstream exons from the last sequence-disrupted exon",
    y = "Ratio ALT/REF mean predicted"
  )
ggsave(p_violin, file = "plots/Exon_dependent_prediction_of_alpha_genome_distance.pdf", width = 8, height = 5)
