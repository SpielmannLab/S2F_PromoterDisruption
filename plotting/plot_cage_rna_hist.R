library(dplyr)
library(ggplot2)

cage_dinuc <- read.table("../output_with_dinucleotide_shuffling/scores_cage.tsv", header = TRUE, sep = "	") |>
  select(ref_sum_cage, alt_sum_cage, ENSEMBL, ontology_curie) |>
  dplyr::rename("Dinucleotide_Shuffle" = "alt_sum_cage") |>
  dplyr::rename("REF" = "ref_sum_cage")
cage_n <- read.table("../output_with_promoter_variant_N/scores_cage.tsv", header = TRUE, sep = "	") |>
  select(alt_sum_cage, ENSEMBL, ontology_curie) |>
  dplyr::rename("N_Replacement" = "alt_sum_cage" )
cage_rand <- read.table("../output_with_random_sequence/scores_cage.tsv", header = TRUE, sep = "	") |>
  select(alt_sum_cage, ENSEMBL, ontology_curie) |>
  dplyr::rename("Random_Base_Replacement" = "alt_sum_cage")

levels <- rev(c("N_Replacement", "Random_Base_Replacement", "Dinucleotide_Shuffle", "REF"))
cage <- inner_join(cage_dinuc, cage_n, by = c("ontology_curie", "ENSEMBL")) |>
  inner_join(cage_rand, by = c("ontology_curie", "ENSEMBL")) |>
  tidyr::pivot_longer(cols = all_of(levels), names_to = "variant", values_to = "sum_cage") |>
  mutate(variant = factor(variant, levels = levels))

rna_seq_dinuc <- read.table("../output_with_dinucleotide_shuffling/scores_rna_seq.tsv", header = TRUE, sep = "	") |>
  select(ref_exon_mean_rna_seq, alt_exon_mean_rna_seq, ENSEMBL, ontology_curie, Assay.title) |>
  dplyr::rename("Dinucleotide_Shuffle" = "alt_exon_mean_rna_seq") |>
  dplyr::rename("REF" = "ref_exon_mean_rna_seq")
rna_seq_n <- read.table("../output_with_promoter_variant_N/scores_rna_seq.tsv", header = TRUE, sep = "	") |>
  select(alt_exon_mean_rna_seq, ENSEMBL, ontology_curie, Assay.title) |>
  dplyr::rename("N_Replacement" = "alt_exon_mean_rna_seq" )
rna_seq_rand <- read.table("../output_with_random_sequence/scores_rna_seq.tsv", header = TRUE, sep = "	") |>
  select(alt_exon_mean_rna_seq, ENSEMBL, ontology_curie, Assay.title) |>
  dplyr::rename("Random_Base_Replacement" = "alt_exon_mean_rna_seq")

levels <- rev(c("N_Replacement", "Random_Base_Replacement", "Dinucleotide_Shuffle", "REF"))
rna_seq <- inner_join(rna_seq_dinuc, rna_seq_n, by = c("ontology_curie", "ENSEMBL", "Assay.title")) |>
  inner_join(rna_seq_rand, by = c("ontology_curie", "ENSEMBL", "Assay.title")) |>
  tidyr::pivot_longer(cols = all_of(levels), names_to = "variant", values_to = "mean_rna_seq") |>
  mutate(variant = factor(variant, levels = levels))

responder_gene <- "ENSG00000187045"
responder_ontology <- "UBERON:0002107"
ensembl_ids <- list(CBX2 = "ENSG00000173894", ARMC5 =  "ENSG00000140691")
ontologies <- list(CBX2 = "UBERON:0001013", ARMC5 = "UBERON:0000473")
non_responder_gene <- ensembl_ids$CBX2 # ARMC5
non_responder_ontology <- ontologies$CBX2

# Extract cage signals for the gene of interest
cage_responder <- filter(cage, ENSEMBL == responder_gene) |>
  filter(ontology_curie == responder_ontology)
cage_non_responder <- filter(cage, ENSEMBL == non_responder_gene) |>
  filter(ontology_curie == non_responder_ontology)
p_cage <- ggplot(cage, aes(x = sum_cage, fill = variant, y = after_stat(count))) +
  geom_density(alpha = 0.5) +
  scale_fill_brewer(palette = "Set2", direction = 1) +
  scale_x_log10(limits = c(1E-1, 7E4)) +
  ylab("Count (genes x tissues)") +
  xlab("CAGE score") +
  theme_bw() +
  # geom_vline(data = cage_responder, mapping = aes(xintercept = sum_cage, color = variant), linetype = 1, linewidth = 2) +
  # geom_vline(data = cage_non_responder, mapping = aes(xintercept = sum_cage, color = variant), linetype = 2, linewidth = 1) +
  # scale_color_brewer(palette = "Set2", direction = 1) +
  theme(aspect.ratio = 0.6, panel.grid.minor = element_blank())

# Extract RNA signals for the gene of interest
rna_seq_responder <- filter(rna_seq, ENSEMBL == responder_gene) |>
  filter(ontology_curie == responder_ontology) |>
  filter(Assay.title == "polyA plus RNA-seq")
rna_seq_non_responder <- filter(rna_seq, ENSEMBL == non_responder_gene) |>
  filter(ontology_curie == non_responder_ontology) |>
  filter(Assay.title == "polyA plus RNA-seq")
p_polya <- ggplot(filter(rna_seq, Assay.title == "polyA plus RNA-seq"), aes(x = mean_rna_seq, fill = variant, y = after_stat(count))) +
  geom_density(alpha = 0.5) +
  scale_fill_brewer(palette = "Set2", direction = 1) +
  scale_x_log10(limits = c(1E-5, 7)) +
  ylab("Count (genes x tissues)") +
  xlab("RNA-SEQ (PolyA) score (mean across exons)") +
  theme_bw() +
  # geom_vline(data = rna_seq_responder, mapping = aes(xintercept = mean_rna_seq, color = variant), linetype = 1, linewidth = 2) +
  # geom_vline(data = rna_seq_non_responder, mapping = aes(xintercept = mean_rna_seq, color = variant), linetype = 2, linewidth = 1) +
  # scale_color_brewer(palette = "Set2", direction = 1) +
  theme(aspect.ratio = 0.6, panel.grid.minor = element_blank())

rna_seq_responder <- filter(rna_seq, ENSEMBL == responder_gene) |>
  filter(ontology_curie == responder_ontology) |>
  filter(Assay.title == "total RNA-seq")
rna_seq_non_responder <- filter(rna_seq, ENSEMBL == non_responder_gene) |>
  filter(ontology_curie == non_responder_ontology) |>
  filter(Assay.title == "total RNA-seq")
p_total <- ggplot(filter(rna_seq, Assay.title == "total RNA-seq"), aes(x = mean_rna_seq, fill = variant, y = after_stat(count))) +
  geom_density(alpha = 0.5) +
  scale_fill_brewer(palette = "Set2", direction = 1) +
  scale_x_log10(limits = c(1E-5, 7)) +
  ylab("Count (genes x tissues)") +
  xlab("RNA-SEQ (total) score") +
  theme_bw() +
  # geom_vline(data = rna_seq_responder, mapping = aes(xintercept = mean_rna_seq, color = variant), linetype = 1, linewidth = 2) +
  # geom_vline(data = rna_seq_non_responder, mapping = aes(xintercept = mean_rna_seq, color = variant), linetype = 2, linewidth = 1) +
  # scale_color_brewer(palette = "Set2", direction = 1) +
  theme(aspect.ratio = 0.6, panel.grid.minor = element_blank())

ggsave(p_cage, file = "cage_score_distribution.pdf", width = 8, height = 4)
ggsave(p_polya, file = "polya_score_distribution.pdf", width = 8, height = 4)
ggsave(p_total, file = "total_score_distribution.pdf", width = 8, height = 4)
ggsave(cowplot::plot_grid(p_cage, p_polya, p_total, nrow = 1), file = "score_distributions.pdf", width = 15, height = 4)
