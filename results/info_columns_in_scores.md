# Interpreting the columns in */scores_{cage/rna_seq}.tsv

Below is a description of all the columns in the TSV files located in the files `*/scores_*.tsv`

## Columns in the */scores_cage.tsv

1. name = Name of the AlphaGenome track
2. strand = Predicted strand
3. Assay title = Name of the AlphaGenome assay
4. ontology_curie = Tissue id
5. biosample_name = Name of the tissue
6. biosample_type = Type of the bio sample (only tissues were included)
7. data_source = AlphaGenome data source
8. nonzero_mean = AlphaGenome-calculated non-zero mean of the score
9. variant_id = Coordinate of the disrupted promoter region (ENSEMBL ID of the assocated gene)
10. ENSEMBL = ENSEMBL ID of the gene, whose promoter region was disrupted
11. ref_sum_cage = The sum of the CAGE signal for the reference sequence within the cage scoring interval
12. alt_sum_cage = THe sum of the CAGE signal for the ALT (promoter-disrupted) sequence within the cage scoring interval
13. diff_log_sum_cage = log2(alt_sum_cage + 1)/log2(ref_sum_cage + 1), calculated as:

    ```python
    score_cage_df["diff_log_sum_cage"] = np.log2((score_cage_df["alt_sum_cage"] + 1) / (score_cage_df["ref_sum_cage"] + 1))
    ```

## Columns in the */scores_rna_seq.tsv

1. name = Name of the AlphaGenome track
2. strand =  Predicted strand
3. Assay title =  Name of the AlphaGenome assay
4. ontology_curie =  Tissue id
5. biosample_name =  Name of the tissue
6. biosample_type =  Type of the biosample (only tissues were included)
7. biosample_life_stage =  Life stage of the biosample
8. data_source =  Data source
9. endedness =  Type of the predicted rna_seq data
10. genetically_modified = Genetically modified status of the sample
11. nonzero_mean = AlphaGenome-calculated non-zero mean of the score
12. variant_id = Coordinate of the disrupted promoter region (ENSEMBL ID of the assocated gene)
13. ENSEMBL = ENSEMBL ID of the gene, whose promoter region was disrupted
14. ref_mean_rna_seq = The mean of the RNASEQ signal for the REF sequence within the RNASEQ scoring interval
15. alt_mean_rna_seq = The mean of the RNASEQ signal for the ALT sequence within the RNASEQ scoring interval
16. diff_log_mean_rna_seq = As above for CAGE, log2((alt_mean_rna_seq + 1)/(ref_mean_rna_seq + 1))
17. ref_exon_mean_rna_seq = The mean of the RNASEQ signal for the REF sequence within the (scored) exons (reported across all scored exons)
18. alt_exon_mean_rna_seq = The mean of the RNASEQ signal for the ALT sequence within the (scored) exons (reported across all scored exons)
19. diff_log_exon_mean_rna_seq = As above, log2((alt_exon_mean_rna_seq + 1)/(ref_exon_mean_rna_seq + 1))
20. ref_mean_per_exon_rna_seq = The mean of the RNASEQ signal for the REF sequence within the (scored) exons (reported per scored exon)
21. alt_mean_per_exon_rna_seq = The mean of the RNASEQ signal for the ALT sequence within the (scored) exons (reported per scored exon)
22. exon_starts = The start coordinates of exons
23. exon_ends = The end coordinates of exons
