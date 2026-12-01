# Readme

This repository contains files and input data required to reproduce the results presented in our [manuscript](https://doi.org/10.64898/2026.11.06.764851)

1. The scripts used for all steps of the analysis can be found in [scripts](./scripts) and [plotting](./plotting)
2. Input data used as the starting point for the analysis and some preprocessed are downloadable at [figshare](https://doi.org/10.6084/m9.figshare.35172679). The following three TSV files contain all the promoter-disrupting variants analysed in the study and can be used as input for the [score_cage_n_rna_seq_alphagenome.py](./scripts/score_cage_n_rna_seq_alphagenome.py) script to score these variants.

   - prom_variants_to_test_N_repl.tsv
   - prom_variants_to_test_GCadj_random.tsv
   - prom_variants_to_test_dinuc_shuffle.tsv

   Note: To reproduce the figures in the manuscript, use the genes listed in these tsv files (and pass them on as `custom_gene_list` in the file `./scripts/link_promoters_to_genes`, instead of random sampling.

3. The predicted scores for the three types of promoter disruptions (Dinucleotide shuffle, GC adjusted random sequence, and N-replacement) are available at [figshare](https://doi.org/10.6084/m9.figshare.35172679).

## Usage of scripts

1. First get representative transcripts, ENCODE promoters, and EPD core promoters using the scripts in [scripts/utils](./scripts/utils)
2. To link promoters to genes: `scripts/link_promoters_to_genes.R`
3. Define the promoter elements and region: `scripts/get_full_promoters_with_regions.R`
4. Define the region for CAGE scoring: `scripts/get_cage_scoring_regions.R`
5. Get the reference sequences for all the promoter regions: `scripts/get_ref_sequences_from_all_regions.R`
6. Create the ALT sequence and a table of promoters with variants to test: `scripts/create_full_promoter_variants_dinuc_shuffle.R` `scripts/create_full_promoter_variants_GCadj_random.R` `scripts/create_full_promoter_variants_N_repl.R`
7. Score the effect of the ALT by submission as variants to alpha genome: `scripts/score_cage_n_rna_seq_alphagenome.py`. Note the script requires a local installation of AlphaGenome. But this can be easily amended to work with cloud API by following the [documentation](https://www.alphagenomedocs.com).
8. Generate plots using scripts in [plotting](./plotting)
