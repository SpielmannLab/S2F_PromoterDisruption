#!/usr/bin/env python
import os
import pickle
from pathlib import Path
import warnings

import pandas as pd
from alphagenome.data import genome
from alphagenome.models import dna_client, dna_output, variant_scorers
from alphagenome_research.model import dna_model
from dotenv import load_dotenv
from huggingface_hub import login
from tqdm import tqdm

print("Now loaded all the libraries")

# Log in to huggingface (this works, because we set the MY_TOKEN_PATH env variable in the shell)
load_dotenv(dotenv_path=Path(os.environ["MY_TOKEN_PATH"]))
login()
print("Now logged in to HuggingFace")

# Set up a dna_model (which is a server)
model = dna_model.create_from_huggingface("all_folds")
print("Started the dna_model")

available_ontologies_shared = pd.read_csv(
    "../input/alphagenome_available_ontologies_shared.tsv", sep="\t"
)
selected_ontologies = (
    available_ontologies_shared[
        (available_ontologies_shared.biosample_type == "tissue")
        & (
            ~available_ontologies_shared["Assay title_rnaseq"].str.contains(
                "total RNA-seq"
            )
        )
    ]
    .copy()
    .reset_index(drop=True)
)

# Gather arguments
ontology_required = set(selected_ontologies["ontology_curie"])
# Gather arguments
# ontology_required = "UBERON:0000955" # For testing just the brain

# Load the variants
vcf = pd.read_csv("prom_variants_to_get_tracks.tsv", sep="\t")

# Parse organism specification.
organism = "human"
organism_map = {
    "human": dna_model.Organism.HOMO_SAPIENS,
    "mouse": dna_model.Organism.MUS_MUSCULUS,
}
organism = organism_map[organism]

# Predict tracks for variants in the VCF file.
tracks = []
variants = []
cage_scoring_intervals = []
rna_seq_scoring_intervals = []

for i, vcf_row in tqdm(vcf.iterrows()):

    variant = genome.Variant(
        chromosome=str(vcf_row.seqnames),
        position=int(vcf_row.start),
        reference_bases=vcf_row.ref_seq,
        alternate_bases=vcf_row.alt_seq,
        name=vcf_row.variant_id,
    )

    cage_interval = genome.Interval(
        chromosome=str(vcf_row.seqnames),
        strand=vcf_row.cage_score_strand,
        start=vcf_row.cage_score_start,
        end=vcf_row.cage_score_end,
    )

    rna_seq_interval = genome.Interval(
        chromosome=str(vcf_row.seqnames),
        strand=vcf_row.rna_score_strand,
        start=vcf_row.rna_score_start,
        end=vcf_row.rna_score_end,
    )

    # Predict the track - for scoring ref and alt alleles in CAGE and RNA. Variant scorers does not give you this.
    # Supported are 16KB, 100KB, 500KB and 1MB - Lets keep 500kb. Should be sufficient
    # 16KB is sufficient for CAGE, but lets do more for RNA_SEQ
    interval_to_predict = cage_interval.resize(dna_client.SEQUENCE_LENGTH_500KB).shift(
        # 200000 ( for output_some_70_variants and output_with_per_exon_score)
        50000 # (for output_with_more_centered_variant)
    )
    cage_scoring_interval = cage_interval.intersect(interval_to_predict)
    rna_seq_scoring_interval = rna_seq_interval.intersect(interval_to_predict)

    # Now predict the tracks
    track = model.predict_variant(
        interval=interval_to_predict,
        variant=variant,
        ontology_terms=ontology_required,
        requested_outputs=[dna_model.OutputType.CAGE,
                           dna_model.OutputType.RNA_SEQ],
    )
    tracks.append(track)
    # also save the variants
    variants.append(variant)
    cage_scoring_intervals.append(cage_scoring_interval)
    rna_seq_scoring_intervals.append(rna_seq_scoring_interval)

# Now save the results in binary pickle format
with open("subset_tracks_cage_n_rna_seq.pkl", "wb") as outp:
    pickle.dump(tracks, outp, pickle.HIGHEST_PROTOCOL)
with open("scored_intervals_rna_seq.pkl", "wb") as outp:
    pickle.dump(rna_seq_scoring_intervals, outp, pickle.HIGHEST_PROTOCOL)
with open("scored_intervals_cage.pkl", "wb") as outp:
    pickle.dump(cage_scoring_intervals, outp, pickle.HIGHEST_PROTOCOL)
with open("subset_variants.pkl", "wb") as outp:
    pickle.dump(variants, outp, pickle.HIGHEST_PROTOCOL)
