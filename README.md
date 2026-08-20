# go_pipeline

Scripts for the GO (Gene Ontology) location hierarchy project: building a
curated Level 4 / Level 5 cellular-component "bucket" hierarchy from GO CC
terms, mapping human proteins to those buckets, and exploring the results
(fuzzy bucket lookup, dendrograms, Human Protein Atlas protein-class
breakdowns).

## Contents

- `build_bucket_definitions.py`, `bucket_definitions.json` — curated bucket
  hierarchy definitions.
- `layer1_fuzzy_match.py`, `layer2_tree_builder.py`, `layer4_llm_explanation.py`
  — pipeline stages for matching, tree building, and LLM-based explanation.
- `bucket_lookup.py` — reverse lookup CLI: given a free-text Level 4/5 bucket
  label (e.g. "axon"), fuzzy-matches it and returns:
  - `--terms`: the GO CC terms assigned to that bucket
  - `--genes`: the human proteins/genes annotated to that bucket
    - `--by-class`: break the gene list down by HPA protein class (console table)
    - `--plot PNG_PATH`: save that breakdown as a bar chart PNG
    - `--output CSV_PATH`: save the matched terms/genes to a CSV file
- `protein_pipeline.py`, `protein_pipeline_2.py`, `protein_dendrogram.py`,
  `Parse uniprot table.py`, `Make tall.py`, `Flatten HPA file.py` — supporting
  data-prep and visualization scripts.

## Data files (not tracked in this repo)

These are large reference/data inputs kept locally next to the scripts
(see `.gitignore`) rather than committed to GitHub:

- `data/go-basic.obo`, `data/location_primary_assignment.csv`,
  `data/uniprot_human_go_cc_*.csv`
- `proteinatlas_flat.tsv` (Human Protein Atlas flat export, used by
  `bucket_lookup.py --by-class` / `--plot`)
- `hgnc_complete_set.csv` / `.xlsx`

Generated per-gene outputs (`*_dendrogram.png`, `*_dendrogram_explanation.txt`)
are also excluded since they're regenerable from the scripts above.

## Requirements

```
anthropic>=0.40.0
rdflib>=7.0.0
rapidfuzz>=3.0.0
matplotlib
```

## Example usage

```
python bucket_lookup.py "synapse" --genes
python bucket_lookup.py "axon" --genes --by-class
python bucket_lookup.py "axon" --genes --plot axon_protein_classes.png --output axon_genes.csv
```
