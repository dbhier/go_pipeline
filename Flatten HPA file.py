#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu Aug 20 12:44:09 2026

@author: danielhier
"""

import pandas as pd

path = "/Users/danielhier/Desktop/Student_Projects/GO_location_hierarchy/scripts/go_pipeline/proteinatlas.tsv"
df = pd.read_csv(path, sep="\t")

target = 'Protein class'

# Split the pipe-delimited string into a list per row, then explode so each
# class gets its own row, then strip stray whitespace around each label.
class_counts = (
    df[target]
    .dropna()
    .str.split(',')
    .explode()
    .str.strip()
    .value_counts()
)

print(class_counts)
print(f"\nTotal unique classes: {class_counts.shape[0]}")
target = 'Protein class'

# Explode so each row = one protein + one class (all other columns duplicated
# across each class a protein belongs to)
df_flat = df.copy()
df_flat[target] = df_flat[target].str.split(',')
df_flat = df_flat.explode(target)
df_flat[target] = df_flat[target].str.strip()
df_flat = df_flat.reset_index(drop=True)

print(df_flat.shape)
print(df_flat.head(10))



target = 'Protein class'

# Classes to keep (excludes disease/drug-target/cancer-related annotation
# categories, keeping the more "functional/molecular" class labels)
keep_classes = [
    "Predicted intracellular proteins",
    "Predicted membrane proteins",
    "Enzymes",
    "Plasma proteins",
    "Metabolic proteins",
    "Transporters",
    "Essential proteins",
    "Predicted secreted proteins",
    "Transcription factors",
    "G-protein coupled receptors",
    "CD markers",
    "RAS pathway related proteins",
    "Immunoglobulin genes",
    "T-cell receptor genes",
    "Ribosomal proteins",
    "Voltage-gated ion channels",
    "Nuclear receptors",
    "RNA polymerase related proteins",
    "Blood group antigen proteins",
    "Citric acid cycle related proteins",
]

df_filtered = df_flat[df_flat[target].isin(keep_classes)].reset_index(drop=True)

print(df_filtered.shape)
print(df_filtered[target].value_counts())

# Save the flattened version for downstream use
out_path = "/Users/danielhier/Desktop/Student_Projects/GO_location_hierarchy/scripts/go_pipeline/proteinatlas_flat.tsv"
df_filtered.to_csv(out_path, sep="\t", index=False)