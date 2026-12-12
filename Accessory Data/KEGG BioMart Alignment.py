# BioMart CSV to find Ensembl IDs from KEGG Query
import pandas as pd
from pathlib import Path

accessory_dir = Path(__file__).resolve().parent

# Load the KEGG genes CSV
kegg_file = accessory_dir / "GSE207128_mouse_complement_cascade_genes.csv"
if not kegg_file.is_file():
    raise FileNotFoundError(f"{kegg_file} missing; run KEGG Pathways.py first")
kegg_df = pd.read_csv(kegg_file)

# Load the BioMart CSV
biomart_file = accessory_dir / "biomart_mmusculus.csv"
if not biomart_file.is_file():
    raise FileNotFoundError(f"{biomart_file} missing; run BioMart Query.py first")
biomart_df = pd.read_csv(biomart_file)
if kegg_df.empty or biomart_df.empty:
    raise ValueError("Input gene mapping CSV is empty; rerun the corresponding query")

# Merge the KEGG and BioMart data on the gene name
merged_df = pd.merge(kegg_df, biomart_df, left_on='gene', right_on='external_gene_name', how='inner')

if merged_df.empty:
    raise ValueError("No matching gene symbols between KEGG and BioMart")

# Save the merged data to a new CSV
output_file = accessory_dir / "kegg_biomart_alignment.csv"
merged_df.to_csv(output_file, index=False)

print(f"✅ Merged data saved to: {output_file}")
