import scanpy as sc
import csv
import yaml
import numpy as np
import matplotlib.pyplot as plt
import scipy.sparse
from pathlib import Path

project_dir = Path(__file__).resolve().parent
accessory_dir = project_dir / "Accessory Data"
figures_dir = project_dir / "figures"
figures_dir.mkdir(parents=True, exist_ok=True)

# Hybrid exports: rasterize dense Scanpy UMAP scatter layers, not text.
# Dotplots remain vector graphics; custom UMAP scatters are rasterized below.
sc.set_figure_params(scanpy=False, vector_friendly=True, dpi_save=600)
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 8,
    "axes.labelsize": 8,
    "axes.titlesize": 9,
    "axes.linewidth": 0.6,
    "xtick.labelsize": 8,
    "ytick.labelsize": 8,
    "legend.fontsize": 8,
    "pdf.fonttype": 42,
    "pdf.compression": 9,
    "svg.fonttype": "none",
    "svg.image_inline": True,
    "savefig.dpi": 600,
    "savefig.facecolor": "white"
})

def save_figure(fig, path):
    path = Path(path)
    for extension in [".pdf", ".svg"]:
        fig.savefig(path.with_suffix(extension), bbox_inches="tight", dpi=600)



# Manuscript UMAPs: identical 70 mm square plotting areas.
# The extra canvas on the right is reserved for the complete-figure legend.
def manuscript_umap():
    fig = plt.figure(figsize=(6.5, 3.5), facecolor="white")
    side = 70 / 25.4
    ax = fig.add_axes([0.45 / 6.5, 0.45 / 3.5, side / 6.5, side / 3.5])
    return fig, ax


def format_umap(ax, coordinates):
    ax.set(xlabel="UMAP 1", ylabel="UMAP 2", xticks=[], yticks=[])
    ax.grid(False)
    # Match limits and geometry between cell-type and expression panels.
    for values, setter in zip(coordinates.T, [ax.set_xlim, ax.set_ylim]):
        lo, hi = values.min(), values.max()
        pad = 0.05 * (hi - lo) if hi > lo else 0.5
        setter(lo - pad, hi + pad)
    for spine in ax.spines.values():
        spine.set_visible(True)
        spine.set_linewidth(0.6)


def export_region(fig, path, artists):
    from matplotlib.transforms import Bbox
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    boxes = [artist.get_tightbbox(renderer) for artist in artists]
    bounds = Bbox.union([box for box in boxes if box is not None])
    bounds = bounds.transformed(fig.dpi_scale_trans.inverted()).padded(0.04)
    for extension in [".pdf", ".svg"]:
        fig.savefig(Path(path).with_suffix(extension), bbox_inches=bounds, dpi=600)


def export_umap_parts(fig, ax, legend, path):
    path = Path(path)
    # save_figure(fig, path)  # Optional combined figure
    export_region(fig, path.with_stem(path.stem + "_legend"), [legend])
    legend.set_visible(False)
    export_region(fig, path.with_stem(path.stem + "_panel"), [ax])
    plt.close(fig)


def plot_cell_types(adata, color, path):
    fig, ax = manuscript_umap()
    sc.pl.umap(adata, color=color, title="", ax=ax,
               legend_loc="right margin", legend_fontsize=8, show=False)
    format_umap(ax, adata.obsm["X_umap"])
    export_umap_parts(fig, ax, ax.get_legend(), path)


# Load the processed data -- Load only the dataset you want to plot
adata = sc.read_h5ad(project_dir / "Data Files" / "Mouse_Census_Brain_PP.h5ad")

# Load the gene dictionary from the updated CSV file
gene_dict = {}
alignment_path = accessory_dir / "kegg_biomart_alignment.csv"
if not alignment_path.is_file():
    raise FileNotFoundError(f"{alignment_path} missing; run KEGG BioMart Alignment.py first")
with open(alignment_path, newline='') as file:
    reader = csv.DictReader(file)  # Use DictReader to handle column names
    for row in reader:
        gene_dict[row['gene']] = row['ensembl_gene_id']  # Map 'gene' to 'ensembl_gene_id'

if not gene_dict:
    raise ValueError("Gene alignment CSV is empty; rerun KEGG BioMart Alignment.py")

# Change .var index
adata.var.set_index("feature_id", inplace=True)
adata.raw.var.set_index("feature_id", inplace=True)

# Load the tissue type dictionary from the yaml file
with open(accessory_dir / "Cell Type Groupings.yaml", "r") as file:
    cell_type_group = yaml.safe_load(file)

# Map cell types to groups
adata.obs['cell_type_group'] = 'Other'
for group, cell_types in cell_type_group.items():
    adata.obs.loc[adata.obs['cell_type'].isin(cell_types), 'cell_type_group'] = group


#%%
'''
UMAP Plotting
This code will plot UMAP for the processed data and color the points by cell type and tissue type.
'''

# Plot UMAP colored by cell type
# Retain the complete whole-brain cell-type overview.
fig, ax = manuscript_umap()
sc.pl.umap(adata, color="cell_type", title="", ax=ax,
           legend_loc="right margin", legend_fontsize=8, show=False)
format_umap(ax, adata.obsm["X_umap"])
save_figure(fig, figures_dir / "umap_cell-type.pdf")
plt.close(fig)

# Plot the UMAP colored by tissue type
plot_cell_types(adata, "cell_type_group", figures_dir / "umap_cell-type-group.pdf")

#%%
'''
UMAP Plot – Comparing Gene Expression
This code will plot UMAP for the processed data and color the points by gene expression.

The function `plot_gene_expression` takes two gene keys and a dictionary mapping Ensembl gene IDs to gene names.
It generates a UMAP plot with a custom colormap based on the expression levels of the two genes.
The function also creates a legend showing the expression levels of both genes.
The UMAP plot is saved to a specified path if provided.
'''


# noinspection PyTypeChecker
def umap_gene_expression(adata, disease, gene1, gene2, gene_dict, save_path=None):
    """
    Creates a UMAP visualization of two genes' expression patterns across cells with a custom colormap.

    This function plots cells on a UMAP projection and colors each cell based on the relative expression
    of two genes, using a bivariate color scheme:
    - Red: High expression of gene1, low expression of gene2
    - Blue: Low expression of gene1, high expression of gene2
    - Purple: High expression of both genes
    - White/light gray: Low expression of both genes

    Parameters
    ----------
    adata : AnnData
        AnnData object containing single-cell RNA-seq data with UMAP coordinates in adata.obsm['X_umap'].
    disease : str
        The disease state to subset (e.g., 'AKI', 'CKD', 'Reference').
    gene1 : str
        Name of the first gene to visualize (will be mapped to red).
    gene2 : str
        Name of the second gene to visualize (will be mapped to blue).
    gene_dict : dict
        Dictionary mapping gene names to Ensembl IDs for lookup in the expression matrix.
    save_path : str, optional
        Path to save the figure. If None, the figure is displayed but not saved.

    Returns
    -------
    None
        The function displays or saves the plot but doesn't return any values.

    Notes
    -----
    - Expression values are min-max normalized for each gene before visualization
    - A small legend is added showing the bivariate color scale
    - The function handles both sparse and dense expression matrices
    """

    # Subset data based on disease type
    adata = adata[adata.obs['disease'] == disease, :].copy()

    if adata.n_obs == 0:
        raise ValueError(f"No cells found for disease state {disease!r}")

    # Fetch Ensembl ID from dictionary or return original gene name
    def get_ensembl_id(gene_name):
        return gene_dict.get(gene_name, gene_name)

    # Extract and flatten gene expression values
    def get_expression(ensembl_id):
        if ensembl_id not in adata.var_names:
            raise ValueError(f"Gene identifier {ensembl_id!r} not found in expression matrix")
        exp = adata[:, ensembl_id].X
        return exp.toarray().ravel() if scipy.sparse.issparse(exp) else exp.ravel()

    # Compute RGB color mapping from normalized expressions
    def compute_colors(x_scatter, y_scatter, white_val=0.9):
        w = (1 - x_scatter) * (1 - y_scatter)
        r = x_scatter * (1 - y_scatter)
        b = (1 - x_scatter) * y_scatter
        p = x_scatter * y_scatter
        return np.clip(np.column_stack([
            white_val * w + r + p,  # Red
            white_val * w,          # Green
            white_val * w + b + p   # Blue
        ]), 0, 1)

    # Get Ensembl IDs and expressions for both genes
    gene1_ensembl = get_ensembl_id(gene1)
    gene2_ensembl = get_ensembl_id(gene2)
    g1_vals = get_expression(gene1_ensembl)
    g2_vals = get_expression(gene2_ensembl)

    # Normalize the gene expressions
    g1_min, g1_max = g1_vals.min(), g1_vals.max()
    g2_min, g2_max = g2_vals.min(), g2_vals.max()
    if g1_max == g1_min or g2_max == g2_min:
        raise ValueError(f"Cannot min-max normalize constant expression: {gene1} or {gene2}")
    g1_scaled = (g1_vals - g1_min) / (g1_max - g1_min)
    g2_scaled = (g2_vals - g2_min) / (g2_max - g2_min)

    # Compute the scatter plot colors
    scatter_colors = compute_colors(g1_scaled, g2_scaled)

    # Plot setup
    fig, ax_umap = manuscript_umap()
    ax_umap.set_facecolor('white')

    # Scatter plot of UMAP results
    ax_umap.scatter(
        adata.obsm['X_umap'][:, 0], adata.obsm['X_umap'][:, 1],
        c=scatter_colors, s=0.75, alpha=1.0, rasterized=True
    )

    # Set title and axis labels
    ax_umap.set_xlabel('UMAP 1')
    ax_umap.set_ylabel('UMAP 2')
    ax_umap.grid(False)
    ax_umap.set_xticks([])
    ax_umap.set_yticks([])

    # Customize axes and figure spines
    for spine in ax_umap.spines.values():
        spine.set_visible(True)
        spine.set_color('black')
        spine.set_linewidth(0.6)

    format_umap(ax_umap, adata.obsm["X_umap"])
    # Place the color scale outside the cell cloud.
    ax_legend = fig.add_axes([3.75 / 6.5, 1.1 / 3.5, 0.85 / 6.5, 0.85 / 3.5])

    # Create a mesh grid for the legend's expression levels
    x_lin = np.linspace(g1_min, g1_max, 100)
    y_lin = np.linspace(g2_min, g2_max, 100)
    X_leg_scaled, Y_leg_scaled = np.meshgrid((x_lin - g1_min) / (g1_max - g1_min),
                                             (y_lin - g2_min) / (g2_max - g2_min))

    # Display the color scale
    ax_legend.imshow(compute_colors(X_leg_scaled.ravel(), Y_leg_scaled.ravel()).reshape(100, 100, 3),
                     origin='lower', aspect='auto', extent=[g1_min, g1_max, g2_min, g2_max])

    # Set legend labels
    g1_ticks = np.linspace(g1_min, g1_max, num=2)
    g2_ticks = np.linspace(g2_min, g2_max, num=2)

    ax_legend.set_xticks(g1_ticks)
    ax_legend.set_yticks(g2_ticks)
    ax_legend.set_xticklabels([f"{val:.2f}" for val in g1_ticks], fontsize=8)
    ax_legend.set_yticklabels([f"{val:.2f}" for val in g2_ticks], fontsize=8)

    ax_legend.set_xlabel(gene1, fontsize=8, fontstyle='italic')
    ax_legend.set_ylabel(gene2, fontsize=8, fontstyle='italic')
    ax_legend.grid(False)

    for spine in ax_legend.spines.values():
        spine.set_visible(True)
        spine.set_color('black')
        spine.set_linewidth(0.6)

    # Save or show plot
    if save_path:
        export_umap_parts(fig, ax_umap, ax_legend, save_path)
    else:
        plt.show()

disease = 'normal' # Choose the disease you want to plot (AKI, CKD, Reference)

# # Plot UMAP of C3 and CFH expression
umap_gene_expression(adata, f"{disease}", "Cfh", "C3", gene_dict, save_path=figures_dir / f"{disease}_umap_CFHvC3.pdf")

# Plot UMAP of CFH and C3ar1 expression
# umap_gene_expression(adata, f"{disease}", "Cfh", "C3ar1", gene_dict, save_path=figures_dir / f"{disease}_umap_CFHvC3ar1.pdf")

# Plot UMAP of CFH and C5ar1 expression
# umap_gene_expression(adata, f"{disease}", "Cfh", "C5ar1", gene_dict, save_path=figures_dir / f"{disease}_umap_CFHvC5ar1.pdf")

# Plot UMAP of CFH and C1qa expression
# umap_gene_expression(adata, f"{disease}", "Cfh", "C1qa", gene_dict, save_path=figures_dir / f"{disease}_umap_CFHvC1qa.pdf")

# Plot UMAP of CFH and C1qb expression
# umap_gene_expression(adata, f"{disease}", "Cfh", "C1qb", gene_dict, save_path=figures_dir / f"{disease}_umap_CFHvC1qb.pdf")

# Plot UMAP of CFH and C4a expression
# umap_gene_expression(adata, f"{disease}", "Cfh", "C4a", gene_dict, save_path=figures_dir / f"{disease}_umap_CFHvC4a.pdf")
