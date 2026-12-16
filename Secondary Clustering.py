import scanpy as sc
import pandas as pd
import numpy as np
import yaml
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


# Clustering parameters (adjust resolution after reviewing the marker plots)
resolution = 0.5
random_seed = 42

# Use the original cell type groupings
with open(accessory_dir / "Cell Type Groupings.yaml") as file:
    cell_type_groups = yaml.safe_load(file)

# Use the complete BioMart annotation, not just the complement pathway genes
biomart = pd.read_csv(accessory_dir / "biomart_mmusculus.csv").dropna(
    subset=["ensembl_gene_id", "external_gene_name"]
)
gene_symbols = biomart.drop_duplicates("ensembl_gene_id").set_index(
    "ensembl_gene_id"
)["external_gene_name"]

# Use the same complement gene mapping as the original UMAP script
alignment = pd.read_csv(accessory_dir / "kegg_biomart_alignment.csv")

# Load in backed mode to avoid reading the entire brain expression matrix into RAM
adata = sc.read_h5ad(
    project_dir / "Data Files" / "Mouse_Census_Brain_PP.h5ad", backed="r"
)

populations = {
    "Microglia": "Microglia and Brain-Resident Macrophages",
    "Vasculature": "Vascular and Meningeal Cells"
}

# Candidate markers for interpreting the subclusters
marker_genes = {
    "Microglia": {
        "Homeostatic": ["P2ry12", "Tmem119", "Sall1", "Cx3cr1", "Hexb"],
        "Reactive-like": ["Apoe", "Trem2", "Lpl", "Cst7", "Spp1"],
        "Interferon": ["Isg15", "Ifit1", "Ifit3", "Irf7"],
        "Proliferative": ["Mki67", "Top2a"],
        "Inflammatory": ["Il1b", "Ccl3", "Ccl4"],
        "Border macrophage": ["Mrc1", "Lyve1", "Cd163", "Pf4", "Ms4a7"],
        "MHC-II": ["Cd74", "H2-Ab1", "H2-Aa"],
        "Monocyte-like": ["Ccr2", "Ly6c2"]
    },
    "Vasculature": {
        "Endothelial": ["Pecam1", "Cldn5", "Cdh5"],
        "Arterial": ["Bmx", "Efnb2", "Gkn3"],
        "Capillary": ["Mfsd2a", "Slc16a1", "Slc7a5"],
        "Venous": ["Slc38a5", "Nr2f2", "Vcam1"],
        "Pericyte": ["Pdgfrb", "Rgs5", "Cspg4", "Kcnj8", "Abcc9"],
        "Smooth muscle": ["Acta2", "Tagln", "Myh11", "Cnn1"],
        "Fibroblast-like": ["Col1a1", "Col1a2", "Dcn", "Lum", "Pdgfra"]
    }
}

# Suggested marker panels for revised Figure 1 (candidate markers, not assigned identities)
figure_marker_genes = {
    "Microglia": {
        "HM": ["P2ry12", "Tmem119", "Sall1", "Hexb", "Fcrls"],
        "M/M": ["Aif1", "Csf1r", "Cd68", "Lyz2"],
        "BM": ["Mrc1", "Lyve1", "Pf4", "Cd163", "Ms4a7"],
        "RS": ["Apoe", "Lpl", "Spp1", "Trem2", "Cst7"],
        "PM": ["Mki67", "Top2a", "Pcna"]
    },
    "Vasculature": {
        "EC": ["Pecam1", "Cldn5", "Kdr", "Cdh5"],
        "P": ["Pdgfrb", "Rgs5", "Cspg4", "Abcc9", "Kcnj8"],
        "VSM": ["Acta2", "Tagln", "Myh11"],
        "SM": ["Dcn", "Lum", "Col1a1", "Col1a2"],
        "VLM": ["Col3a1", "Col1a1", "Dcn", "Pdgfra"]
    }
}

# Extract and independently cluster each population
for name, group in populations.items():
    print(f"\nProcessing {name}...")

    mask = adata.obs["cell_type"].isin(cell_type_groups[group]).to_numpy()
    if mask.sum() < 20:
        raise ValueError(f"Too few cells for {name}: {mask.sum()}")

    # X already contains normalized, log-transformed expression.
    # Read only selected rows; do not load the redundant raw matrix or old graphs.
    subset = sc.AnnData(
        X=adata[mask, :].X,
        obs=adata.obs.loc[mask].copy(),
        var=adata.var.copy()
    )
    # Remove categories inherited from the full brain dataset that are absent
    # from this subset, so UMAP legends reflect only the cells being plotted.
    for column in ["cell_type", "dataset_id"]:
        subset.obs[column] = subset.obs[column].astype("category").cat.remove_unused_categories()

    subset.var_names = subset.var["feature_id"].astype(str)
    if not subset.var_names.is_unique:
        raise ValueError("Ensembl feature identifiers are not unique")

    # Prefer BioMart symbols: gget's ensembl=True may leave feature_name as an ID.
    symbols = subset.var_names.to_series().map(gene_symbols)
    if "feature_name" in subset.var:
        census_symbols = subset.var["feature_name"].astype("string").replace("", pd.NA)
        symbols = symbols.fillna(census_symbols)
    subset.var["gene_symbol"] = symbols.fillna(subset.var_names.to_series()).astype(str)

    # Resolve complement genes using the same mapping as the original plots.
    for gene in ["Cfh", "C3"]:
        candidates = alignment.loc[alignment["gene"] == gene, "ensembl_gene_id"]
        matches = subset.var_names.intersection(candidates.dropna().astype(str))
        if len(matches) != 1:
            raise ValueError(f"{gene}: expected one mapped feature, found {list(matches)}; "
                             f"alignment candidates: {candidates.tolist()}")
        subset.var.loc[matches[0], "gene_symbol"] = gene

    # Use unique display labels for plotting, retaining the original gene symbols.
    labels = subset.var["gene_symbol"].copy()
    duplicates = labels.duplicated(keep=False)
    labels.loc[duplicates] = labels.loc[duplicates] + " (" + labels.index[duplicates] + ")"
    subset.var["gene_label"] = labels
    print(f"{subset.n_obs:,} cells and {subset.n_vars:,} genes")

    # Keep Ensembl IDs as the index and resolve symbols explicitly
    def get_gene_id(symbol):
        matches = subset.var_names[subset.var["gene_symbol"] == symbol]
        if len(matches) == 1:
            return matches[0]
        if len(matches) > 1:
            print(f"Ambiguous gene symbol {symbol}: {list(matches)}; not choosing arbitrarily")
        return None

    complement_ids = [subset.var_names.intersection(
        alignment.loc[alignment["gene"] == gene, "ensembl_gene_id"].dropna().astype(str)
    )[0] for gene in ["Cfh", "C3"]]
    if any(gene is None for gene in complement_ids):
        raise ValueError("Cfh or C3 could not be uniquely mapped to an Ensembl ID")
    print("Complement gene IDs:", dict(zip(["Cfh", "C3"], complement_ids)))

    # Select variable genes separately within each population.
    # Exclude Cfh and C3 from PCA, but retain them for marker and expression plots.
    batch_count = subset.obs["dataset_id"].nunique()
    sc.pp.highly_variable_genes(
        subset, flavor="seurat", n_top_genes=2000,
        batch_key="dataset_id" if batch_count > 1 else None
    )
    subset.var.loc[complement_ids, "highly_variable"] = False
    n_pcs = min(30, subset.n_obs - 1, int(subset.var["highly_variable"].sum()) - 1)
    if n_pcs < 2:
        raise ValueError(f"Insufficient variable genes for {name}")

    sc.tl.pca(subset, n_comps=n_pcs, zero_center=False,
              mask_var="highly_variable", random_state=random_seed)

    # Reintegrate the datasets within the selected population
    representation = "X_pca"
    if batch_count > 1:
        sc.external.pp.harmony_integrate(
            subset, key="dataset_id", random_state=random_seed
        )
        representation = "X_pca_harmony"

    sc.pp.neighbors(subset, n_neighbors=15, use_rep=representation,
                    random_state=random_seed)
    sc.tl.leiden(subset, resolution=resolution, flavor="igraph",
                 directed=False, n_iterations=2, random_state=random_seed)
    sc.tl.umap(subset, random_state=random_seed)

    print(subset.obs["leiden"].value_counts().sort_index())
    if subset.obs["leiden"].nunique() < 2:
        raise ValueError(f"Only one cluster found for {name}; review clustering resolution")

    # Supplementary UMAP: use the same embedding and Leiden IDs as the dotplot.
    fig, ax = manuscript_umap()
    sc.pl.umap(subset, color="leiden", title="", ax=ax,
               legend_loc="on data", legend_fontsize=8,
               legend_fontweight="bold", legend_fontoutline=1, show=False)
    format_umap(ax, subset.obsm["X_umap"])
    # Match the frameless UMAPs in the assembled manuscript figure.
    ax.set(xlabel="", ylabel="")
    for spine in ax.spines.values():
        spine.set_visible(False)
    export_region(fig, figures_dir / f"{name}_leiden_panel.pdf", [ax])
    plt.close(fig)

    # Optional dataset-of-origin UMAP (not needed for the current figure).
    # plot_cell_types(subset, "dataset_id", figures_dir / f"{name}_dataset.pdf")

    # Plot the original cell types separately
    plot_cell_types(subset, "cell_type", figures_dir / f"{name}_cell_types.pdf")

    # Identify enriched markers using all retained genes, not just HVGs
    sc.tl.rank_genes_groups(subset, groupby="leiden", method="wilcoxon",
                            use_raw=False, pts=True)
    markers = sc.get.rank_genes_groups_df(subset, group=None)
    markers.insert(2, "gene_symbol", markers["names"].map(subset.var["gene_symbol"]))
    markers.to_csv(accessory_dir / f"{name}_subcluster_markers.csv", index=False)

    # sc.pl.rank_genes_groups_dotplot(
    #     subset, groupby="leiden", n_genes=5, gene_symbols="gene_label",
    #     standard_scale="var", use_raw=False, show=False
    # )
    # save_figure(plt.gcf(), figures_dir / f"{name}_top_markers.pdf")
    # plt.close("all")

    # # Plot established markers to support biological annotation
    # available_markers = {}
    # for label, genes in marker_genes[name].items():
    #     ids = [gene_id for gene in genes if (gene_id := get_gene_id(gene)) is not None]
    #     if ids:
    #         available_markers[label] = subset.var.loc[ids, "gene_label"].tolist()

    # if available_markers:
    #     sc.pl.dotplot(subset, available_markers, groupby="leiden",
    #                   gene_symbols="gene_label", standard_scale="var",
    #                   use_raw=False, show=False)
    #     save_figure(plt.gcf(), figures_dir / f"{name}_canonical_markers.pdf")
    #     plt.close("all")

    # Revised Figure 1 marker dotplot, grouped by Leiden subcluster.
    # Retain shared vascular markers in both requested groups.
    figure_markers = {}
    for label, genes in figure_marker_genes[name].items():
        labels = []
        for gene in genes:
            gene_id = get_gene_id(gene)
            if gene_id is None:
                print(f"{name}: omitting unavailable or ambiguous Figure 1 marker {gene}")
            else:
                labels.append(subset.var.loc[gene_id, "gene_label"])
        if labels:
            figure_markers[label] = labels

    # Cfh and C3 are always the last two columns, in that order.
    figure_markers["C"] = subset.var.loc[complement_ids, "gene_label"].tolist()
    # No per-gene scaling: color represents mean normalized log expression.
    dotplot = sc.pl.dotplot(subset, figure_markers, groupby="leiden",
                            gene_symbols="gene_label", use_raw=False,
                            standard_scale=None, show=False, return_fig=True,
                            var_group_rotation=0)
    axes = dotplot.get_axes()
    for label in axes["mainplot_ax"].get_xticklabels():
        label.set_fontstyle("italic")
    fig = axes["mainplot_ax"].figure
    for axis in axes.values():
        for label in axis.get_xticklabels() + axis.get_yticklabels():
            label.set_fontsize(8)
        for label in [axis.xaxis.label, axis.yaxis.label, axis.title]:
            label.set_fontsize(8)
    # Keep the full dotplot and export its actual legends separately.
    path = figures_dir / f"{name}_figure1_markers.pdf"
    # save_figure(fig, path)  # Optional combined dotplot
    legend_axes = [axes[key] for key in ("size_legend_ax", "color_legend_ax") if key in axes]
    if legend_axes:
        export_region(fig, path.with_stem(path.stem + "_legend"), legend_axes)
        for axis in legend_axes:
            axis.set_visible(False)
        panel_axes = [axis for key, axis in axes.items()
                      if key not in ("size_legend_ax", "color_legend_ax")]
        export_region(fig, path.with_stem(path.stem + "_panel"), panel_axes)
    plt.close("all")

    # # Plot Cfh and C3 individually and across clusters (unscaled mean log expression)
    # sc.pl.umap(subset, color=complement_ids, title=["Cfh", "C3"],
    #            use_raw=False, cmap="Reds", show=False)
    # save_figure(plt.gcf(), figures_dir / f"{name}_Cfh_C3_expression.pdf")
    # plt.close("all")

    # sc.pl.dotplot(subset, subset.var.loc[complement_ids, "gene_label"].tolist(),
    #               groupby="leiden", gene_symbols="gene_label", use_raw=False, show=False)
    # save_figure(plt.gcf(), figures_dir / f"{name}_Cfh_C3_dotplot.pdf")
    # plt.close("all")

    # Bivariate expression colors, matching the original red/blue/purple scheme
    expression = subset[:, complement_ids].X
    expression = expression.toarray() if scipy.sparse.issparse(expression) else np.asarray(expression)
    minimum = expression.min(axis=0)
    span = expression.max(axis=0) - minimum
    scaled = np.divide(expression - minimum, span, out=np.zeros_like(expression),
                       where=span != 0)
    x, y = scaled.T
    white = 0.9 * (1 - x) * (1 - y)
    colors = np.clip(np.column_stack([white + x, white, white + y]), 0, 1)

    fig, ax = manuscript_umap()
    ax.scatter(*subset.obsm["X_umap"].T, c=colors, s=0.75, rasterized=True)
    ax.set(xlabel="UMAP 1", ylabel="UMAP 2",
           xticks=[], yticks=[])
    ax.grid(False)
    # The legend shows relative expression within this population
    format_umap(ax, subset.obsm["X_umap"])
    legend = fig.add_axes([3.75 / 6.5, 1.1 / 3.5, 0.85 / 6.5, 0.85 / 3.5])
    gx, gy = np.meshgrid(np.linspace(0, 1, 100), np.linspace(0, 1, 100))
    if span[0] == 0:
        gx[:] = 0
    if span[1] == 0:
        gy[:] = 0
    w = 0.9 * (1 - gx) * (1 - gy)
    legend.imshow(np.clip(np.stack([w + gx, w, w + gy], axis=-1), 0, 1),
                  origin="lower", extent=[0, 1, 0, 1])
    legend.set(xlabel="Cfh", ylabel="C3", xticks=[0, 1], yticks=[0, 1],
               xticklabels=[f"{minimum[0]:.2f}", f"{minimum[0]+span[0]:.2f}"],
               yticklabels=[f"{minimum[1]:.2f}", f"{minimum[1]+span[1]:.2f}"])
    legend.xaxis.label.set_fontstyle("italic")
    legend.yaxis.label.set_fontstyle("italic")
    legend.tick_params(labelsize=8)
    export_umap_parts(fig, ax, legend, figures_dir / f"{name}_Cfh_C3_bivariate.pdf")

    # Save cluster assignments, composition and complement expression summaries
    assignments = subset.obs[["leiden", "cell_type", "dataset_id"]].copy()
    if "donor_id" in subset.obs:
        assignments["donor_id"] = subset.obs["donor_id"]
    assignments[["UMAP1", "UMAP2"]] = subset.obsm["X_umap"]
    assignments[["Cfh", "C3"]] = expression
    assignments.to_csv(accessory_dir / f"{name}_subcluster_assignments.csv")

    pd.crosstab(assignments["leiden"], assignments["cell_type"]).to_csv(
        accessory_dir / f"{name}_cell_type_composition.csv"
    )
    pd.crosstab(assignments["leiden"], assignments["dataset_id"]).to_csv(
        accessory_dir / f"{name}_dataset_composition.csv"
    )
    if "donor_id" in assignments:
        pd.crosstab(assignments["leiden"],
                    [assignments["dataset_id"], assignments["donor_id"]]).to_csv(
            accessory_dir / f"{name}_donor_composition.csv"
        )

    summary = assignments.groupby("leiden", observed=True).agg(
        n_cells=("Cfh", "size"),
        Cfh_mean=("Cfh", "mean"),
        Cfh_percent_positive=("Cfh", lambda x: 100 * (x > 0).mean()),
        C3_mean=("C3", "mean"),
        C3_percent_positive=("C3", lambda x: 100 * (x > 0).mean())
    )
    summary.to_csv(accessory_dir / f"{name}_complement_expression.csv")
    print(summary)
    del subset

adata.file.close()
print("\nSecondary clustering complete.")
