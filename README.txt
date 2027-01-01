In-house RNA-seq workflow guide

The full function reference and examples are in README.md.
Python entry point: Python/scRNAseq_preprocessing.py
R entry point: R/scRNAseq_preprocessing.R

Workflow guide

Pairwise edgeR filtering

edgeR_pairwise() supports configurable expression thresholds and optional
force_keep_genes for specified genes with positive total counts. The
results identify ordinary filter passes and forced retentions separately.

Cell Ranger sample-level QC

Use cellranger_qc_summary() with one metadata row per sample and the
parent folder containing the sample outputs. Review key QC metrics,
failed files, and estimated extra read pairs at the chosen depth.
See README.md for the export example.

Bulk RNA-seq violin plots

plot_bulk_violin() supports side-by-side splits by default or separate
facets with split_layout = "facet". Use replicate_col to average repeated
observations. The default stat_method = "wilcox.test" compares ranks.
Choose stat_method = "t.test" for Welch's comparison of group means.
Both tests are two-sided and unpaired. Shared replicate IDs cause a
comparison to be skipped. Check Test, Statistic and Test_status in
the returned stats table. Set show_stats = FALSE for a plot alone
with an empty stats table. See README.md for a worked example.

Single-cell pairwise limma

run_scrna_limma_pairwise() uses matched studies by default.
Set matched_studies_only = FALSE to retain eligible single-condition
studies. Study adjustment across multiple studies still requires at least
one matched study. Inspect study_table and summary after fitting.

Limma MA plots

Use plot_limma_MA() with a limma topTable or a result from
run_scrna_limma_pairwise() or limma_voom_pairwise(). The plot shows
AveExpr versus logFC and carries the filter summary in DE_summary.

AnnData-to-R limma handoff

Use export_scrna_limma_inputs() to align natural-log1p expression and raw
counts by gene and cell ID. Export the two matrices, gene IDs, cell IDs,
and metadata to a fresh folder. Read the files into R and assign their
original gene and cell IDs before calling run_scrna_limma_pairwise().
See README.md for the export and import example.

Python-to-R pseudobulk handoff

QC-filtered cells → aggregate_pseudobulk_counts() → export_pseudobulk_counts()
  → read_pseudobulk_project() → replicate-level R analysis by cell population

Aggregate raw counts by independent biological replicate and cell type.
Use a fresh export folder and keep the Matrix Market and annotation files
together in their exported order. In R, use aggregate_raw_counts() for
group means or totals and keep independent replicates for DE. README.md
includes the full Python and R examples.

Python scRNA-seq workflow

10X files → import and align metadata → cell calling and per-sample QC
  → normalize, select features, and build embedding → cluster and annotate
    ├─ signature scores, expression summaries, or exploratory markers
    └─ UMAP, composition, expression, and donor-level plots

Data arrangement and preprocessing

1. Convert legacy feature files with convert_genes_to_features() if needed. Import each sample with read_one_gsm(), preserve raw counts, and attach unique cell IDs and sample, donor, and batch metadata before combining samples.
2. Use ordmag_filter() when starting from uncalled raw barcodes. Inspect counts, detected genes, and mitochondrial fraction per capture. Choose filters from the observed distributions and record thresholds and retained counts. Run doublet detection (scDblFinder by capture) and assess ambient RNA using external tools when supported by the input.

Analysis

1. In Scanpy, normalize and log-transform the analysis matrix, keep counts separately, and build PCA, neighbours, clusters, and annotations. Use quick_umap() to fit a reference embedding and quick_umap_proj() to project query cells using the same PCA basis.
2. Match markers with match_genes_to_adata(), score two signatures with score_and_assign_two_signatures(), or summarize expression and detection with cluster_expression_summary().
3. Use wilcoxon_am1_vs_am2() for exploratory cell-level ranking. For get_scanpy_de_table(), first run Scanpy with an explicit comparator as shown in its example. Use biological replicates for condition-level inference.

Plotting

Use plot_anndata_group_umap() for embeddings, plot_adata_stacked_bar() for composition, and plot_seurat_violins() for exploratory cell-level expression. Use plot_gene_expression_by_age() for donor means or plot_at2_age_cell_style() for sample-level AT2 abundance. trim_axs() removes unused subplot axes.

Use plot_anndata_gene_umap() for one panel per gene on adata.obsm["X_umap"].
The default source is adata.raw.X. Set use_raw=False for adata.X or specify
a layer to override both. For comparable colour values across panels, use

    fig, axes = plot_anndata_gene_umap(
        adata, ["Cd74", "H2-Ab1"], use_raw=False,
        axis_style="arrow", axis_first_only=True,
        shared_color_scale=True, vmax="p99.5",
    )

This example shows arrows only on the first panel. The default draws labelled
lines on every panel. Set show_axis=False to hide axes. Pass title, colour bar
and export options by keyword because the new axis controls precede them.
Set width_cm and height_cm per panel. Equal scaling may expand a coordinate
range. Verbose output reports measured sizes and PDF export keeps the margins.

The default GENE_UMAP_COLORS gradient runs from light to dark purple.
By default each gene has its own colour limits and zeros appear in grey.

Use plot_gene_violin_with_stats() with log-normalized adata.raw.X and
Seaborn 0.13 or newer. Omit diet_col to colour cells by cell type alone.
For independent replicates, use unique IDs across conditions, for example

    fig, ax, plot_df, stats_df = plot_gene_violin_with_stats(
        adata, "Cd74", celltype_col="CellType", diet_col="Diet",
        replicate_col="MouseID", comparisons=[("LFD", "HFD")],
        min_cells=10, min_replicates=2, adjust_p=True, show_ns=False,
    )

Violins show cells. This example compares mouse means within each cell type
using two-sided Mann-Whitney U tests. It requires 10 cells per mouse and
two qualifying mice per condition. These thresholds only affect testing.
Omitting replicate_col switches requested tests to individual cells. Use
this only for exploration because cells from one mouse may be correlated.
Cell tests require at least max(2, min_cells) cells per group.

Valid tests require statsmodels. Results include raw P values and BH FDR
across valid comparisons in the call. adjust_p=True displays FDR and
show_ns=False hides brackets unless the displayed value is below 0.05.
Use keywords after comparisons because the argument order has changed.
Stored condition colours take precedence over the DIET_COLORS fallback.

R bulk RNA-seq workflow

featureCounts + sample metadata → alignment and sample QC → define contrast
  ├─ raw counts → edgeR or limma-voom → DE tables → MA plot and DE heatmap
  └─ normalized expression → expression plots, TF activity, or bulk NicheNet

Data arrangement and preprocessing

1. Run read_featurecounts_project() then check_featurecounts_project(). Check gene and sample alignment, assignment rates, library sizes, replicate labels, and batch metadata.
2. Review sample QC with plot_bulk_qc() and plot_bulk_pca() before settling exclusions. Use subset_featurecounts_project() for the selected samples and prepare_bulk_expression() when downstream functions require normalized expression.

Analysis

1. Pass the count project to edgeR_pairwise() or limma_voom_pairwise() with a reference group, comparison group, and study-specific covariates. Use edgeR_condition_response() for supported condition-response designs. collect_edgeR_pairwise() combines named edgeR comparisons.
2. Choose optional branches based on the question. Use prepare_bulk_gene_de() and run_bulk_gene_enrichment() for gene sets, infer_bulk_tf_activity() followed by limma_tf_pairwise() for TF activity, or prepare_bulk_signaling_expression() followed by run_bulk_nichenet() for bulk signaling.

Plotting

Review contrasts with plot_edgeR_MA(), plot_DE_heatmap(), or plot_signed_manhattan(). Use VlnPlot_fc() directly on a count project and plot_bulk_violin() or plot_gene_set_heatmap() on prepared expression. Use plot_bulk_tf_heatmap() for TF activity and plot_bulk_nichenet_activity() for ligand activity. For ligand–receptor evidence, use prepare_bulk_nichenet_lr_plot_data() before its dot plot or connectivity plot.

plot_DE_heatmap() accepts either a Seurat object or an expression matrix
and matching metadata. It shows one column per group. See README.md
for both call styles and migration from the former plot_de_heatmap().

R scRNA-seq workflow

Counts + sample metadata → per-capture QC → normalized and annotated cells
  ├─ scoring and marker summaries → expression plots
  ├─ Monocle graph and root → pseudotime models → paths and heatmaps
  ├─ CellChat → interaction and pathway networks → network plots
  ├─ NicheNet prior + receiver targets → candidate links → circos and GO heatmap
  └─ SCENIC (external) → regulons and activity scores → regulon plots

Data arrangement and preprocessing

1. In Seurat or equivalent tools, preserve raw counts and attach unique cell IDs and sample, donor, batch, and condition labels. Inspect counts, detected genes, and mitochondrial fraction by capture. Record the chosen thresholds, run scDblFinder by capture, and assess ambient RNA when supported.
2. Normalize, build the embedding, cluster, and annotate in the analysis package. For matrix CellChat, use non-negative, unscaled normalized expression (genes × cells), metadata row names matching cell IDs, and a CellType column. For Monocle, prepare a CDS with a learned UMAP principal graph and a biologically justified root.

Analysis

- Scoring and expression. Use Seurat for signature scoring or use the Python scoring helper on AnnData. Use calculate_expression_summary() with aligned counts and normalized expression for population detection and mean expression.
- Pairwise differential expression. Use run_scrna_limma_pairwise() with aligned raw counts, natural-log1p expression and cell metadata. Supply an independent biological replicate column for pseudobulk limma-voom. Without it, the cell-level fit is exploratory.
- Monocle. Order cells with the chosen root in Monocle, select paths with get_two_monocle_paths(), and use check_path() after path cell selection to review coverage. Use split_path_by_genotype() for optional genotype subsets and run_monocle_Q1() for path-level pseudotime models.
- CellChat. Run run_cellchat() for a selected Seurat condition or run_cellchat_matrix() on a prepared matrix and metadata. Review eligible groups and use matching settings when comparing runs. Treat network scores as exploratory and account for biological replication separately.
- NicheNet. Obtain expressed ligands and receptors, receiver target genes, and the organism-matched ligand–target prior. Use build_lrt_from_custom_lr() for prioritized links and run_nichenet_gobp() for GO biological-process enrichment with a study-appropriate background.
- SCENIC. Run SCENIC externally with organism-matched resources. Infer candidate regulatory networks, prune by motif evidence, and score regulon activity in individual cells.

Plotting

Use Seurat for expression and annotation plots. Use plot_two_monocle_paths() or plot_two_monocle_paths_pseudotime() for trajectories and make_Q1_pseudotime_heatmap() for fitted expression. Use CellChat's network plotting functions on the returned object. Use plot_lr_chord() with a prepared ligand–receptor table, plot_lrt_circos() with prioritized links, and plot_nichenet_gobp_heatmap() for enrichment results. Plot SCENIC regulon activity with external tools.

Matrix CellChat run outputs
Use a fresh folder per run. group_sizes.csv records eligible populations.
A skipped run writes skipped.txt and returns NULL. A completed run returns
a CellChat object and saves <run_name>_cellchat.rds.
