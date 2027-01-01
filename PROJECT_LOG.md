# Project Log

This file records changes to the reusable in-house single-cell RNA-seq
preprocessing pipelines. All project files are maintained under
`D:/Xiaonan/CODEX_projects/Inhouse_scripts/Inhouse_scripts`.

## R bulk violin test selection

- Updated `plot_bulk_violin()` in place. Added Welch's two-sample t-test
  through `stat_method = "t.test"` and kept Wilcoxon rank-sum as the default.
- Reused `BULK_VIOLIN_MACARON_COLORS`. Updated Roxygen and both READMEs
  to explain method selection, test statistics and skipped comparisons.

## Python violin comparisons and FDR

- Updated `plot_gene_violin_with_stats()` in place with exploratory cell tests,
  replicate filters, group summaries, U statistics and BH-adjusted P values.
- Added stored condition colours, annotation and point controls, and export
  options. Documented the testing modes and argument order in both READMEs.

## Python gene UMAP axes and figure dimensions

- Updated `plot_anndata_gene_umap()` in place with line and arrow axes,
  first-panel placement, equal coordinate scaling and measured panel sizes.
- Enabled axes by default, increased bottom and left margins to 0.5 cm
  and changed relative colour bar height to 0.60. Added evenly spaced ticks
  and preserved the full figure dimensions on export.
- Updated the docstring and both READMEs with axis options and usage examples.

## Python gene expression UMAPs

- Added `plot_anndata_gene_umap()` for single-gene and multi-gene panels
  with configurable expression sources, percentile limits and figure export.
- Saved the six supplied purple shades as `GENE_UMAP_COLORS` and documented
  expression sources and shared colour scales in both READMEs.

## Python gene expression violins by condition

- Added `plot_gene_violin_with_stats()` for single-cell distributions and
  optional two-sided Mann-Whitney U tests on independent replicate means.
- Exported the supplied `DIET_COLORS` palette and documented inputs, results,
  sample sizes and unadjusted P values in both READMEs.

## Pairwise edgeR expression filtering

- Updated `edgeR_pairwise()` with configurable expression filters,
  optional forced retention of expressed genes, and filter provenance.
- Documented the new inputs and outputs in both READMEs.

## 2026-12-21

- Added Python `cellranger_qc_summary()` for sample-level metrics,
  sequencing-depth estimates, QC plots, and optional export.
- Saved the supplied QC palettes and documented the workflow in both READMEs.

## 2026-12-19

- Updated `plot_bulk_violin()` with dodged and faceted splits, optional
  replicate averaging, Wilcoxon annotations, and a `plot` / `stats` return.
- Saved the supplied soft palette and documented the interface in both READMEs.

## Pairwise single-cell limma study selection

- Updated `run_scrna_limma_pairwise()` with optional unmatched-study
  inclusion, estimability checks, study composition diagnostics and
  per-gene threshold flags. Matched-only selection remains the default.
- Documented the updated analysis in both READMEs.

## Grouped DE heatmap replacement

- Replaced `plot_de_heatmap()` with the supplied `plot_DE_heatmap()`.
  Added Seurat and matrix/metadata input paths, documented their averaging
  defaults, and saved the supplied BuPu palette for reuse.
- Updated both READMEs with input examples and migration notes.

## 2026-12-16

- Added R `plot_limma_MA()` for single-cell and bulk limma results, with
  expression and significance thresholds, gene labels, and optional export.
  Reused the MA palette and updated both READMEs.

- Added Python `export_scrna_limma_inputs()` for the aligned count,
  normalized expression, and metadata handoff to R limma. Documented
  export and import in the READMEs.

- Added Python pseudobulk count aggregation and Matrix Market export.
- Added the R bundle reader and grouped raw count summaries, and documented
  the Python-to-R handoff in both READMEs.

- Added `run_scrna_limma_pairwise()` with matched-study selection,
  exploratory cell-level limma, and replicate-level pseudobulk limma-voom.
- Documented the inputs and outputs and added the helper to both README
  workflows. Detection and mean-expression thresholds annotate direction
  labels after testing.

## 2026-12-10

- Added `run_cellchat_matrix()` with cell-count and sender eligibility checks,
  run reports, and RDS export. The existing Seurat entry point remains available.
- Added workflow diagrams and stage-by-stage instructions for Python scRNA-seq,
  R bulk/pseudobulk, and R scRNA-seq to README.md and README.txt.

## 2026-11-27

- Added `VlnPlot_fc()` for sample-level Seurat-style featureCounts violins
  using raw counts, CPM, or log2(CPM + 1).
- Added `plot_edgeR_MA()` for threshold-based MA plots with directional
  gene labelling, plus the supplied `EDGER_MA_COLORS` palette.
- Added Roxygen parameter and return documentation and README examples.

## 2026-10-25

### Audit

- Compared both files in `D:/Xiaonan/CODEX_projects/Inhouse_scripts/updated`
  against the GitHub-tracked R and Python pipelines before editing.
- Found no duplicate function definitions in either updated file and no
  functionally duplicate R additions; the similarly named heatmap functions
  operate on distinct inputs and answer distinct plotting questions.
- The updated Python candidate contained no added or modified functions and
  omitted the repository's newer `cluster_expression_summary()` utility, so
  the tracked Python pipeline was preserved to avoid an unrequested deletion.

### Added

- Added Python `get_scanpy_de_table()` to combine stored Scanpy differential-
  expression statistics with group means, detection percentages, average
  log1p expression, and direction labels; the helper validates stored grouping
  and expression-source settings and requires an explicit reference group.
- Added Python `plot_gene_expression_by_age()` for donor-level two-group gene-
  expression summaries, minimum-cell filtering, Mann-Whitney testing, optional
  FDR adjustment, sparse-safe donor aggregation, and reusable figure export.
- Added `AGE_EXPRESSION_COLORS` to preserve the separately supplied Young/Old
  donor-expression palette without overwriting the AT2-abundance palette.
- Added Python `match_genes_to_adata()` for ordered exact and
  case-insensitive marker matching against AnnData variable names.
- Added Python `plot_at2_age_cell_style()` for sample-level young-versus-old
  AT2 abundance visualization with biological-replicate points and a
  Mann-Whitney U comparison.
- Added `AT2_AGE_GROUP_COLORS` as the reusable supplied Young/Old palette and
  documented both new functions, their returns, assumptions, and usage.
- Added eight R cell-communication and NicheNet utilities covering
  condition-specific CellChat, population expression summaries, custom
  ligand-receptor-target construction, circos/chord plots, GO enrichment,
  GO heatmaps, and graphics export.
- Added `LRT_RECEPTOR_MACARON_COLORS` as the reusable 16-colour receptor palette
  supplied with the circos workflow.
- Added complete Roxygen and README documentation for inputs, returned objects,
  dependencies, ordering behavior, side effects, backgrounds, and cell-level
  inference limitations.
- Added the R `resolve_principal_node_names()` helper to normalize named and
  one-based numeric closest-vertex formats across Monocle versions, with strict
  validation and complete Roxygen and README documentation.
- Added nine R Monocle utilities for rooted two-path selection and plotting,
  genotype splitting, path QC, nonlinear pseudotime modelling, fitted-profile
  heatmaps, and compatible save/load checkpoints.
- Added reusable Monocle cell-type, heatmap-annotation, and continuous BuPu
  pseudotime palettes while preserving the supplied colour values.
- Added complete Roxygen parameter, return-value, side-effect, dependency, and
  scientific-interpretation documentation for the Monocle workflow.
- Added `quick_umap()` to fit and retain a reusable umap-learn model from
  reference PCA coordinates while storing the reference embedding in AnnData.
- Added `quick_umap_proj()` to project query observations through a fitted
  reference UMAP model after validating PCA dimensional compatibility.
- Added `wilcoxon_am1_vs_am2()` for bidirectional exploratory Scanpy Wilcoxon
  comparisons, complete result extraction, and configurable marker filtering.
- Added complete Python docstrings for every new input, output, side effect,
  validation error, usage example, and scientific interpretation constraint.
- Added 16 R bulk RNA-seq functions covering TF activity inference and testing,
  TF and gene heatmaps, gene-DE collection, enrichment, overall condition
  response, paired expression, signaling-expression preparation, NicheNet
  analysis, and ligand-receptor evidence plots.
- Added reusable paired-expression, diverging activity/signaling, NicheNet
  activity, sender-annotation, and binary connectivity palettes supplied by
  the new plotting functions.
- Added complete Roxygen input and output documentation for every new public R
  function, including functions that arrived without documentation.
- Added README function-index entries, workflow examples, dependencies,
  returned objects, interpretation cautions, and reusable palette entries.

### Changed

- Restored `build_lrt_from_custom_lr()` to the implementation that preceded
  commit `c8e1c49`, including its original documented arguments, prioritization
  behavior, returned provenance fields, and matching README example, at the
  user's request.
- Selected the newest supplied `plot_lrt_circos()` implementation with
  `lr_order_table` and exact sector-order safeguards; excluded its three
  identical duplicate attachments and the distinct older implementation.
- Made `calculate_expression_summary()` reusable by exposing its previously
  implicit count and normalized-expression matrices as aligned parameters, and
  namespaced/localized package dependencies in the new workflow.
- Made `check_path()` reusable by exposing its previously implicit cell-type
  and genotype column names as validated parameters, and removed the duplicate
  continuous-colour scale from the supplied pseudotime plot.
- Updated the README R function index with the complete Monocle workflow,
  examples, dependencies, checkpoint behavior, palettes, and cell-level model
  interpretation cautions.
- Updated the Python public export list and README function index, dependency
  notes, examples, return contracts, and reference-projection and cell-level
  differential-expression cautions for the three new functions.
- Updated `plot_gene_set_heatmap()` and `plot_de_heatmap()` with the supplied
  explicit PDF filename handling.
- Replaced embedded supplied colour vectors with named reusable constants while
  preserving their original colour values and plotting defaults.
- Made `plot_bulk_paired_expression()` namespace-safe and added an explicit
  ggplot2 dependency check so it can be reused after sourcing the pipeline
  without attaching ggplot2 globally.
- Made `facet_by = NULL` work for both paired and unpaired expression plots,
  added complete custom-colour validation, and corrected the README TF heatmap
  example to supply the required subtype field and matching display orders.

### Verification

- Automated runtime tests were not run, following the user's standing
  instruction.
- Statically checked the three new Python definitions, public exports,
  docstring coverage, README entries, function-name uniqueness, whitespace,
  Git scope, working-tree diff, and final staged diff before committing.
- Statically reviewed function-name uniqueness, candidate-versus-repository
  differences, Roxygen coverage, README coverage, whitespace, Git scope, and
  the final staged diff before committing.

## 2026-09-13

### Added

- Added `prepare_bulk_expression()` as the shared R bulk/pseudobulk
  sample-selection and normalization layer, returning aligned selected counts,
  metadata, gene annotations, an edgeR object, log2 CPM, and explicit
  normalization provenance.
- Documented all preparation inputs and outputs, supported edgeR normalization
  methods, sample-selection behavior, ordering guarantees, and analytical
  scope in Roxygen and the README.
- Added `cluster_expression_summary()` to the Python pipeline for long-form
  cluster- or region-level mean-expression and detection-percentage summaries
  of requested genes from `adata.X` or a named layer.
- Documented every input and output field, validation behavior, sparse-matrix
  handling, grouping and gene ordering, and the interpretation of expression
  values greater than zero.

### Changed

- Refactored `plot_bulk_violin()` and `plot_gene_set_heatmap()` to accept the
  reusable object from `prepare_bulk_expression()` so the same selected sample
  set and normalization settings can be shared across figures without
  recalculation.
- Updated both plot functions' validation, verbose summaries, returned
  provenance, Roxygen examples, README function index, and usage examples for
  the two-step preparation-and-visualization workflow.
- Added the new expression-summary utility to the Python public export list,
  README import example, function index, and usage documentation.
- Preserved sparse matrices during group-level calculations and kept the input
  AnnData object unchanged.

### Verification

- Statically reviewed the three R function signatures, Roxygen input and output
  documentation, prepared-object alignment checks, retained visualization
  safeguards, README examples, project log, and Git diff.
- Automated tests were not added or run, following the user's standing
  instruction.
- Reviewed the function signature, requested-gene filtering, grouping and
  layer validation, sparse and dense calculation paths, return columns,
  docstring, README, project log, and Git diff before committing.

## 2026-09-12

### Added

- Added `plot_gene_set_heatmap()` to the R bulk/pseudobulk visualization
  section for ordered gene-program heatmaps from raw project counts, with TMM
  log2-CPM normalization, optional aggregation, annotations, and clustering.
- Added `GENE_SET_HEATMAP_COLORS` as the reusable five-colour purple palette
  supplied with the gene-set heatmap.
- Documented every gene-set heatmap input and returned object, gene resolution,
  normalization, aggregation, metadata ordering, row scaling, annotation,
  clustering, export, dependencies, and scientific scope.
- Added `plot_de_heatmap()` to the R differential-expression visualization
  section for direction-balanced gene selection and normalized sample-level
  ComplexHeatmap output.
- Added `DE_HEATMAP_COLORS` as the reusable blue-white-muted-red diverging
  palette supplied with the heatmap.
- Documented every heatmap input and returned object, normalized-expression
  requirement, directional selection, forced genes, visualization-only batch
  correction, row transformation, annotation, clustering, labels, export,
  dependencies, and scientific caveats.
- Added `plot_bulk_violin()` to the R bulk/pseudobulk visualization section
  for TMM-normalized log2-CPM distributions of requested genes, with optional
  metadata subsetting, split facets, boxplots, and reproducible sample points.
- Added `BULK_VIOLIN_MACARON_COLORS` as the reusable 12-colour palette supplied
  with the violin plot.
- Documented every violin-plot input and returned object, gene resolution,
  normalization, facet layout, figure export behavior, dependencies, and
  scientific scope.
- Added `collect_edgeR_pairwise()` and its internal shared collector to combine
  named edgeR analyses with explicit reference, comparison, sorting, original
  gene-row, and signed-significance fields.
- Added `plot_signed_manhattan()` for directional adjusted-p-value overviews
  across pairwise comparisons and sorting groups, with four gene-order modes,
  symmetric thresholds, per-panel labels, optional y capping and rasterization,
  flexible facets, and complete returned plotting data and summaries.
- Added `SIGNED_MANHATTAN_MACARON_COLORS` as the reusable 12-colour comparison
  palette supplied with the signed Manhattan plot.
- Added `plot_bulk_qc()` to the R visualization section for faceted
  sample-level read, assignment, and count-matrix library-size QC panels.
- Added the reusable 12-colour `BULK_QC_MACARON_COLORS` R palette, preserving
  the supplied neutral-grey-first ordering for reference or control groups.
- Documented every QC plotting parameter, returned object, dependency, figure
  export behavior, and the interpretation of optional connecting lines.
- Added `plot_bulk_pca()` to the R visualization section for validated
  sample-level PCA of bulk or replicate-aware pseudobulk featureCounts
  projects.
- Added the reusable 15-colour `BULK_PCA_MACARON_COLORS` R palette and used it
  as the PCA function's default for ordered groups.
- Documented filtering, TMM normalization, variable-gene selection, PCA axes,
  colour and shape mappings, convex hulls, sample labels, saving, dependencies,
  scientific scope, and every returned analysis object.
- Added the internal `.prepare_pairwise_dat()` R helper to centralize metadata
  subsetting, complete-case handling, replicate summaries, covariate design,
  rank validation, and the explicit `group2 - group1` contrast.
- Added `edgeR_pairwise()` for comparison-specific expression filtering, TMM
  normalization, robust dispersion estimation, quasi-likelihood fitting, and
  annotated pairwise results.
- Added `limma_voom_pairwise()` for comparison-specific filtering and TMM,
  voom precision weighting, empirical Bayes fitting, and annotated pairwise
  results with a standardized `FDR` column.

### Changed

- Updated `plot_bulk_violin()` with a documented `violin_scale` option for
  equal-width, equal-area, or sample-count-scaled violins, passed directly to
  `ggplot2::geom_violin()` and reported in verbose output.
- Reworked the supplied gene-set heatmap into the namespace-safe R pipeline
  style, removing its attached-pipe dependency and adding project, gene-set,
  count, metadata, aggregation, ordering, scaling, palette, clustering, and
  graphics-device safeguards.
- Required aggregated annotation and ordering fields to be constant within
  their groups and aligned the default purple colour breaks to the requested
  z-score cap or observed expression range.
- Reworked the supplied heatmap function into the namespace-safe R pipeline
  style, removing its attached-pipe dependency and adding identifier,
  statistic, metadata, cutoff, correction, ordering, annotation, palette,
  clustering, display, and non-zero-variance safeguards.
- Kept batch and covariate removal isolated to the visualization matrix and
  retained the original differential-expression statistics for auditability.
- Reworked the supplied violin function into the existing namespace-safe R
  pipeline style, with project and count validation, collision-safe metadata,
  explicit factor and palette handling, split-aware summaries, and no reliance
  on an attached pipe operator.
- Updated `plot_signed_manhattan()` with case-insensitive alphabetical ordering
  as the default, revised point and export dimensions, and FDR-first label
  ranking with directional log-fold-change tie breaking.
- Added stable row identifiers, reproducible expanded ggrepel placement,
  optional upward/downward triangles for capped genes, capped counts in the
  panel summary, a separate label summary, and the applied `cap_y` in the
  returned object.
- Preserved original fold changes and FDR values while protecting signed plots
  from exact zero FDR values using a bounded plotting-only replacement.
- Centralized list extraction for the collector and plotter, while allowing the
  plotter to accept a previously collected table or compatible named result
  data frames and retaining differing annotation columns across analyses.
- Removed the supplied plotter's dplyr dependency by constructing its per-panel
  significance summary with base R.
- Added identifier, statistic, cutoff, ordering, label-map, palette, facet,
  rasterization, and numeric-layout safeguards to both DE overview utilities.
- Recalculated `LibrarySize` from the aligned count matrix on every QC call and
  removed unused dplyr and tidyr requirements from the supplied function.
- Added project-alignment, count-integrity, metric-type, finite-value,
  sample-identifier, categorical-group, factor-order, palette, layout, and
  numeric-range safeguards to the bulk QC plotting workflow.
- Added count-integrity, metadata-order, subset, factor-order, palette, shape,
  numeric-range, component-availability, and non-zero-variance safeguards to
  the supplied PCA workflow.
- Preserved the supplied function's optional figure saving and comprehensive
  return structure while keeping the input project unchanged.
- Captured pairwise metadata subset expressions together with their calling
  environments, preventing forwarded expressions from losing access to
  metadata columns or caller-defined values.
- Documented and enforced a consistent effect direction: positive `logFC`
  always means higher expression in `group2` relative to `group1`.
- Added cutoff, model-variable, count-integrity, replication, empty-filter, and
  full-rank design safeguards for both pairwise workflows.
- Ensured fitted DE statistics remain authoritative by renaming conflicting
  gene-annotation fields with an `annotation_` prefix.
- Stored the prepared comparison factor explicitly in returned DGEList objects
  and excluded stale or unrelated metadata `group` fields from construction.

### Verification

- Automated tests were not added or run, following the user's standing
  instruction.
- Reviewed the revised violin-scale interface, Roxygen guidance, plotting-layer
  mapping, verbose output, README explanation, project log, and Git diff before
  committing.
- Reviewed the gene-set heatmap project alignment, normalization, gene mapping,
  duplicate-set handling, sample aggregation, metadata constancy, ordering,
  row scaling, colour breaks, annotations, clustering, export, return interface,
  reusable palette, Roxygen comments, README, and Git diff before committing.
- Reviewed the DE heatmap input alignment, directional selection, forced-gene
  reservation, visualization-only correction, row scaling and capping, column
  ordering, annotations, clustering, label placement, export, returned data,
  reusable palette, Roxygen comments, README, and Git diff before committing.
- Reviewed the bulk violin normalization flow, gene matching, metadata joins,
  ordering, facets, plot layers, summaries, return interface, reusable palette,
  Roxygen comments, README, and Git diff before committing.
- Reviewed the revised signed-Manhattan defaults, label ranking and identity,
  capped-point layers, facet-aware label placement, plot expansion, summary
  fields, return interface, Roxygen documentation, README, and Git diff before
  committing.
- Reviewed the edgeR collection provenance, effect direction, FDR-zero handling,
  gene ordering, label selection, facet structure, plotting layers, reusable
  palette, Roxygen interfaces, README examples, and Git diff before committing.
- Reviewed the bulk QC data flow, requested metrics, faceting and line grouping,
  reusable palette, Roxygen interface, README example, and Git diff before
  committing.
- Reviewed the PCA workflow, plot-layer ordering, reusable palette, complete
  Roxygen interface, README example, and Git diff before committing.
- Reviewed the shared design preparation, contrast direction, edgeR and
  limma-voom flows, returned objects, documentation, and Git diff before
  committing.

### Commit

- `feat: add violin scaling modes` — Added configurable width, area, and
  sample-count scaling to the existing bulk expression violin plot.
- `feat: add gene-set expression heatmap` — Added the documented gene-program
  ComplexHeatmap utility, reusable purple palette, safeguards, and README
  guidance.
- `feat: add differential-expression heatmap` — Added the documented DE-selected
  ComplexHeatmap utility, reusable diverging palette, safeguards, and README
  guidance.
- `feat: add bulk RNA-seq violin plotter` — Added the documented expression
  distribution utility, reusable palette, validation safeguards, and README
  guidance.
- `feat: refine signed Manhattan labels and capping` — Updated the existing
  function with stable FDR-ranked labels, capped-point indicators, expanded
  plotting space, additional summaries, revised defaults, and documentation.
- `feat: add pairwise DE collector and signed Manhattan plot` — Added the two
  documented DE overview utilities, shared extraction, reusable palette,
  safeguards, and README guidance.
- `feat: add bulk RNA-seq QC plotter` — Added the documented faceted QC
  utility, reusable grey-first macaron palette, safeguards, and README guide.
- `feat: add bulk RNA-seq PCA plotter` — Added the documented PCA utility,
  reusable macaron palette, validation safeguards, and README guidance.
- `feat: add pairwise edgeR and limma-voom workflows` — Added shared design
  preparation, two documented pairwise DE methods, validation safeguards, and
  README usage guidance.

## 2026-09-11

### Added

- Added the repository-level `README.md` as the maintained function reference
  for both language-specific single-cell RNA-seq pipelines.
- Catalogued all exported Python functions with their workflow roles,
  inputs, principal return values, practical examples, dependencies, and
  relevant scientific caveats.
- Documented the reusable `MHCII_GROUP_COLORS` and `WT_CKO_COLORS` palettes.
- Documented the R pipeline's structured workflow sections and implemented
  function inventory so users can distinguish available utilities from planned
  sections.
- Added `score_and_assign_two_signatures()` to the Python signature-scoring and
  annotation section. The function scores two supplied gene programs from
  `adata.raw`, a selected layer, or `adata.X`, then assigns each cell to the
  higher score with optional ambiguity handling.
- Added `read_featurecounts_project()` to the R data-loading section for
  importing featureCounts matrices, aligning study metadata, merging optional
  gene annotation and assignment summaries, and optionally constructing an
  edgeR `DGEList`.
- Added complete Roxygen documentation for every input and returned list
  component, including dependencies, side effects, examples, and analytical
  scope.
- Added `check_featurecounts_project()` to the R quality-control section for
  auditing count, metadata, gene, and optional QC ordering; identifier
  uniqueness; missing, negative, and integer-like counts; and assignment-rate
  summaries.
- Preserved the supplied human-readable audit while adding an invisible,
  structured result with overall and individual check outcomes for reuse in
  automated workflows.
- Added `subset_featurecounts_project()` to the R project-manipulation section
  for selecting samples with metadata expressions while synchronizing counts,
  annotations, QC, and featureCounts summary data.
- Rebuilds an optional edgeR `DGEList` for the selected samples while retaining
  every gene for later design-aware expression filtering.

### Changed

- Established the maintenance convention that `README.md` is updated whenever
  a function, palette, parameter interface, or return value is added or
  changed.
- Added validation for signature genes, expression-source conflicts, scoring
  parameters, output-column collisions, and categorical labels while
  preserving first-signature assignment for tied scores.
- Kept scaling isolated from the original expression matrix and documented the
  potential memory cost of zero-centred scaling on sparse matrices.
- Updated the README's R function index and clarified that the featureCounts
  reader supports bulk RNA-seq or sample-level pseudobulk data rather than
  cell-by-gene single-cell matrices.
- Documented the distinction between structural validity and integer-like
  counts, since fractional featureCounts output can be intentional.
- Added an explicit finite-count check so infinite values cannot be omitted
  from aggregate audit results or incorrectly reported as valid.
- Added incoming and outgoing ordering checks plus complete-summary coverage
  validation to prevent silently misaligned featureCounts subsets.
- Rejected duplicate identifiers before name-based subsetting and preserved
  original featureCounts sample-name provenance in selected-sample order.
- Aligned `read_featurecounts_project()` original sample names to retained
  samples so projects imported with `strict=FALSE` remain subset-compatible.
- Prevented stale edgeR `lib.size` and `norm.factors` metadata fields from
  overriding values recalculated for a newly subsetted `DGEList`.

### Verification

- Automated tests were not added or run, following the user's standing
  instruction.
- Reviewed the README against the exported Python interface, the R pipeline,
  and the Git diff before committing.

### Commit

- `docs: add pipeline function reference README` — Added the maintained Python
  and R pipeline reference and this log entry.
- `feat: add two-signature scoring and assignment` — Added reusable two-program
  scoring, assignment, validation, documentation, and the updated README index.
- `feat: add featureCounts project reader` — Added the reusable R importer,
  alignment and QC safeguards, optional annotation and edgeR output, and
  corresponding README documentation.
- `feat: add featureCounts project checker` — Added reusable structural and
  count-value auditing with printed and programmatic results.
- `feat: add featureCounts project subsetting` — Added metadata-driven sample
  selection, synchronized project components, optional edgeR rebuilding, and
  README documentation.

## 2026-09-07

### Added

- Added `plot_seurat_violins()` to the Python visualization section for
  multi-gene, grouped AnnData expression plots combining violins, individual
  cells, central box plots, and optional two-group significance brackets.
- Added two-sided Mann–Whitney comparisons between the first two ordered groups
  and optional Benjamini–Hochberg FDR correction across plotted genes.
- Documented expression-source selection, gene and group ordering, panel layout,
  plot layers, statistical output, saving, and optional expression-data return.
- Documented that cell-level tests are exploratory and do not replace
  replicate-aware pseudobulk or mixed-model differential-expression analysis.
- Saved the supplied `WT`/`cKO` colours as the reusable exported
  `WT_CKO_COLORS` palette.

### Changed

- Updated `plot_seurat_violins()` to accept `mannwhitney`, `mann-whitney`, and
  `mw` as aliases for the two-sided Mann–Whitney U test.
- Added explicit empty-group-order validation, aligned violin hue order with the
  requested group order, and avoided empty-series summary warnings.
- Added the previously missing `legend_fontsize` and `legend_title_fontsize`
  parameters with 12-point defaults, preventing undefined-name errors when a
  shared legend is displayed.
- Removed the automatic `plt.show()` call so callers control interactive display
  and can compose or save the returned figure before showing it.
- Added `gene_fontstyle="italic"` for configurable gene-title styling, rejected
  simultaneous `use_raw=True` and `layer=...`, and hid panels safely when a gene
  has no non-missing expression values in the selected cells.
- Updated the reusable `WT_CKO_COLORS` palette to the newly supplied values:
  `WT="#898C8B"` and `cKO="#9CB4CC"`.

### Verification

- Automated tests were not added or run, following the user's standing
  instruction.
- Reviewed function organization, statistical assumptions, input/output
  documentation, and the Git diff before committing.

### Commit

- `feat: add Seurat-style AnnData violin plots` — Added the violin plotter,
  exploratory statistics, saved palette, and this log entry.
- `fix: refine Seurat-style violin plotting` — Added test aliases, group-order
  safeguards, working legend font controls, and caller-controlled display.
- `feat: refine violin titles and expression source` — Added italic gene titles,
  expression-source validation, empty-panel handling, and the revised WT/cKO
  palette.

## 2026-09-06

### Added

- Added `plot_adata_stacked_bar()` to the Python visualization section for
  stacked cell-composition percentages calculated from AnnData metadata.
- Documented and preserved both exclusion modes: renormalizing after excluded
  cells are removed, or hiding excluded segments after percentages are based on
  all complete observations.
- Added configurable category and bar ordering, colours, internal percentage
  labels, plot styling, output saving, and optional percentage-table return.
- Saved the supplied `MHCIIhi`/`MHCIIlo` colour mapping as the reusable exported
  `MHCII_GROUP_COLORS` palette.
- Kept visualization separate from filtering by operating on a metadata copy;
  caller-supplied colour mappings are also copied before missing colours are
  filled.

### Verification

- Automated tests were not added or run, following the user's standing
  instruction.
- Reviewed function organization, input/output documentation, and the Git diff
  before committing.

### Commit

- `feat: add AnnData composition stacked bar plot` — Added the composition
  plotter and this log entry.

## 2026-09-05

### Added

- Added `plot_anndata_group_umap()` to the Python visualization section for
  publication-sized categorical UMAP plots from AnnData objects.
- Preserved its single-scatter-call behavior so points can be rasterized as one
  layer while axes, labels, title, and legend remain vector objects.
- Documented all layout, palette, styling, legend, coordinate, rasterization,
  saving, and return parameters.

### Changed

- Extended `plot_anndata_group_umap()` with the optional `top_group` parameter.
  A selected category is validated and drawn last so it remains visually above
  all other cells without changing categorical legend order.
- Extended `plot_anndata_group_umap()` with `legend_ncol` for configurable
  multi-column legends and compact inter-column and marker-to-label spacing.
- Expanded `plot_anndata_group_umap()` with `split_by` and `split_categories`.
  It now supports one unsplit UMAP, subset panels split by another annotation,
  or full-data highlight panels when splitting by `group_col` itself.
- Added exact per-panel sizing, configurable panel gaps and titles, shared or
  panel-specific coordinate limits, far-left-only y-axes, and configurable
  legend column spacing. The function now consistently returns a one-dimensional
  NumPy array of axes, including for an unsplit plot.
- Refined the overall UMAP title position so it is horizontally centred over
  the combined panels and vertically centred within the reserved top margin.

### Verification

- Automated tests were not added or run, following the user's standing
  instruction.
- Reviewed the function organization, documentation, and Git diff before
  committing.

### Commit

- `feat: add categorical AnnData UMAP plotter` — Added the UMAP plotting
  utility and this log entry.
- `feat: support top group in AnnData UMAP plots` — Added foreground plotting
  for a selected annotation group.
- `feat: support multi-column UMAP legends` — Added configurable legend columns
  and compact spacing.
- `feat: add split-panel AnnData UMAP plotting` — Added split and highlight
  modes with exact multi-panel layout controls.
- `fix: center UMAP title in top margin` — Refined the overall title placement.

## 2026-09-04

### Added

- Created `Python/scRNAseq_preprocessing.py` with logically separated data
  loading, 10X file preparation, and visualization sections.
- Added `read_one_gsm()` for reading one GEO 10X matrix and preserving barcode
  and GSM metadata.
- Added `convert_genes_to_features()` for converting legacy two-column 10X gene
  files into modern three-column feature files.
- Added `trim_axs()` for removing unused Matplotlib axes from plot grids.
- Added `ordmag_filter()` for approximate Cell Ranger OrdMag Step 1 cell
  calling from dense or SciPy sparse raw UMI matrices.
- Added detailed NumPy-style docstrings covering each Python function's input
  parameters, output value, exceptions, side effects, and examples.
- Initialized `R/scRNAseq_preprocessing.R` for future R functions, with Roxygen
  documentation conventions and preprocessing-stage sections. No Python
  functions were translated into R.
- Added the pipeline design and implementation plan.

### Verification

- Automated tests were not added or run, following the user's explicit
  instruction for this project update.
- Reviewed the created files and Git diff before committing.

### Commits

- `7eccf56` — Defined the initial scRNA-seq preprocessing pipeline design.
- `b9f7210` — Added the legacy 10X feature-conversion design.
- `c1584c8` — Added the plotting axes utility design.
- `1e54624` — Added the implementation plan.
- `feat: initialize scRNA-seq preprocessing scripts` — Implementation commit
  containing this log entry.
- `feat: add OrdMag cell-calling filter` — Added `ordmag_filter()` and its
  complete input/output documentation.
