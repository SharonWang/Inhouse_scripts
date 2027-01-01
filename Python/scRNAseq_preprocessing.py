"""Reusable Python utilities for single-cell RNA-seq preprocessing.

Functions are grouped by their role in a typical preprocessing workflow. New
Python functions should be added to the relevant section and documented with a
complete docstring describing their inputs, outputs, side effects, and errors.
"""

from __future__ import annotations

import math
from collections.abc import Iterable, Mapping
from numbers import Integral
from pathlib import Path
from typing import TYPE_CHECKING, Any

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator, PercentFormatter
from scipy import sparse

if TYPE_CHECKING:
    from anndata import AnnData
    from matplotlib.axes import Axes
    from matplotlib.figure import Figure


__all__ = [
    "AGE_EXPRESSION_COLORS",
    "AT2_AGE_GROUP_COLORS",
    "CELLRANGER_QC_COLORS",
    "CELLRANGER_QC_REFERENCE_COLORS",
    "DIET_COLORS",
    "GENE_UMAP_COLORS",
    "MHCII_GROUP_COLORS",
    "WT_CKO_COLORS",
    "aggregate_pseudobulk_counts",
    "cellranger_qc_summary",
    "cluster_expression_summary",
    "convert_genes_to_features",
    "export_pseudobulk_counts",
    "export_scrna_limma_inputs",
    "get_scanpy_de_table",
    "match_genes_to_adata",
    "ordmag_filter",
    "plot_at2_age_cell_style",
    "plot_adata_stacked_bar",
    "plot_anndata_gene_umap",
    "plot_anndata_group_umap",
    "plot_gene_expression_by_age",
    "plot_gene_violin_with_stats",
    "plot_seurat_violins",
    "read_one_gsm",
    "quick_umap",
    "quick_umap_proj",
    "score_and_assign_two_signatures",
    "trim_axs",
    "wilcoxon_am1_vs_am2",
]


# =============================================================================
# Reusable colour palettes
# =============================================================================


CELLRANGER_QC_COLORS = (
    "#91ACC8", "#C9A3B8", "#99B8A7", "#B8AED5",
    "#D9B692", "#A7C4C2", "#D6A6A6", "#B5B5B5",
)

CELLRANGER_QC_REFERENCE_COLORS = ("#B85C70", "#777777", "#7B91B0")



AGE_EXPRESSION_COLORS = {
    "Young": "#78B7A3",
    "Old": "#C17C3B",
}
"""Reusable colours for donor-level Young/Old expression comparisons."""


AT2_AGE_GROUP_COLORS = {
    "Young": "#78B7A3",
    "Old": "#D98973",
}
"""Reusable colour mapping for young- and old-age AT2 comparisons."""


DIET_COLORS = {
    "LFD": "#8FB9C9",
    "NCD": "#D89AA8",
    "HFD": "#86B29E",
}
"""Reusable diet colours for condition-level expression plots."""


GENE_UMAP_COLORS = (
    "#E9E2F2", "#D5CBE8", "#B39DDB", "#9067B5", "#713B96", "#4A176B",
)
"""Low-to-high expression colours for continuous gene UMAPs."""


MHCII_GROUP_COLORS = {
    "MHCIIhi": "#E7B2B6",
    "MHCIIlo": "#B7C3E0",
}
"""Reusable colour mapping for high- and low-MHCII annotation groups."""


WT_CKO_COLORS = {
    "WT": "#898C8B",
    "cKO": "#9CB4CC",
}
"""Reusable colour mapping for wild-type and conditional-knockout groups."""


# =============================================================================
# Shared filesystem helpers
# =============================================================================


def _validate_data_directory(data_dir: str | Path) -> Path:
    """Return a validated directory path used by file-based utilities."""
    data_path = Path(data_dir)

    if not data_path.exists():
        raise FileNotFoundError(f"Data directory does not exist: {data_path}")

    if not data_path.is_dir():
        raise NotADirectoryError(f"Data path is not a directory: {data_path}")

    return data_path


# =============================================================================
# Data loading and 10X file preparation
# =============================================================================


def read_one_gsm(data_dir: str | Path, gsm: str) -> AnnData:
    """Read one GEO 10X sample and attach its barcode and GSM metadata.

    The input directory must contain one matrix file whose name matches
    ``{gsm}_*_matrix.mtx.gz``. Scanpy uses the portion before
    ``matrix.mtx.gz`` as the filename prefix and expects the corresponding
    barcode and feature files to use that same prefix::

        {prefix}barcodes.tsv.gz
        {prefix}features.tsv.gz
        {prefix}matrix.mtx.gz

    Parameters
    ----------
    data_dir : str or pathlib.Path
        Directory containing the gzip-compressed 10X matrix, barcode, and
        feature files. The directory must already exist.
    gsm : str
        GEO Sample accession, such as ``"GSM7732265"``. Leading and trailing
        whitespace is removed before matching files and recording metadata.

    Returns
    -------
    anndata.AnnData
        Gene-expression matrix returned by :func:`scanpy.read_10x_mtx`.
        ``adata.obs["barcode"]`` contains the original observation names and
        ``adata.obs["GSM"]`` contains the normalized ``gsm`` value.

    Raises
    ------
    FileNotFoundError
        If ``data_dir`` does not exist or no matching matrix file is found.
    NotADirectoryError
        If ``data_dir`` exists but is not a directory.
    ValueError
        If ``gsm`` is empty or contains only whitespace.
    RuntimeError
        If more than one matrix file matches the supplied ``gsm``.
    ImportError
        If Scanpy is not installed in the active Python environment.

    Examples
    --------
    >>> adata = read_one_gsm("data/geo", "GSM7732265")
    >>> adata.obs[["barcode", "GSM"]].head()

    Notes
    -----
    Gene symbols are used as variable names and made unique. Only
    gene-expression features are retained by Scanpy.
    """
    data_path = _validate_data_directory(data_dir)

    # Normalize the accession before using it in filenames and metadata.
    if gsm is None or not str(gsm).strip():
        raise ValueError("gsm must be a non-empty GEO sample accession")
    gsm = str(gsm).strip()

    # Exactly one matrix is required so that sample selection is unambiguous.
    matrix_files = sorted(data_path.glob(f"{gsm}_*_matrix.mtx.gz"))

    if not matrix_files:
        raise FileNotFoundError(
            f"No matrix.mtx.gz file found for {gsm} in: {data_path}"
        )

    if len(matrix_files) > 1:
        matches = "\n".join(map(str, matrix_files))
        raise RuntimeError(f"Multiple matrix files found for {gsm}:\n{matches}")

    matrix_file = matrix_files[0]
    prefix = matrix_file.name.removesuffix("matrix.mtx.gz")

    print(f"Reading {gsm}")
    print(f"  prefix: {prefix}")

    # Import Scanpy only when this reader is used. This keeps file-conversion
    # and plotting helpers importable in environments that do not need Scanpy.
    import scanpy as sc

    sample_adata = sc.read_10x_mtx(
        path=data_path,
        prefix=prefix,
        var_names="gene_symbols",
        make_unique=True,
        gex_only=True,
    )

    # Preserve original barcodes before later processing can rename cells.
    sample_adata.obs["barcode"] = sample_adata.obs_names.astype(str)
    sample_adata.obs["GSM"] = gsm

    return sample_adata


def convert_genes_to_features(
    data_dir: str | Path,
    overwrite: bool = False,
) -> list[Path]:
    """Convert legacy 10X gene files to modern 10X feature files.

    Each ``*_genes.tsv.gz`` input is expected to contain at least two
    tab-separated columns: gene identifier and gene symbol. The first two
    columns are retained and a third column containing ``"Gene Expression"``
    is added to create the corresponding ``*_features.tsv.gz`` file.

    Parameters
    ----------
    data_dir : str or pathlib.Path
        Directory containing one or more ``*_genes.tsv.gz`` files. The
        directory must already exist.
    overwrite : bool, default=False
        Whether an existing ``*_features.tsv.gz`` output may be replaced. When
        ``False``, existing outputs are preserved and reported as skipped.

    Returns
    -------
    list[pathlib.Path]
        Output paths written during this call, sorted by their source
        filenames. Existing files skipped because ``overwrite=False`` are not
        included.

    Raises
    ------
    FileNotFoundError
        If ``data_dir`` does not exist or contains no ``*_genes.tsv.gz`` files.
    NotADirectoryError
        If ``data_dir`` exists but is not a directory.
    TypeError
        If ``overwrite`` is not a Boolean value.
    ValueError
        If an input file contains fewer than two columns.
    pandas.errors.ParserError
        If pandas cannot parse an input file as tab-separated data.

    Examples
    --------
    >>> outputs = convert_genes_to_features("data/10x")
    >>> for output in outputs:
    ...     print(output.name)

    Notes
    -----
    Outputs are written as headerless, index-free, gzip-compressed TSV files.
    """
    data_path = _validate_data_directory(data_dir)

    if not isinstance(overwrite, bool):
        raise TypeError("overwrite must be a Boolean value")

    # Sort inputs to make conversion and return order deterministic.
    gene_files = sorted(data_path.glob("*_genes.tsv.gz"))

    if not gene_files:
        raise FileNotFoundError(
            f"No *_genes.tsv.gz files found in: {data_path}"
        )

    print(f"Found {len(gene_files)} genes.tsv.gz files\n")

    converted: list[Path] = []
    skipped: list[Path] = []

    for gene_file in gene_files:
        # Replace only the terminal legacy suffix when deriving the output.
        feature_file = gene_file.with_name(
            gene_file.name.removesuffix("_genes.tsv.gz") + "_features.tsv.gz"
        )

        if feature_file.exists() and not overwrite:
            print(f"Skipping existing: {feature_file.name}")
            skipped.append(feature_file)
            continue

        # Read every field as text so identifiers retain their exact spelling.
        genes = pd.read_csv(gene_file, sep="\t", header=None, dtype=str)

        if genes.shape[1] < 2:
            raise ValueError(
                f"{gene_file.name} has only {genes.shape[1]} column(s). "
                "Expected at least 2 columns."
            )

        # Modern 10X feature files use ID, symbol, and feature-type columns.
        features = genes.iloc[:, :2].copy()
        features[2] = "Gene Expression"

        features.to_csv(
            feature_file,
            sep="\t",
            header=False,
            index=False,
            compression="gzip",
        )

        converted.append(feature_file)
        print(
            "Converted:\n"
            f"  {gene_file.name}\n"
            f"  -> {feature_file.name}\n"
            f"  {len(features):,} features"
        )

    print(f"\nDone.\nConverted: {len(converted)}\nSkipped:   {len(skipped)}")

    return converted


# =============================================================================
# Quality control and cell calling
# =============================================================================


def cellranger_qc_summary(
    meta,
    dataDir,
    sample_col="SampleName",
    label_col=None,
    group_col=None,
    colors=None,
    metrics=None,
    reads_per_cell_refs=(20000, 30000),
    target_reads_per_cell=30000,
    reference_lines=None,
    ncols=3,
    panel_width=4,
    panel_height=3.5,
    rotation=45,
    show_values=True,
    show=True,
    save_dir=None,
    prefix="CellRanger_QC",
    dpi=300,
    verbose=True
):
    """
    Read Cell Ranger count metrics_summary.csv files and
    generate sample-level QC summaries.

    Parameters
    ----------
    meta : pandas.DataFrame
        Sample metadata. One row per sample.

    dataDir : str or Path
        Parent directory containing Cell Ranger sample folders.

    sample_col : str
        Metadata column matching the Cell Ranger folder name.

    label_col : str or None
        Metadata column used as figure labels.
        If None, use sample_col.

    group_col : str or None
        Metadata column used to assign consistent colors.

    colors : dict, list or None
        Custom colors for samples or groups.

    metrics : list or None
        QC metrics to plot. If None, use default metrics.

    reads_per_cell_refs : tuple
        Reference lines for mean reads per cell.

    target_reads_per_cell : int
        Target for calculating additional sequencing.

    reference_lines : dict or None
        Optional reference lines for other QC metrics.
        Percentage metrics use a 0-100 scale.

    ncols : int
        Number of metric panels in each row.
    panel_width, panel_height : float
        Width and height of each panel in inches.
    rotation : float
        Sample-label rotation in degrees.
    show_values : bool
        Annotate bars with their metric values.
    show : bool
        Display the assembled figure using Matplotlib.
    save_dir : str, Path or None
        Directory for saving tables and PDF and PNG figures. Existing files
        with matching names are overwritten.
    prefix : str
        Filename stem for saved tables and figures.
    dpi : int
        Resolution of the PNG in dots per inch.
    verbose : bool
        Print import progress and a sequencing-depth summary.

    Returns
    -------
    dict
        summary       : All metadata and Cell Ranger metrics.
        summary_key   : Selected important QC metrics.
        sequencing    : Additional sequencing requirements.
        failed_samples: Missing or unreadable files.
        unavailable_metrics : Requested metrics with no usable numeric values.
        colors        : Mapping of group or sample labels to colours.
        figure        : Matplotlib figure.
        axes          : Two-dimensional array of axes, including hidden panels.

    Notes
    -----
    Reads one summary row per sample. Additional sequencing assumes a
    constant cell count and is an arithmetic estimate at the specified target.
    Unmarked fractional values for known percentage metrics are multiplied
    by 100. This is a sample-level report and does not filter cells.
    """

    # Validate input

    from matplotlib.ticker import StrMethodFormatter

    dataDir = _validate_data_directory(dataDir)
    if not isinstance(meta, pd.DataFrame) or not meta.columns.is_unique:
        raise ValueError("meta must be a DataFrame with unique column names.")
    meta = meta.copy().reset_index(drop=True)

    label_col = sample_col if label_col is None else label_col

    required_cols = [sample_col, label_col]

    if group_col is not None:
        required_cols.append(group_col)

    missing_cols = [
        col for col in required_cols
        if col not in meta.columns
    ]

    if missing_cols:
        raise ValueError(
            f"Missing metadata columns: {missing_cols}"
        )

    if meta.empty:
        raise ValueError("Metadata is empty.")

    if meta[sample_col].isna().any():
        raise ValueError("Missing sample IDs in metadata.")

    meta[sample_col] = (
        meta[sample_col].astype(str).str.strip()
    )

    if meta[sample_col].eq("").any():
        raise ValueError("Empty sample IDs in metadata.")

    if meta[sample_col].duplicated().any():
        raise ValueError(
            f"Duplicated sample IDs in {sample_col}"
        )

    if isinstance(ncols, bool) or not isinstance(ncols, Integral) or ncols < 1:
        raise ValueError("ncols must be >= 1.")

    if not np.isfinite(target_reads_per_cell) or target_reads_per_cell <= 0:
        raise ValueError(
            "target_reads_per_cell must be positive."
        )

    if sample_col in {"MetricsFile", "Error"} or "MetricsFile" in meta:
        raise ValueError("Metadata conflicts with reserved diagnostic columns.")
    for sample in meta[sample_col]:
        if Path(sample).name != sample or sample in {".", ".."} or ":" in sample or "\\" in sample:
            raise ValueError(f"Sample must be a folder name: {sample!r}")
    if save_dir is not None and (
        not isinstance(prefix, str) or not prefix.strip() or prefix in {".", ".."}
        or any(char in prefix for char in "/\\:")
    ):
        raise ValueError("prefix must be a non-empty filename stem.")

    # Define QC metrics

    default_metrics = [
        "Estimated Number of Cells",
        "Mean Reads per Cell",
        "Median Genes per Cell",
        "Median UMI Counts per Cell",
        "Sequencing Saturation",
        "Fraction Reads in Cells",
        "Valid Barcodes",
        "Reads Mapped to Genome",
        "Reads Mapped Confidently to Transcriptome",
        "Q30 Bases in Barcode",
        "Q30 Bases in RNA Read",
        "Q30 Bases in UMI"
    ]

    metric_titles = {
        "Estimated Number of Cells": "Estimated cells",
        "Mean Reads per Cell": "Mean reads per cell",
        "Median Genes per Cell": "Median genes per cell",
        "Median UMI Counts per Cell": "Median UMIs per cell",
        "Sequencing Saturation": "Sequencing saturation",
        "Fraction Reads in Cells": "Fraction reads in cells",
        "Valid Barcodes": "Valid barcodes",
        "Valid UMIs": "Valid UMIs",
        "Reads Mapped to Genome": "Genome mapping",
        "Reads Mapped Confidently to Genome":
            "Confident genome mapping",
        "Reads Mapped Confidently to Transcriptome":
            "Confident transcriptome mapping",
        "Q30 Bases in Barcode": "Q30 – Barcode",
        "Q30 Bases in RNA Read": "Q30 – RNA read",
        "Q30 Bases in UMI": "Q30 – UMI",
        "Total Genes Detected": "Total genes detected",
        "Number of Reads": "Total read pairs"
    }

    # Handle naming differences between Cell Ranger versions
    metric_aliases = {
        "Q30 Bases in RNA": "Q30 Bases in RNA Read",
        "cDNA PCR Duplication": "Sequencing Saturation"
    }

    metrics = (
        default_metrics.copy()
        if metrics is None
        else [metrics] if isinstance(metrics, str) else list(metrics)
    )

    # Remove duplicated metric names
    metrics = list(dict.fromkeys(metric_aliases.get(metric, metric) for metric in metrics))

    # Helper functions

    def is_percentage_metric(metric):
        return (
            metric.startswith("Q30")
            or metric.startswith("Reads Mapped")
            or metric.startswith("Reads Confidently Mapped")
            or metric.startswith("Fraction")
            or metric in {
                "Sequencing Saturation",
                "Valid Barcodes",
                "Valid UMIs"
            }
        )

    def parse_metric(value, metric):
        """
        Convert Cell Ranger values to numeric values.

        Examples
        --------
        '18,234' -> 18234
        '45.6%'  -> 45.6

        Percentage metrics are returned on a 0-100 scale.
        Unmarked fractions between 0 and 1 are assumed
        to be fractions and multiplied by 100.
        """

        if pd.isna(value):
            return np.nan

        value = str(value).strip().replace(",", "")

        if value.lower() in {
            "", "nan", "none", "na", "n/a", "--"
        }:
            return np.nan

        has_percent = value.endswith("%")

        if has_percent:
            value = value[:-1]

        try:
            numeric = float(value)
            if not np.isfinite(numeric):
                return np.nan

            if (
                is_percentage_metric(metric)
                and not has_percent
                and 0 <= numeric <= 1
            ):
                numeric *= 100

            return numeric

        except ValueError:
            return value

    # Read metrics_summary.csv for each sample

    results = []
    failed_samples = []

    for i, row in meta.iterrows():
        sample = row[sample_col]

        metrics_file = (
            dataDir
            / sample
            / "outs"
            / "metrics_summary.csv"
        )

        try:
            if not metrics_file.is_file():
                raise FileNotFoundError(metrics_file)

            sample_metrics = pd.read_csv(
                metrics_file,
                dtype=str,
                encoding="utf-8-sig"
            )

            sample_metrics.columns = (
                sample_metrics.columns.str.strip()
            )

            if len(sample_metrics) != 1:
                raise ValueError(
                    "Expected one row in metrics_summary.csv; "
                    f"found {len(sample_metrics)}."
                )

            metric_dict = {}

            for metric, value in (
                sample_metrics.iloc[0].items()
            ):
                canonical_metric = metric_aliases.get(
                    metric, metric
                )

                # Prefer canonical names when both are present
                if (
                    canonical_metric in sample_metrics.columns
                    and canonical_metric != metric
                ):
                    continue

                metric_dict[canonical_metric] = parse_metric(
                    value,
                    canonical_metric
                )

            # Prevent accidental overwriting of metadata
            overlap = set(row.index) & set(metric_dict)

            if overlap:
                raise ValueError(
                    f"Metadata/metric column overlap: {overlap}"
                )

            sample_result = row.to_dict()
            sample_result.update(metric_dict)

            sample_result["MetricsFile"] = str(metrics_file)

            results.append(sample_result)

            if verbose:
                print(
                    f"[{i + 1}/{len(meta)}] "
                    f"Loaded {sample}"
                )

        except (OSError, ValueError, UnicodeError) as error:
            failed_samples.append({
                sample_col: sample,
                "MetricsFile": str(metrics_file),
                "Error": str(error)
            })

            if verbose:
                print(
                    f"[{i + 1}/{len(meta)}] "
                    f"Failed: {sample} | {error}"
                )

    failed_samples = pd.DataFrame(
        failed_samples,
        columns=[sample_col, "MetricsFile", "Error"]
    )

    if not results:
        raise RuntimeError(
            "No Cell Ranger metrics were successfully loaded. "
            + "; ".join(f"{row[sample_col]}: {row['Error']}" for row in failed_samples.head().to_dict("records"))
        )

    qc_summary = pd.DataFrame(results)

    # Extract important QC metrics

    important_metrics = default_metrics + [
        "Number of Reads",
        "Total Genes Detected",
        "Valid UMIs",
        "Reads Mapped Confidently to Genome"
    ]

    summary_cols = [
        sample_col,
        label_col
    ]

    if group_col is not None:
        summary_cols.append(group_col)

    summary_cols += important_metrics
    summary_cols = list(dict.fromkeys(summary_cols))

    summary_cols = [
        col for col in summary_cols
        if col in qc_summary.columns
    ]

    qc_summary_key = qc_summary[summary_cols].copy()

    # Calculate additional sequencing requirements

    def numeric_column(column):
        if column not in qc_summary.columns:
            return pd.Series(
                np.nan,
                index=qc_summary.index
            )

        return pd.to_numeric(
            qc_summary[column],
            errors="coerce"
        )

    n_cells = numeric_column("Estimated Number of Cells")
    reads_per_cell = numeric_column("Mean Reads per Cell")
    total_reads = numeric_column("Number of Reads")

    # Use actual total reads where available
    # Otherwise estimate from cells × mean reads/cell
    total_reads = total_reads.fillna(
        n_cells * reads_per_cell
    )

    target_total_reads = (
        n_cells * target_reads_per_cell
    )

    additional_reads = (
        target_total_reads - total_reads
    ).clip(lower=0)

    sequencing = qc_summary[
        list(dict.fromkeys([sample_col, label_col]))
    ].copy()

    sequencing["Estimated_Cells"] = n_cells

    sequencing["Current_Reads_per_Cell"] = (
        reads_per_cell
    )

    sequencing["Sequencing_Saturation_pct"] = (
        numeric_column("Sequencing Saturation")
    )

    sequencing["Median_Genes_per_Cell"] = (
        numeric_column("Median Genes per Cell")
    )

    sequencing["Median_UMIs_per_Cell"] = (
        numeric_column("Median UMI Counts per Cell")
    )

    sequencing["Target_Reads_per_Cell"] = (
        target_reads_per_cell
    )

    sequencing["Current_Read_Pairs_M"] = (
        total_reads / 1e6
    )

    sequencing["Target_Read_Pairs_M"] = (
        target_total_reads / 1e6
    )

    sequencing["Additional_Read_Pairs_M"] = (
        additional_reads / 1e6
    )

    # Assuming PE150 sequencing
    sequencing["Additional_Gb_PE150"] = (
        additional_reads * 300 / 1e9
    )

    # Assuming 28 bp R1 + 90 bp R2
    sequencing["Additional_Gb_28_90"] = (
        additional_reads * 118 / 1e9
    )

    sequencing["Depth_Status"] = np.select(
        [
            reads_per_cell.isna(),
            (reads_per_cell < 20000) & (reads_per_cell < target_reads_per_cell),
            reads_per_cell < target_reads_per_cell
        ],
        [
            "Missing",
            "Below 20k",
            "Below target"
        ],
        default="Target reached"
    )

    # Assign plotting labels and colors

    labels = (
        qc_summary[label_col]
        .fillna(qc_summary[sample_col])
        .astype(str)
        .tolist()
    )

    if group_col is None:
        groups = qc_summary[sample_col].tolist()

    else:
        groups = (
            qc_summary[group_col]
            .fillna("Unknown")
            .astype(str)
            .tolist()
        )

    unique_groups = list(dict.fromkeys(groups))

    default_colors = CELLRANGER_QC_COLORS

    if colors is None:
        color_dict = {
            group: default_colors[
                i % len(default_colors)
            ]
            for i, group in enumerate(unique_groups)
        }

    elif isinstance(colors, Mapping):
        color_dict = {
            group: colors.get(group, "#B5B5B5")
            for group in unique_groups
        }

    else:
        colors = list(colors)

        if len(colors) < len(unique_groups):
            raise ValueError(
                "Not enough colors for all samples/groups."
            )

        color_dict = dict(zip(unique_groups, colors))

    bar_colors = [
        color_dict[group]
        for group in groups
    ]

    # Prepare reference lines

    plot_refs = {
        "Mean Reads per Cell": reads_per_cell_refs
    }

    if reference_lines is not None:
        plot_refs.update(reference_lines)

    # Skip metrics missing from all samples
    available_metrics = [
        metric for metric in metrics
        if metric in qc_summary.columns
        and numeric_column(metric).notna().any()
    ]

    unavailable_metrics = [
        metric for metric in metrics
        if metric not in available_metrics
    ]

    if unavailable_metrics and verbose:
        print(
            "\nUnavailable plotting metrics:",
            unavailable_metrics
        )

    if not available_metrics:
        raise ValueError(
            "None of the requested QC metrics are available."
        )

    # Generate QC summary figure

    nrows = math.ceil(
        len(available_metrics) / ncols
    )

    fig, axes = plt.subplots(
        nrows=nrows,
        ncols=ncols,
        figsize=(
            ncols * panel_width,
            nrows * panel_height
        ),
        squeeze=False,
        constrained_layout=True
    )

    axes_flat = axes.ravel()

    x = np.arange(len(qc_summary))

    for ax, metric in zip(
        axes_flat,
        available_metrics
    ):
        values = numeric_column(metric).to_numpy(
            dtype=float
        )

        valid = np.isfinite(values)

        bars = ax.bar(
            x[valid],
            values[valid],
            color=np.asarray(bar_colors)[valid],
            width=0.65,
            edgecolor="#555555",
            linewidth=0.4,
            zorder=3
        )

        is_pct = is_percentage_metric(metric)

        # Reference lines
        refs = plot_refs.get(metric, [])

        if refs is None:
            refs = []

        if np.isscalar(refs):
            refs = [refs]

        refs = [float(ref) for ref in refs]
        if not all(np.isfinite(ref) and ref >= 0 for ref in refs):
            raise ValueError(f"Reference lines for {metric!r} must be finite and non-negative.")

        reference_colors = CELLRANGER_QC_REFERENCE_COLORS

        for j, ref in enumerate(refs):
            ax.axhline(
                ref,
                color=reference_colors[
                    j % len(reference_colors)
                ],
                linestyle="--",
                linewidth=1,
                zorder=2
            )

            ax.text(
                0.98,
                ref,
                f"{ref:,.0f}" + ("%" if is_pct else ""),
                transform=ax.get_yaxis_transform(),
                ha="right",
                va="bottom",
                fontsize=8,
                color=reference_colors[
                    j % len(reference_colors)
                ]
            )

        # Axis limits
        if is_pct:
            ymax = max(
                100,
                np.nanmax(values),
                max(refs, default=0)
            )

            ax.set_ylim(0, ymax * 1.12)
            ax.set_ylabel("%")

        else:
            ymax = max(
                np.nanmax(values),
                max(refs, default=0),
                1
            )

            ax.set_ylim(0, ymax * 1.18)

            ax.yaxis.set_major_formatter(
                StrMethodFormatter("{x:,.0f}")
            )

        # Show numeric values above each bar
        if show_values:
            for bar, value in zip(bars, values[valid]):
                text = (
                    f"{value:.1f}%"
                    if is_pct
                    else f"{value:,.0f}"
                )

                ax.annotate(
                    text,
                    xy=(
                        bar.get_x() + bar.get_width() / 2,
                        value
                    ),
                    xytext=(0, 3),
                    textcoords="offset points",
                    ha="center",
                    va="bottom",
                    fontsize=9
                )

        # Mark missing metrics
        for position in x[~valid]:
            ax.text(
                position,
                ax.get_ylim()[1] * 0.025,
                "NA",
                ha="center",
                va="bottom",
                fontsize=8,
                color="grey"
            )

        ax.set_title(
            metric_titles.get(metric, metric),
            fontsize=12,
            fontweight="medium",
            pad=10
        )

        ax.set_xticks(x)
        ax.set_xticklabels(
            labels,
            rotation=rotation,
            ha="right" if rotation else "center",
            fontsize=9
        )

        ax.set_xlim(-0.6, len(x) - 0.4)

        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

        ax.grid(
            axis="y",
            linestyle=":",
            alpha=0.3,
            zorder=0
        )

        ax.tick_params(
            axis="both",
            labelsize=9
        )

    # Remove unused panels
    for ax in axes_flat[len(available_metrics):]:
        ax.set_visible(False)

    fig.suptitle(
        "Cell Ranger – Sequencing QC Summary",
        fontsize=16,
        fontweight="medium"
    )

    # Save results

    if save_dir is not None:
        save_dir = Path(save_dir)
        save_dir.mkdir(
            parents=True,
            exist_ok=True
        )

        qc_summary.to_csv(
            save_dir / f"{prefix}_All_metrics.csv",
            index=False
        )

        qc_summary_key.to_csv(
            save_dir / f"{prefix}_Key_metrics.csv",
            index=False
        )

        sequencing.to_csv(
            save_dir / f"{prefix}_Sequencing.csv",
            index=False,
            float_format="%.3f"
        )

        failed_samples.to_csv(
            save_dir / f"{prefix}_Failed_samples.csv",
            index=False
        )

        fig.savefig(
            save_dir / f"{prefix}.pdf",
            bbox_inches="tight"
        )

        fig.savefig(
            save_dir / f"{prefix}.png",
            dpi=dpi,
            bbox_inches="tight",
            facecolor="white"
        )

        if verbose:
            print(f"\nResults saved to: {save_dir}")

    # Print summary

    if verbose:
        print("\n" + "=" * 60)
        print("Cell Ranger QC summary")
        print("=" * 60)

        print(f"Total samples:       {len(meta)}")
        print(f"Successful samples:  {len(qc_summary)}")
        print(f"Failed samples:      {len(failed_samples)}")

        print(
            f"Total estimated cells: "
            f"{n_cells.sum(min_count=1):,.0f}"
        )

        print(
            f"Total read pairs: "
            f"{total_reads.sum(min_count=1) / 1e6:,.2f} M"
        )

        print(
            f"Target reads/cell: "
            f"{target_reads_per_cell:,}"
        )

        print(
            f"Additional read pairs: "
            f"{additional_reads.sum(min_count=1) / 1e6:,.2f} M"
        )

        print(
            f"Additional sequencing (PE150): "
            f"{additional_reads.sum(min_count=1) * 300 / 1e9:,.2f} Gb"
        )

        if additional_reads.isna().any():
            print(
                "Note: sequencing totals exclude samples "
                "with missing read/cell information."
            )

        print("=" * 60)

    if show:
        plt.show()

    return {
        "summary": qc_summary,
        "summary_key": qc_summary_key,
        "sequencing": sequencing,
        "failed_samples": failed_samples,
        "unavailable_metrics": unavailable_metrics,
        "colors": color_dict,
        "figure": fig,
        "axes": axes
    }



def ordmag_filter(
    adata: AnnData,
    expect_cells: int = 8000,
) -> tuple[np.ndarray, float, np.ndarray]:
    """Call cells using an approximate Cell Ranger OrdMag Step 1 filter.

    The function ranks barcodes by their total UMI counts, calculates the 99th
    percentile among the highest-ranked ``expect_cells`` barcodes, and retains
    barcodes with total counts of at least one tenth of that value.

    Parameters
    ----------
    adata : anndata.AnnData
        AnnData object containing the raw UMI count matrix in ``adata.X``.
        Rows must represent barcodes or cells and columns must represent genes.
        Both dense arrays and SciPy sparse matrices are supported.
    expect_cells : int, default=8000
        Approximate number of expected cells. The calculation uses the smaller
        of this value and the number of available barcodes. Must be a positive
        integer; Boolean values are not accepted.

    Returns
    -------
    keep : numpy.ndarray
        One-dimensional Boolean array with one value per barcode. ``True``
        identifies a barcode whose total UMI count meets the OrdMag cutoff.
    threshold : float
        OrdMag UMI cutoff, calculated as one tenth of the 99th percentile of
        the top-ranked barcodes.
    total_umi : numpy.ndarray
        One-dimensional array containing the total UMI count for every barcode
        in the original row order.

    Raises
    ------
    TypeError
        If ``expect_cells`` is not an integer.
    ValueError
        If ``expect_cells`` is not positive or ``adata.X`` has no barcode rows.
    AttributeError
        If ``adata`` does not provide an ``X`` count matrix.

    Examples
    --------
    >>> keep, threshold, total_umi = ordmag_filter(adata, expect_cells=8000)
    >>> filtered_adata = adata[keep].copy()

    Notes
    -----
    This is an approximation of Cell Ranger's OrdMag Step 1 procedure. It does
    not perform EmptyDrops-style testing or other later cell-calling steps.
    """
    if isinstance(expect_cells, bool) or not isinstance(expect_cells, Integral):
        raise TypeError("expect_cells must be an integer")

    if expect_cells <= 0:
        raise ValueError("expect_cells must be greater than zero")

    # Sum raw UMI counts across genes while supporting both sparse and dense X.
    if sparse.issparse(adata.X):
        total_umi = np.asarray(adata.X.sum(axis=1)).ravel()
    else:
        total_umi = np.asarray(adata.X.sum(axis=1)).ravel()

    if total_umi.size == 0:
        raise ValueError("adata.X must contain at least one barcode row")

    # Rank totals without changing the order of values returned to the caller.
    ranked = np.sort(total_umi)[::-1]
    n_barcodes = min(expect_cells, len(ranked))
    top_n = ranked[:n_barcodes]

    # Cell Ranger's OrdMag heuristic uses one tenth of a robust upper count.
    robust_maximum = float(np.percentile(top_n, 99))
    threshold = robust_maximum / 10
    keep = total_umi >= threshold

    print(f"Expected cells: {expect_cells:,}")
    print(f"99th percentile m: {robust_maximum:,.1f} UMIs")
    print(f"OrdMag cutoff m/10: {threshold:,.1f} UMIs")
    print(f"Called cells: {keep.sum():,}")

    return keep, threshold, total_umi


# =============================================================================
# Pseudobulk aggregation and cross-language export
# =============================================================================


def _pseudobulk_integer_counts(matrix: Any) -> sparse.csr_matrix:
    """Validate raw counts and convert to CSR with safe int64 sums."""
    if matrix is None:
        raise ValueError("A raw count matrix is required")
    source = matrix.tocoo() if sparse.issparse(matrix) else np.asarray(matrix)
    values = source.data if sparse.issparse(source) else source
    if (
        values.dtype.kind not in "iuf"
        or not np.isfinite(values).all()
        or np.any(values < 0)
        or (values.dtype.kind == "f" and not np.equal(values, np.floor(values)).all())
    ):
        raise ValueError("Raw counts must be finite non-negative integers")
    if np.sum(values, dtype=np.float64) >= 2**63:
        raise ValueError("Total count exceeds the supported int64 range")
    return sparse.csr_matrix(source.astype(np.int64))





def aggregate_pseudobulk_counts(
    adata: AnnData,
    sample_col: str | Iterable[str] = "Sample",
    groupby: str | Iterable[str] = "CellType",
    metadata_cols: Iterable[str] | None = None,
    layer: str | None = "counts",
    use_raw: bool = False,
    min_cells: int = 20,
    save: str | Path | None = None,
    verbose: bool = True,
) -> AnnData:
    """Aggregate single-cell raw counts into pseudobulk samples.

    Raw counts are summed independently for each observed combination
    of biological sample identifiers and cell population annotations.

    Parameters
    ----------
    adata : anndata.AnnData
        Input AnnData containing cells in rows and genes in columns.
        The input object is not modified.

    sample_col : str or iterable of str, default="Sample"
        Column(s) in adata.obs identifying biological replicates.
        Multiple columns can be supplied when sample identifiers
        are reused across studies or experimental batches.

    groupby : str or iterable of str, default="CellType"
        Additional metadata columns defining cell populations.
        Use an empty tuple to aggregate by biological sample only.

    metadata_cols : iterable of str or None
        Additional metadata columns retained in pseudobulk obs.
        Each column must be constant within each aggregation group.

    layer : str or None, default="counts"
        Layer containing raw integer counts.
        If None, use adata.X unless use_raw=True.

    use_raw : bool, default=False
        Use adata.raw.X and adata.raw.var.
        Requires layer=None. The raw representation must contain
        unnormalized integer counts.

    min_cells : int, default=20
        Minimum number of cells required per pseudobulk sample.

    save : str, pathlib.Path or None
        Optional output path for the pseudobulk h5ad file.

    verbose : bool, default=True
        Print aggregation and quality-control summaries.

    Returns
    -------
    anndata.AnnData
        Pseudobulk AnnData containing:

        X
            Sparse integer count matrix (samples x genes).
        obs
            Pseudobulk sample metadata and QC metrics.
        var
            Original gene annotations.
        uns["pseudobulk_qc"]
            QC summary including excluded aggregation groups.
        uns["pseudobulk_settings"]
            Aggregation parameters and count source.

    Raises
    ------
    KeyError
        If requested metadata columns or count layers are absent.
    ValueError
        If metadata contain missing values, metadata are inconsistent,
        counts are invalid, or no pseudobulk samples pass QC.

    Notes
    -----
    Counts are summed, not averaged. Normalization should be performed
    after aggregation using sample-level methods such as edgeR TMM.

    Groups below min_cells or with zero total counts are excluded.

    The biological sample identifier must represent an independent
    biological replicate, not an individual cell or sequencing lane.
    """

    from anndata import AnnData

    # Validate parameters

    def _as_column_list(value, parameter_name):

        if value is None:
            return []

        if isinstance(value, str):
            value = [value]
        else:
            value = list(value)

        if any(
            not isinstance(x, str) or not x.strip()
            for x in value
        ):
            raise ValueError(
                f"{parameter_name} must contain non-empty column names"
            )

        if len(value) != len(set(value)):
            raise ValueError(
                f"{parameter_name} contains duplicated columns"
            )

        return value

    sample_cols = _as_column_list(
        sample_col,
        "sample_col",
    )

    group_cols = _as_column_list(
        groupby,
        "groupby",
    )

    metadata_cols = _as_column_list(
        metadata_cols,
        "metadata_cols",
    )

    if not sample_cols:
        raise ValueError(
            "At least one biological sample column is required"
        )

    if (
        isinstance(min_cells, bool)
        or not isinstance(min_cells, Integral)
        or min_cells < 1
    ):
        raise ValueError(
            "min_cells must be a positive integer"
        )

    if use_raw and layer is not None:
        raise ValueError(
            "use_raw=True requires layer=None"
        )

    if adata.n_obs == 0 or adata.n_vars == 0:
        raise ValueError("adata is empty")

    if adata.isbacked:
        raise ValueError(
            "Backed AnnData is not supported. "
            "Load into memory using adata.to_memory() first."
        )

    if not adata.obs_names.is_unique:
        raise ValueError(
            "adata.obs_names must be unique"
        )

    # Prepare metadata

    aggregation_cols = list(
        dict.fromkeys(
            sample_cols + group_cols
        )
    )

    metadata_cols = [
        col for col in metadata_cols
        if col not in aggregation_cols
    ]

    required_cols = (
        aggregation_cols + metadata_cols
    )

    if not adata.obs.columns.is_unique:
        raise ValueError("adata.obs column names must be unique")

    missing_cols = [
        col for col in required_cols
        if col not in adata.obs.columns
    ]

    if missing_cols:
        raise KeyError(
            "Missing adata.obs columns: "
            + ", ".join(missing_cols)
        )

    reserved_cols = {
        "PseudobulkID",
        "n_cells",
        "total_counts",
        "n_genes_detected",
        "retained",
        "exclusion_reason",
    }

    conflicting_cols = (
        set(required_cols) & reserved_cols
    )

    if conflicting_cols:
        raise ValueError(
            "Metadata columns conflict with output columns: "
            + ", ".join(sorted(conflicting_cols))
        )

    metadata = adata.obs[
        required_cols
    ].copy()

    if metadata.isna().any().any():

        missing_summary = (
            metadata.isna().sum()
        )

        missing_summary = missing_summary[
            missing_summary > 0
        ]

        raise ValueError(
            "Metadata contain missing values:\n"
            + missing_summary.to_string()
        )

    for col in aggregation_cols:

        metadata[col] = (
            metadata[col]
            .astype(str)
            .str.strip()
        )

        if metadata[col].eq("").any():
            raise ValueError(
                f"Metadata column {col!r} contains blank values"
            )

    # Extract raw count matrix

    if use_raw:

        if adata.raw is None:
            raise ValueError(
                "use_raw=True, but adata.raw is unavailable"
            )

        counts = adata.raw.X
        gene_metadata = adata.raw.var.copy()

        count_source = "adata.raw.X"

    elif layer is not None:

        if layer not in adata.layers:
            raise KeyError(
                f"Layer not found: {layer!r}"
            )

        counts = adata.layers[layer]
        gene_metadata = adata.var.copy()

        count_source = f"adata.layers[{layer!r}]"

    else:

        counts = adata.X
        gene_metadata = adata.var.copy()

        count_source = "adata.X"

    if not gene_metadata.index.is_unique:
        raise ValueError(
            "Gene identifiers must be unique"
        )

    if counts is None or counts.shape != (
        adata.n_obs,
        len(gene_metadata),
    ):
        raise ValueError(
            "Count matrix dimensions do not match metadata"
        )

    # Validate raw counts

    counts = _pseudobulk_integer_counts(counts)

    # Define pseudobulk aggregation groups

    group_codes = (
        metadata.groupby(
            aggregation_cols,
            observed=True,
            sort=False,
        )
        .ngroup()
        .to_numpy(dtype=np.int64)
    )

    grouped_metadata = metadata.groupby(
        group_codes,
        sort=True,
    )

    # Additional metadata must be constant within each group

    if metadata_cols:

        metadata_consistency = (
            grouped_metadata[metadata_cols]
            .nunique(dropna=False)
        )

        conflicts = metadata_consistency.gt(1)

        if conflicts.any().any():

            conflicting_cols = (
                conflicts.columns[
                    conflicts.any(axis=0)
                ].tolist()
            )

            raise ValueError(
                "Metadata are inconsistent within pseudobulk "
                "aggregation groups: "
                + ", ".join(conflicting_cols)
                + ". Check sample identifiers or include "
                "the relevant columns in the aggregation groups."
            )

    pb_metadata = grouped_metadata.first()

    pb_metadata["n_cells"] = (
        grouped_metadata.size().astype(int)
    )

    n_groups = len(pb_metadata)

    # Aggregate raw counts using sparse matrix multiplication

    # Membership matrix: pseudobulk groups x cells

    membership = sparse.csr_matrix(

        (
            np.ones(
                adata.n_obs,
                dtype=np.int64,
            ),

            (
                group_codes,
                np.arange(adata.n_obs),
            ),
        ),

        shape=(
            n_groups,
            adata.n_obs,
        ),
    )

    # (groups x cells) @ (cells x genes)
    # = groups x genes

    pb_counts = (
        membership @ counts
    ).tocsr()

    pb_counts.eliminate_zeros()

    # Calculate pseudobulk QC metrics

    pb_metadata["total_counts"] = np.asarray(
        pb_counts.sum(axis=1)
    ).ravel()

    pb_metadata["n_genes_detected"] = (
        pb_counts.getnnz(axis=1)
    )

    pb_metadata.index = pd.Index(

        [
            f"PB_{i + 1:05d}"
            for i in range(n_groups)
        ],

        name="PseudobulkID",
    )

    sufficient_cells = (
        pb_metadata["n_cells"] >= min_cells
    )

    nonzero_counts = (
        pb_metadata["total_counts"] > 0
    )

    keep = (
        sufficient_cells & nonzero_counts
    )

    pb_metadata["retained"] = keep

    pb_metadata["exclusion_reason"] = np.select(

        [
            ~sufficient_cells & ~nonzero_counts,
            ~sufficient_cells,
            ~nonzero_counts,
        ],

        [
            "Low cell number and zero counts",
            "Low cell number",
            "Zero counts",
        ],

        default="Retained",
    )

    qc_summary = pb_metadata.copy()

    if not keep.any():

        raise ValueError(
            "No pseudobulk samples passed QC. "
            f"Check min_cells={min_cells} and count availability."
        )

    # Construct pseudobulk AnnData

    pb = AnnData(

        X=pb_counts[
            keep.to_numpy(),
            :
        ].copy(),

        obs=pb_metadata.loc[
            keep
        ].drop(
            columns=[
                "retained",
                "exclusion_reason",
            ]
        ).copy(),

        var=gene_metadata.copy(),
    )

    pb.uns["pseudobulk_qc"] = (
        qc_summary
    )

    pb.uns["pseudobulk_settings"] = {

        "sample_cols": sample_cols,

        "group_cols": group_cols,

        "metadata_cols": metadata_cols,

        "aggregation_cols": aggregation_cols,

        "count_source": count_source,

        "aggregation_method": "sum",

        "min_cells": int(min_cells),

        "n_input_cells": int(adata.n_obs),

        "n_input_genes": int(len(gene_metadata)),

        "n_groups_before_qc": int(n_groups),

        "n_groups_after_qc": int(pb.n_obs),
    }

    # Report aggregation summary

    if verbose:

        print("\n" + "=" * 70)
        print("Pseudobulk count aggregation")
        print("=" * 70)

        print(f"Count source: {count_source}")

        print(
            "Aggregation columns:",
            " + ".join(aggregation_cols),
        )

        print(f"Input cells: {adata.n_obs:,}")

        print(f"Input genes: {len(gene_metadata):,}")

        print(f"Minimum cells per sample: {min_cells}")

        print(f"Groups before QC: {n_groups:,}")

        print(f"Groups after QC: {pb.n_obs:,}")

        print(
            f"Excluded groups: "
            f"{n_groups - pb.n_obs:,}"
        )

        print(
            f"Retained cells: "
            f"{pb.obs['n_cells'].sum():,}"
        )

        print(
            f"Pseudobulk matrix: "
            f"{pb.n_obs:,} samples x "
            f"{pb.n_vars:,} genes"
        )

        print("\nPseudobulk QC:")

        print(
            qc_summary["exclusion_reason"]
            .value_counts()
            .to_string()
        )

        if group_cols:

            group_summary = (

                pb.obs.groupby(
                    group_cols,
                    observed=True,
                    sort=False,
                )

                .agg(
                    n_samples=("n_cells", "size"),
                    total_cells=("n_cells", "sum"),
                    min_cells=("n_cells", "min"),
                    median_cells=("n_cells", "median"),
                    max_cells=("n_cells", "max"),
                )
            )

            print("\nCell population summary:")

            print(
                group_summary.to_string()
            )

    # Optionally save pseudobulk AnnData

    if save is not None:

        save = Path(save)

        save.parent.mkdir(
            parents=True,
            exist_ok=True,
        )

        pb.write_h5ad(save)

        if verbose:
            print(f"\nSaved: {save}")

    return pb



def export_pseudobulk_counts(
    pb: AnnData,
    outdir: str | Path,
    verbose: bool = True,
) -> dict[str, Path]:
    """Export a pseudobulk AnnData bundle for read_pseudobulk_project() in R.

    Parameters
    ----------
    pb : anndata.AnnData
        Pseudobulk object with unnormalized integer counts in X, samples in
        rows, genes in columns, and unique non-blank sample and feature IDs.
        Every sample must have a positive library size. Optional
        uns["pseudobulk_qc"] must be a pandas DataFrame.
    outdir : str or pathlib.Path
        Output directory, created if absent. Existing bundle files are
        protected. Use a new folder for each export.
    verbose : bool, default=True
        Print matrix dimensions and output paths.

    Returns
    -------
    dict[str, pathlib.Path]
        Paths keyed by "counts", "metadata", "genes", and optionally "qc".
        Counts are written as a genes-by-samples integer Matrix Market file.
        Metadata and gene tables are written in the corresponding axis order.
    """
    from scipy.io import mmwrite

    if pb.isbacked or not pb.n_obs or not pb.n_vars:
        raise ValueError("Provide a non-empty in-memory pseudobulk AnnData")
    for names in (pb.obs_names, pb.var_names):
        if not names.is_unique or names.hasnans or any(not str(x).strip() for x in names):
            raise ValueError("Sample and feature identifiers must be unique and non-blank")
    if (not pb.obs.columns.is_unique or not pb.var.columns.is_unique
            or "PseudobulkID" in pb.obs or "FeatureID" in pb.var):
        raise ValueError("Annotation columns must be unique and avoid reserved export IDs")

    counts = _pseudobulk_integer_counts(pb.X)
    if np.any(np.asarray(counts.sum(axis=1)).ravel() == 0):
        raise ValueError("One or more pseudobulk samples contain zero counts")

    genes = pb.var.copy()
    for column in ("gene_id", "gene_name"):
        if column not in genes:
            genes[column] = pb.var_names.to_numpy()
    qc = pb.uns.get("pseudobulk_qc")
    if qc is not None and not isinstance(qc, pd.DataFrame):
        raise TypeError("pb.uns['pseudobulk_qc'] must be a pandas DataFrame")

    outdir = Path(outdir)
    files = {
        "counts": outdir / "counts.mtx",
        "metadata": outdir / "metadata.tsv",
        "genes": outdir / "genes.tsv",
    }
    qc_path = outdir / "Pseudobulk_QC.csv"
    for path in (*files.values(), qc_path):
        if path.exists():
            raise FileExistsError(f"Bundle output already exists: {path}")
    outdir.mkdir(parents=True, exist_ok=True)

    # Matrix Market carries dimensions but no identifiers. Both tables must
    # retain their original AnnData axis order for the R reader.
    mmwrite(str(files["counts"]), counts.T.tocoo(), field="integer", symmetry="general")
    pb.obs.to_csv(files["metadata"], sep="\t", index_label="PseudobulkID")
    genes.to_csv(files["genes"], sep="\t", index_label="FeatureID")
    if qc is not None:
        qc.to_csv(qc_path)
        files["qc"] = qc_path

    if verbose:
        print(f"Exported {pb.n_obs:,} samples and {pb.n_vars:,} genes to {outdir}")
        for name, path in files.items():
            print(f"{name}: {path}")
    return files



def export_scrna_limma_inputs(
    adata: AnnData,
    outdir: str | Path,
    data_source: str = "raw",
    counts_layer: str | None = "counts",
    counts_adata: AnnData | None = None,
    metadata_columns: Iterable[str] | None = None,
    verbose: bool = True,
) -> dict[str, Any]:
    """
    Export AnnData for run_scrna_limma_pairwise() in R.

    Parameters
    ----------
    adata : AnnData
        AnnData containing normalized expression and cell metadata.

    outdir : str or Path
        Destination directory, created if needed. Existing bundle files
        are protected from overwrites.

    data_source : str
        "raw" : use adata.raw.X
        "X"   : use adata.X
        Other : use adata.layers[data_source]

        Expression must be natural-log log1p normalized,
        non-scaled and non-regressed.

    counts_layer : str or None
        Layer containing raw integer counts.
        If None, use X from the count-containing AnnData.

    counts_adata : AnnData or None
        Optional independent AnnData containing full-gene
        raw counts. If None, use adata.

    metadata_columns : iterable of str or None
        Metadata columns to export.
        If None, export all columns from adata.obs.

    verbose : bool
        Print export summary.

    Returns
    -------
    dict
        Output directory, dimensions, source settings, nonzero counts,
        metadata column names, and string paths keyed by genes, barcodes,
        metadata, data, and counts. Both Matrix Market files have genes in
        rows and cells in columns, in the order given by the ID files.
    """

    from scipy.io import mmwrite

    if adata.isbacked or (counts_adata is not None and counts_adata.isbacked):
        raise ValueError("Export requires in-memory AnnData objects")

    # Extract normalized expression

    if data_source == "raw":

        if adata.raw is None:
            raise ValueError("adata.raw is not available.")

        data_mat = adata.raw.X
        genes = pd.Index(adata.raw.var_names.astype(str))

    elif data_source == "X":

        data_mat = adata.X
        genes = pd.Index(adata.var_names.astype(str))

    else:

        if data_source not in adata.layers:
            raise KeyError(
                f"Layer '{data_source}' was not found."
            )

        data_mat = adata.layers[data_source]
        genes = pd.Index(adata.var_names.astype(str))

    barcodes = pd.Index(adata.obs_names.astype(str))

    if not genes.is_unique:
        raise ValueError("Duplicated gene names detected.")

    if not barcodes.is_unique:
        raise ValueError("Duplicated cell barcodes detected.")

    if len(genes) == 0 or len(barcodes) == 0:
        raise ValueError("No genes or cells available.")

    for identifiers in (genes, barcodes):
        if any(not value.strip() or any(ch in value for ch in "\t\r\n")
               for value in identifiers):
            raise ValueError("Gene and cell IDs must be non-blank single TSV fields")

    # Extract and align raw counts

    count_obj = adata if counts_adata is None else counts_adata

    if not count_obj.obs_names.is_unique:
        raise ValueError("Duplicated barcodes in count object.")

    if not count_obj.var_names.is_unique:
        raise ValueError("Duplicated genes in count object.")

    missing_cells = barcodes.difference(count_obj.obs_names)
    missing_genes = genes.difference(count_obj.var_names)

    if len(missing_cells) > 0:
        raise ValueError(
            f"{len(missing_cells):,} cells missing from counts. "
            f"Examples: {missing_cells[:5].tolist()}"
        )

    if len(missing_genes) > 0:
        raise ValueError(
            f"{len(missing_genes):,} genes missing from counts. "
            f"Examples: {missing_genes[:5].tolist()}\n"
            "Please provide full-gene counts_adata, "
            "or select data_source='X' to export current genes only."
        )

    # Enforce identical cell and gene order
    count_obj = count_obj[barcodes, genes]

    if counts_layer is None:

        counts_mat = count_obj.X

    else:

        if counts_layer not in count_obj.layers:
            raise KeyError(
                f"Counts layer '{counts_layer}' was not found."
            )

        counts_mat = count_obj.layers[counts_layer]

    # Validate stored values before coalescing sparse duplicates.
    expected_shape = (len(barcodes), len(genes))
    if data_mat is None or data_mat.shape != expected_shape:
        raise ValueError("Normalized expression dimensions do not match the IDs")
    if counts_mat is None or counts_mat.shape != expected_shape:
        raise ValueError("Raw count dimensions do not match the IDs")
    source = data_mat.tocoo() if sparse.issparse(data_mat) else np.asarray(data_mat)
    values = source.data if sparse.issparse(source) else source
    if values.dtype.kind not in "iuf" or not np.isfinite(values).all() or np.any(values < 0):
        raise ValueError("Use finite non-negative unscaled log1p normalized expression")

    data_mat = sparse.csr_matrix(source, dtype=np.float64, copy=True)
    data_mat.sum_duplicates()
    if not np.isfinite(data_mat.data).all():
        raise ValueError("Coalesced normalized expression contains non-finite values")
    counts_mat = _pseudobulk_integer_counts(counts_mat)
    data_mat.eliminate_zeros()
    counts_mat.eliminate_zeros()

    # Prepare cell metadata

    if not adata.obs.columns.is_unique:
        raise ValueError("adata.obs column names must be unique")
    if metadata_columns is None:

        metadata = adata.obs.copy()

    else:
        metadata_columns = (
            [metadata_columns] if isinstance(metadata_columns, str)
            else list(metadata_columns)
        )
        if len(metadata_columns) != len(set(metadata_columns)):
            raise ValueError("metadata_columns must not contain duplicates")

        missing_columns = [
            col for col in metadata_columns
            if col not in adata.obs.columns
        ]

        if missing_columns:
            raise KeyError(
                f"Missing metadata columns: {missing_columns}"
            )

        metadata = adata.obs[metadata_columns].copy()

    metadata = metadata.loc[barcodes].copy()

    # CellID must be identical to barcodes.tsv
    if "CellID" in metadata.columns:
        metadata = metadata.drop(columns="CellID")

    metadata.insert(
        0,
        "CellID",
        barcodes.to_numpy()
    )

    # Create output directory

    outdir = Path(outdir)
    files = {
        "genes": outdir / "genes.tsv",
        "barcodes": outdir / "barcodes.tsv",
        "metadata": outdir / "metadata.tsv",
        "data": outdir / "data.mtx",
        "counts": outdir / "counts.mtx"
    }

    for path in files.values():
        if path.exists():
            raise FileExistsError(f"Bundle output already exists: {path}")
    outdir.mkdir(parents=True, exist_ok=True)

    # Write one literal ID per line for R's readLines().
    files["genes"].write_text("\n".join(genes) + "\n", encoding="utf-8")
    files["barcodes"].write_text("\n".join(barcodes) + "\n", encoding="utf-8")

    metadata.to_csv(
        files["metadata"],
        sep="\t",
        index=False,
        header=True,
        na_rep="NA"
    )

    # Export matrices as genes x cells

    mmwrite(
        str(files["data"]),
        data_mat.T.tocoo(),
        field="real",
        symmetry="general"
    )

    mmwrite(
        str(files["counts"]),
        counts_mat.T.tocoo(),
        field="integer",
        symmetry="general"
    )

    # Export summary

    summary = {
        "outdir": str(outdir),
        "n_genes": len(genes),
        "n_cells": len(barcodes),
        "matrix_shape": (len(genes), len(barcodes)),
        "data_source": data_source,
        "counts_layer": counts_layer,
        "data_nnz": data_mat.nnz,
        "counts_nnz": counts_mat.nnz,
        "metadata_columns": metadata.columns.tolist(),
        "files": {
            key: str(value)
            for key, value in files.items()
        }
    }

    if verbose:
        print(f"Exported {len(genes):,} genes and {len(barcodes):,} cells to {outdir}")
        for name, path in files.items():
            print(f"{name}: {path}")

    return summary



# =============================================================================
# Gene identifier matching
# =============================================================================


def match_genes_to_adata(
    gene_list: Iterable[str],
    adata: AnnData,
) -> list[str]:
    """Match requested genes to the variable names of an AnnData object.

    Each requested gene is first matched exactly against ``adata.var_names``.
    If no exact match exists, a case-insensitive match is attempted. When
    multiple AnnData variables differ only by letter case, the first variable
    in ``adata.var_names`` is used. Missing genes are omitted, and duplicate
    matches are removed while preserving requested-gene order.

    Parameters
    ----------
    gene_list : iterable of str
        Gene names to match. Each value is converted to a stripped string.
        Empty values and genes absent from ``adata.var_names`` are ignored.
    adata : anndata.AnnData
        AnnData object whose ``var_names`` define the available genes. The
        object is inspected but is not modified.

    Returns
    -------
    list[str]
        Matched gene names using the exact spelling and capitalization stored
        in ``adata.var_names``. The list contains no duplicates.

    Raises
    ------
    TypeError
        If ``gene_list`` is a single string rather than an iterable of gene
        names.
    AttributeError
        If ``adata`` does not provide ``var_names``.

    Examples
    --------
    >>> genes = match_genes_to_adata(["SFTPC", "Krt8"], adata)

    Notes
    -----
    Case-insensitive matching can be ambiguous when variable names differ
    only by capitalization. The first variable is retained deterministically.
    """
    if isinstance(gene_list, (str, bytes)):
        raise TypeError("gene_list must be an iterable of gene names, not a string")

    if not hasattr(adata, "var_names"):
        raise AttributeError("adata must provide a var_names attribute")

    var_names = pd.Index(adata.var_names).astype(str)
    exact_names = set(var_names)

    # Keep the first stored spelling for case-insensitive collisions.
    upper_to_name: dict[str, str] = {}
    for var_name in var_names:
        upper_to_name.setdefault(var_name.upper(), var_name)

    matched: list[str] = []
    seen: set[str] = set()

    for gene in gene_list:
        normalized_gene = str(gene).strip()
        if not normalized_gene:
            continue

        if normalized_gene in exact_names:
            matched_gene = normalized_gene
        else:
            matched_gene = upper_to_name.get(normalized_gene.upper())

        if matched_gene is not None and matched_gene not in seen:
            matched.append(matched_gene)
            seen.add(matched_gene)

    return matched


# =============================================================================
# Signature scoring and annotation
# =============================================================================


def score_and_assign_two_signatures(
    adata: AnnData,
    gene_list_1: Iterable[str],
    gene_list_2: Iterable[str],
    score_name_1: str = "Signature1_score",
    score_name_2: str = "Signature2_score",
    output_col: str = "Signature_group",
    label_1: str = "Signature1",
    label_2: str = "Signature2",
    ambiguous_label: str = "Ambiguous",
    use_raw: bool = True,
    layer: str | None = None,
    scale: bool = True,
    max_value: float | None = 10,
    zero_center: bool = True,
    ambiguous: bool = False,
    ambiguous_threshold: float = 0,
    ctrl_size: int = 50,
    n_bins: int = 25,
    random_state: int | None = 0,
    make_categorical: bool = True,
    verbose: bool = True,
) -> AnnData:
    """Score two gene signatures and assign each cell to the higher score.

    The function constructs a temporary AnnData object from the selected
    expression source, optionally scales that matrix, and calculates both
    scores with :func:`scanpy.tl.score_genes`. The scores and final assignment
    are then written to the original object's ``obs`` table. Ties are assigned
    to ``label_1``. When ambiguity handling is enabled, a cell is assigned to
    ``ambiguous_label`` if both scores are below ``ambiguous_threshold``.

    Parameters
    ----------
    adata : anndata.AnnData
        AnnData object to annotate. Its observation order is preserved. The
        selected expression source must contain cells in the same order as
        ``adata.obs``.
    gene_list_1 : iterable of str
        Genes defining the first signature. Duplicate names are removed while
        preserving their first occurrence. Missing genes are reported and
        ignored, but at least one requested gene must be available.
    gene_list_2 : iterable of str
        Genes defining the second signature. Duplicate names are removed while
        preserving their first occurrence. Missing genes are reported and
        ignored, but at least one requested gene must be available.
    score_name_1 : str, default="Signature1_score"
        Name of the first score column written to ``adata.obs``.
    score_name_2 : str, default="Signature2_score"
        Name of the second score column written to ``adata.obs``.
    output_col : str, default="Signature_group"
        Name of the final signature-assignment column written to ``adata.obs``.
    label_1 : str, default="Signature1"
        Assignment for cells whose first score is greater than or equal to
        their second score.
    label_2 : str, default="Signature2"
        Assignment for cells whose second score is greater than their first
        score.
    ambiguous_label : str, default="Ambiguous"
        Assignment for cells whose two scores are both below
        ``ambiguous_threshold`` when ``ambiguous=True``.
    use_raw : bool, default=True
        Whether to score expression from ``adata.raw``. This cannot be enabled
        together with ``layer``.
    layer : str, optional
        Name of an AnnData layer to score. When omitted with ``use_raw=False``,
        expression is obtained from ``adata.X``.
    scale : bool, default=True
        Whether to call :func:`scanpy.pp.scale` on the temporary scoring object
        before calculating the signatures. The original expression matrix is
        not scaled or otherwise modified.
    max_value : float, optional, default=10
        Maximum absolute scaled value passed to :func:`scanpy.pp.scale`. Use
        ``None`` to disable clipping.
    zero_center : bool, default=True
        Whether :func:`scanpy.pp.scale` zero-centres expression values. Centred
        scaling can convert a sparse matrix to a dense matrix.
    ambiguous : bool, default=False
        Whether to assign ``ambiguous_label`` when both scores are below the
        ambiguity threshold.
    ambiguous_threshold : float, default=0
        Strict upper bound used for both scores when identifying ambiguous
        cells. A cell is ambiguous only when both values are below this value.
    ctrl_size : int, default=50
        Number of reference genes sampled for each expression bin by
        :func:`scanpy.tl.score_genes`. Must be a positive integer.
    n_bins : int, default=25
        Number of expression-level bins used to select reference genes. Must be
        an integer of at least two.
    random_state : int, optional, default=0
        Random seed passed to :func:`scanpy.tl.score_genes` for reproducible
        control-gene selection. Use ``None`` to leave it unspecified.
    make_categorical : bool, default=True
        Whether to store ``output_col`` as an ordered pandas categorical. The
        order is ``label_1``, optionally ``ambiguous_label``, then ``label_2``.
    verbose : bool, default=True
        Whether to print the expression source, present and missing genes,
        score summaries, and assignment counts and percentages.

    Returns
    -------
    anndata.AnnData
        The same object supplied through ``adata``, modified in place with
        ``score_name_1``, ``score_name_2``, and ``output_col`` in ``adata.obs``.
        Existing columns with those names are replaced.

    Raises
    ------
    TypeError
        If a gene list is not iterable, contains non-string values, or a
        scoring-size parameter has the wrong type.
    ValueError
        If output names or group labels are invalid, the requested expression
        source is unavailable or conflicting, a gene list is empty or has no
        genes in the selected source, or a scoring-size parameter is invalid.
    ImportError
        If Scanpy or AnnData is not installed in the active environment.

    Examples
    --------
    >>> adata = score_and_assign_two_signatures(
    ...     adata,
    ...     gene_list_1=["Cd74", "H2-Ab1"],
    ...     gene_list_2=["S100a8", "S100a9"],
    ...     label_1="MHCIIhi",
    ...     label_2="Inflammatory",
    ...     ambiguous=True,
    ...     ambiguous_threshold=0,
    ... )
    >>> adata.obs[["Signature1_score", "Signature2_score", "Signature_group"]]

    Notes
    -----
    Supply an expression representation appropriate for gene-set scoring,
    commonly normalized and log-transformed values. If raw counts are stored in
    ``adata.raw``, the default ``use_raw=True`` may not be analytically
    appropriate. With ``scale=True``, the selected matrix is copied so the
    original data are protected; ``zero_center=True`` may densify sparse data
    and substantially increase memory use for large datasets.
    """
    # Output columns must be distinct so scores are not silently overwritten.
    output_names = [score_name_1, score_name_2, output_col]
    if any(not isinstance(name, str) or not name.strip() for name in output_names):
        raise ValueError("score and output column names must be non-empty strings")
    if len(set(output_names)) != len(output_names):
        raise ValueError("score_name_1, score_name_2, and output_col must be distinct")

    # Ordered categorical labels must be unique and non-empty.
    labels = [label_1, label_2]
    if ambiguous:
        labels.append(ambiguous_label)
    if any(not isinstance(label, str) or not label.strip() for label in labels):
        raise ValueError("assignment labels must be non-empty strings")
    if len(set(labels)) != len(labels):
        raise ValueError("assignment labels must be distinct")

    if use_raw and layer is not None:
        raise ValueError("Choose either use_raw=True or layer=..., not both")
    if layer is not None and (not isinstance(layer, str) or not layer.strip()):
        raise ValueError("layer must be a non-empty string when provided")

    if isinstance(ctrl_size, bool) or not isinstance(ctrl_size, Integral):
        raise TypeError("ctrl_size must be an integer")
    if ctrl_size <= 0:
        raise ValueError("ctrl_size must be greater than zero")
    if isinstance(n_bins, bool) or not isinstance(n_bins, Integral):
        raise TypeError("n_bins must be an integer")
    if n_bins < 2:
        raise ValueError("n_bins must be at least two")

    def clean_gene_list(genes: Iterable[str], argument_name: str) -> list[str]:
        """Validate, de-duplicate, and preserve the order of a gene list."""
        if isinstance(genes, str):
            genes = [genes]
        try:
            cleaned = list(dict.fromkeys(genes))
        except TypeError as exc:
            raise TypeError(f"{argument_name} must be an iterable of strings") from exc
        if not cleaned:
            raise ValueError(f"{argument_name} must contain at least one gene")
        if any(not isinstance(gene, str) or not gene for gene in cleaned):
            raise TypeError(f"{argument_name} must contain only non-empty strings")
        return cleaned

    genes_1 = clean_gene_list(gene_list_1, "gene_list_1")
    genes_2 = clean_gene_list(gene_list_2, "gene_list_2")

    # Import optional single-cell dependencies only when scoring is requested.
    import anndata
    import scanpy as sc

    # Work on an independent matrix so optional scaling never changes adata.
    if use_raw:
        if adata.raw is None:
            raise ValueError("use_raw=True, but adata.raw is None")
        source_matrix = adata.raw.X
        source_var = adata.raw.var
        source_name = "adata.raw"
    elif layer is not None:
        if layer not in adata.layers:
            available_layers = list(adata.layers.keys())
            raise ValueError(
                f"Layer '{layer}' not found. Available layers: {available_layers}"
            )
        source_matrix = adata.layers[layer]
        source_var = adata.var
        source_name = f"adata.layers['{layer}']"
    else:
        source_matrix = adata.X
        source_var = adata.var
        source_name = "adata.X"

    adata_score = anndata.AnnData(
        X=source_matrix.copy(),
        obs=adata.obs.copy(),
        var=source_var.copy(),
    )
    adata_score.var_names = adata_score.var_names.astype(str)

    available_genes = set(adata_score.var_names)
    genes_1_present = [gene for gene in genes_1 if gene in available_genes]
    genes_2_present = [gene for gene in genes_2 if gene in available_genes]
    genes_1_missing = [gene for gene in genes_1 if gene not in available_genes]
    genes_2_missing = [gene for gene in genes_2 if gene not in available_genes]

    if not genes_1_present:
        raise ValueError("None of the genes in gene_list_1 were found")
    if not genes_2_present:
        raise ValueError("None of the genes in gene_list_2 were found")

    if verbose:
        print(f"Expression source: {source_name}")
        print(f"\n{score_name_1}: {len(genes_1_present)}/{len(genes_1)} genes found")
        if genes_1_missing:
            print("Missing:", genes_1_missing)
        print(f"\n{score_name_2}: {len(genes_2_present)}/{len(genes_2)} genes found")
        if genes_2_missing:
            print("Missing:", genes_2_missing)

    if scale:
        if verbose:
            print(
                f"\nScaling expression (max_value={max_value}, "
                f"zero_center={zero_center})..."
            )
        sc.pp.scale(
            adata_score,
            zero_center=zero_center,
            max_value=max_value,
        )

    # Calculate each score independently using the same expression background.
    sc.tl.score_genes(
        adata_score,
        gene_list=genes_1_present,
        score_name=score_name_1,
        ctrl_size=ctrl_size,
        n_bins=n_bins,
        random_state=random_state,
        use_raw=False,
    )
    sc.tl.score_genes(
        adata_score,
        gene_list=genes_2_present,
        score_name=score_name_2,
        ctrl_size=ctrl_size,
        n_bins=n_bins,
        random_state=random_state,
        use_raw=False,
    )

    # Reindex defensively before copying scores back to the original object.
    adata.obs[score_name_1] = adata_score.obs[score_name_1].reindex(
        adata.obs_names
    ).to_numpy()
    adata.obs[score_name_2] = adata_score.obs[score_name_2].reindex(
        adata.obs_names
    ).to_numpy()

    score_1 = adata.obs[score_name_1]
    score_2 = adata.obs[score_name_2]
    groups = np.where(score_1 >= score_2, label_1, label_2).astype(object)

    if ambiguous:
        ambiguous_mask = (
            (score_1 < ambiguous_threshold) & (score_2 < ambiguous_threshold)
        )
        groups[ambiguous_mask] = ambiguous_label

    adata.obs[output_col] = groups
    if make_categorical:
        category_order = [label_1, label_2]
        if ambiguous:
            category_order.insert(1, ambiguous_label)
        adata.obs[output_col] = pd.Categorical(
            adata.obs[output_col],
            categories=category_order,
            ordered=True,
        )

    if verbose:
        print("\nScore summary:")
        print(adata.obs[[score_name_1, score_name_2]].describe())
        print(f"\n{output_col}:")
        counts = adata.obs[output_col].value_counts(sort=False)
        percentages = adata.obs[output_col].value_counts(
            normalize=True,
            sort=False,
        ) * 100
        print(pd.DataFrame({"n": counts, "percent": percentages}))

    return adata


# =============================================================================
# Cluster-level expression summaries
# =============================================================================


def cluster_expression_summary(
    adata: AnnData,
    genes: Iterable[str],
    groupby: str,
    layer: str | None = None,
) -> pd.DataFrame:
    """Summarize mean expression and detection percentage by cell group.

    This cluster-level summary is useful for sparse targeted spatial-
    transcriptomics and single-cell RNA-seq data, where individual-cell marker
    gating may be unstable. For each observed group and available requested
    gene, the function reports mean expression and the percentage of cells
    whose expression value is greater than zero.

    Parameters
    ----------
    adata : anndata.AnnData
        AnnData object with cells or spots in rows, genes in columns, and the
        grouping variable in ``adata.obs``. The object is read but not
        modified.
    genes : iterable of str
        Gene names to summarize. Names are matched exactly against
        ``adata.var_names``. Duplicate requested names are removed while
        preserving their first-occurrence order. Missing genes are ignored,
        but at least one requested gene must be available.
    groupby : str
        Name of the ``adata.obs`` column defining the groups to summarize.
        The column must exist and contain no missing values. Observed group
        labels are converted to strings and returned in alphabetical order.
    layer : str, optional
        Name of an expression matrix in ``adata.layers``. If ``None``, values
        are read from ``adata.X``. The selected matrix may be dense or a SciPy
        sparse matrix.

    Returns
    -------
    pandas.DataFrame
        Long-form table with one row per observed group and available gene.
        The grouping column is named by ``groupby`` and is followed by
        ``gene``, ``mean_expression``, ``pct_expressing``, and ``n_cells``.
        ``pct_expressing`` is the percentage of cells or spots with a selected
        expression value greater than zero, and ``n_cells`` is repeated for
        every gene within the corresponding group.

    Raises
    ------
    TypeError
        If ``genes`` is a string rather than an iterable of gene names, if a
        requested gene name is not a non-empty string, or if ``groupby`` or
        ``layer`` has an invalid type.
    KeyError
        If ``groupby`` is absent from ``adata.obs`` or the requested ``layer``
        is absent from ``adata.layers``.
    ValueError
        If no genes were requested, none are present in ``adata.var_names``,
        variable names are duplicated, the grouping column is empty or
        contains missing values, or the selected expression matrix contains
        non-finite values.

    Examples
    --------
    >>> summary = cluster_expression_summary(
    ...     adata,
    ...     genes=["EPCAM", "KRT8", "KRT18"],
    ...     groupby="leiden",
    ...     layer="log1p",
    ... )
    >>> summary.head()

    Notes
    -----
    The selected expression representation determines the interpretation of
    both output metrics. Detection percentages are most naturally interpreted
    for non-negative count or normalized-expression matrices in which zero
    represents no detected transcript. On centred or scaled layers, values
    greater than zero instead mean values above that layer's zero point.

    Sparse inputs remain sparse during group subsetting; only the small
    per-group summary vectors are converted to dense NumPy arrays.
    """
    if isinstance(genes, (str, bytes)) or not isinstance(genes, Iterable):
        raise TypeError("genes must be an iterable of non-empty strings")

    requested_genes: list[str] = []
    seen_genes: set[str] = set()
    for gene in genes:
        if not isinstance(gene, str) or not gene:
            raise TypeError("each gene must be a non-empty string")
        if gene not in seen_genes:
            requested_genes.append(gene)
            seen_genes.add(gene)

    if not requested_genes:
        raise ValueError("genes must contain at least one gene name")

    if not getattr(adata.var_names, "is_unique", True):
        raise ValueError("adata.var_names must contain unique gene names")

    available_genes = [
        gene for gene in requested_genes if gene in adata.var_names
    ]
    if not available_genes:
        raise ValueError("None of the requested genes are in adata.var_names")

    if not isinstance(groupby, str):
        raise TypeError("groupby must be a string")
    if not groupby:
        raise ValueError("groupby must be a non-empty column name")
    if groupby not in adata.obs.columns:
        raise KeyError(f"groupby column not found in adata.obs: {groupby}")

    groups = adata.obs[groupby]
    if groups.empty:
        raise ValueError(f"adata.obs[{groupby!r}] must contain at least one value")
    if groups.isna().any():
        raise ValueError(f"adata.obs[{groupby!r}] contains missing values")
    group_labels = groups.astype(str)

    if layer is not None:
        if not isinstance(layer, str):
            raise TypeError("layer must be a string or None")
        if not layer:
            raise ValueError("layer must be a non-empty name when supplied")
        if layer not in adata.layers:
            raise KeyError(f"layer not found in adata.layers: {layer}")

    adata_genes = adata[:, available_genes]
    expression = (
        adata_genes.layers[layer] if layer is not None else adata_genes.X
    )

    if sparse.issparse(expression):
        expression = expression.tocsr()
        if not np.isfinite(expression.data).all():
            raise ValueError("selected expression matrix contains non-finite values")
    else:
        expression = np.asarray(expression)
        if not np.isfinite(expression).all():
            raise ValueError("selected expression matrix contains non-finite values")

    results: list[pd.DataFrame] = []
    for group in sorted(group_labels.unique()):
        mask = group_labels.to_numpy() == group
        group_expression = expression[mask]

        if sparse.issparse(group_expression):
            mean_expression = np.asarray(
                group_expression.mean(axis=0)
            ).ravel()
            pct_expressing = np.asarray(
                (group_expression > 0).mean(axis=0)
            ).ravel() * 100
        else:
            mean_expression = group_expression.mean(axis=0)
            pct_expressing = (group_expression > 0).mean(axis=0) * 100

        results.append(
            pd.DataFrame(
                {
                    groupby: group,
                    "gene": available_genes,
                    "mean_expression": mean_expression,
                    "pct_expressing": pct_expressing,
                    "n_cells": int(mask.sum()),
                }
            )
        )

    return pd.concat(results, ignore_index=True)


# =============================================================================
# Dimensionality reduction and reference projection
# =============================================================================


def quick_umap(
    adata_ref: AnnData,
    n_neighbors: int = 10,
    min_dist: float = 0.5,
    spread: float = 1.0,
    n_components: int = 2,
    alpha: float = 1.0,
    a: float | None = None,
    b: float | None = None,
    negative_sample_rate: int = 5,
    init_coords: Any = "spectral",
    random_state: int | None = 0,
    **kwargs: Any,
) -> Any:
    """Fit a UMAP model to reference PCA coordinates and store its embedding.

    The fitted ``umap-learn`` model can subsequently project observations whose
    PCA coordinates are expressed in the same reference PCA feature space by
    passing it to :func:`quick_umap_proj`. Scanpy neighbour metadata is used to
    recover the high-dimensional distance metric, but the stored Scanpy graph
    itself is not supplied to ``umap-learn``.

    Parameters
    ----------
    adata_ref : anndata.AnnData
        Reference object containing PCA coordinates in
        ``adata_ref.obsm["X_pca"]`` and Scanpy neighbour metadata in
        ``adata_ref.uns["neighbors"]``. The object is modified in place only
        by writing the fitted coordinates to ``adata_ref.obsm["X_umap"]``.
    n_neighbors : int, default=10
        Size of the local neighbourhood used by ``umap.UMAP``. Must be an
        integer of at least two.
    min_dist : float, default=0.5
        Minimum distance between embedded points. Must be non-negative and no
        greater than ``spread``.
    spread : float, default=1.0
        Effective scale of embedded points. Must be positive and at least
        ``min_dist``.
    n_components : int, default=2
        Number of UMAP dimensions to calculate. Must be a positive integer.
    alpha : float, default=1.0
        Initial learning rate passed to ``umap.UMAP`` as ``learning_rate``.
        Must be positive.
    a : float, optional
        First UMAP distance-curve parameter. Supply together with ``b``. When
        both are omitted, they are calculated from ``spread`` and
        ``min_dist`` with :func:`umap.umap_.find_ab_params`.
    b : float, optional
        Second UMAP distance-curve parameter. Supply together with ``a``.
    negative_sample_rate : int, default=5
        Number of negative samples per positive edge during optimization.
        Must be a positive integer.
    init_coords : str or array-like, default="spectral"
        Initialization passed to the UMAP ``init`` argument, such as
        ``"spectral"``, ``"random"``, or an initial coordinate array.
    random_state : int, optional, default=0
        Random seed passed to ``umap.UMAP``. Use ``None`` for unseeded fitting.
    **kwargs
        Additional keyword arguments forwarded unchanged to ``umap.UMAP``.
        They must not duplicate arguments explicitly supplied by this
        function. ``densmap=True``, a ``transform_mode`` other than
        ``"embedding"``, and ``precomputed_knn`` are rejected because they can
        violate the fitted embedding and projection contract of these helpers.

    Returns
    -------
    umap.umap_.UMAP
        Fitted UMAP estimator. Its ``embedding_`` is copied to
        ``adata_ref.obsm["X_umap"]`` and its ``transform`` method can be used
        for reference projection.

    Raises
    ------
    KeyError
        If ``X_pca`` or Scanpy neighbour metadata is absent.
    TypeError
        If an integer-valued parameter has the wrong type or the stored
        neighbour parameters are not mappings.
    ValueError
        If a numerical parameter is invalid, only one of ``a`` and ``b`` is
        supplied, or the PCA matrix is empty, non-two-dimensional, or contains
        non-finite values; also raised for a precomputed-distance metric or an
        incompatible UMAP fitting mode.
    ImportError
        If ``umap-learn`` is not installed in the active environment.

    Examples
    --------
    >>> model = quick_umap(adata_ref, n_neighbors=15, min_dist=0.3)
    >>> adata_ref.obsm["X_umap"].shape
    (adata_ref.n_obs, 2)

    Notes
    -----
    This function fits UMAP directly from ``X_pca``. It does not reproduce a
    Scanpy UMAP that was optimized from a precomputed connectivity graph.
    Keep the fitted model together with the PCA transformation and preprocessing
    provenance needed to place new data in the identical PCA feature space.
    """
    try:
        import umap.umap_ as umap_module
    except ImportError as exc:
        raise ImportError(
            "quick_umap requires umap-learn; install it in the analysis "
            "environment before calling this function"
        ) from exc

    if "X_pca" not in adata_ref.obsm:
        raise KeyError('adata_ref.obsm must contain "X_pca"')
    if "neighbors" not in adata_ref.uns:
        raise KeyError('adata_ref.uns must contain "neighbors"')

    integer_parameters = {
        "n_neighbors": n_neighbors,
        "n_components": n_components,
        "negative_sample_rate": negative_sample_rate,
    }
    for parameter_name, parameter_value in integer_parameters.items():
        if isinstance(parameter_value, bool) or not isinstance(
            parameter_value, Integral
        ):
            raise TypeError(f"{parameter_name} must be an integer")
    if n_neighbors < 2:
        raise ValueError("n_neighbors must be at least two")
    if n_components <= 0:
        raise ValueError("n_components must be greater than zero")
    if negative_sample_rate <= 0:
        raise ValueError("negative_sample_rate must be greater than zero")
    if isinstance(random_state, bool) or (
        random_state is not None and not isinstance(random_state, Integral)
    ):
        raise TypeError("random_state must be an integer or None")

    numerical_parameters = {
        "min_dist": min_dist,
        "spread": spread,
        "alpha": alpha,
    }
    numerical_values: dict[str, float] = {}
    for parameter_name, parameter_value in numerical_parameters.items():
        try:
            numerical_values[parameter_name] = float(parameter_value)
        except (TypeError, ValueError) as exc:
            raise TypeError(f"{parameter_name} must be numeric") from exc
        if not np.isfinite(numerical_values[parameter_name]):
            raise ValueError(f"{parameter_name} must be finite")

    min_dist = numerical_values["min_dist"]
    spread = numerical_values["spread"]
    alpha = numerical_values["alpha"]
    if min_dist < 0:
        raise ValueError("min_dist must be non-negative")
    if spread <= 0:
        raise ValueError("spread must be greater than zero")
    if min_dist > spread:
        raise ValueError("min_dist must be less than or equal to spread")
    if alpha <= 0:
        raise ValueError("alpha must be greater than zero")

    if (a is None) != (b is None):
        raise ValueError("a and b must either both be supplied or both be None")
    if a is None and b is None:
        a, b = umap_module.find_ab_params(spread=spread, min_dist=min_dist)
    else:
        try:
            a = float(a)
            b = float(b)
        except (TypeError, ValueError) as exc:
            raise TypeError("a and b must be numeric when supplied") from exc
        if not np.isfinite(a) or not np.isfinite(b) or a <= 0 or b <= 0:
            raise ValueError("a and b must be finite positive values")

    neighbor_metadata = adata_ref.uns["neighbors"]
    if not isinstance(neighbor_metadata, Mapping):
        raise TypeError('adata_ref.uns["neighbors"] must be a mapping')
    neighbor_params = neighbor_metadata.get("params", {})
    if not isinstance(neighbor_params, Mapping):
        raise TypeError('adata_ref.uns["neighbors"]["params"] must be a mapping')
    metric = neighbor_params.get("metric", "euclidean")
    metric_kwds = neighbor_params.get("metric_kwds", {}) or {}
    if not isinstance(metric_kwds, Mapping):
        raise TypeError("stored neighbor metric_kwds must be a mapping")
    if metric == "precomputed":
        raise ValueError(
            'quick_umap cannot reuse metric="precomputed" with PCA coordinates'
        )

    # These umap-learn modes do not produce a reusable coordinate transformer.
    transform_mode = kwargs.get("transform_mode", "embedding")
    if transform_mode != "embedding":
        raise ValueError('transform_mode must be "embedding" for projection')
    if kwargs.get("densmap", False):
        raise ValueError("densmap=True is incompatible with UMAP projection")
    if kwargs.get("precomputed_knn") is not None:
        raise ValueError(
            "precomputed_knn is not supported by this reusable projection helper"
        )

    pca_coordinates = np.ascontiguousarray(
        adata_ref.obsm["X_pca"],
        dtype=np.float32,
    )
    if pca_coordinates.ndim != 2:
        raise ValueError('adata_ref.obsm["X_pca"] must be two-dimensional')
    if pca_coordinates.shape[0] < 2 or pca_coordinates.shape[1] == 0:
        raise ValueError('adata_ref.obsm["X_pca"] must contain at least two rows')
    if not np.isfinite(pca_coordinates).all():
        raise ValueError('adata_ref.obsm["X_pca"] contains non-finite values')

    umap_ref = umap_module.UMAP(
        n_neighbors=int(n_neighbors),
        n_components=int(n_components),
        learning_rate=alpha,
        min_dist=min_dist,
        spread=spread,
        a=a,
        b=b,
        negative_sample_rate=int(negative_sample_rate),
        init=init_coords,
        random_state=random_state,
        metric=metric,
        metric_kwds=dict(metric_kwds),
        **kwargs,
    )
    umap_ref.fit(pca_coordinates)
    adata_ref.obsm["X_umap"] = np.asarray(umap_ref.embedding_).copy()

    return umap_ref


def quick_umap_proj(adata_new: AnnData, umap_ref: Any) -> np.ndarray:
    """Project new observations through a fitted reference UMAP model.

    Parameters
    ----------
    adata_new : anndata.AnnData
        New object containing PCA coordinates in ``adata_new.obsm["X_pca"]``.
        These coordinates must have been generated in the same PCA loading,
        feature, scaling, and component space used to fit ``umap_ref``. The
        AnnData object is read but not modified.
    umap_ref : umap.umap_.UMAP
        Fitted estimator returned by :func:`quick_umap`. It must provide a
        callable ``transform`` method.

    Returns
    -------
    numpy.ndarray
        Projected UMAP coordinates with one row per observation in
        ``adata_new`` and one column per UMAP component. The coordinates are
        returned only; callers may store them in ``adata_new.obsm`` if desired.

    Raises
    ------
    KeyError
        If ``adata_new.obsm`` does not contain ``X_pca``.
    TypeError
        If ``umap_ref`` does not provide a callable ``transform`` method.
    ValueError
        If the new PCA matrix is empty, non-two-dimensional, contains
        non-finite values, or has a different number of PCA components from
        the fitted reference model when that requirement can be determined.

    Examples
    --------
    >>> projected = quick_umap_proj(adata_query, model)
    >>> adata_query.obsm["X_umap_ref"] = projected

    Notes
    -----
    UMAP projection is meaningful only when the query PCA coordinates were
    calculated using the reference preprocessing and PCA transformation. It
    is not enough for the matrices merely to have the same number of columns.
    """
    if "X_pca" not in adata_new.obsm:
        raise KeyError('adata_new.obsm must contain "X_pca"')
    transform = getattr(umap_ref, "transform", None)
    if not callable(transform):
        raise TypeError("umap_ref must be a fitted model with transform()")

    pca_coordinates = np.ascontiguousarray(
        adata_new.obsm["X_pca"],
        dtype=np.float32,
    )
    if pca_coordinates.ndim != 2:
        raise ValueError('adata_new.obsm["X_pca"] must be two-dimensional')
    if pca_coordinates.shape[0] == 0 or pca_coordinates.shape[1] == 0:
        raise ValueError('adata_new.obsm["X_pca"] must not be empty')
    if not np.isfinite(pca_coordinates).all():
        raise ValueError('adata_new.obsm["X_pca"] contains non-finite values')

    expected_features = getattr(umap_ref, "n_features_in_", None)
    if expected_features is None:
        reference_data = getattr(umap_ref, "_raw_data", None)
        if reference_data is not None and np.ndim(reference_data) == 2:
            expected_features = reference_data.shape[1]
    if (
        expected_features is not None
        and pca_coordinates.shape[1] != expected_features
    ):
        raise ValueError(
            "query PCA component count does not match the fitted UMAP model: "
            f"expected {expected_features}, received {pca_coordinates.shape[1]}"
        )

    return np.asarray(transform(pca_coordinates))


# =============================================================================
# Exploratory differential expression
# =============================================================================


def get_scanpy_de_table(
    adata: AnnData,
    groupby: str,
    group1: str,
    group2: str,
    key: str,
    use_raw: bool = True,
    layer: str | None = None,
    expression_threshold: float = 0,
) -> pd.DataFrame:
    """Augment stored Scanpy differential-expression results with expression summaries.

    The function extracts one group from a result stored by
    :func:`scanpy.tl.rank_genes_groups`, calculates group-specific mean
    expression and detection percentages from the selected expression source,
    and returns a limma/edgeR-style annotated table. The selected expression
    matrix is expected to contain normalized, log1p-transformed values.

    Parameters
    ----------
    adata : anndata.AnnData
        AnnData object containing both the stored Scanpy result and the cells
        used to calculate group-level expression summaries. It is not modified.
    groupby : str
        Column in ``adata.obs`` containing the group labels.
    group1 : str
        Focal group extracted from the stored Scanpy result. Positive
        ``logfoldchanges`` values are labelled as higher in this group.
    group2 : str
        Comparison group used for the additional expression summaries.
    key : str
        Key under ``adata.uns`` supplied as ``key_added`` when
        ``scanpy.tl.rank_genes_groups()`` was run.
    use_raw : bool, default=True
        Whether to calculate means and detection percentages from
        ``adata.raw``. When ``False``, ``adata.X`` and ``adata.var_names`` are
        used unless ``layer`` is supplied.
    layer : str or None, default=None
        Named normalized/log1p expression layer used when ``use_raw=False``.
        It must match the layer recorded in the stored Scanpy result.
    expression_threshold : float, default=0
        Non-negative threshold above which a value is counted as detected.
        Zero is generally appropriate for non-negative log1p expression.

    Returns
    -------
    pandas.DataFrame
        Stored Scanpy statistics merged with focal/comparison mean log1p
        expression, detection percentages, average mean expression,
        percentage-point detection difference, and effect direction. Rows are
        sorted by adjusted and nominal p-value when those columns are present.

    Raises
    ------
    KeyError
        If the grouping column, stored result key, or requested result group is
        unavailable.
    TypeError
        If scalar parameters have incompatible types.
    ValueError
        If groups are identical or empty, the stored contrast cannot be
        verified, the selected source is unavailable, variable names are
        duplicated, expression values are non-finite, or
        ``expression_threshold`` is negative or non-finite.

    Examples
    --------
    >>> import scanpy as sc
    >>> sc.tl.rank_genes_groups(
    ...     adata,
    ...     groupby="MHCII_group",
    ...     groups=["MHCIIhi"],
    ...     reference="MHCIIlo",
    ...     method="wilcoxon",
    ...     use_raw=True,
    ...     key_added="MHCIIhi_vs_MHCIIlo_explicit",
    ... )
    >>> table = get_scanpy_de_table(
    ...     adata,
    ...     groupby="MHCII_group",
    ...     group1="MHCIIhi",
    ...     group2="MHCIIlo",
    ...     key="MHCIIhi_vs_MHCIIlo_explicit",
    ...     use_raw=True,
    ... )

    Notes
    -----
    This helper does not rerun differential expression. It validates the
    stored grouping, reference, raw-data setting, and layer. Results calculated
    against ``"rest"`` are rejected because AnnData subsetting can preserve a
    result whose historical comparison included additional groups. Rerun
    :func:`scanpy.tl.rank_genes_groups` with ``reference=group2`` before using
    this helper. Means are arithmetic means on the selected log1p scale, not
    back-transformed count means.
    """
    string_parameters = {
        "groupby": groupby,
        "group1": group1,
        "group2": group2,
        "key": key,
    }
    for parameter_name, parameter_value in string_parameters.items():
        if not isinstance(parameter_value, str):
            raise TypeError(f"{parameter_name} must be a string")
        if not parameter_value.strip():
            raise ValueError(f"{parameter_name} must be a non-empty string")
    if group1 == group2:
        raise ValueError("group1 and group2 must be different")
    if not isinstance(use_raw, bool):
        raise TypeError("use_raw must be a Boolean")
    if layer is not None and not isinstance(layer, str):
        raise TypeError("layer must be a string or None")
    if layer == "":
        raise ValueError("layer must be non-empty when supplied")
    if use_raw and layer is not None:
        raise ValueError("choose either use_raw=True or a layer, not both")
    if isinstance(expression_threshold, bool):
        raise TypeError("expression_threshold must be numeric")
    try:
        expression_threshold = float(expression_threshold)
    except (TypeError, ValueError) as exc:
        raise TypeError("expression_threshold must be numeric") from exc
    if not np.isfinite(expression_threshold) or expression_threshold < 0:
        raise ValueError("expression_threshold must be finite and non-negative")

    if groupby not in adata.obs.columns:
        raise KeyError(f"column not found in adata.obs: {groupby}")
    if key not in adata.uns:
        raise KeyError(f"rank_genes_groups key not found in adata.uns: {key}")

    group_values = adata.obs[groupby].astype("string")
    mask1 = group_values.eq(str(group1)).fillna(False).to_numpy(dtype=bool)
    mask2 = group_values.eq(str(group2)).fillna(False).to_numpy(dtype=bool)
    if not mask1.any() or not mask2.any():
        raise ValueError(
            f"both groups must contain cells: {group1}={mask1.sum()}, "
            f"{group2}={mask2.sum()}"
        )

    stored_result = adata.uns[key]
    if not isinstance(stored_result, Mapping):
        raise ValueError(f"adata.uns[{key!r}] is not a verifiable result mapping")
    stored_parameters = stored_result.get("params")
    if not isinstance(stored_parameters, Mapping):
        raise ValueError(
            f"adata.uns[{key!r}] does not contain verifiable rank_genes_groups params"
        )
    stored_groupby = stored_parameters.get("groupby")
    stored_reference = stored_parameters.get("reference")
    if stored_groupby != groupby:
        raise ValueError(
            f"stored result uses groupby={stored_groupby!r}, not {groupby!r}"
        )
    if stored_reference is None:
        raise ValueError("stored result does not record its reference group")
    if str(stored_reference) == "rest":
        raise ValueError(
            "stored reference='rest' cannot verify a historical two-group "
            f"contrast; rerun rank_genes_groups with reference={group2!r}"
        )
    if str(stored_reference) != str(group2):
        raise ValueError(
            f"stored result uses reference={stored_reference!r}, not {group2!r}"
        )

    stored_use_raw = stored_parameters.get("use_raw")
    if stored_use_raw is not None and bool(stored_use_raw) != use_raw:
        raise ValueError(
            "use_raw does not match the expression source recorded in the stored result"
        )
    stored_layer = stored_parameters.get("layer")
    if stored_layer != layer:
        raise ValueError(
            f"layer={layer!r} does not match stored result layer={stored_layer!r}"
        )

    if use_raw:
        if adata.raw is None:
            raise ValueError("use_raw=True, but adata.raw is unavailable")
        expression_matrix = adata.raw.X
        genes = pd.Index(adata.raw.var_names).astype(str)
    else:
        if layer is not None:
            if layer not in adata.layers:
                raise KeyError(f"layer not found in adata.layers: {layer}")
            expression_matrix = adata.layers[layer]
        else:
            expression_matrix = adata.X
        genes = pd.Index(adata.var_names).astype(str)

    if genes.has_duplicates:
        raise ValueError("the selected expression source contains duplicate gene names")
    if expression_matrix.shape != (adata.n_obs, len(genes)):
        raise ValueError("the selected expression matrix is not aligned to adata observations")
    if sparse.issparse(expression_matrix):
        if not np.isfinite(expression_matrix.data).all():
            raise ValueError("the selected expression matrix contains non-finite values")
    elif not np.isfinite(np.asarray(expression_matrix)).all():
        raise ValueError("the selected expression matrix contains non-finite values")

    import scanpy as sc

    try:
        de = sc.get.rank_genes_groups_df(
            adata,
            group=group1,
            key=key,
        )
    except KeyError as exc:
        raise KeyError(
            f"group {group1!r} is unavailable in rank_genes_groups result {key!r}"
        ) from exc
    de = de.rename(columns={"names": "gene"})
    if "gene" not in de.columns or "logfoldchanges" not in de.columns:
        raise ValueError(
            "the stored Scanpy result must contain names and logfoldchanges"
        )
    de["gene"] = de["gene"].astype(str)

    def _mean_by_mask(mask: np.ndarray) -> np.ndarray:
        selected = expression_matrix[mask, :]
        return np.asarray(selected.mean(axis=0)).ravel()

    def _percentage_by_mask(mask: np.ndarray) -> np.ndarray:
        selected = expression_matrix[mask, :]
        if sparse.issparse(selected):
            detected = selected > expression_threshold
            return np.asarray(detected.mean(axis=0)).ravel() * 100
        return np.mean(
            np.asarray(selected) > expression_threshold,
            axis=0,
        ) * 100

    print(f"{group1}: {mask1.sum()} cells")
    print(f"{group2}: {mask2.sum()} cells")

    mean1 = _mean_by_mask(mask1)
    mean2 = _mean_by_mask(mask2)
    pct1 = _percentage_by_mask(mask1)
    pct2 = _percentage_by_mask(mask2)
    mean1_column = f"mean_{group1}_log1p"
    mean2_column = f"mean_{group2}_log1p"
    pct1_column = f"pct_{group1}"
    pct2_column = f"pct_{group2}"

    expression_statistics = pd.DataFrame(
        {
            "gene": genes,
            mean1_column: mean1,
            mean2_column: mean2,
            pct1_column: pct1,
            pct2_column: pct2,
        }
    )
    de = de.merge(expression_statistics, on="gene", how="left", validate="one_to_one")
    de["AveExpr_log1p"] = (de[mean1_column] + de[mean2_column]) / 2
    de["pct_diff"] = de[pct1_column] - de[pct2_column]
    de["Direction"] = np.select(
        [de["logfoldchanges"] > 0, de["logfoldchanges"] < 0],
        [f"Higher in {group1}", f"Higher in {group2}"],
        default="No difference",
    )

    preferred_columns = [
        "gene",
        "Direction",
        "AveExpr_log1p",
        mean1_column,
        mean2_column,
        pct1_column,
        pct2_column,
        "pct_diff",
        "logfoldchanges",
        "scores",
        "pvals",
        "pvals_adj",
    ]
    existing_columns = [
        column for column in preferred_columns if column in de.columns
    ]
    other_columns = [column for column in de.columns if column not in existing_columns]
    de = de[existing_columns + other_columns]

    sort_columns = [column for column in ["pvals_adj", "pvals"] if column in de]
    if sort_columns:
        de = de.sort_values(sort_columns, ascending=True, na_position="last")

    return de.reset_index(drop=True)


def wilcoxon_am1_vs_am2(
    adata_AM: AnnData,
    group_col: str = "MHCII_group",
    am1_label: str = "MHCIIhi",
    am2_label: str = "MHCIIlo",
    use_raw: bool = True,
    layer: str | None = None,
    min_logfc: float = 0.25,
    max_padj: float = 0.05,
    min_pct: float = 0.10,
    key_added: str = "AM1_AM2_wilcoxon",
) -> dict[str, Any]:
    """Compare two alveolar-macrophage groups with Scanpy Wilcoxon tests.

    The function retains only the two requested annotation groups, runs
    bidirectional marker testing, extracts complete result tables, and returns
    filtered positive-marker tables for each group.

    Parameters
    ----------
    adata_AM : anndata.AnnData
        AnnData object containing alveolar macrophages or another population
        whose two subgroups should be compared. The original object is not
        modified; a copied two-group subset is returned.
    group_col : str, default="MHCII_group"
        Column in ``adata_AM.obs`` containing the two group labels.
    am1_label : str, default="MHCIIhi"
        Label treated as AM1 and compared against ``am2_label``.
    am2_label : str, default="MHCIIlo"
        Label treated as AM2 and compared against ``am1_label``. It must be
        distinct from ``am1_label``.
    use_raw : bool, default=True
        Whether Scanpy should use ``adata_AM.raw`` as the expression source.
        This cannot be enabled together with ``layer``. The selected source
        must contain normalized, logarithmized expression rather than counts.
    layer : str, optional
        Normalized and logarithmized expression layer to test when
        ``use_raw=False``. If both ``layer`` and ``use_raw`` are disabled,
        ``adata_AM.X`` is used and must likewise be normalized and
        logarithmized.
    min_logfc : float, default=0.25
        Minimum Scanpy log-fold-change estimate used to retain an upregulated
        gene. The value must be finite.
    max_padj : float, default=0.05
        Maximum Benjamini-Hochberg-adjusted p-value used for filtering. Must
        lie between zero and one, inclusive.
    min_pct : float, default=0.10
        Minimum fraction of cells expressing a gene in its focal group. Must
        lie between zero and one, inclusive. Applied when Scanpy returns the
        ``pct_nz_group`` column.
    key_added : str, default="AM1_AM2_wilcoxon"
        Key used to store Scanpy differential-expression results in the
        returned subset's ``uns`` mapping.

    Returns
    -------
    dict of str to object
        Dictionary containing ``adata`` (the copied two-group subset),
        ``am1_all`` and ``am2_all`` (complete Scanpy result data frames),
        ``am1_up`` and ``am2_up`` (filtered positive-marker tables), and
        ``key_added`` (the storage key used for the analysis). Complete tables
        include ``comparison`` and ``upregulated_in`` provenance columns.

    Raises
    ------
    KeyError
        If ``group_col`` or the requested ``layer`` is absent.
    TypeError
        If a name, label, Boolean flag, or numerical threshold has the wrong
        type.
    ValueError
        If labels are identical or absent, expression-source choices conflict,
        ``adata.raw`` is required but missing, no genes are available, or a
        filtering threshold is outside its permitted range.
    ImportError
        If Scanpy is not installed in the active environment.

    Examples
    --------
    >>> result = wilcoxon_am1_vs_am2(
    ...     adata_am,
    ...     group_col="MHCII_group",
    ...     am1_label="MHCIIhi",
    ...     am2_label="MHCIIlo",
    ...     use_raw=True,
    ... )
    >>> result["am1_up"].head()

    Notes
    -----
    The function prints included cell counts and filtered marker counts to
    standard output. Scanpy's approximate log-fold changes assume that the
    selected expression source contains logarithmized data. The function
    cannot infer preprocessing provenance reliably, so callers must verify
    that ``adata.raw``, the selected layer, or ``adata.X`` contains normalized
    log-expression values before running the analysis.

    Scanpy's cell-level Wilcoxon procedure treats cells as observations. It is
    appropriate for exploratory marker ranking, but it does not account for
    biological replication. For inferential comparisons across replicated
    samples or donors, use a donor-aware or sample-level pseudobulk model.
    """
    try:
        import scanpy as sc
    except ImportError as exc:
        raise ImportError(
            "wilcoxon_am1_vs_am2 requires Scanpy; install it in the analysis "
            "environment before calling this function"
        ) from exc

    string_parameters = {
        "group_col": group_col,
        "am1_label": am1_label,
        "am2_label": am2_label,
        "key_added": key_added,
    }
    for parameter_name, parameter_value in string_parameters.items():
        if not isinstance(parameter_value, str):
            raise TypeError(f"{parameter_name} must be a string")
        if not parameter_value.strip():
            raise ValueError(f"{parameter_name} must be a non-empty string")
    if am1_label == am2_label:
        raise ValueError("am1_label and am2_label must be different")
    if not isinstance(use_raw, bool):
        raise TypeError("use_raw must be a Boolean")
    if layer is not None and not isinstance(layer, str):
        raise TypeError("layer must be a string or None")
    if layer == "":
        raise ValueError("layer must be a non-empty string when supplied")
    if use_raw and layer is not None:
        raise ValueError("choose either use_raw=True or a layer, not both")

    threshold_parameters = {
        "min_logfc": min_logfc,
        "max_padj": max_padj,
        "min_pct": min_pct,
    }
    thresholds: dict[str, float] = {}
    for parameter_name, parameter_value in threshold_parameters.items():
        if isinstance(parameter_value, bool):
            raise TypeError(f"{parameter_name} must be numeric")
        try:
            thresholds[parameter_name] = float(parameter_value)
        except (TypeError, ValueError) as exc:
            raise TypeError(f"{parameter_name} must be numeric") from exc
        if not np.isfinite(thresholds[parameter_name]):
            raise ValueError(f"{parameter_name} must be finite")
    min_logfc = thresholds["min_logfc"]
    max_padj = thresholds["max_padj"]
    min_pct = thresholds["min_pct"]
    if not 0 <= max_padj <= 1:
        raise ValueError("max_padj must lie between zero and one")
    if not 0 <= min_pct <= 1:
        raise ValueError("min_pct must lie between zero and one")

    if group_col not in adata_AM.obs.columns:
        raise KeyError(f"column not found in adata_AM.obs: {group_col}")
    observed_groups = set(adata_AM.obs[group_col].dropna().astype(str))
    missing_groups = {am1_label, am2_label} - observed_groups
    if missing_groups:
        raise ValueError("missing groups: " + ", ".join(sorted(missing_groups)))
    if use_raw and adata_AM.raw is None:
        raise ValueError(
            "use_raw=True, but adata_AM.raw is absent; set use_raw=False or "
            "provide a normalized layer"
        )
    if layer is not None and layer not in adata_AM.layers:
        raise KeyError(f"layer not found in adata_AM.layers: {layer}")

    selected_cells = adata_AM.obs[group_col].astype(str).isin(
        [am1_label, am2_label]
    )
    adata_de = adata_AM[selected_cells].copy()
    adata_de.obs[group_col] = pd.Categorical(
        adata_de.obs[group_col].astype(str),
        categories=[am1_label, am2_label],
        ordered=True,
    )

    print("Cells included:")
    print(adata_de.obs[group_col].value_counts(sort=False))

    number_genes = adata_de.raw.n_vars if use_raw else adata_de.n_vars
    if number_genes == 0:
        raise ValueError("the selected expression source contains no genes")

    sc.tl.rank_genes_groups(
        adata_de,
        groupby=group_col,
        groups=[am1_label, am2_label],
        reference="rest",
        method="wilcoxon",
        corr_method="benjamini-hochberg",
        tie_correct=True,
        pts=True,
        n_genes=number_genes,
        use_raw=use_raw,
        layer=layer,
        key_added=key_added,
    )

    am1_all = sc.get.rank_genes_groups_df(
        adata_de,
        group=am1_label,
        key=key_added,
    )
    am2_all = sc.get.rank_genes_groups_df(
        adata_de,
        group=am2_label,
        key=key_added,
    )

    am1_all["comparison"] = f"{am1_label}_vs_{am2_label}"
    am1_all["upregulated_in"] = am1_label
    am2_all["comparison"] = f"{am2_label}_vs_{am1_label}"
    am2_all["upregulated_in"] = am2_label

    def filter_upregulated(table: pd.DataFrame) -> pd.DataFrame:
        """Apply the caller's effect-size, FDR, and detection filters."""
        keep = (
            (table["logfoldchanges"] >= min_logfc)
            & (table["pvals_adj"] <= max_padj)
        )
        if "pct_nz_group" in table.columns:
            keep &= table["pct_nz_group"] >= min_pct
        return (
            table.loc[keep]
            .sort_values(
                ["logfoldchanges", "scores"],
                ascending=[False, False],
            )
            .reset_index(drop=True)
        )

    am1_up = filter_upregulated(am1_all)
    am2_up = filter_upregulated(am2_all)

    print(f"\n{am1_label}-up genes: {len(am1_up):,}")
    print(f"{am2_label}-up genes: {len(am2_up):,}")

    return {
        "adata": adata_de,
        "am1_all": am1_all,
        "am2_all": am2_all,
        "am1_up": am1_up,
        "am2_up": am2_up,
        "key_added": key_added,
    }


# =============================================================================
# Visualization utilities
# =============================================================================


def plot_gene_expression_by_age(
    adata: AnnData,
    genes: Iterable[str] = ("PLAUR", "GDF15", "NR4A1"),
    group_col: str = "Age_group",
    donor_col: str = "Sample",
    group_order: Iterable[str] = ("Young", "Old"),
    layer: str | None = None,
    use_raw: bool = False,
    min_cells_per_donor: int = 20,
    colors: Mapping[str, str] | None = None,
    figsize: tuple[float, float] | None = None,
    show_points: bool = True,
    point_size: float = 45,
    test: str = "mannwhitney",
    adjust_p: bool = True,
    save: str | Path | None = None,
    dpi: int = 300,
    transparent: bool = True,
) -> tuple[pd.DataFrame, pd.DataFrame, Figure, np.ndarray]:
    """Plot donor-level mean gene expression across two age groups.

    Cells are aggregated to one mean value per biological donor and age group
    before statistical testing, so plotted points and test observations are
    donors rather than cells. Donor/group combinations with fewer than
    ``min_cells_per_donor`` cells are excluded.

    Parameters
    ----------
    adata : anndata.AnnData
        AnnData object containing expression values and donor/group metadata.
        The object is inspected but is not modified.
    genes : iterable of str, default=("PLAUR", "GDF15", "NR4A1")
        Unique genes to summarize and plot, in display order. All genes must be
        present in the selected expression source.
    group_col : str, default="Age_group"
        ``adata.obs`` column containing the two age-group labels.
    donor_col : str, default="Sample"
        ``adata.obs`` column identifying independent biological donors.
    group_order : iterable of str, default=("Young", "Old")
        Exactly two distinct group labels, in plotting and contrast order.
    layer : str or None, default=None
        Expression layer used when ``use_raw=False``. ``None`` uses
        ``adata.X``. A layer cannot be combined with ``use_raw=True``.
    use_raw : bool, default=False
        Whether to read expression from ``adata.raw``.
    min_cells_per_donor : int, default=20
        Minimum cells required for each retained donor/group combination.
    colors : mapping of str to str or None, default=None
        Colours for the two labels in ``group_order``. ``None`` uses
        :data:`AGE_EXPRESSION_COLORS`. The supplied mapping is not modified.
    figsize : tuple of float or None, default=None
        Figure width and height in inches. ``None`` uses 3.4 inches per gene
        and a height of 4 inches.
    show_points : bool, default=True
        Whether to overlay jittered donor-level observations.
    point_size : float, default=45
        Donor-point area in points squared.
    test : str, default="mannwhitney"
        Donor-level test. Currently only a two-sided Mann-Whitney U test is
        supported.
    adjust_p : bool, default=True
        Whether to apply Benjamini-Hochberg adjustment across plotted genes.
    save : str, pathlib.Path, or None, default=None
        Optional output filename. Missing parent directories are created.
    dpi : int, default=300
        Raster resolution used when saving the figure.
    transparent : bool, default=True
        Whether a saved figure should have a transparent background.

    Returns
    -------
    donor_df : pandas.DataFrame
        One row per retained donor/group combination, containing mean
        expression for every requested gene and the contributing cell count.
    stats_df : pandas.DataFrame
        Per-gene donor counts, Mann-Whitney statistic, nominal p-value,
        adjusted p-value, and significance label. Tests with fewer than two
        donors in either group are returned as missing.
    fig : matplotlib.figure.Figure
        Completed multi-panel figure.
    axes : numpy.ndarray
        One-dimensional array of axes in gene display order.

    Raises
    ------
    KeyError
        If metadata, expression layers, or requested genes are absent.
    TypeError
        If Boolean or integer controls have incompatible types.
    ValueError
        If groups, donor assignments, matrices, palettes, dimensions, or
        plotting parameters are invalid, or no donor passes the cell filter.

    Examples
    --------
    >>> donor_df, stats_df, fig, axes = plot_gene_expression_by_age(
    ...     adata,
    ...     genes=["PLAUR", "GDF15", "NR4A1"],
    ...     group_col="Age_group",
    ...     donor_col="Sample",
    ...     group_order=["Young", "Old"],
    ...     layer="log1p",
    ...     save="outputs/age_expression.pdf",
    ... )

    Notes
    -----
    The selected expression source should be normalized and preferably
    log-transformed. Sparse cell-level matrices remain sparse during donor
    aggregation; only the resulting donor mean vectors are materialized. The
    unpaired Mann-Whitney test does not model covariates, batch, repeated
    measures, or paired donors.
    """
    if isinstance(genes, (str, bytes)):
        raise TypeError("genes must be an iterable of gene names, not a string")
    selected_genes = [str(gene).strip() for gene in genes]
    if not selected_genes or any(not gene for gene in selected_genes):
        raise ValueError("genes must contain non-empty gene names")
    if len(set(selected_genes)) != len(selected_genes):
        raise ValueError("genes must not contain duplicates")

    string_parameters = {"group_col": group_col, "donor_col": donor_col}
    for parameter_name, parameter_value in string_parameters.items():
        if not isinstance(parameter_value, str):
            raise TypeError(f"{parameter_name} must be a string")
        if not parameter_value.strip():
            raise ValueError(f"{parameter_name} must be a non-empty string")

    if isinstance(group_order, (str, bytes)):
        raise TypeError("group_order must contain two labels, not a string")
    ordered_groups = [str(group).strip() for group in group_order]
    if len(ordered_groups) != 2 or any(not group for group in ordered_groups):
        raise ValueError("group_order must contain exactly two non-empty labels")
    if ordered_groups[0] == ordered_groups[1]:
        raise ValueError("group_order labels must be different")

    if not isinstance(use_raw, bool):
        raise TypeError("use_raw must be a Boolean")
    if layer is not None and not isinstance(layer, str):
        raise TypeError("layer must be a string or None")
    if layer == "":
        raise ValueError("layer must be non-empty when supplied")
    if use_raw and layer is not None:
        raise ValueError("choose either use_raw=True or a layer, not both")
    if not isinstance(min_cells_per_donor, Integral) or isinstance(
        min_cells_per_donor, bool
    ):
        raise TypeError("min_cells_per_donor must be an integer")
    if min_cells_per_donor < 1:
        raise ValueError("min_cells_per_donor must be positive")
    if not isinstance(show_points, bool) or not isinstance(adjust_p, bool):
        raise TypeError("show_points and adjust_p must be Booleans")
    if not isinstance(transparent, bool):
        raise TypeError("transparent must be a Boolean")
    if not np.isfinite(point_size) or point_size <= 0:
        raise ValueError("point_size must be positive and finite")
    if not isinstance(dpi, Integral) or isinstance(dpi, bool):
        raise TypeError("dpi must be an integer")
    if dpi < 1:
        raise ValueError("dpi must be positive")
    if test != "mannwhitney":
        raise ValueError("test must be 'mannwhitney'")

    if figsize is None:
        figsize = (3.4 * len(selected_genes), 4.0)
    elif len(figsize) != 2 or any(
        not np.isfinite(value) or value <= 0 for value in figsize
    ):
        raise ValueError("figsize must contain two positive finite values")

    missing_metadata = [
        column for column in [group_col, donor_col] if column not in adata.obs
    ]
    if missing_metadata:
        raise KeyError("missing adata.obs columns: " + ", ".join(missing_metadata))

    metadata = adata.obs[[group_col, donor_col]].copy()
    if metadata.isna().any().any():
        raise ValueError("group and donor metadata must not contain missing values")
    metadata[group_col] = metadata[group_col].astype(str).str.strip()
    metadata[donor_col] = metadata[donor_col].astype(str).str.strip()
    if (metadata[[group_col, donor_col]] == "").any().any():
        raise ValueError("group and donor metadata must not contain blank values")

    if use_raw:
        if adata.raw is None:
            raise ValueError("use_raw=True, but adata.raw is unavailable")
        available_genes = pd.Index(adata.raw.var_names).astype(str)
        if available_genes.has_duplicates:
            raise ValueError("adata.raw contains duplicate gene names")
        missing_genes = [
            gene for gene in selected_genes if gene not in available_genes
        ]
        if missing_genes:
            raise KeyError("genes absent from adata.raw: " + ", ".join(missing_genes))
        expression_matrix = adata.raw[:, selected_genes].X
    else:
        available_genes = pd.Index(adata.var_names).astype(str)
        if available_genes.has_duplicates:
            raise ValueError("adata.var_names contains duplicate gene names")
        missing_genes = [
            gene for gene in selected_genes if gene not in available_genes
        ]
        if missing_genes:
            raise KeyError(
                "genes absent from adata.var_names: " + ", ".join(missing_genes)
            )
        if layer is None:
            expression_matrix = adata[:, selected_genes].X
        else:
            if layer not in adata.layers:
                raise KeyError(f"layer not found in adata.layers: {layer}")
            expression_matrix = adata[:, selected_genes].layers[layer]

    if expression_matrix.shape != (adata.n_obs, len(selected_genes)):
        raise ValueError("selected expression values are not aligned to adata")
    if sparse.issparse(expression_matrix):
        if not np.isfinite(expression_matrix.data).all():
            raise ValueError("selected expression values must be finite")
    else:
        expression_matrix = np.asarray(expression_matrix)
        if not np.isfinite(expression_matrix).all():
            raise ValueError("selected expression values must be finite")

    comparison_mask = metadata[group_col].isin(ordered_groups).to_numpy()
    if not comparison_mask.any():
        raise ValueError("no cells belong to the requested groups")
    comparison_metadata = metadata.loc[comparison_mask].copy()

    sample_counts = (
        comparison_metadata.groupby([donor_col, group_col], observed=True)
        .size()
        .rename("n_cells")
        .reset_index()
    )
    valid_sample_counts = sample_counts.loc[
        sample_counts["n_cells"] >= min_cells_per_donor
    ].copy()
    if valid_sample_counts.empty:
        raise ValueError("no donor/group combination meets min_cells_per_donor")

    donor_group_counts = valid_sample_counts.groupby(donor_col)[group_col].nunique()
    repeated_donors = donor_group_counts[donor_group_counts > 1].index.tolist()
    if repeated_donors:
        raise ValueError(
            "donors occur in both groups but the requested test is unpaired: "
            + ", ".join(map(str, repeated_donors))
        )

    donor_counts = valid_sample_counts.groupby(group_col, observed=True)[
        donor_col
    ].nunique()
    missing_donor_groups = [
        group for group in ordered_groups if donor_counts.get(group, 0) == 0
    ]
    if missing_donor_groups:
        raise ValueError(
            "no retained donors for groups: " + ", ".join(missing_donor_groups)
        )

    metadata_groups = metadata[group_col].to_numpy()
    metadata_donors = metadata[donor_col].to_numpy()
    donor_records: list[dict[str, Any]] = []
    for _, sample_record in valid_sample_counts.iterrows():
        pair_mask = (
            (metadata_donors == sample_record[donor_col])
            & (metadata_groups == sample_record[group_col])
        )
        pair_matrix = expression_matrix[pair_mask, :]
        mean_expression = np.asarray(pair_matrix.mean(axis=0)).ravel()
        donor_record: dict[str, Any] = {
            donor_col: sample_record[donor_col],
            group_col: sample_record[group_col],
            "n_cells": int(sample_record["n_cells"]),
        }
        donor_record.update(zip(selected_genes, mean_expression))
        donor_records.append(donor_record)

    donor_df = pd.DataFrame(donor_records)

    plot_df = donor_df.melt(
        id_vars=[donor_col, group_col, "n_cells"],
        value_vars=selected_genes,
        var_name="Gene",
        value_name="Mean_expression",
    )

    from scipy.stats import mannwhitneyu

    statistics: list[dict[str, Any]] = []
    for gene in selected_genes:
        gene_data = plot_df.loc[plot_df["Gene"] == gene]
        first_group = gene_data.loc[
            gene_data[group_col] == ordered_groups[0], "Mean_expression"
        ].dropna()
        second_group = gene_data.loc[
            gene_data[group_col] == ordered_groups[1], "Mean_expression"
        ].dropna()
        if len(first_group) >= 2 and len(second_group) >= 2:
            statistic, p_value = mannwhitneyu(
                first_group,
                second_group,
                alternative="two-sided",
            )
        else:
            statistic, p_value = np.nan, np.nan
        statistics.append(
            {
                "Gene": gene,
                f"n_{ordered_groups[0]}": len(first_group),
                f"n_{ordered_groups[1]}": len(second_group),
                "statistic": statistic,
                "p_value": p_value,
            }
        )

    stats_df = pd.DataFrame(statistics)
    stats_df["p_adjusted"] = stats_df["p_value"]
    valid_pvalues = stats_df["p_value"].notna()
    if adjust_p and valid_pvalues.any():
        from statsmodels.stats.multitest import multipletests

        stats_df.loc[valid_pvalues, "p_adjusted"] = multipletests(
            stats_df.loc[valid_pvalues, "p_value"],
            method="fdr_bh",
        )[1]

    def _pvalue_label(pvalue: float) -> str:
        if pd.isna(pvalue):
            return "NA"
        if pvalue < 0.0001:
            return "****"
        if pvalue < 0.001:
            return "***"
        if pvalue < 0.01:
            return "**"
        if pvalue < 0.05:
            return "*"
        return "ns"

    stats_df["significance"] = stats_df["p_adjusted"].map(_pvalue_label)
    resolved_colors = dict(AGE_EXPRESSION_COLORS if colors is None else colors)
    missing_colors = set(ordered_groups) - set(resolved_colors)
    if missing_colors:
        raise KeyError("colors is missing groups: " + ", ".join(sorted(missing_colors)))

    import seaborn as sns

    fig, axes_grid = plt.subplots(
        1,
        len(selected_genes),
        figsize=figsize,
        squeeze=False,
    )
    axes = axes_grid.ravel()
    for ax, gene in zip(axes, selected_genes):
        gene_data = plot_df.loc[plot_df["Gene"] == gene].copy()
        sns.violinplot(
            data=gene_data,
            x=group_col,
            y="Mean_expression",
            order=ordered_groups,
            palette=resolved_colors,
            inner=None,
            cut=0,
            linewidth=1,
            saturation=0.9,
            ax=ax,
        )
        sns.boxplot(
            data=gene_data,
            x=group_col,
            y="Mean_expression",
            order=ordered_groups,
            width=0.22,
            showfliers=False,
            boxprops={"facecolor": "white", "edgecolor": "black", "linewidth": 1},
            whiskerprops={"color": "black", "linewidth": 1},
            capprops={"color": "black", "linewidth": 1},
            medianprops={"color": "black", "linewidth": 1.4},
            ax=ax,
        )
        if show_points:
            sns.stripplot(
                data=gene_data,
                x=group_col,
                y="Mean_expression",
                order=ordered_groups,
                palette=resolved_colors,
                size=np.sqrt(point_size),
                jitter=0.12,
                edgecolor="black",
                linewidth=0.5,
                alpha=0.9,
                ax=ax,
                zorder=3,
            )

        result = stats_df.loc[stats_df["Gene"] == gene].iloc[0]
        adjusted_pvalue = result["p_adjusted"]
        significance = result["significance"]
        y_min, y_max = ax.get_ylim()
        y_range = y_max - y_min
        if not np.isfinite(y_range) or y_range <= 0:
            y_range = 1.0
        bracket_y = y_max + 0.06 * y_range
        tick_height = 0.025 * y_range
        ax.plot(
            [0, 0, 1, 1],
            [
                bracket_y - tick_height,
                bracket_y,
                bracket_y,
                bracket_y - tick_height,
            ],
            color="black",
            linewidth=1,
        )
        if pd.isna(adjusted_pvalue):
            p_text = "NA"
        elif adjusted_pvalue < 0.001:
            p_label = "FDR" if adjust_p else "P"
            p_text = f"{significance}\n{p_label} = {adjusted_pvalue:.1e}"
        else:
            p_label = "FDR" if adjust_p else "P"
            p_text = f"{significance}\n{p_label} = {adjusted_pvalue:.3f}"
        ax.text(
            0.5,
            bracket_y + 0.015 * y_range,
            p_text,
            ha="center",
            va="bottom",
            fontsize=10,
        )
        ax.set_ylim(y_min, y_max + 0.22 * y_range)
        ax.set_title(
            gene,
            fontsize=14,
            fontweight="bold",
            fontstyle="italic",
            pad=10,
        )
        ax.set_xlabel("")
        ax.set_ylabel("Mean expression per sample", fontsize=11, fontweight="bold")
        ax.tick_params(axis="x", labelsize=11, length=0)
        ax.tick_params(axis="y", labelsize=10)
        ax.grid(False)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.spines["left"].set_linewidth(1)
        ax.spines["bottom"].set_linewidth(1)

    fig.tight_layout()
    if save is not None:
        output_path = Path(save)
        output_path.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(
            output_path,
            dpi=int(dpi),
            bbox_inches="tight",
            transparent=transparent,
            facecolor="none" if transparent else "white",
        )

    return donor_df, stats_df, fig, axes


def trim_axs(axs: Any, N: int) -> np.ndarray:
    """Flatten an axes collection and remove axes beyond the first ``N``.

    This helper is useful when a rectangular subplot grid contains more panels
    than are needed for single-cell RNA-seq quality-control or exploratory
    plots. Removing the unused axes prevents empty panels from appearing.

    Parameters
    ----------
    axs : matplotlib.axes.Axes or array-like of matplotlib.axes.Axes
        One Matplotlib Axes object or a collection returned by functions such
        as :func:`matplotlib.pyplot.subplots`. Multidimensional collections are
        flattened in row-major order.
    N : int
        Number of axes to retain. Must be between zero and the total number of
        supplied axes, inclusive. Boolean values are not accepted as integers.

    Returns
    -------
    numpy.ndarray
        One-dimensional object array containing exactly the first ``N`` axes.

    Raises
    ------
    TypeError
        If ``N`` is not an integer, or if an element of ``axs`` does not expose
        a callable ``remove`` method.
    ValueError
        If ``N`` is negative or exceeds the number of supplied axes.

    Examples
    --------
    >>> import matplotlib.pyplot as plt
    >>> fig, axs = plt.subplots(2, 2)
    >>> axs = trim_axs(axs, 3)
    >>> len(axs)
    3

    Notes
    -----
    The source figure is modified in place because every surplus axis is
    removed from its figure.
    """
    if isinstance(N, bool) or not isinstance(N, Integral):
        raise TypeError("N must be an integer")

    # Convert scalar, list-like, and multidimensional inputs to one shape.
    axes = np.asarray(axs, dtype=object).reshape(-1)

    if N < 0 or N > len(axes):
        raise ValueError(f"N must be between 0 and {len(axes)}, inclusive")

    if any(not callable(getattr(ax, "remove", None)) for ax in axes):
        raise TypeError("axs must contain only Axes-like objects")

    for ax in axes[N:]:
        ax.remove()

    return axes[:N]


def plot_anndata_group_umap(
    adata: AnnData,
    group_col: str,
    split_by: str | None = None,
    split_categories: Iterable[Any] | None = None,
    palette: dict[Any, Any] | None = None,
    point_size: float = 18,
    point_alpha: float = 0.5,
    na_color: Any = "#D3D3D3",
    umap_key: str = "X_umap",
    top_group: Any | None = None,
    width_cm: float = 4,
    height_cm: float = 4,
    left_cm: float = 1.20,
    right_cm: float = 0.25,
    bottom_cm: float = 1.05,
    top_cm: float = 0.45,
    panel_gap_cm: float = 0.50,
    show_legend: bool = True,
    legend_title: str | None = None,
    legend_marker_size: float = 6,
    legend_fontsize: float = 8,
    legend_title_size: float = 9,
    legend_gap_cm: float = 0.35,
    legend_width_cm: float = 3.5,
    legend_ncol: int = 2,
    legend_columnspacing: float = 1.2,
    legend_handletextpad: float = 0.5,
    title: str | None = None,
    xlabel: str = "UMAP1",
    ylabel: str = "UMAP2",
    axis_label_size: float = 10,
    title_size: float = 11,
    split_title_size: float = 10,
    tick_label_size: float = 8,
    spine_width: float = 1.0,
    tick_width: float = 1.0,
    tick_length: float = 3,
    tick_nbins: int = 4,
    padding_fraction: float = 0.03,
    shared_limits: bool = True,
    rasterized: bool = False,
    transparent: bool = True,
    save: str | Path | None = None,
    dpi: float = 600,
) -> tuple[Figure, np.ndarray]:
    """Plot categorical AnnData annotations on one or more UMAP panels.

    With no split, one UMAP is coloured by ``group_col``. Splitting by another
    annotation creates one cell-subset panel per split category. Splitting by
    ``group_col`` instead creates highlight panels: every panel contains all
    cells, but only its selected category is coloured and drawn on top. Each
    panel uses one scatter call, allowing points to be rasterized together while
    axes, labels, titles, ticks, and the legend remain vector objects.

    Parameters
    ----------
    adata : anndata.AnnData
        AnnData object whose ``obs`` table contains ``group_col`` and whose
        ``obsm`` mapping contains two-dimensional UMAP coordinates.
    group_col : str
        Name of the categorical column in ``adata.obs`` used to colour cells.
        Non-categorical values are converted to a pandas categorical series.
    split_by : str, optional
        Annotation column used to create multiple panels. If different from
        ``group_col``, each panel contains only cells from one split category.
        If equal to ``group_col``, each panel contains all cells and highlights
        one group. If omitted, a single unsplit panel is drawn.
    split_categories : iterable, optional
        Ordered subset of observed ``split_by`` categories to plot. By default,
        every observed category is used in categorical order. Ignored when
        ``split_by`` is omitted.
    palette : dict, optional
        Mapping from every observed non-missing group to a Matplotlib-compatible
        colour. If omitted, colours are read from
        ``adata.uns[f"{group_col}_colors"]`` when available; otherwise the
        Matplotlib ``tab20`` colour map is used. A supplied mapping is not
        modified or stored in ``adata``.
    point_size : float, default=18
        Marker area passed to ``Axes.scatter`` in points squared.
    point_alpha : float, default=0.5
        Opacity of plotted cell markers.
    na_color : color, default="#D3D3D3"
        Matplotlib-compatible colour used for cells with missing group values.
    umap_key : str, default="X_umap"
        Key in ``adata.obsm`` containing at least two UMAP coordinate columns.
    top_group : optional
        Category to draw after all other groups so its cells appear visually on
        top. The value must exactly match one of the observed, non-missing
        categories in ``group_col``. This affects unsplit and normal split
        panels; highlight panels always draw their selected group last.
    width_cm : float, default=4
        Physical width of each UMAP plotting box in centimetres.
    height_cm : float, default=4
        Physical height of each UMAP plotting box in centimetres.
    left_cm : float, default=1.20
        Space to the left of the first plotting box in centimetres.
    right_cm : float, default=0.25
        Space after the last plotting box in centimetres.
    bottom_cm : float, default=1.05
        Space below the plotting box in centimetres.
    top_cm : float, default=0.45
        Space above the plotting box in centimetres.
    panel_gap_cm : float, default=0.50
        Horizontal gap between adjacent UMAP panels in centimetres.
    show_legend : bool, default=True
        Whether to create a figure-level legend for groups and missing values.
    legend_title : str, optional
        Legend heading. Defaults to ``group_col`` when the legend is displayed.
    legend_marker_size : float, default=6
        Diameter of legend markers in points.
    legend_fontsize : float, default=8
        Font size of legend labels in points.
    legend_title_size : float, default=9
        Font size of the legend title in points.
    legend_gap_cm : float, default=0.35
        Horizontal gap before the legend area in centimetres.
    legend_width_cm : float, default=3.5
        Width reserved for the legend in centimetres.
    legend_ncol : int, default=2
        Number of columns used to arrange legend entries.
    legend_columnspacing : float, default=1.2
        Horizontal spacing between legend columns in font-size units.
    legend_handletextpad : float, default=0.5
        Gap between each legend marker and its label in font-size units.
    title : str, optional
        Overall plot title, horizontally centred over the combined panel area
        and vertically centred within the reserved top margin. No title is
        drawn when omitted.
    xlabel : str, default="UMAP1"
        Label displayed on the horizontal axis.
    ylabel : str, default="UMAP2"
        Label displayed on the vertical axis.
    axis_label_size : float, default=10
        Font size of both axis labels in points.
    title_size : float, default=11
        Font size of the overall figure title in points.
    split_title_size : float, default=10
        Font size of category titles shown above split panels.
    tick_label_size : float, default=8
        Font size of axis tick labels in points.
    spine_width : float, default=1.0
        Line width of the visible left and bottom axes spines.
    tick_width : float, default=1.0
        Line width of major tick marks.
    tick_length : float, default=3
        Length of major tick marks in points.
    tick_nbins : int, default=4
        Maximum approximate number of integer major tick intervals per axis.
    padding_fraction : float, default=0.03
        Fraction of each coordinate range added to both sides of its axis. A
        fixed padding of one is used when a coordinate range is zero.
    shared_limits : bool, default=True
        Whether every split panel uses limits calculated from all cells. When
        ``False``, each panel derives limits from the cells it displays.
    rasterized : bool, default=False
        Whether to rasterize each panel's scatter collection in vector output.
    transparent : bool, default=True
        Whether saved figures use a transparent background.
    save : str or pathlib.Path, optional
        Output filename passed to ``Figure.savefig``. The figure is not written
        when omitted.
    dpi : float, default=600
        Resolution passed to ``Figure.savefig`` when ``save`` is provided.

    Returns
    -------
    fig : matplotlib.figure.Figure
        Newly created figure, sized from the requested centimetre dimensions.
    axes : numpy.ndarray
        One-dimensional object array containing the UMAP axes in split-category
        order. An unsplit plot returns an array containing one Axes object.

    Raises
    ------
    KeyError
        If ``group_col`` or ``split_by`` is absent from ``adata.obs``,
        ``umap_key`` is absent from ``adata.obsm``, or a supplied palette lacks
        an observed group.
    ValueError
        If the UMAP array is not two-dimensional with at least two columns, its
        row count differs from ``adata.n_obs``, no non-missing groups exist, or
        stored AnnData colours do not match all categorical levels. Also raised
        when ``top_group`` is not an observed group, a requested split category
        is unavailable, or no split panels can be created.

    Examples
    --------
    >>> fig, axes = plot_anndata_group_umap(
    ...     adata,
    ...     group_col="cell_type",
    ...     split_by="sample",
    ...     rasterized=True,
    ...     save="cell_type_umap.pdf",
    ... )

    Notes
    -----
    In split mode only the far-left panel retains its y-axis. Category and split
    order follow pandas categorical order. ``top_group`` changes drawing order
    without changing the legend order.
    """
    # -------------------------------------------------------------------------
    # Validate the AnnData inputs and UMAP coordinates.
    # -------------------------------------------------------------------------
    if group_col not in adata.obs.columns:
        raise KeyError(f"'{group_col}' was not found in adata.obs.")

    if split_by is not None and split_by not in adata.obs.columns:
        raise KeyError(f"'{split_by}' was not found in adata.obs.")

    if umap_key not in adata.obsm:
        raise KeyError(f"'{umap_key}' was not found in adata.obsm.")

    umap_xy = np.asarray(adata.obsm[umap_key])

    if umap_xy.ndim != 2 or umap_xy.shape[1] < 2:
        raise ValueError(
            f"adata.obsm['{umap_key}'] must contain at least two columns."
        )

    if umap_xy.shape[0] != adata.n_obs:
        raise ValueError(
            f"adata.obsm['{umap_key}'] has {umap_xy.shape[0]} rows, "
            f"but adata has {adata.n_obs} cells."
        )

    # -------------------------------------------------------------------------
    # Normalize group information and omit unused categorical levels.
    # -------------------------------------------------------------------------
    group_values = adata.obs[group_col].copy()

    if not isinstance(group_values.dtype, pd.CategoricalDtype):
        group_values = group_values.astype("category")

    all_categories = list(group_values.cat.categories)
    groups = [group for group in all_categories if (group_values == group).any()]

    if not groups:
        raise ValueError(f"No non-missing groups found in '{group_col}'.")

    if top_group is not None and top_group not in groups:
        raise ValueError(
            f"top_group={top_group!r} was not found in "
            f"adata.obs['{group_col}']. Available groups: {groups}"
        )

    # -------------------------------------------------------------------------
    # Resolve a complete palette for the groups that are present.
    # -------------------------------------------------------------------------
    color_key = f"{group_col}_colors"

    if palette is None:
        if color_key in adata.uns:
            stored_colors = list(adata.uns[color_key])

            if len(stored_colors) != len(all_categories):
                raise ValueError(
                    f"adata.obs['{group_col}'] has {len(all_categories)} "
                    f"categories, but adata.uns['{color_key}'] has "
                    f"{len(stored_colors)} colours."
                )

            full_palette = dict(zip(all_categories, stored_colors))
            palette = {group: full_palette[group] for group in groups}
        else:
            cmap = plt.get_cmap("tab20")
            palette = {group: cmap(i % 20) for i, group in enumerate(groups)}
    else:
        missing = [group for group in groups if group not in palette]
        if missing:
            raise KeyError(
                "No colour supplied for: " + ", ".join(map(str, missing))
            )

    # -------------------------------------------------------------------------
    # Resolve the ordered set of panels.
    # -------------------------------------------------------------------------
    if split_by is None:
        split_levels = [None]
    else:
        split_values = adata.obs[split_by].copy()
        if not isinstance(split_values.dtype, pd.CategoricalDtype):
            split_values = split_values.astype("category")

        available_split_levels = [
            level
            for level in split_values.cat.categories
            if (split_values == level).any()
        ]

        if split_categories is None:
            split_levels = available_split_levels
        else:
            requested_split_levels = list(split_categories)
            missing_split = [
                level
                for level in requested_split_levels
                if level not in available_split_levels
            ]
            if missing_split:
                raise ValueError(
                    "These split categories were not found: "
                    + ", ".join(map(str, missing_split))
                )
            split_levels = requested_split_levels

    if not split_levels:
        raise ValueError("No split categories available to plot.")

    # -------------------------------------------------------------------------
    # Calculate shared limits and exact multi-panel figure dimensions.
    # -------------------------------------------------------------------------
    x_all = umap_xy[:, 0]
    y_all = umap_xy[:, 1]
    x_range = np.ptp(x_all)
    y_range = np.ptp(y_all)
    x_pad = padding_fraction * x_range if x_range > 0 else 1
    y_pad = padding_fraction * y_range if y_range > 0 else 1
    global_xlim = (np.nanmin(x_all) - x_pad, np.nanmax(x_all) + x_pad)
    global_ylim = (np.nanmin(y_all) - y_pad, np.nanmax(y_all) + y_pad)

    n_panels = len(split_levels)
    plot_area_width_cm = n_panels * width_cm + (n_panels - 1) * panel_gap_cm
    legend_extra_cm = legend_gap_cm + legend_width_cm if show_legend else 0
    figure_width_cm = (
        left_cm + plot_area_width_cm + right_cm + legend_extra_cm
    )
    figure_height_cm = bottom_cm + height_cm + top_cm
    cm_to_inch = 1 / 2.54
    fig = plt.figure(
        figsize=(figure_width_cm * cm_to_inch, figure_height_cm * cm_to_inch)
    )

    axes: list[Axes] = []

    # -------------------------------------------------------------------------
    # Build and format each UMAP panel.
    # -------------------------------------------------------------------------
    for panel_i, split_level in enumerate(split_levels):
        panel_left_cm = left_cm + panel_i * (width_cm + panel_gap_cm)
        ax = fig.add_axes(
            [
                panel_left_cm / figure_width_cm,
                bottom_cm / figure_height_cm,
                width_cm / figure_width_cm,
                height_cm / figure_height_cm,
            ]
        )
        axes.append(ax)

        # Highlight mode keeps every cell and colours only the selected group.
        if split_by == group_col:
            x = x_all
            y = y_all
            panel_groups = group_values.copy()
            colors = np.full(adata.n_obs, na_color, dtype=object)
            selected_mask = (panel_groups == split_level).to_numpy()
            colors[selected_mask] = palette[split_level]
            order_rank = np.zeros(adata.n_obs, dtype=int)
            order_rank[selected_mask] = 1
        else:
            # Normal mode uses every cell when unsplit or a split-level subset.
            if split_by is None:
                panel_mask = np.ones(adata.n_obs, dtype=bool)
            else:
                panel_mask = (adata.obs[split_by] == split_level).to_numpy()

            panel_idx = np.where(panel_mask)[0]
            x = x_all[panel_idx]
            y = y_all[panel_idx]
            panel_groups = group_values.iloc[panel_idx]
            colors = np.full(len(panel_idx), na_color, dtype=object)
            order_rank = np.zeros(len(panel_idx), dtype=int)

            for group_i, group in enumerate(groups, start=1):
                mask = (panel_groups == group).to_numpy()
                colors[mask] = palette[group]
                order_rank[mask] = group_i

            if top_group is not None:
                top_mask = (panel_groups == top_group).to_numpy()
                order_rank[top_mask] = len(groups) + 1

        # Stable sorting preserves original cell order within each category.
        order = np.argsort(order_rank, kind="stable")
        points = ax.scatter(
            x[order],
            y[order],
            s=point_size,
            c=colors[order],
            alpha=point_alpha,
            linewidths=0,
            edgecolors="none",
            rasterized=rasterized,
            zorder=2,
        )
        points.set_gid(
            "all_umap_dots"
            if split_by is None
            else f"umap_dots_{split_level}"
        )

        if shared_limits:
            ax.set_xlim(global_xlim)
            ax.set_ylim(global_ylim)
        else:
            local_x_range = np.ptp(x)
            local_y_range = np.ptp(y)
            local_x_pad = (
                padding_fraction * local_x_range if local_x_range > 0 else 1
            )
            local_y_pad = (
                padding_fraction * local_y_range if local_y_range > 0 else 1
            )
            ax.set_xlim(np.nanmin(x) - local_x_pad, np.nanmax(x) + local_x_pad)
            ax.set_ylim(np.nanmin(y) - local_y_pad, np.nanmax(y) + local_y_pad)

        ax.set_box_aspect(height_cm / width_cm)
        ax.xaxis.set_major_locator(MaxNLocator(nbins=tick_nbins, integer=True))
        ax.yaxis.set_major_locator(MaxNLocator(nbins=tick_nbins, integer=True))
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.spines["left"].set_linewidth(spine_width)
        ax.spines["bottom"].set_linewidth(spine_width)
        ax.tick_params(
            axis="both",
            which="major",
            labelsize=tick_label_size,
            width=tick_width,
            length=tick_length,
            direction="out",
        )
        ax.grid(False)
        ax.set_xlabel(xlabel, fontsize=axis_label_size)

        # Only the far-left split panel retains the y-axis and its label.
        if panel_i == 0:
            ax.set_ylabel(ylabel, fontsize=axis_label_size)
        else:
            ax.set_ylabel("")
            ax.spines["left"].set_visible(False)
            ax.tick_params(axis="y", which="both", left=False, labelleft=False)

        if split_by is not None:
            ax.set_title(
                str(split_level),
                fontsize=split_title_size,
                fontweight="normal",
                pad=7,
            )

    axes_array = np.asarray(axes, dtype=object)

    # Place an overall title above the centre of the combined plotting area.
    if title is not None:
        plot_center_cm = left_cm + plot_area_width_cm / 2
        title_y_cm = bottom_cm + height_cm + top_cm * 0.55
        fig.text(
            plot_center_cm / figure_width_cm,
            title_y_cm / figure_height_cm,
            title,
            ha="center",
            va="center",
            fontsize=title_size,
        )

    # Create one vector legend shared by all panels.
    if show_legend:
        if legend_title is None:
            legend_title = group_col

        legend_handles = [
            Line2D(
                [0],
                [0],
                marker="o",
                linestyle="",
                markerfacecolor=palette[group],
                markeredgecolor="none",
                alpha=1.0,
                markersize=legend_marker_size,
                label=str(group),
            )
            for group in groups
        ]

        if group_values.isna().any():
            legend_handles.append(
                Line2D(
                    [0],
                    [0],
                    marker="o",
                    linestyle="",
                    markerfacecolor=na_color,
                    markeredgecolor="none",
                    alpha=1.0,
                    markersize=legend_marker_size,
                    label="NA",
                )
            )

        legend_left_cm = (
            left_cm + plot_area_width_cm + right_cm + legend_gap_cm
        )
        fig.legend(
            handles=legend_handles,
            title=legend_title,
            frameon=False,
            loc="center left",
            bbox_to_anchor=(legend_left_cm / figure_width_cm, 0.5),
            bbox_transform=fig.transFigure,
            borderaxespad=0,
            fontsize=legend_fontsize,
            title_fontsize=legend_title_size,
            ncol=legend_ncol,
            columnspacing=legend_columnspacing,
            handletextpad=legend_handletextpad,
        )

    if save is not None:
        fig.savefig(save, dpi=dpi, transparent=transparent)

    return fig, axes_array


def plot_anndata_gene_umap(
    adata,
    genes,

    # ----------------------------------------------------------
    # Expression source
    # ----------------------------------------------------------
    use_raw=True,
    layer=None,
    embedding_key="X_umap",

    # ----------------------------------------------------------
    # Panel layout
    # ----------------------------------------------------------
    ncols=None,
    width_cm=4,
    height_cm=4,
    top_cm=0.9,
    bottom_cm=0.5,
    left_cm=0.5,
    right_cm=0.2,
    hspace_cm=0.6,
    wspace_cm=0.6,

    # ----------------------------------------------------------
    # Cell appearance
    # ----------------------------------------------------------
    point_size=4,
    point_alpha=0.8,
    sort_order=True,
    rasterized=False,

    # ----------------------------------------------------------
    # Expression colours
    # ----------------------------------------------------------
    cmap=None,
    zero_color="#E5E5E5",
    zero_alpha=None,
    vmin=0,
    vmax="p99.5",
    positive_only=False,
    shared_color_scale=False,

    # ----------------------------------------------------------
    # UMAP coordinate limits
    # ----------------------------------------------------------
    shared_limits=True,
    xlim=None,
    ylim=None,
    axis_padding=0.05,
    equal_aspect=True,

    # ----------------------------------------------------------
    # UMAP axes
    # ----------------------------------------------------------
    show_axis=True,
    axis_style="line",
    axis_first_only=False,
    axis_length=0.20,
    axis_x=0.02,
    axis_y=0.02,
    axis_linewidth=0.7,
    axis_arrow_size=7,
    axis_fontsize=7,
    axis_label_pad=0.035,
    axis_color="#333333",

    # ----------------------------------------------------------
    # Gene title
    # ----------------------------------------------------------
    show_title=True,
    title_size=9,
    title_weight="normal",
    title_style="italic",
    title_pad=4,

    # ----------------------------------------------------------
    # Colour bar
    # ----------------------------------------------------------
    colorbar=True,
    colorbar_width_cm=0.15,
    colorbar_gap_cm=0.12,
    colorbar_space_cm=0.8,
    colorbar_height=0.60,
    colorbar_tick_size=7,
    colorbar_n_ticks=3,
    colorbar_label=None,
    colorbar_label_size=7,

    # ----------------------------------------------------------
    # Output
    # ----------------------------------------------------------
    save=None,
    dpi=600,
    transparent=True,
    show=True,
    verbose=True
) -> tuple[Figure, np.ndarray]:
    """Draw one expression panel per gene on an existing AnnData embedding.

    Parameters
    ----------
    adata : AnnData
        Cells with embedding coordinates in obsm and dense or sparse expression.
    genes : str or iterable of str
        Unique feature names in panel order, matched exactly in the chosen source.
    use_raw : bool
        Use raw.X by default. Set False to use X when no layer is specified.
    layer : str or None
        Named layer to use in preference to both raw.X and X.
    embedding_key : str
        Key in obsm whose first two columns supply horizontal and vertical coordinates.
    ncols : int or None
        Maximum panels per row. None places all genes in one row.
    width_cm, height_cm : float
        Width and height of each plotting area in centimetres, excluding margins.
    top_cm : float
        Space above each panel for its title, in centimetres.
    bottom_cm, left_cm, right_cm : float
        Outer figure margins in centimetres on the corresponding sides.
    hspace_cm, wspace_cm : float
        Vertical gap between rows and horizontal gap between columns in centimetres.
    point_size : float
        Marker area in squared points.
    point_alpha : float
        Cell opacity from zero (transparent) to one (opaque).
    sort_order : bool
        Draw higher expression last so it remains visible in dense regions.
    rasterized : bool
        Rasterize points in vector exports while keeping text and axes as vectors.
    cmap : str, list, tuple, matplotlib.colors.Colormap or None
        Registered map name, colour sequence or colormap. Defaults to the
        light-to-dark purple GENE_UMAP_COLORS gradient.
    zero_color : colour or None
        Background colour for exact zeros. None maps zeros through the gradient.
    zero_alpha : float or None
        Opacity of separately drawn zeros. Defaults to point_alpha.
    vmin, vmax : float, str, dict or None
        Lower and upper colour limits. Use numbers, percentiles such as "p99.5",
        or None for observed extrema. Per-gene dictionaries must cover every
        requested gene. Values outside the limits use the endpoint colours.
    positive_only : bool
        Compute percentiles from positive values when present. This does not
        remove any cells from the plot.
    shared_color_scale : bool
        Pool expression across genes for common limits. Incompatible with
        gene-specific dictionaries.
    shared_limits : bool
        Use all finite coordinate pairs for common axes. If False, compute
        limits separately using cells with finite expression for each gene.
    xlim, ylim : pair of float or None
        Explicit horizontal and vertical bounds overriding automatic limits.
    axis_padding : float
        Fraction of the coordinate range added to each end of automatic limits.
    equal_aspect : bool
        Expand one coordinate range, even for explicit bounds, to preserve
        equal units on both axes at the requested physical panel dimensions.
    show_axis : bool
        Show labelled UMAP axes by default. Set False to hide them.
    axis_style : {"line", "arrow"}
        Draw left and bottom lines without ticks or a pair of direction arrows.
    axis_first_only : bool
        When axes are enabled, restrict them to the first gene panel.
    axis_length : float
        Arrow length as a fraction of the corresponding panel dimension.
    axis_x, axis_y : float
        Arrow origin in panel fractions measured from the lower left.
    axis_linewidth : float
        Width of axis lines or arrow shafts in points.
    axis_arrow_size : float
        Matplotlib arrowhead mutation scale in points.
    axis_fontsize : float
        Size of the UMAP1 and UMAP2 labels in points.
    axis_label_pad : float
        Distance between arrows and labels in panel fractions.
    axis_color : colour
        Matplotlib colour used for axis lines, arrows and labels.
    show_title : bool
        Label each panel with its gene name.
    title_size, title_pad : float
        Gene label size and space above the plotting area in points.
    title_weight, title_style : str
        Matplotlib font weight and style for gene labels.
    colorbar : bool
        Draw a vertical colour bar beside each panel.
    colorbar_width_cm, colorbar_gap_cm, colorbar_space_cm : float
        Bar width, gap from the panel and extra room for labels in centimetres.
    colorbar_height : float
        Fraction of panel height occupied by the bar, greater than zero and at most one.
    colorbar_tick_size : float
        Tick label size in points.
    colorbar_n_ticks : int or None
        Number of evenly spaced ticks. None uses automatic tick placement.
    colorbar_label : str or None
        Optional label applied to each colour bar.
    colorbar_label_size : float
        Colour bar label size in points.
    save : str or Path or None
        Optional file path. Missing parent directories are created.
    dpi : int
        Output resolution for raster images and rasterized points.
    transparent : bool
        Save with a transparent background if True or a white background otherwise.
    show : bool
        Display the figure after any export.
    verbose : bool
        Print expression summaries, limits, measured panel and figure sizes
        in centimetres, and the saved path when applicable.

    Returns
    -------
    fig : matplotlib.figure.Figure
        Figure containing all gene panels and optional colour bars.
    axes : numpy.ndarray
        One-dimensional array of plotting axes in gene order, excluding colour bars.

    Raises
    ------
    ValueError
        If the requested features, expression source, embedding, panel sizes
        or colour limits are unavailable or invalid.
    """
    import matplotlib as mpl
    from matplotlib.colors import LinearSegmentedColormap, Normalize

    # ==========================================================
    # 1. Check input
    # ==========================================================

    if isinstance(genes, str):

        genes = [genes]

    else:

        genes = list(genes)

    if len(genes) == 0:
        raise ValueError(
            "Please provide at least one gene."
        )

    if len(genes) != len(set(genes)):
        raise ValueError(
            "Duplicated gene names detected."
        )

    if embedding_key not in adata.obsm:
        raise ValueError(
            f"{embedding_key} not found in adata.obsm."
        )

    if width_cm <= 0 or height_cm <= 0:
        raise ValueError(
            "width_cm and height_cm must be positive."
        )

    if axis_style not in ["line", "arrow"]:
        raise ValueError(
            "axis_style must be 'line' or 'arrow'."
        )

    if not 0 < colorbar_height <= 1:
        raise ValueError(
            "colorbar_height must be between 0 and 1."
        )

    if axis_padding < 0:
        raise ValueError(
            "axis_padding must be non-negative."
        )

    if zero_alpha is None:

        zero_alpha = point_alpha

    # ==========================================================
    # 2. Determine expression source
    # ==========================================================

    if layer is not None:

        if layer not in adata.layers:
            raise ValueError(
                f"Layer '{layer}' not found in adata.layers."
            )

        expression_source = adata

        gene_names = adata.var_names

        source_name = f"adata.layers['{layer}']"

    elif use_raw:

        if adata.raw is None:
            raise ValueError(
                "adata.raw is unavailable. "
                "Set use_raw=False to use adata.X."
            )

        expression_source = adata.raw

        gene_names = adata.raw.var_names

        source_name = "adata.raw.X"

    else:

        expression_source = adata

        gene_names = adata.var_names

        source_name = "adata.X"

    # ----------------------------------------------------------
    # Check gene availability
    # ----------------------------------------------------------

    missing_genes = [
        gene for gene in genes
        if gene not in gene_names
    ]

    if missing_genes:
        raise ValueError(
            f"Genes not found in {source_name}: "
            f"{missing_genes}"
        )

    if not gene_names.is_unique:
        raise ValueError(
            "Gene identifiers must be unique."
        )

    # ==========================================================
    # 3. Extract UMAP coordinates
    # ==========================================================

    coordinates = np.asarray(
        adata.obsm[embedding_key],
        dtype=float
    )

    if (
        coordinates.ndim != 2
        or coordinates.shape[1] < 2
    ):
        raise ValueError(
            "UMAP embedding must contain at least two dimensions."
        )

    x = coordinates[:, 0]
    y = coordinates[:, 1]

    valid_coordinates = (
        np.isfinite(x) &
        np.isfinite(y)
    )

    if not valid_coordinates.any():
        raise ValueError(
            "No valid UMAP coordinates were found."
        )

    # ==========================================================
    # 4. Extract gene expression
    # ==========================================================

    expression_dict = {}

    for gene in genes:

        if layer is not None:

            X = adata[:, gene].layers[layer]

        else:

            X = expression_source[:, gene].X

        if sparse.issparse(X):

            expression = X.toarray().ravel()

        else:

            expression = np.asarray(X).ravel()

        expression = expression.astype(float)

        if len(expression) != adata.n_obs:
            raise ValueError(
                f"Unexpected expression dimensions for {gene}."
            )

        if not np.any(
            np.isfinite(expression) &
            valid_coordinates
        ):
            raise ValueError(
                f"No valid expression values for {gene}."
            )

        expression_dict[gene] = expression

    # ==========================================================
    # 5. Define expression colour map
    # ==========================================================

    if cmap is None:

        cmap = LinearSegmentedColormap.from_list(
            "Gene_expression",
            GENE_UMAP_COLORS,
            N=256
        )

    elif isinstance(cmap, (list, tuple)):

        cmap = LinearSegmentedColormap.from_list(
            "Custom_gene_expression",
            cmap,
            N=256
        )

    elif isinstance(cmap, str):

        cmap = mpl.colormaps.get_cmap(cmap)

    # ==========================================================
    # 6. Helper function for expression limits
    # ==========================================================

    def resolve_limit(
        values,
        limit,
        gene=None,
        positive_only=False,
        upper=True
    ):

        values = np.asarray(values)

        values = values[
            np.isfinite(values)
        ]

        if isinstance(limit, dict):

            if gene not in limit:
                raise ValueError(
                    f"No expression limit provided for {gene}."
                )

            limit = limit[gene]

        if limit is None:

            if upper:
                return float(np.max(values))

            return float(np.min(values))

        if isinstance(limit, str):

            if not limit.lower().startswith("p"):
                raise ValueError(
                    f"Invalid percentile specification: {limit}"
                )

            percentile = float(limit[1:])

            if not 0 <= percentile <= 100:
                raise ValueError(
                    "Percentile must be between 0 and 100."
                )

            if positive_only:

                positive_values = values[
                    values > 0
                ]

                if len(positive_values) > 0:

                    values = positive_values

            return float(
                np.percentile(values, percentile)
            )

        return float(limit)

    # ==========================================================
    # 7. Determine expression colour limits
    # ==========================================================

    def calculate_expression_limits(
        values,
        gene=None
    ):

        values = np.asarray(values)

        values = values[
            np.isfinite(values)
        ]

        lower = resolve_limit(
            values,
            vmin,
            gene=gene,
            positive_only=positive_only,
            upper=False
        )

        upper = resolve_limit(
            values,
            vmax,
            gene=gene,
            positive_only=positive_only,
            upper=True
        )

        current_vmax = (
            vmax[gene]
            if isinstance(vmax, dict)
            else vmax
        )

        # ------------------------------------------------------
        # Handle sparsely expressed genes
        # ------------------------------------------------------

        if upper <= lower:

            if (
                isinstance(current_vmax, str)
                or current_vmax is None
            ):

                upper = float(np.max(values))

                if upper <= lower:

                    upper = lower + 1.0

            else:

                raise ValueError(
                    f"vmax must exceed vmin for {gene}."
                )

        if not np.isfinite([lower, upper]).all():
            raise ValueError(
                f"Invalid colour limits for {gene}."
            )

        return lower, upper

    expression_limits = {}

    if shared_color_scale:

        if (
            isinstance(vmin, dict)
            or isinstance(vmax, dict)
        ):
            raise ValueError(
                "Gene-specific limits cannot be combined "
                "with shared_color_scale=True."
            )

        pooled_expression = np.concatenate(
            [
                expression_dict[gene][valid_coordinates]
                for gene in genes
            ]
        )

        global_limits = calculate_expression_limits(
            pooled_expression
        )

        for gene in genes:

            expression_limits[gene] = global_limits

    else:

        for gene in genes:

            expression_limits[gene] = (
                calculate_expression_limits(
                    expression_dict[gene][valid_coordinates],
                    gene=gene
                )
            )

    # ==========================================================
    # 8. Expression summary
    # ==========================================================

    if verbose:

        summary = []

        for gene in genes:

            expression = expression_dict[gene]

            expression = expression[
                np.isfinite(expression) &
                valid_coordinates
            ]

            positive = expression[
                expression > 0
            ]

            summary.append({

                "Gene": gene,

                "N_cells": len(expression),

                "N_positive": len(positive),

                "Pct_positive": (
                    100 * len(positive) / len(expression)
                ),

                "Mean_expression": np.mean(expression),

                "Mean_positive_expression": (
                    np.mean(positive)
                    if len(positive) > 0
                    else np.nan
                ),

                "Max_expression": np.max(expression),

                "Plot_vmin": expression_limits[gene][0],

                "Plot_vmax": expression_limits[gene][1]
            })

        summary_df = pd.DataFrame(summary)

        print("=" * 70)
        print(f"Expression source: {source_name}")
        print(f"Embedding: {embedding_key}")
        print(f"Shared colour scale: {shared_color_scale}")
        print(f"Positive-only percentile: {positive_only}")
        print("=" * 70)

        print(
            summary_df.round(4).to_string(index=False)
        )

    # ==========================================================
    # 9. Determine UMAP coordinate limits
    # ==========================================================

    def get_umap_limits(
        x_values,
        y_values,
        padding=0.05,
        xlim=None,
        ylim=None
    ):

        valid = (
            np.isfinite(x_values) &
            np.isfinite(y_values)
        )

        x_values = x_values[valid]
        y_values = y_values[valid]

        # ------------------------------------------------------
        # Original coordinate limits
        # ------------------------------------------------------

        xmin = float(np.min(x_values))
        xmax = float(np.max(x_values))

        ymin = float(np.min(y_values))
        ymax = float(np.max(y_values))

        x_range = max(xmax - xmin, 1e-8)
        y_range = max(ymax - ymin, 1e-8)

        # ------------------------------------------------------
        # Add coordinate padding
        # ------------------------------------------------------

        if xlim is None:

            xmin -= padding * x_range
            xmax += padding * x_range

        else:

            xmin, xmax = map(float, xlim)

        if ylim is None:

            ymin -= padding * y_range
            ymax += padding * y_range

        else:

            ymin, ymax = map(float, ylim)

        if xmax <= xmin or ymax <= ymin:
            raise ValueError(
                "Invalid UMAP coordinate limits."
            )

        # ------------------------------------------------------
        # Preserve physical aspect ratio
        # ------------------------------------------------------

        if equal_aspect:

            x_center = (xmin + xmax) / 2
            y_center = (ymin + ymax) / 2

            x_range = xmax - xmin
            y_range = ymax - ymin

            panel_ratio = width_cm / height_cm

            # Expand the shorter coordinate dimension

            if x_range / y_range > panel_ratio:

                y_range = x_range / panel_ratio

            else:

                x_range = y_range * panel_ratio

            xmin = x_center - x_range / 2
            xmax = x_center + x_range / 2

            ymin = y_center - y_range / 2
            ymax = y_center + y_range / 2

        return (xmin, xmax), (ymin, ymax)

    # ----------------------------------------------------------
    # Shared coordinate limits across genes
    # ----------------------------------------------------------

    if shared_limits:

        shared_xlim, shared_ylim = get_umap_limits(
            x,
            y,
            padding=axis_padding,
            xlim=xlim,
            ylim=ylim
        )

    # ==========================================================
    # 10. Calculate physical figure dimensions
    # ==========================================================

    n_genes = len(genes)

    if ncols is None:

        ncols = n_genes

    if not isinstance(ncols, int) or ncols < 1:
        raise ValueError(
            "ncols must be a positive integer."
        )

    ncols = min(ncols, n_genes)

    nrows = math.ceil(n_genes / ncols)

    # ----------------------------------------------------------
    # Additional space for colour bars
    # ----------------------------------------------------------

    if colorbar:

        extra_width_cm = (
            colorbar_gap_cm
            + colorbar_width_cm
            + colorbar_space_cm
        )

    else:

        extra_width_cm = 0

    panel_width_cm = (
        width_cm + extra_width_cm
    )

    panel_height_cm = (
        height_cm + top_cm
    )

    # ----------------------------------------------------------
    # Total figure dimensions
    # ----------------------------------------------------------

    fig_width_cm = (
        left_cm
        + ncols * panel_width_cm
        + (ncols - 1) * wspace_cm
        + right_cm
    )

    fig_height_cm = (
        bottom_cm
        + nrows * panel_height_cm
        + (nrows - 1) * hspace_cm
    )

    # ==========================================================
    # 11. Create figure
    # ==========================================================

    fig = plt.figure(
        figsize=(
            fig_width_cm / 2.54,
            fig_height_cm / 2.54
        ),
        layout="none"
    )

    axes = []

    # ==========================================================
    # 12. Plot gene expression
    # ==========================================================

    for i, gene in enumerate(genes):

        row = i // ncols
        col = i % ncols

        # ------------------------------------------------------
        # Panel position in centimetres
        # ------------------------------------------------------

        x0_cm = (
            left_cm
            + col * (panel_width_cm + wspace_cm)
        )

        y0_cm = (
            fig_height_cm
            - (row + 1) * panel_height_cm
            - row * hspace_cm
        )

        # ------------------------------------------------------
        # Fixed physical dimensions of UMAP plotting area
        # ------------------------------------------------------

        ax = fig.add_axes([

            x0_cm / fig_width_cm,

            y0_cm / fig_height_cm,

            width_cm / fig_width_cm,

            height_cm / fig_height_cm
        ])

        axes.append(ax)

        # ------------------------------------------------------
        # Extract expression
        # ------------------------------------------------------

        expression = expression_dict[gene]

        valid = (
            valid_coordinates &
            np.isfinite(expression)
        )

        gene_min, gene_max = expression_limits[gene]

        norm = Normalize(
            vmin=gene_min,
            vmax=gene_max,
            clip=True
        )

        # ------------------------------------------------------
        # Non-expressing cells
        # ------------------------------------------------------

        zero_mask = (
            valid & (expression == 0)
        )

        if zero_color is not None:

            ax.scatter(

                x[zero_mask],
                y[zero_mask],

                s=point_size,
                c=zero_color,

                alpha=zero_alpha,

                edgecolors="none",
                linewidths=0,

                rasterized=rasterized,
                zorder=1
            )

            expression_mask = (
                valid & (expression != 0)
            )

        else:

            expression_mask = valid

        # ------------------------------------------------------
        # Sort cells by expression
        # ------------------------------------------------------

        indices = np.where(
            expression_mask
        )[0]

        if sort_order:

            indices = indices[
                np.argsort(
                    expression[indices],
                    kind="stable"
                )
            ]

        # ------------------------------------------------------
        # Expressing cells
        # ------------------------------------------------------

        ax.scatter(

            x[indices],
            y[indices],

            c=expression[indices],

            cmap=cmap,
            norm=norm,

            s=point_size,
            alpha=point_alpha,

            edgecolors="none",
            linewidths=0,

            rasterized=rasterized,
            zorder=2
        )

        # ======================================================
        # 13. Apply coordinate limits and fixed panel dimensions
        # ======================================================

        if shared_limits:

            current_xlim = shared_xlim
            current_ylim = shared_ylim

        else:

            current_xlim, current_ylim = get_umap_limits(
                x[valid],
                y[valid],
                padding=axis_padding,
                xlim=xlim,
                ylim=ylim
            )

        ax.set_xlim(current_xlim)
        ax.set_ylim(current_ylim)

        # Keep the exact physical dimensions specified above.
        # Coordinate ranges have already been adjusted to
        # preserve the embedding geometry.

        ax.set_aspect("auto")

        ax.set_box_aspect(
            height_cm / width_cm
        )

        ax.set_autoscale_on(False)

        # ======================================================
        # 14. Gene title
        # ======================================================

        if show_title:

            ax.set_title(

                gene,

                fontsize=title_size,
                fontweight=title_weight,
                fontstyle=title_style,

                pad=title_pad
            )

        # ======================================================
        # 15. UMAP axes
        # ======================================================

        ax.grid(False)

        ax.set_xticks([])
        ax.set_yticks([])

        draw_axis = (
            show_axis
            and (
                not axis_first_only
                or i == 0
            )
        )

        # ------------------------------------------------------
        # No axes
        # ------------------------------------------------------

        if not draw_axis:

            ax.set_axis_off()

        # ------------------------------------------------------
        # Conventional UMAP axes
        # ------------------------------------------------------

        elif axis_style == "line":

            ax.spines["top"].set_visible(False)
            ax.spines["right"].set_visible(False)

            ax.spines["bottom"].set_visible(True)
            ax.spines["left"].set_visible(True)

            ax.spines["bottom"].set_linewidth(
                axis_linewidth
            )

            ax.spines["left"].set_linewidth(
                axis_linewidth
            )

            ax.spines["bottom"].set_color(
                axis_color
            )

            ax.spines["left"].set_color(
                axis_color
            )

            ax.set_xlabel(
                "UMAP1",
                fontsize=axis_fontsize,
                color=axis_color,
                labelpad=2
            )

            ax.set_ylabel(
                "UMAP2",
                fontsize=axis_fontsize,
                color=axis_color,
                labelpad=2
            )

            ax.tick_params(
                axis="both",
                length=0,
                width=0
            )

        # ------------------------------------------------------
        # Directional arrow axes
        # ------------------------------------------------------

        elif axis_style == "arrow":

            ax.set_axis_off()

            arrowprops = dict(
                arrowstyle="-|>",
                color=axis_color,
                linewidth=axis_linewidth,
                mutation_scale=axis_arrow_size,
                shrinkA=0,
                shrinkB=0
            )

            # UMAP1 arrow

            ax.annotate(

                "",

                xy=(
                    axis_x + axis_length,
                    axis_y
                ),

                xytext=(
                    axis_x,
                    axis_y
                ),

                xycoords="axes fraction",
                textcoords="axes fraction",

                arrowprops=arrowprops,
                annotation_clip=False,
                zorder=10
            )

            # UMAP2 arrow

            ax.annotate(

                "",

                xy=(
                    axis_x,
                    axis_y + axis_length
                ),

                xytext=(
                    axis_x,
                    axis_y
                ),

                xycoords="axes fraction",
                textcoords="axes fraction",

                arrowprops=arrowprops,
                annotation_clip=False,
                zorder=10
            )

            # UMAP1 label

            ax.text(

                axis_x + axis_length / 2,
                axis_y - axis_label_pad,

                "UMAP1",

                transform=ax.transAxes,

                ha="center",
                va="top",

                fontsize=axis_fontsize,
                color=axis_color,

                clip_on=False,
                zorder=10
            )

            # UMAP2 label

            ax.text(

                axis_x - axis_label_pad,
                axis_y + axis_length / 2,

                "UMAP2",

                transform=ax.transAxes,

                ha="right",
                va="center",

                rotation=90,

                fontsize=axis_fontsize,
                color=axis_color,

                clip_on=False,
                zorder=10
            )

        # ======================================================
        # 16. Colour bar
        # ======================================================

        if colorbar:

            cbar_height_cm = (
                height_cm * colorbar_height
            )

            cbar_x_cm = (
                x0_cm
                + width_cm
                + colorbar_gap_cm
            )

            cbar_y_cm = (
                y0_cm
                + (height_cm - cbar_height_cm) / 2
            )

            # Independent colour bar axes.
            # This prevents shrinking of the UMAP panel.

            cax = fig.add_axes([

                cbar_x_cm / fig_width_cm,

                cbar_y_cm / fig_height_cm,

                colorbar_width_cm / fig_width_cm,

                cbar_height_cm / fig_height_cm
            ])

            sm = mpl.cm.ScalarMappable(
                norm=norm,
                cmap=cmap
            )

            sm.set_array([])

            cbar = fig.colorbar(
                sm,
                cax=cax,
                orientation="vertical"
            )

            cbar.outline.set_visible(False)

            cbar.ax.tick_params(

                labelsize=colorbar_tick_size,

                length=2,
                width=0.5,
                pad=2
            )

            # Colour bar tick positions

            if colorbar_n_ticks is not None:

                ticks = np.linspace(
                    gene_min,
                    gene_max,
                    colorbar_n_ticks
                )

                cbar.set_ticks(ticks)

                cbar.set_ticklabels([
                    f"{value:.2g}"
                    for value in ticks
                ])

            if colorbar_label is not None:

                cbar.set_label(
                    colorbar_label,
                    fontsize=colorbar_label_size,
                    labelpad=3
                )

    # ==========================================================
    # 17. Verify physical plotting dimensions
    # ==========================================================

    fig.canvas.draw()

    if verbose:

        print("\n" + "=" * 70)
        print("Actual UMAP panel dimensions")
        print("=" * 70)

        for gene, ax in zip(genes, axes):

            bbox = (
                ax.get_window_extent()
                .transformed(
                    fig.dpi_scale_trans.inverted()
                )
            )

            actual_width = bbox.width * 2.54

            actual_height = bbox.height * 2.54

            print(
                f"{gene}: "
                f"{actual_width:.3f} × "
                f"{actual_height:.3f} cm | "
                f"Ratio = "
                f"{actual_width / actual_height:.3f}"
            )

        print(
            f"Total figure dimensions: "
            f"{fig_width_cm:.3f} × "
            f"{fig_height_cm:.3f} cm"
        )

    # ==========================================================
    # 18. Save figure
    # ==========================================================

    if save is not None:

        save = Path(save)

        save.parent.mkdir(
            parents=True,
            exist_ok=True
        )

        # Preserve exact PDF dimensions.
        # Avoid automatic tight bounding-box cropping.

        with mpl.rc_context({
            "savefig.bbox": None,
            "pdf.fonttype": 42,
            "ps.fonttype": 42
        }):

            fig.savefig(

                save,

                dpi=dpi,

                transparent=transparent,

                facecolor=(
                    "none"
                    if transparent
                    else "white"
                ),

                bbox_inches=None
            )

        if verbose:

            print(f"Saved: {save}")

    # ==========================================================
    # 19. Show and return
    # ==========================================================

    if show:

        plt.show()

    return fig, np.asarray(
        axes,
        dtype=object
    )


def plot_adata_stacked_bar(
    adata: AnnData,
    x_col: str,
    stack_col: str,
    class_order: Iterable[Any] | None = None,
    colors: dict[Any, Any] | None = None,
    x_order: Iterable[Any] | None = None,
    exclude: Iterable[Any] | None = None,
    renormalize: bool = True,
    width: float = 0.68,
    figsize: tuple[float, float] = (4.8, 5.2),
    ylabel: str = "Cell proportion (%)",
    xlabel: str | None = None,
    title: str | None = None,
    legend_title: str | None = None,
    show_labels: bool = True,
    label_min_pct: float = 8,
    label_fontsize: float = 10,
    xtick_rotation: float = 0,
    xtick_fontsize: float = 12,
    ytick_fontsize: float = 11,
    legend_fontsize: float = 11,
    legend_title_fontsize: float = 11,
    edgecolor: Any = "white",
    linewidth: float = 1.2,
    save: str | Path | None = None,
    dpi: float = 600,
    transparent: bool = True,
    return_table: bool = True,
) -> tuple[Figure, Axes, pd.DataFrame] | tuple[Figure, Axes]:
    """Plot cell-composition percentages from AnnData metadata as stacked bars.

    The function tabulates two columns from ``adata.obs`` without modifying the
    AnnData object. Missing metadata rows are removed before percentages are
    calculated. Excluded stack categories may be removed either before or after
    normalization, depending on ``renormalize``.

    Parameters
    ----------
    adata : anndata.AnnData
        AnnData object containing the grouping metadata in ``adata.obs``.
    x_col : str
        Observation column defining individual bars, for example ``"sample"``,
        ``"Condition_FatType"``, or ``"Study"``.
    stack_col : str
        Observation column defining the categories stacked within each bar, for
        example ``"MHCII_group"`` or ``"CellType_Broad"``.
    class_order : iterable, optional
        Stack-category order from the bottom to the top of each bar. Categories
        absent from the data are retained as zero-height segments. By default,
        the crosstab column order is used.
    colors : dict, optional
        Mapping from stack categories to Matplotlib-compatible colours. Missing
        mappings are filled from ``tab20``. The supplied mapping is copied and
        is therefore not modified. If omitted, all colours come from ``tab20``.
    x_order : iterable, optional
        Desired left-to-right order of bars. Requested values absent from the
        percentage table are ignored. By default, crosstab index order is used.
    exclude : iterable, optional
        Stack categories to omit, such as ``["Ambiguous"]``.
    renormalize : bool, default=True
        If ``True``, excluded cells are removed before calculating percentages,
        so each non-empty bar sums to 100%. If ``False``, percentages are first
        calculated from all cells and excluded segments are then hidden, so a
        displayed bar may sum to less than 100%.
    width : float, default=0.68
        Width of each bar in Matplotlib x-axis units.
    figsize : tuple of float, default=(4.8, 5.2)
        Figure width and height in inches.
    ylabel : str, default="Cell proportion (%)"
        Label displayed on the vertical axis.
    xlabel : str, optional
        Label displayed on the horizontal axis. No label is added when omitted.
    title : str, optional
        Plot title. No title is added when omitted.
    legend_title : str, optional
        Legend heading. Defaults to ``stack_col`` with underscores replaced by
        spaces.
    show_labels : bool, default=True
        Whether sufficiently large bar segments display internal percentages.
    label_min_pct : float, default=8
        Minimum segment percentage required for an internal text label.
    label_fontsize : float, default=10
        Font size of internal percentage labels in points.
    xtick_rotation : float, default=0
        Rotation of horizontal-axis labels in degrees. Rotated labels are
        right-aligned; unrotated labels are centred.
    xtick_fontsize : float, default=12
        Font size of horizontal-axis tick labels in points.
    ytick_fontsize : float, default=11
        Font size of vertical-axis tick labels in points.
    legend_fontsize : float, default=11
        Font size of legend entries in points.
    legend_title_fontsize : float, default=11
        Font size of the legend title in points.
    edgecolor : color, default="white"
        Matplotlib-compatible colour used for segment borders.
    linewidth : float, default=1.2
        Width of segment borders in points.
    save : str or pathlib.Path, optional
        Output filename passed to ``Figure.savefig``. Nothing is written when
        omitted.
    dpi : float, default=600
        Resolution used when saving the figure.
    transparent : bool, default=True
        Whether a saved figure uses a transparent background.
    return_table : bool, default=True
        Whether to return the percentage table together with the figure and
        axes.

    Returns
    -------
    fig : matplotlib.figure.Figure
        Figure containing the stacked percentage bar plot.
    ax : matplotlib.axes.Axes
        Axes containing the stacked bars and legend.
    pct_df : pandas.DataFrame
        Percentage table with bars as rows and stack categories as columns.
        Returned only when ``return_table=True``.

    Raises
    ------
    ValueError
        If ``x_col`` or ``stack_col`` is absent from ``adata.obs``, or if no
        complete observations remain after removing missing and excluded data.

    Examples
    --------
    >>> fig, ax, percentages = plot_adata_stacked_bar(
    ...     adata,
    ...     x_col="sample",
    ...     stack_col="MHCII_group",
    ...     colors=MHCII_GROUP_COLORS,
    ...     exclude=["Ambiguous"],
    ... )

    Notes
    -----
    ``plt.show()`` is called before returning. The source AnnData object and a
    caller-supplied ``colors`` mapping are not modified.
    """
    # -------------------------------------------------------------------------
    # Validate and copy the required observation metadata.
    # -------------------------------------------------------------------------
    for column in (x_col, stack_col):
        if column not in adata.obs.columns:
            raise ValueError(
                f"'{column}' not found in adata.obs. "
                f"Available columns: {list(adata.obs.columns)}"
            )

    metadata = adata.obs[[x_col, stack_col]].copy()
    metadata = metadata.dropna(subset=[x_col, stack_col])
    metadata[x_col] = metadata[x_col].astype(str)
    metadata[stack_col] = metadata[stack_col].astype(str)

    if metadata.empty:
        raise ValueError(
            f"No complete observations remain for '{x_col}' and '{stack_col}'."
        )

    excluded_classes = [] if exclude is None else [str(x) for x in exclude]

    # -------------------------------------------------------------------------
    # Calculate percentages before or after category exclusion as requested.
    # -------------------------------------------------------------------------
    if renormalize:
        if excluded_classes:
            metadata = metadata[~metadata[stack_col].isin(excluded_classes)]
        if metadata.empty:
            raise ValueError("No observations remain after excluding categories.")
        pct_df = pd.crosstab(
            metadata[x_col], metadata[stack_col], normalize="index"
        ) * 100
    else:
        pct_df = pd.crosstab(
            metadata[x_col], metadata[stack_col], normalize="index"
        ) * 100
        if excluded_classes:
            pct_df = pct_df.drop(columns=excluded_classes, errors="ignore")

    # Use explicit stack and x-axis orderings when the caller supplies them.
    if class_order is None:
        ordered_classes = list(pct_df.columns)
    else:
        ordered_classes = [str(category) for category in class_order]
    pct_df = pct_df.reindex(columns=ordered_classes, fill_value=0)

    if x_order is not None:
        requested_x_order = [str(value) for value in x_order]
        existing_x_order = [
            value for value in requested_x_order if value in pct_df.index
        ]
        pct_df = pct_df.reindex(existing_x_order)

    if pct_df.empty:
        raise ValueError("No bars remain after applying the requested ordering.")

    # -------------------------------------------------------------------------
    # Resolve a complete colour mapping without mutating caller-owned input.
    # -------------------------------------------------------------------------
    if colors is None:
        cmap = plt.get_cmap("tab20")
        resolved_colors = {
            category: cmap(i % 20)
            for i, category in enumerate(ordered_classes)
        }
    else:
        resolved_colors = dict(colors)
        missing_colors = [
            category
            for category in ordered_classes
            if category not in resolved_colors
        ]
        cmap = plt.get_cmap("tab20")
        for i, category in enumerate(missing_colors):
            resolved_colors[category] = cmap(i % 20)

    # -------------------------------------------------------------------------
    # Draw each category from the bottom to the top of every stacked bar.
    # -------------------------------------------------------------------------
    fig, ax = plt.subplots(figsize=figsize)
    x_positions = np.arange(len(pct_df))
    bottom = np.zeros(len(pct_df))

    for state in ordered_classes:
        values = pct_df[state].to_numpy(dtype=float)
        ax.bar(
            x_positions,
            values,
            bottom=bottom,
            width=width,
            color=resolved_colors[state],
            edgecolor=edgecolor,
            linewidth=linewidth,
            label=str(state).replace("_", "-"),
        )

        if show_labels:
            for bar_i, value in enumerate(values):
                if value >= label_min_pct:
                    ax.text(
                        x_positions[bar_i],
                        bottom[bar_i] + value / 2,
                        f"{value:.1f}%",
                        ha="center",
                        va="center",
                        fontsize=label_fontsize,
                        fontweight="bold",
                        color="black",
                    )

        bottom += values

    # -------------------------------------------------------------------------
    # Format axes, title, and the external legend.
    # -------------------------------------------------------------------------
    ax.set_xticks(x_positions)
    tick_alignment = "right" if xtick_rotation != 0 else "center"
    ax.set_xticklabels(
        pct_df.index.astype(str),
        fontsize=xtick_fontsize,
        fontweight="bold",
        rotation=xtick_rotation,
        ha=tick_alignment,
    )
    ax.tick_params(axis="x", length=0)
    ax.set_ylabel(ylabel, fontsize=13, fontweight="bold")

    if xlabel is not None:
        ax.set_xlabel(xlabel, fontsize=13, fontweight="bold")

    ax.set_ylim(0, 100)
    ax.set_yticks(np.arange(0, 101, 20))
    ax.yaxis.set_major_formatter(PercentFormatter(xmax=100))
    ax.tick_params(axis="y", labelsize=ytick_fontsize, width=1, length=4)

    if title is not None:
        ax.set_title(title, fontsize=14, fontweight="bold", pad=10)

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_linewidth(1.2)
    ax.spines["bottom"].set_linewidth(1.2)
    ax.grid(False)

    if legend_title is None:
        legend_title = stack_col.replace("_", " ")

    legend = ax.legend(
        title=legend_title,
        bbox_to_anchor=(1.02, 1),
        loc="upper left",
        frameon=False,
        fontsize=legend_fontsize,
        title_fontsize=legend_title_fontsize,
        handlelength=1.2,
        labelspacing=0.7,
    )
    legend.get_title().set_fontweight("bold")
    plt.tight_layout()

    if save is not None:
        fig.savefig(
            save,
            dpi=dpi,
            bbox_inches="tight",
            transparent=transparent,
        )

    plt.show()

    if return_table:
        return fig, ax, pct_df
    return fig, ax


def plot_seurat_violins(
    adata: AnnData,
    genes: str | Iterable[str],
    groupby: str,
    order: Iterable[Any] | None = None,
    palette: dict[Any, Any] | None = None,
    layer: str | None = None,
    use_raw: bool = False,
    ncols: int = 3,
    show_points: bool = True,
    point_size: float = 1.6,
    point_alpha: float = 0.65,
    point_marker: str = "D",
    point_color: Any = "black",
    jitter: float = 0.28,
    show_box: bool = True,
    box_width: float = 0.12,
    show_stats: bool = True,
    test: str = "mannwhitney",
    adjust_p: bool = True,
    show_pvalue: bool = False,
    violin_linewidth: float = 1.0,
    title_fontsize: float = 17,
    gene_fontstyle: str = "italic",
    axis_label_fontsize: float = 14,
    tick_fontsize: float = 14,
    ylabel: str = "Expression Level",
    xlabel: str = "Identity",
    show_legend: bool = True,
    legend_title: str | None = None,
    legend_fontsize: float = 12,
    legend_title_fontsize: float = 12,
    panel_width: float = 4.2,
    panel_height: float = 4.5,
    save: str | Path | None = None,
    dpi: float = 300,
    transparent: bool = False,
    return_data: bool = False,
) -> (
    tuple[pd.DataFrame, Figure, np.ndarray]
    | tuple[pd.DataFrame, Figure, np.ndarray, pd.DataFrame]
):
    """Draw Seurat-style gene-expression violin plots from an AnnData object.

    Each gene panel combines a violin, optional individual-cell points, an
    optional central box plot, and an optional comparison between the first two
    groups in ``order``. Mann–Whitney p-values can be adjusted across all genes
    with the Benjamini–Hochberg false-discovery-rate procedure.

    Parameters
    ----------
    adata : anndata.AnnData
        AnnData object containing expression values and grouping metadata.
    genes : str or iterable of str
        One gene or an ordered collection of genes to plot. Genes unavailable
        from the selected expression source are reported and skipped.
    groupby : str
        Column in ``adata.obs`` used to group cells along the horizontal axis.
    order : iterable, optional
        Group order for plotting. When statistics are enabled, only the first
        two groups are compared. By default, categorical order is preserved;
        otherwise first-observed order is used.
    palette : dict, optional
        Mapping from group labels to Matplotlib-compatible colours. Missing
        mappings are filled from Seaborn ``Set2``. The supplied mapping is
        copied and is not modified.
    layer : str, optional
        AnnData layer passed to :func:`scanpy.get.obs_df`. By default,
        expression is read from ``adata.X`` unless ``use_raw=True``.
    use_raw : bool, default=False
        Whether to obtain expression from ``adata.raw``.
    ncols : int, default=3
        Maximum number of gene panels per figure row. Must be positive.
    show_points : bool, default=True
        Whether to overlay individual-cell points.
    point_size : float, default=1.6
        Size of individual-cell markers in Seaborn units.
    point_alpha : float, default=0.65
        Opacity of individual-cell markers.
    point_marker : str, default="D"
        Matplotlib marker code used for individual cells.
    point_color : color, default="black"
        Matplotlib-compatible colour used for individual-cell markers.
    jitter : float, default=0.28
        Horizontal jitter applied to individual-cell markers.
    show_box : bool, default=True
        Whether to overlay a white box plot with whiskers and median.
    box_width : float, default=0.12
        Width of the central box plot in categorical-axis units.
    show_stats : bool, default=True
        Whether to compare ``order[0]`` and ``order[1]`` for every plotted gene
        and draw a significance bracket.
    test : str, default="mannwhitney"
        Statistical test name. ``"mannwhitney"``, ``"mann-whitney"``, and
        ``"mw"`` select the same two-sided Mann–Whitney U test.
    adjust_p : bool, default=True
        Whether to apply Benjamini–Hochberg FDR adjustment across plotted genes.
        When ``False``, the unadjusted p-value is copied to the ``FDR`` column.
    show_pvalue : bool, default=False
        Whether brackets show numeric ``P``/``FDR`` values instead of
        significance symbols.
    violin_linewidth : float, default=1.0
        Width of violin boundary lines.
    title_fontsize : float, default=17
        Font size of gene titles in points.
    gene_fontstyle : str, default="italic"
        Matplotlib font style applied to gene titles.
    axis_label_fontsize : float, default=14
        Font size of horizontal and vertical axis labels in points.
    tick_fontsize : float, default=14
        Font size of axis tick labels in points.
    ylabel : str, default="Expression Level"
        Vertical-axis label shown on the left-most panel of each row.
    xlabel : str, default="Identity"
        Horizontal-axis label shown on every used panel.
    show_legend : bool, default=True
        Whether to add a shared figure-level group legend.
    legend_title : str, optional
        Shared legend title. No title is displayed when omitted.
    legend_fontsize : float, default=12
        Font size of shared legend entries in points.
    legend_title_fontsize : float, default=12
        Font size of the shared legend title in points.
    panel_width : float, default=4.2
        Width of each gene panel in inches.
    panel_height : float, default=4.5
        Height of each gene panel in inches.
    save : str or pathlib.Path, optional
        Output filename passed to ``Figure.savefig``. Nothing is written when
        omitted.
    dpi : float, default=300
        Resolution used when saving the figure.
    transparent : bool, default=False
        Whether a saved figure uses a transparent background.
    return_data : bool, default=False
        Whether to append the extracted long-form expression table to the
        returned values.

    Returns
    -------
    stats_df : pandas.DataFrame
        One row per plotted gene with compared groups, cell counts, means,
        medians, Mann–Whitney statistic, raw p-value, and FDR. Empty when
        ``show_stats=False``.
    fig : matplotlib.figure.Figure
        Figure containing the gene-expression panels and optional shared legend.
    axes : numpy.ndarray
        Flattened object array containing all allocated axes. Unused axes are
        hidden when the panel grid is larger than the number of genes.
    expression_df : pandas.DataFrame
        Extracted expression values and ordered group labels. Returned only when
        ``return_data=True``.

    Raises
    ------
    ValueError
        If ``groupby`` is unavailable, no genes are supplied or found, raw data
        are requested but absent, ``use_raw`` and ``layer`` are requested
        together, fewer than two groups are available for enabled statistics,
        ``ncols`` is invalid, no selected-group cells remain, or ``test`` is
        unsupported.
    ImportError
        If Scanpy, Seaborn, SciPy statistics, or statsmodels is unavailable in
        the active Python environment.

    Examples
    --------
    >>> stats, fig, axes = plot_seurat_violins(
    ...     adata,
    ...     genes=["Gata3", "Il5"],
    ...     groupby="genotype",
    ...     order=["WT", "cKO"],
    ...     palette=WT_CKO_COLORS,
    ... )

    Notes
    -----
    The statistical comparison treats cells as independent observations. It is
    suitable for exploratory visualization but does not account for biological
    replication or donor/sample structure and should not replace replicate-aware
    pseudobulk or mixed-model differential-expression analysis. The function
    does not call ``plt.show()``; display remains under caller control.
    """
    # -------------------------------------------------------------------------
    # Validate grouping, genes, expression source, and panel layout.
    # -------------------------------------------------------------------------
    if groupby not in adata.obs.columns:
        raise ValueError(
            f"'{groupby}' is not present in adata.obs. "
            f"Available columns: {list(adata.obs.columns)}"
        )

    if use_raw and layer is not None:
        raise ValueError("Use either use_raw=True or layer=..., not both.")

    requested_genes = [genes] if isinstance(genes, str) else list(genes)
    if not requested_genes:
        raise ValueError("No genes were provided.")

    if isinstance(ncols, bool) or not isinstance(ncols, Integral) or ncols <= 0:
        raise ValueError("ncols must be a positive integer")

    if use_raw:
        if adata.raw is None:
            raise ValueError("use_raw=True but adata.raw is None.")
        available_genes = set(adata.raw.var_names.astype(str))
    else:
        available_genes = set(adata.var_names.astype(str))

    missing_genes = [
        gene for gene in requested_genes if gene not in available_genes
    ]
    if missing_genes:
        print("Warning: the following genes were not found and will be skipped:")
        print(missing_genes)

    selected_genes = [
        gene for gene in requested_genes if gene in available_genes
    ]
    if not selected_genes:
        raise ValueError("None of the requested genes were found.")

    # Preserve categorical order unless the caller provides an explicit order.
    if order is None:
        if isinstance(adata.obs[groupby].dtype, pd.CategoricalDtype):
            group_order = list(adata.obs[groupby].cat.categories)
        else:
            group_order = list(pd.unique(adata.obs[groupby].dropna()))
    else:
        group_order = list(order)
    group_order = [str(group) for group in group_order]

    if not group_order:
        raise ValueError("No groups were found.")

    if show_stats and len(group_order) < 2:
        raise ValueError("At least two groups are required for statistical testing.")

    supported_tests = {"mannwhitney", "mann-whitney", "mw"}
    if show_stats and test.lower() not in supported_tests:
        raise ValueError(
            f"Unsupported test: {test}. Currently supported: 'mannwhitney'."
        )

    # Keep optional visualization/statistics dependencies local to this helper.
    import scanpy as sc
    import seaborn as sns
    from matplotlib.patches import Patch
    from scipy.stats import mannwhitneyu
    from statsmodels.stats.multitest import multipletests

    # Resolve colours without mutating a palette owned by the caller.
    if palette is None:
        default_colors = sns.color_palette("Set2", n_colors=len(group_order))
        resolved_palette = dict(zip(group_order, default_colors))
    else:
        resolved_palette = {str(key): value for key, value in palette.items()}
        missing_colors = [
            group for group in group_order if group not in resolved_palette
        ]
        extra_colors = sns.color_palette("Set2", n_colors=len(missing_colors))
        resolved_palette.update(zip(missing_colors, extra_colors))

    expression_df = sc.get.obs_df(
        adata,
        keys=[groupby] + selected_genes,
        layer=layer,
        use_raw=use_raw,
    )
    expression_df[groupby] = expression_df[groupby].astype(str)
    expression_df = expression_df[
        expression_df[groupby].isin(group_order)
    ].copy()

    if expression_df.empty:
        raise ValueError("No cells remain after applying the requested group order.")

    expression_df[groupby] = pd.Categorical(
        expression_df[groupby], categories=group_order, ordered=True
    )

    # -------------------------------------------------------------------------
    # Compare the first two ordered groups for every selected gene.
    # -------------------------------------------------------------------------
    stat_results: list[dict[str, Any]] = []
    if show_stats:
        group1, group2 = group_order[:2]

        for gene in selected_genes:
            values1 = expression_df.loc[
                expression_df[groupby] == group1, gene
            ].dropna()
            values2 = expression_df.loc[
                expression_df[groupby] == group2, gene
            ].dropna()

            if len(values1) > 0 and len(values2) > 0:
                result = mannwhitneyu(values1, values2, alternative="two-sided")
                pvalue = result.pvalue
                statistic = result.statistic
            else:
                pvalue = np.nan
                statistic = np.nan

            stat_results.append(
                {
                    "Gene": gene,
                    "Group1": group1,
                    "Group2": group2,
                    "n_Group1": len(values1),
                    "n_Group2": len(values2),
                    "mean_Group1": values1.mean() if len(values1) > 0 else np.nan,
                    "mean_Group2": values2.mean() if len(values2) > 0 else np.nan,
                    "median_Group1": (
                        values1.median() if len(values1) > 0 else np.nan
                    ),
                    "median_Group2": (
                        values2.median() if len(values2) > 0 else np.nan
                    ),
                    "statistic": statistic,
                    "pvalue": pvalue,
                }
            )

        stats_df = pd.DataFrame(stat_results)
        stats_df["FDR"] = np.nan
        valid_pvalues = stats_df["pvalue"].notna()
        if valid_pvalues.any():
            if adjust_p:
                stats_df.loc[valid_pvalues, "FDR"] = multipletests(
                    stats_df.loc[valid_pvalues, "pvalue"], method="fdr_bh"
                )[1]
            else:
                stats_df.loc[valid_pvalues, "FDR"] = stats_df.loc[
                    valid_pvalues, "pvalue"
                ]
    else:
        stats_df = pd.DataFrame()

    def _pvalue_label(pvalue: float) -> str:
        """Format one raw or adjusted p-value for a plot annotation."""
        if pd.isna(pvalue):
            return "NA"
        if show_pvalue:
            label = "FDR" if adjust_p else "P"
            return f"{label} = {pvalue:.2g}"
        if pvalue < 0.0001:
            return "****"
        if pvalue < 0.001:
            return "***"
        if pvalue < 0.01:
            return "**"
        if pvalue < 0.05:
            return "*"
        return "ns"

    # -------------------------------------------------------------------------
    # Create the panel grid and render each selected gene.
    # -------------------------------------------------------------------------
    ncols_use = min(ncols, len(selected_genes))
    nrows = math.ceil(len(selected_genes) / ncols_use)
    fig, axes = plt.subplots(
        nrows=nrows,
        ncols=ncols_use,
        figsize=(panel_width * ncols_use, panel_height * nrows),
        squeeze=False,
    )
    axes_flat = axes.flatten()

    for gene_i, gene in enumerate(selected_genes):
        ax = axes_flat[gene_i]
        gene_df = expression_df[[groupby, gene]].copy()
        gene_df.columns = [groupby, "Expression"]
        gene_df = gene_df.dropna()

        if gene_df.empty:
            ax.set_visible(False)
            continue

        sns.violinplot(
            data=gene_df,
            x=groupby,
            y="Expression",
            order=group_order,
            hue=groupby,
            hue_order=group_order,
            palette=resolved_palette,
            legend=False,
            inner=None,
            cut=0,
            linewidth=violin_linewidth,
            saturation=1,
            ax=ax,
        )

        if show_points:
            sns.stripplot(
                data=gene_df,
                x=groupby,
                y="Expression",
                order=group_order,
                color=point_color,
                marker=point_marker,
                size=point_size,
                alpha=point_alpha,
                jitter=jitter,
                ax=ax,
                zorder=2,
            )

        if show_box:
            sns.boxplot(
                data=gene_df,
                x=groupby,
                y="Expression",
                order=group_order,
                width=box_width,
                showfliers=False,
                showcaps=True,
                boxprops={
                    "facecolor": "white",
                    "edgecolor": "black",
                    "linewidth": 1.2,
                    "zorder": 3,
                },
                whiskerprops={"color": "black", "linewidth": 1.2},
                capprops={"color": "black", "linewidth": 1.2},
                medianprops={"color": "black", "linewidth": 1.8},
                ax=ax,
                zorder=3,
            )

        ymin = gene_df["Expression"].min()
        ymax = gene_df["Expression"].max()
        yrange = ymax - ymin
        if not np.isfinite(yrange) or yrange == 0:
            yrange = 1

        if show_stats:
            adjusted_pvalue = stats_df.loc[
                stats_df["Gene"] == gene, "FDR"
            ].iloc[0]
            bracket_y = ymax + 0.07 * yrange
            bracket_height = 0.035 * yrange
            ax.plot(
                [0, 0, 1, 1],
                [
                    bracket_y,
                    bracket_y + bracket_height,
                    bracket_y + bracket_height,
                    bracket_y,
                ],
                color="black",
                linewidth=1.2,
                clip_on=False,
            )
            ax.text(
                0.5,
                bracket_y + bracket_height,
                _pvalue_label(adjusted_pvalue),
                ha="center",
                va="bottom",
                fontsize=11,
            )
            upper_margin = 0.22
        else:
            upper_margin = 0.08

        ax.set_ylim(ymin - 0.03 * yrange, ymax + upper_margin * yrange)
        ax.set_title(
            gene,
            fontsize=title_fontsize,
            fontstyle=gene_fontstyle,
            pad=14,
        )
        ax.set_xlabel(xlabel, fontsize=axis_label_fontsize)
        if gene_i % ncols_use == 0:
            ax.set_ylabel(ylabel, fontsize=axis_label_fontsize)
        else:
            ax.set_ylabel("")
        ax.tick_params(axis="both", labelsize=tick_fontsize, width=1)
        ax.grid(False)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.spines["left"].set_linewidth(1.1)
        ax.spines["bottom"].set_linewidth(1.1)

        if ax.get_legend() is not None:
            ax.get_legend().remove()

    # Hide surplus axes while retaining them in the returned flattened array.
    for unused_i in range(len(selected_genes), len(axes_flat)):
        axes_flat[unused_i].set_visible(False)

    if show_legend:
        handles = [
            Patch(
                facecolor=resolved_palette[group],
                edgecolor="black",
                label=group,
            )
            for group in group_order
        ]
        legend = fig.legend(
            handles=handles,
            title=legend_title,
            loc="center right",
            bbox_to_anchor=(1.02, 0.5),
            frameon=False,
            fontsize=legend_fontsize,
            title_fontsize=legend_title_fontsize,
        )
        if legend_title is not None:
            legend.get_title().set_fontweight("bold")
        fig.tight_layout(rect=[0, 0, 0.94, 1])
    else:
        fig.tight_layout()

    if save is not None:
        fig.savefig(
            save,
            dpi=dpi,
            bbox_inches="tight",
            transparent=transparent,
            facecolor="none" if transparent else "white",
        )

    if return_data:
        return stats_df, fig, axes_flat, expression_df
    return stats_df, fig, axes_flat


def plot_gene_violin_with_stats(
    adata,
    gene,

    # ----------------------------------------------------------
    # Metadata
    # ----------------------------------------------------------
    celltype_col="CellType",
    diet_col=None,
    replicate_col=None,

    # ----------------------------------------------------------
    # Category order
    # ----------------------------------------------------------
    diet_order=None,
    celltype_order=None,

    # ----------------------------------------------------------
    # Statistical comparisons
    # ----------------------------------------------------------
    comparisons=None,
    adjust_p=False,
    min_cells=1,
    min_replicates=2,

    # ----------------------------------------------------------
    # Appearance
    # ----------------------------------------------------------
    palette=None,
    celltype_palette=None,
    figsize=(8.5, 4.8),
    inner="box",
    cut=0,
    linewidth=0.8,
    title=None,

    # ----------------------------------------------------------
    # Font sizes
    # ----------------------------------------------------------
    title_size=14,
    axis_label_size=12,
    xtick_size=11,
    ytick_size=10,
    legend_title_size=11,
    legend_text_size=10,
    stats_text_size=8,

    # ----------------------------------------------------------
    # Statistical annotation
    # ----------------------------------------------------------
    use_stars=False,
    show_ns=True,
    bracket_linewidth=0.8,
    bracket_spacing=0.11,
    bracket_height=0.025,
    bracket_text_gap=0.008,

    # ----------------------------------------------------------
    # Individual cell points
    # ----------------------------------------------------------
    show_points=False,
    point_size=0.5,
    point_alpha=0.15,
    rasterized=True,

    # ----------------------------------------------------------
    # Output
    # ----------------------------------------------------------
    save=None,
    dpi=600,
    transparent=False,
    show=True,
    verbose=True
) -> tuple[Figure, Axes, pd.DataFrame, pd.DataFrame]:
    """Plot cell-level expression and compare conditions within cell types.

    Parameters
    ----------
    adata : AnnData
        Cells with log-normalized expression in dense or sparse raw.X and
        grouping annotations in obs.
    gene : str
        Exact unique feature name in adata.raw.var_names.
    celltype_col : str
        Observation column defining the cell types along the horizontal axis.
    diet_col : str or None
        Experimental condition column. Omit to plot by cell type alone.
    replicate_col : str or None
        Supply a biological replicate ID to compare replicate means. IDs
        must be unique across conditions. None selects exploratory tests
        on individual cells, which may be correlated within replicates.
    diet_order : sequence of str or None
        Conditions to keep in display order. For Diet containing only LFD,
        NCD or HFD, use that order by default. Otherwise use categorical
        order or first appearance.
    celltype_order : sequence of str or None
        Cell types to retain in display order. Defaults to categorical
        order or first appearance. Unobserved labels are omitted.
    comparisons : iterable of pairs of str or None
        Condition pairs to test within each cell type. Omit to skip tests.
        Ignored when fewer than two conditions remain.
    adjust_p : bool
        Display Benjamini-Hochberg FDR instead of raw P values. Both are
        returned for all valid tests across cell types and pairs in this call.
    min_cells : int
        Minimum cells per replicate, condition and cell type for a replicate
        mean to enter testing. Cell-level tests require at least the larger
        of two and min_cells per group. Violins retain all eligible cells.
    min_replicates : int
        Minimum qualifying replicates per group for replicate tests, at least two.
    palette : dict, sequence, str or None
        Seaborn colours for conditions or, with one condition, cell types.
        For multiple conditions, prefer stored categorical colours in adata.uns,
        then DIET_COLORS for known diets, otherwise Set2.
    celltype_palette : dict, sequence, str or None
        Single-condition override. Without an applicable palette, use
        categorical colours from adata.uns when available, otherwise Set2.
    figsize : tuple of float
        Figure width and height in inches.
    inner : str or None
        Summary inside each violin, e.g. "box" or None.
    cut : float
        Density extension beyond observed values in bandwidth units.
    linewidth : float
        Violin outline width in points.
    title : str or None
        Heading, defaulting to the gene name.
    title_size : float
        Heading size in points.
    axis_label_size : float
        Expression axis label size in points.
    xtick_size, ytick_size : float
        Horizontal and vertical tick label sizes in points, respectively.
    legend_title_size, legend_text_size : float
        Legend heading and entry sizes in points, respectively.
    stats_text_size : float
        Comparison annotation size in points.
    use_stars : bool
        Display stars based on the selected P value or FDR.
    show_ns : bool
        If False, draw brackets only for displayed values below 0.05.
        All requested comparisons remain in the results.
    bracket_linewidth : float
        Comparison bracket width in points.
    bracket_spacing : float
        Vertical bracket spacing as a fraction of the expression range.
    bracket_height, bracket_text_gap : float
        Bracket height and label offset as fractions of the expression range.
    show_points : bool
        Overlay jittered individual cells.
    point_size : float
        Marker size for the cell overlay in points.
    point_alpha : float
        Cell overlay opacity from zero to one.
    rasterized : bool
        Rasterize overlaid cells in vector output.
    save : str or Path or None
        Optional output path. Missing parent directories are created.
    dpi : int
        Resolution for raster images and rasterized points, default 600.
    transparent : bool
        Use a transparent background on export instead of white.
    show : bool
        Display the figure after any export.
    verbose : bool
        Print the testing mode, any cell-level warning and the saved path.

    Returns
    -------
    fig : matplotlib.figure.Figure
        Figure returned even when show is False.
    ax : matplotlib.axes.Axes
        Axis containing the violins and any comparison brackets.
    plot_df : pandas.DataFrame
        Selected observation columns and Expression, one row per retained
        cell with complete annotations and finite expression.
    stats_df : pandas.DataFrame
        One row per gene, cell type and condition pair. Stats_level identifies
        whether N1 and N2 count cells or qualifying replicates. Includes means,
        medians, Mean_difference (group 2 minus group 1), U_statistic, P_value,
        FDR, P_display and Significance. Empty when testing is disabled.

    Raises
    ------
    ValueError
        If expression, annotations, selections, colours or comparisons are
        invalid, or replicate IDs span conditions during testing.

    Notes
    -----
    Requires seaborn >= 0.13 and statsmodels for valid comparisons. Two-sided
    Mann-Whitney U tests report missing statistics and P values when either
    group falls below the relevant sample size threshold.
    """
    import seaborn as sns
    from scipy.stats import mannwhitneyu

    # ==========================================================
    # 1. Check input
    # ==========================================================

    if adata.raw is None:
        raise ValueError(
            "adata.raw is not available."
        )

    if gene not in adata.raw.var_names:
        raise ValueError(
            f"{gene} not found in adata.raw.var_names."
        )

    required_cols = [celltype_col]

    if diet_col is not None:
        required_cols.append(diet_col)

    if replicate_col is not None:
        required_cols.append(replicate_col)

    if len(set(required_cols)) != len(required_cols):
        raise ValueError(
            "Please specify distinct metadata columns."
        )

    missing_cols = [
        c for c in required_cols
        if c not in adata.obs.columns
    ]

    if missing_cols:
        raise ValueError(
            f"Missing columns in adata.obs: {missing_cols}"
        )

    if min_cells < 1:
        raise ValueError(
            "min_cells must be at least 1."
        )

    if min_replicates < 2:
        raise ValueError(
            "min_replicates must be at least 2."
        )

    # ==========================================================
    # 2. Extract gene expression from adata.raw
    # ==========================================================

    X = adata.raw[:, gene].X

    if sparse.issparse(X):

        expression = X.toarray().ravel()

    else:

        expression = np.asarray(X).ravel()

    if len(expression) != adata.n_obs:
        raise ValueError(
            f"{gene} must correspond to exactly one feature."
        )

    # ==========================================================
    # 3. Prepare plotting dataframe
    # ==========================================================

    plot_df = adata.obs[required_cols].copy()

    plot_df["Expression"] = expression

    plot_df = plot_df.dropna(
        subset=required_cols + ["Expression"]
    ).copy()

    plot_df = plot_df[
        np.isfinite(plot_df["Expression"])
    ].copy()

    plot_df[celltype_col] = (
        plot_df[celltype_col].astype(str)
    )

    if diet_col is not None:

        plot_df[diet_col] = (
            plot_df[diet_col].astype(str)
        )

    if replicate_col is not None:

        plot_df[replicate_col] = (
            plot_df[replicate_col].astype(str)
        )

    # ==========================================================
    # 4. Determine cell type order
    # ==========================================================

    if celltype_order is None:

        original = adata.obs[celltype_col]

        if isinstance(
            original.dtype,
            pd.CategoricalDtype
        ):

            celltype_order = [
                str(x)
                for x in original.cat.categories
            ]

        else:

            celltype_order = list(
                plot_df[celltype_col].unique()
            )

    # Retain observed cell types only

    observed_celltypes = set(
        plot_df[celltype_col].unique()
    )

    celltype_order = list(dict.fromkeys(
        str(ct)
        for ct in celltype_order
        if str(ct) in observed_celltypes
    ))

    if not celltype_order:
        raise ValueError(
            "No matching cell types found."
        )

    plot_df = plot_df[
        plot_df[celltype_col].isin(celltype_order)
    ].copy()

    # ==========================================================
    # 5. Determine experimental condition order
    # ==========================================================

    if diet_col is not None:

        if diet_order is None:

            original_diet = adata.obs[diet_col]

            observed_diets = set(
                plot_df[diet_col].unique()
            )

            if (
                diet_col == "Diet"
                and observed_diets.issubset(
                    {"LFD", "NCD", "HFD"}
                )
            ):

                diet_order = [
                    "LFD",
                    "NCD",
                    "HFD"
                ]

            elif isinstance(
                original_diet.dtype,
                pd.CategoricalDtype
            ):

                diet_order = [
                    str(x)
                    for x in original_diet.cat.categories
                ]

            else:

                diet_order = list(
                    plot_df[diet_col].unique()
                )

        # Retain observed conditions

        observed_diets = set(
            plot_df[diet_col].unique()
        )

        diet_order = list(dict.fromkeys(
            str(d)
            for d in diet_order
            if str(d) in observed_diets
        ))

        if not diet_order:
            raise ValueError(
                f"No matching groups found in {diet_col}."
            )

        plot_df = plot_df[
            plot_df[diet_col].isin(diet_order)
        ].copy()

        plot_df[diet_col] = pd.Categorical(
            plot_df[diet_col],
            categories=diet_order,
            ordered=True
        )

    else:

        diet_order = []

    # Remove absent cell types after condition filtering

    celltype_order = [
        ct for ct in celltype_order
        if ct in plot_df[celltype_col].unique()
    ]

    plot_df[celltype_col] = pd.Categorical(
        plot_df[celltype_col],
        categories=celltype_order,
        ordered=True
    )

    if plot_df.empty:
        raise ValueError(
            "No cells remain after filtering."
        )

    # ----------------------------------------------------------
    # Determine single or multiple conditions
    # ----------------------------------------------------------

    multiple_groups = len(diet_order) > 1

    if multiple_groups:

        hue_col = diet_col
        hue_order = diet_order

    else:

        hue_col = celltype_col
        hue_order = celltype_order

    # ==========================================================
    # 6. Determine colour palette
    # ==========================================================

    def get_anndata_palette(adata, col):

        color_key = f"{col}_colors"

        original = adata.obs[col]

        if (
            color_key in adata.uns
            and isinstance(
                original.dtype,
                pd.CategoricalDtype
            )
            and len(adata.uns[color_key])
            == len(original.cat.categories)
        ):

            return dict(
                zip(
                    original.cat.categories.astype(str),
                    adata.uns[color_key]
                )
            )

        return None

    if multiple_groups:

        # ------------------------------------------------------
        # Multiple conditions: colour by condition
        # ------------------------------------------------------

        if palette is None:

            palette = get_anndata_palette(
                adata,
                diet_col
            )

        if palette is None:

            if set(diet_order).issubset(
                DIET_COLORS.keys()
            ):

                palette = DIET_COLORS

    else:

        # ------------------------------------------------------
        # Single condition: colour by cell type
        # ------------------------------------------------------

        if celltype_palette is not None:

            palette = celltype_palette

        elif palette is None or (
            isinstance(palette, dict)
            and not set(celltype_order).intersection(palette)
        ):

            palette = get_anndata_palette(
                adata,
                celltype_col
            )

    # Default fallback palette

    if palette is None:

        palette = dict(
            zip(
                hue_order,
                sns.color_palette(
                    "Set2",
                    n_colors=len(hue_order)
                )
            )
        )

    # Validate palette

    if isinstance(palette, dict):

        missing_colors = [
            x for x in hue_order
            if x not in palette
        ]

        if missing_colors:
            raise ValueError(
                f"Missing palette colours for: {missing_colors}"
            )

        plot_palette = {
            x: palette[x]
            for x in hue_order
        }

    else:

        plot_palette = palette

    # ==========================================================
    # 7. Validate statistical comparisons
    # ==========================================================

    if not multiple_groups or comparisons is None:

        comparisons = []

    else:

        comparisons = list(comparisons)

        for g1, g2 in comparisons:

            if (
                g1 not in diet_order
                or g2 not in diet_order
                or g1 == g2
            ):

                raise ValueError(
                    f"Invalid comparison: {(g1, g2)}. "
                    f"Available groups: {diet_order}"
                )

    # ==========================================================
    # 8. Helper functions
    # ==========================================================

    def format_pvalue(p, adjusted=False):

        if pd.isna(p):
            return "NA"

        prefix = "FDR" if adjusted else "P"

        if p < 0.0001:
            return f"{prefix} < 0.0001"

        value = f"{p:.4f}".rstrip("0").rstrip(".")

        return f"{prefix} = {value}"

    def p_to_stars(p):

        if pd.isna(p):
            return "NA"

        if p < 0.0001:
            return "****"

        elif p < 0.001:
            return "***"

        elif p < 0.01:
            return "**"

        elif p < 0.05:
            return "*"

        else:
            return "ns"

    # ==========================================================
    # 9. Prepare statistical testing dataframe
    # ==========================================================

    if comparisons:

        if replicate_col is not None:

            # --------------------------------------------------
            # Biological replicate-level testing
            # --------------------------------------------------

            stat_df = (
                plot_df
                .groupby(
                    [
                        replicate_col,
                        celltype_col,
                        diet_col
                    ],
                    observed=True
                )
                .agg(
                    Expression=("Expression", "mean"),
                    N_cells=("Expression", "size")
                )
                .reset_index()
            )

            # Check independence of replicate IDs

            replicate_groups = (
                stat_df
                .groupby(
                    replicate_col,
                    observed=True
                )[diet_col]
                .nunique()
            )

            if replicate_groups.gt(1).any():

                raise ValueError(
                    "Replicate IDs occur in multiple conditions. "
                    "Check for paired samples or reused IDs."
                )

            # Minimum cells per biological replicate

            stat_df = stat_df.loc[
                stat_df["N_cells"] >= min_cells
            ].copy()

            stats_level = "Replicate"

            minimum_n = min_replicates

            if verbose:

                print(
                    "Statistics based on biological "
                    "replicate-level means."
                )

                print(
                    f"Replicate column: {replicate_col}"
                )

                print(
                    f"Minimum cells per replicate: {min_cells}"
                )

        else:

            # --------------------------------------------------
            # Cell-level testing
            # --------------------------------------------------

            stat_df = plot_df.copy()

            stats_level = "Cell"

            minimum_n = max(2, min_cells)

            if verbose:

                print(
                    "WARNING: Statistics based on individual cells."
                )

                print(
                    "Potential pseudoreplication. "
                    "Use for exploratory analysis only."
                )

    else:

        stat_df = None

        stats_level = None

        minimum_n = 0

        if verbose:

            print(
                "No statistical comparisons requested."
            )

    # ==========================================================
    # 10. Perform pairwise statistical comparisons
    # ==========================================================

    stats_results = []

    if comparisons:

        for ct in celltype_order:

            sub = stat_df[
                stat_df[celltype_col] == ct
            ]

            for g1, g2 in comparisons:

                v1 = sub.loc[
                    sub[diet_col] == g1,
                    "Expression"
                ].dropna().to_numpy()

                v2 = sub.loc[
                    sub[diet_col] == g2,
                    "Expression"
                ].dropna().to_numpy()

                # ------------------------------------------------
                # Mann-Whitney U test
                # ------------------------------------------------

                if (
                    len(v1) < minimum_n
                    or len(v2) < minimum_n
                ):

                    statistic = np.nan
                    p = np.nan

                else:

                    statistic, p = mannwhitneyu(
                        v1,
                        v2,
                        alternative="two-sided"
                    )

                # ------------------------------------------------
                # Expression summary
                # ------------------------------------------------

                mean1 = (
                    np.mean(v1)
                    if len(v1) > 0
                    else np.nan
                )

                mean2 = (
                    np.mean(v2)
                    if len(v2) > 0
                    else np.nan
                )

                median1 = (
                    np.median(v1)
                    if len(v1) > 0
                    else np.nan
                )

                median2 = (
                    np.median(v2)
                    if len(v2) > 0
                    else np.nan
                )

                # ------------------------------------------------
                # Store statistical results
                # ------------------------------------------------

                stats_results.append({

                    "Gene": gene,

                    "CellType": ct,

                    "Stats_level": stats_level,

                    "Group1": g1,
                    "Group2": g2,

                    "N1": len(v1),
                    "N2": len(v2),

                    "Mean1": mean1,
                    "Mean2": mean2,

                    "Median1": median1,
                    "Median2": median2,

                    "Mean_difference": mean2 - mean1,

                    "U_statistic": statistic,

                    "P_value": p
                })

    stats_df = pd.DataFrame(
        stats_results,
        columns=[
            "Gene",
            "CellType",
            "Stats_level",
            "Group1",
            "Group2",
            "N1",
            "N2",
            "Mean1",
            "Mean2",
            "Median1",
            "Median2",
            "Mean_difference",
            "U_statistic",
            "P_value"
        ]
    )

    # ==========================================================
    # 11. Multiple testing correction
    # ==========================================================

    stats_df["FDR"] = np.nan

    if not stats_df.empty:

        valid = stats_df["P_value"].notna()

        if valid.any():

            from statsmodels.stats.multitest import multipletests

            stats_df.loc[valid, "FDR"] = multipletests(
                stats_df.loc[valid, "P_value"],
                method="fdr_bh"
            )[1]

    # Determine values used for annotation

    if adjust_p:

        stats_df["P_display"] = stats_df["FDR"]

    else:

        stats_df["P_display"] = stats_df["P_value"]

    stats_df["Significance"] = (
        stats_df["P_display"].apply(p_to_stars)
    )

    # ==========================================================
    # 12. Create violin plot
    # ==========================================================

    with sns.axes_style("white"):
        fig, ax = plt.subplots(figsize=figsize)

    sns.violinplot(

        data=plot_df,

        x=celltype_col,
        y="Expression",
        hue=hue_col,

        order=celltype_order,
        hue_order=hue_order,

        palette=plot_palette,

        dodge=multiple_groups,
        legend=multiple_groups,

        inner=inner,
        cut=cut,
        density_norm="width",

        linewidth=linewidth,
        saturation=1,

        ax=ax
    )

    # ----------------------------------------------------------
    # Optional individual cell expression
    # ----------------------------------------------------------

    if show_points:

        sns.stripplot(

            data=plot_df,

            x=celltype_col,
            y="Expression",
            hue=hue_col,

            order=celltype_order,
            hue_order=hue_order,

            dodge=multiple_groups,

            palette={
                x: "#333333"
                for x in hue_order
            },

            size=point_size,
            alpha=point_alpha,
            jitter=True,

            legend=False,
            rasterized=rasterized,

            ax=ax
        )

    # ==========================================================
    # 13. Title and axis formatting
    # ==========================================================

    ax.set_title(
        gene if title is None else title,
        fontsize=title_size,
        fontweight="bold",
        fontstyle="italic",
        pad=10
    )

    ax.set_xlabel("")

    ax.set_ylabel(
        "Normalized expression",
        fontsize=axis_label_size,
        labelpad=6
    )

    ax.tick_params(
        axis="x",
        labelsize=xtick_size,
        rotation=35
    )

    ax.tick_params(
        axis="y",
        labelsize=ytick_size
    )

    for label in ax.get_xticklabels():

        label.set_horizontalalignment("right")

    # ==========================================================
    # 14. Legend
    # ==========================================================

    if multiple_groups:

        ax.legend(

            title=diet_col,

            frameon=False,

            bbox_to_anchor=(1.02, 1),
            loc="upper left",

            borderaxespad=0,

            fontsize=legend_text_size,
            title_fontsize=legend_title_size,

            handlelength=0.8,
            handletextpad=0.4,

            labelspacing=0.5
        )

    else:

        legend = ax.get_legend()

        if legend is not None:
            legend.remove()

    # ==========================================================
    # 15. Publication-style appearance
    # ==========================================================

    ax.grid(False)

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    ax.spines["left"].set_linewidth(0.8)
    ax.spines["bottom"].set_linewidth(0.8)

    ax.tick_params(
        axis="both",
        width=0.8,
        length=3
    )

    # ==========================================================
    # 16. Pairwise statistical annotations
    # ==========================================================

    y_min = float(
        plot_df["Expression"].min()
    )

    y_max = float(
        plot_df["Expression"].max()
    )

    y_range = y_max - y_min

    if y_range <= 0:

        y_range = max(
            abs(y_max),
            1.0
        )

    max_bracket_y = y_max + 0.05 * y_range

    if not stats_df.empty:

        n_hue = len(diet_order)

        # Seaborn default hue dodge width

        hue_width = 0.8

        offsets = np.linspace(
            -hue_width / 2 + hue_width / (2 * n_hue),
             hue_width / 2 - hue_width / (2 * n_hue),
            n_hue
        )

        hue_positions = dict(
            zip(diet_order, offsets)
        )

        for i, ct in enumerate(celltype_order):

            plot_sub = plot_df[
                plot_df[celltype_col] == ct
            ]

            stat_sub = stats_df[
                stats_df["CellType"] == ct
            ].copy()

            if plot_sub.empty or stat_sub.empty:

                continue

            # Remove non-significant comparisons if requested

            if not show_ns:

                stat_sub = stat_sub[
                    stat_sub["P_display"] < 0.05
                ].copy()

            ct_ymax = plot_sub["Expression"].max()

            base_y = ct_ymax + 0.05 * y_range

            step = bracket_spacing * y_range

            h = bracket_height * y_range

            for j, (_, result) in enumerate(
                stat_sub.iterrows()
            ):

                g1 = result["Group1"]
                g2 = result["Group2"]

                p = result["P_display"]

                # ------------------------------------------------
                # Statistical label
                # ------------------------------------------------

                if pd.isna(p):

                    label = f"n < {minimum_n}"

                elif use_stars:

                    label = p_to_stars(p)

                else:

                    label = format_pvalue(
                        p,
                        adjusted=adjust_p
                    )

                # ------------------------------------------------
                # Statistical bracket positions
                # ------------------------------------------------

                x1 = i + hue_positions[g1]
                x2 = i + hue_positions[g2]

                y = base_y + j * step

                # Draw bracket

                ax.plot(

                    [x1, x1, x2, x2],

                    [y, y + h, y + h, y],

                    linewidth=bracket_linewidth,
                    color="black",
                    clip_on=False
                )

                # Draw statistical annotation

                ax.text(

                    (x1 + x2) / 2,

                    y + h + bracket_text_gap * y_range,

                    label,

                    ha="center",
                    va="bottom",

                    fontsize=stats_text_size,
                    color="#333333",

                    clip_on=False
                )

                max_bracket_y = max(
                    max_bracket_y,
                    y + h + bracket_text_gap * y_range
                    + 0.07 * y_range
                )

    # ==========================================================
    # 17. Adjust Y-axis
    # ==========================================================

    ax.set_ylim(
        y_min - 0.02 * y_range,
        max_bracket_y
    )

    # ==========================================================
    # 18. Layout and save
    # ==========================================================

    fig.tight_layout()

    if save is not None:

        save = Path(save)

        save.parent.mkdir(
            parents=True,
            exist_ok=True
        )

        fig.savefig(

            save,

            dpi=dpi,
            bbox_inches="tight",

            transparent=transparent,

            facecolor=(
                "none"
                if transparent
                else "white"
            )
        )

        if verbose:

            print(f"Saved: {save}")

    # ==========================================================
    # 19. Show and return
    # ==========================================================

    if show:

        plt.show()

    return fig, ax, plot_df, stats_df


def plot_at2_age_cell_style(
    pct: pd.DataFrame,
    at2_row: str = "AT2",
    young_max_age: float = 6,
    old_min_age: float = 18,
    palette: Mapping[str, str] | None = None,
    figsize: tuple[float, float] = (4.2, 4.8),
    point_size: float = 55,
    save: str | Path | None = None,
) -> tuple[pd.DataFrame, Figure, Axes, Any]:
    """Compare sample-level AT2 percentages between young and old animals.

    The function parses a leading numeric age from each sample name, assigns
    samples at or below ``young_max_age`` to ``"Young"`` and samples at or
    above ``old_min_age`` to ``"Old"``, and omits intermediate ages. It draws
    violins, internal box plots, and jittered biological-replicate points, then
    annotates a two-sided Mann-Whitney U test.

    Parameters
    ----------
    pct : pandas.DataFrame
        Percentage table with cell types or groups in rows and biological
        samples in columns. Values must be percentages in the inclusive range
        0 to 100. Sample names must begin with a numeric age, for example
        ``"18_Lung_OF1"``.
    at2_row : str, default="AT2"
        Row label containing the AT2 percentages.
    young_max_age : float, default=6
        Inclusive maximum age assigned to the Young group.
    old_min_age : float, default=18
        Inclusive minimum age assigned to the Old group. It must be greater
        than ``young_max_age``.
    palette : mapping of str to str or None, default=None
        Colours for the ``"Young"`` and ``"Old"`` groups. ``None`` uses
        :data:`AT2_AGE_GROUP_COLORS`. The supplied mapping is not modified.
    figsize : tuple of float, default=(4.2, 4.8)
        Matplotlib figure width and height in inches.
    point_size : float, default=55
        Area of each biological-replicate point in points squared.
    save : str, pathlib.Path, or None, default=None
        Optional output filename. Missing parent directories are created and
        the figure is saved at 300 dpi with a transparent background.

    Returns
    -------
    plot_df : pandas.DataFrame
        Long-form table containing sample name, AT2 percentage, parsed age,
        and ordered age group for the samples included in the comparison.
    fig : matplotlib.figure.Figure
        Matplotlib figure containing the completed plot.
    ax : matplotlib.axes.Axes
        Axis containing the violin, box plot, points, and test annotation.
    test_result : scipy.stats._mannwhitneyu.MannwhitneyuResult
        Two-sided Mann-Whitney U statistic and p-value.

    Raises
    ------
    TypeError
        If ``pct`` is not a pandas DataFrame.
    KeyError
        If ``at2_row`` is absent or the palette lacks a required group.
    ValueError
        If thresholds, figure settings, or extracted values are invalid, or
        if either comparison group contains no usable samples.

    Examples
    --------
    >>> plot_df, fig, ax, test = plot_at2_age_cell_style(
    ...     pct,
    ...     at2_row="AT2",
    ...     save="outputs/AT2_young_old.pdf",
    ... )

    Notes
    -----
    The test treats biological samples, not cells, as observations. It does
    not adjust for covariates, batch, pairing, or repeated measures.
    """
    if not isinstance(pct, pd.DataFrame):
        raise TypeError("pct must be a pandas DataFrame")
    if at2_row not in pct.index:
        raise KeyError(f"{at2_row!r} was not found in pct.index")

    thresholds = np.asarray([young_max_age, old_min_age], dtype=float)
    if not np.all(np.isfinite(thresholds)) or young_max_age >= old_min_age:
        raise ValueError(
            "young_max_age and old_min_age must be finite and non-overlapping"
        )

    if len(figsize) != 2 or any(
        not np.isfinite(value) or value <= 0 for value in figsize
    ):
        raise ValueError("figsize must contain two positive finite values")
    if not np.isfinite(point_size) or point_size <= 0:
        raise ValueError("point_size must be positive and finite")

    resolved_palette = dict(
        AT2_AGE_GROUP_COLORS if palette is None else palette
    )
    missing_palette_groups = set(AT2_AGE_GROUP_COLORS) - set(resolved_palette)
    if missing_palette_groups:
        raise KeyError(
            "palette is missing age groups: "
            + ", ".join(sorted(missing_palette_groups))
        )

    at2_values = pct.loc[at2_row]
    if isinstance(at2_values, pd.DataFrame):
        raise ValueError(f"pct contains duplicate rows named {at2_row!r}")

    plot_df = pd.DataFrame(
        {
            "Age_Sample": at2_values.index.astype(str),
            "AT2_percentage": pd.to_numeric(
                at2_values.to_numpy(), errors="coerce"
            ),
        }
    )
    plot_df["Age"] = pd.to_numeric(
        plot_df["Age_Sample"].str.extract(r"^(\d+(?:\.\d+)?)")[0],
        errors="coerce",
    )

    invalid_age_samples = plot_df.loc[
        plot_df["Age"].isna(), "Age_Sample"
    ].tolist()
    if invalid_age_samples:
        raise ValueError(
            "Could not parse a leading numeric age from samples: "
            + ", ".join(invalid_age_samples)
        )

    percentage_values = plot_df["AT2_percentage"].to_numpy(dtype=float)
    valid_percentages = (
        np.isfinite(percentage_values)
        & (percentage_values >= 0)
        & (percentage_values <= 100)
    )
    if not np.all(valid_percentages):
        invalid_percentage_samples = plot_df.loc[
            ~valid_percentages, "Age_Sample"
        ].tolist()
        raise ValueError(
            "AT2 percentages must be numeric, finite, and between 0 and 100 "
            "for samples: "
            + ", ".join(invalid_percentage_samples)
        )

    plot_df["Age_group"] = pd.NA
    plot_df.loc[plot_df["Age"] <= young_max_age, "Age_group"] = "Young"
    plot_df.loc[plot_df["Age"] >= old_min_age, "Age_group"] = "Old"
    # Valid intermediate-age samples are intentionally outside the comparison.
    plot_df = plot_df.dropna(subset=["Age_group"]).copy()

    order = ["Young", "Old"]
    plot_df["Age_group"] = pd.Categorical(
        plot_df["Age_group"], categories=order, ordered=True
    )
    young = plot_df.loc[
        plot_df["Age_group"] == "Young", "AT2_percentage"
    ].astype(float)
    old = plot_df.loc[
        plot_df["Age_group"] == "Old", "AT2_percentage"
    ].astype(float)
    if young.empty or old.empty:
        raise ValueError(
            "Young and Old groups must each contain at least one usable sample"
        )

    import seaborn as sns
    from scipy.stats import mannwhitneyu

    test_result = mannwhitneyu(young, old, alternative="two-sided")
    p_value = float(test_result.pvalue)
    fig, ax = plt.subplots(figsize=figsize)

    sns.violinplot(
        data=plot_df,
        x="Age_group",
        y="AT2_percentage",
        order=order,
        palette=resolved_palette,
        inner=None,
        cut=0,
        width=0.72,
        linewidth=1.2,
        saturation=0.9,
        ax=ax,
    )
    for collection in ax.collections:
        collection.set_edgecolor("black")
        collection.set_linewidth(1.1)
        collection.set_alpha(0.65)

    sns.boxplot(
        data=plot_df,
        x="Age_group",
        y="AT2_percentage",
        order=order,
        width=0.20,
        showfliers=False,
        showcaps=True,
        boxprops={
            "facecolor": "white",
            "edgecolor": "black",
            "linewidth": 1.2,
            "zorder": 3,
        },
        medianprops={"color": "black", "linewidth": 1.5},
        whiskerprops={"color": "black", "linewidth": 1.2},
        capprops={"color": "black", "linewidth": 1.2},
        ax=ax,
    )

    rng = np.random.default_rng(1)
    for x_position, group in enumerate(order):
        group_values = plot_df.loc[
            plot_df["Age_group"] == group, "AT2_percentage"
        ].astype(float).to_numpy()
        jitter = rng.uniform(-0.085, 0.085, size=len(group_values))
        ax.scatter(
            np.full(len(group_values), x_position) + jitter,
            group_values,
            s=point_size,
            facecolor=resolved_palette[group],
            edgecolor="black",
            linewidth=0.9,
            alpha=0.95,
            zorder=5,
        )

    data_min = float(plot_df["AT2_percentage"].min())
    data_max = float(plot_df["AT2_percentage"].max())
    data_range = max(data_max - data_min, 1.0)
    bracket_y = data_max + 0.10 * data_range
    bracket_height = 0.035 * data_range
    ax.plot(
        [0, 0, 1, 1],
        [
            bracket_y,
            bracket_y + bracket_height,
            bracket_y + bracket_height,
            bracket_y,
        ],
        color="black",
        linewidth=1.1,
        clip_on=False,
    )
    p_label = (
        r"$P < 0.001$" if p_value < 0.001 else rf"$P = {p_value:.3f}$"
    )
    ax.text(
        0.5,
        bracket_y + bracket_height + 0.015 * data_range,
        p_label,
        ha="center",
        va="bottom",
        fontsize=10,
    )

    ax.set_xticks([0, 1])
    ax.set_xticklabels(
        [f"Young\nn = {len(young)}", f"Old\nn = {len(old)}"]
    )
    ax.set_xlabel("")
    ax.set_ylabel("AT2 cells (%)", fontsize=11)
    ax.set_title("AT2 abundance", fontsize=12, pad=10)
    ax.grid(False)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_linewidth(1.2)
    ax.spines["bottom"].set_linewidth(1.2)
    ax.tick_params(axis="both", width=1.1, length=4, labelsize=10)
    ax.set_ylim(
        max(0, data_min - 0.10 * data_range),
        bracket_y + 0.20 * data_range,
    )
    fig.tight_layout()

    if save is not None:
        output_path = Path(save)
        output_path.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(
            output_path,
            dpi=300,
            bbox_inches="tight",
            transparent=True,
        )

    return plot_df, fig, ax, test_result
