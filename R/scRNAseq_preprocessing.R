#' In-house single-cell RNA-seq preprocessing utilities
#'
#' This script contains reusable R functions for single-cell RNA-seq
#' preprocessing. Functions supplied in R will be placed in the appropriate
#' workflow section and documented with Roxygen comments describing all input
#' parameters and return values.
#'
#' Python functions are maintained separately in
#' `Python/scRNAseq_preprocessing.py` and are not translated automatically.
#'
#' @keywords internal
NULL


# =============================================================================
# Reusable palettes
# =============================================================================


#' Macaron colour palette for bulk RNA-seq visualizations
#'
#' A reusable vector of 15 muted pastel colours originally supplied with
#' [plot_bulk_pca()]. Unnamed colours are intentional so plotting functions can
#' assign them in the requested factor-level order.
#'
#' @return A character vector containing 15 hexadecimal colour values.
#'
#' @examples
#' BULK_PCA_MACARON_COLORS
#' BULK_PCA_MACARON_COLORS[seq_len(3)]
BULK_PCA_MACARON_COLORS <- c(
    "#E6A4A8", # strawberry pink
    "#9DB7D5", # blueberry blue
    "#A8C8A0", # pistachio green
    "#E5C07B", # vanilla yellow
    "#B8A1C8", # lavender
    "#8FC7C3", # mint
    "#D7A6C2", # raspberry
    "#C7B299", # caramel
    "#A9B8C6", # blue-grey
    "#D8B4A0", # peach
    "#A5C3D5", # sky blue
    "#C3B6D8", # violet
    "#D8C79F", # biscuit
    "#9FBDB0", # sage
    "#D2A7A0"  # dusty rose
)


#' Macaron colour palette for bulk RNA-seq QC plots
#'
#' A reusable vector of 12 muted colours supplied with [plot_bulk_qc()]. The
#' leading neutral grey is useful for reference or control groups. Colours are
#' intentionally unnamed so functions can assign them in a requested group
#' order.
#'
#' @return A character vector containing 12 hexadecimal colour values.
#'
#' @examples
#' BULK_QC_MACARON_COLORS
#' BULK_QC_MACARON_COLORS[seq_len(3)]
BULK_QC_MACARON_COLORS <- c(
    "#BDBDBD", # grey
    "#9DB7D5", # blueberry
    "#A8C8A0", # pistachio
    "#E6A4A8", # strawberry
    "#E5C07B", # vanilla
    "#B8A1C8", # lavender
    "#8FC7C3", # mint
    "#D7A6C2", # raspberry
    "#C7B299", # caramel
    "#A5C3D5", # sky
    "#D8B4A0", # peach
    "#9FBDB0"  # sage
)


#' Macaron colour palette for bulk RNA-seq violin plots
#'
#' A reusable vector of 12 muted pastel colours supplied with
#' [plot_bulk_violin()]. Colours are intentionally unnamed so the function can
#' assign them after resolving the requested group order.
#'
#' @return A character vector containing 12 hexadecimal colour values.
#'
#' @examples
#' BULK_VIOLIN_MACARON_COLORS
#' BULK_VIOLIN_MACARON_COLORS[seq_len(3)]
BULK_VIOLIN_MACARON_COLORS <- c(
    "#E6A4A8", # pink
    "#9DB7D5", # blue
    "#A8C8A0", # green
    "#E5C07B", # yellow
    "#B8A1C8", # lavender
    "#8FC7C3", # mint
    "#D7A6C2", # raspberry
    "#D8B4A0", # peach
    "#A5C3D5", # sky
    "#9FBDB0", # sage
    "#C7B299", # caramel
    "#C3B6D8"  # violet
)


#' Optional soft palette for bulk RNA-seq violin plots
BULK_VIOLIN_SOFT_COLORS <- c(
    "#AFC8DF", "#E6B4B9", "#AFC8B8", "#B8B3D8",
    "#E8C6A0", "#C7D9D0", "#D9B8D0", "#E5DDB5"
)


#' Direction colours for edgeR MA plots
#'
#' @return Named hexadecimal character vector for Up, Down, and NS genes.
EDGER_MA_COLORS <- c(
    Up = "#D87A91",
    Down = "#69A9A4",
    NS = "#D5D8DB"
)



#' Diverging palette for differential-expression heatmaps
#'
#' A reusable blue-white-red palette for signed expression heatmaps. The
#' low, midpoint, and high colours are intentionally unnamed because they map
#' directly to the symmetric heatmap scale.
#'
#' @return A character vector containing three hexadecimal colour values.
#'
#' @examples
#' DE_HEATMAP_COLORS
DE_HEATMAP_COLORS <- c(
    "#5B78A5", # lower expression
    "#FFFFFF", # midpoint
    "#C76B6B"  # higher expression
)


#' Sequential BuPu colours for grouped differential-expression heatmaps
GROUP_DE_HEATMAP_COLORS <- c(
    "#F7FCFD", "#E0ECF4", "#BFD3E6", "#9EBCDA",
    "#8C96C6", "#8C6BB1", "#88419D", "#810F7C"
)


#' Sequential purple palette for gene-set expression heatmaps
#'
#' A reusable five-colour light-to-dark purple palette supplied with
#' [plot_gene_set_heatmap()]. For row z-scores it is mapped symmetrically from
#' the negative display limit through zero to the positive display limit.
#'
#' @return A character vector containing five hexadecimal colour values.
#'
#' @examples
#' GENE_SET_HEATMAP_COLORS
GENE_SET_HEATMAP_COLORS <- c(
    "#F2F2F2", # near-white
    "#D6D6E7", # pale lavender
    "#A89BD0", # purple midpoint
    "#6A51A3", # deep purple
    "#301934"  # darkest purple
)


#' Macaron comparison palette for signed Manhattan plots
#'
#' A reusable vector of 12 muted colours supplied with
#' [plot_signed_manhattan()]. Colours are intentionally unnamed so they can be
#' assigned after comparison labels and their display order have been resolved.
#'
#' @return A character vector containing 12 hexadecimal colour values.
#'
#' @examples
#' SIGNED_MANHATTAN_MACARON_COLORS
#' SIGNED_MANHATTAN_MACARON_COLORS[seq_len(3)]
SIGNED_MANHATTAN_MACARON_COLORS <- c(
    "#9DB7D5", # blueberry
    "#A8C8A0", # pistachio
    "#E6A4A8", # strawberry
    "#B8A1C8", # lavender
    "#E5C07B", # vanilla
    "#8FC7C3", # mint
    "#D7A6C2", # raspberry
    "#D8B4A0", # peach
    "#A5C3D5", # sky
    "#9FBDB0", # sage
    "#C7B299", # caramel
    "#C3B6D8"  # violet
)


#' Macaron palette for paired bulk-expression plots
#'
#' Six muted colours supplied with [plot_bulk_paired_expression()].
#'
#' @return A character vector containing six hexadecimal colour values.
BULK_PAIRED_EXPRESSION_COLORS <- c(
    "#E8B4B8", "#B8C7E0", "#B9D8C2",
    "#F3C77F", "#D6B8D8", "#AFCFD3"
)


#' Diverging palettes for bulk activity and expression heatmaps
#'
#' `BULK_SIGNALING_DIVERGING_COLORS` stores the supplied blue, white, and
#' muted-red anchors. `BULK_ACTIVITY_DIVERGING_COLORS` expands those anchors to
#' 100 colours for TF, gene-expression, comparison, and signaling heatmaps.
#'
#' @return Character vectors containing three and 100 hexadecimal colours,
#'   respectively.
BULK_SIGNALING_DIVERGING_COLORS <- c("#8199C1", "#FFFFFF", "#D68188")

BULK_ACTIVITY_DIVERGING_COLORS <- grDevices::colorRampPalette(
    BULK_SIGNALING_DIVERGING_COLORS
)(100)


#' Sequential palette for NicheNet ligand-activity heatmaps
#'
#' A 100-colour white-to-purple gradient for corrected AUPR scores.
#'
#' @return A character vector containing 100 hexadecimal colour values.
BULK_NICHENET_ACTIVITY_COLORS <- grDevices::colorRampPalette(
    c("#FFFFFF", "#B4B9D9", "#59348A")
)(100)


#' Sender and connectivity palettes for NicheNet plots
#'
#' Named sender-population colours and binary absent/present link colours used
#' by [plot_bulk_nichenet_lr_connectivity()].
#'
#' @return `BULK_NICHENET_SENDER_COLORS` is a named three-colour vector;
#'   `BULK_NICHENET_CONNECTIVITY_COLORS` is a two-colour vector.
BULK_NICHENET_SENDER_COLORS <- c(
    pATM = "#D9A6A6",
    cATM = "#AFC8B8",
    sATM = "#B8B3D8"
)

BULK_NICHENET_CONNECTIVITY_COLORS <- c("#F5F5F5", "#8199C1")


#' Receptor palette for ligand-receptor-target circos diagrams
#'
#' Sixteen supplied macaron colours assigned to receptor genes when an explicit
#' named receptor palette is not provided.
#'
#' @return A character vector containing 16 hexadecimal colours.
LRT_RECEPTOR_MACARON_COLORS <- c(
    "#D98989", "#879BC5", "#69A995", "#AD83AD",
    "#D783AE", "#70ABC4", "#72B59C", "#8E99C2",
    "#CC8E85", "#65A795", "#9A82BE", "#D89898",
    "#82B38D", "#C38DB2", "#779FC2", "#B58BC7"
)


#' Cell-type colours for Monocle trajectory plots
#'
#' Named palettes supplied for the selected AT2-2 to AT2-1/AT1 trajectory
#' plots. The heatmap palette retains the supplied alpha channel.
#'
#' @return Named character vectors mapping cell-type labels to colours.
MONOCLE_PATH_CELLTYPE_COLORS <- c(
    "AT2-2" = "#B7C3E0", "AT2-1" = "#D9BE9B",
    "AT1" = "#78B7A3", "Club cell" = "#E49A72"
)


#' Semi-transparent cell-type colours for Monocle heatmaps
#'
#' Named colours supplied for cell-type annotations above fitted pseudotime
#' heatmaps. The eight-digit hexadecimal values retain their alpha channel.
#'
#' @return A named character vector mapping four cell-type labels to colours.
MONOCLE_HEATMAP_CELLTYPE_COLORS <- c(
    "AT2-2" = "#FF557180", "AT2-1" = "#0077C980",
    "AT1" = "#F2982980", "Club cell" = "#67AA6980"
)


#' Sequential purple palette for Monocle pseudotime
#'
#' A 100-colour interpolation of the nine-colour ColorBrewer BuPu palette
#' supplied with [plot_two_monocle_paths_pseudotime()].
#'
#' @return A character vector containing 100 hexadecimal colours.
MONOCLE_PSEUDOTIME_COLORS <- grDevices::colorRampPalette(
    c(
        "#F7FCFD", "#E0ECF4", "#BFD3E6", "#9EBCDA", "#8C96C6",
        "#8C6BB1", "#88419D", "#810F7C", "#4D004B"
    )
)(100)


# =============================================================================
# Monocle trajectory selection, modelling, visualization, and persistence
# =============================================================================


#' Resolve Monocle closest-vertex values to principal-node names
#'
#' Normalize the output of Monocle closest-vertex mappings across versions.
#' Values already matching graph vertex names such as `Y_1` are returned
#' unchanged; otherwise strictly positive one-based integer indices are mapped
#' to the supplied principal-node names.
#'
#' @param closest_vertex_values Vector of closest principal vertices returned
#'   by Monocle. Numeric values are interpreted as one-based indices. Character
#'   values are interpreted as graph-node names when all match; otherwise they
#'   must all be digit-string one-based indices.
#' @param principal_node_names Character vector of principal-graph vertex names
#'   in the same order used by the numeric indices. Names must be non-missing,
#'   non-empty, and unique.
#'
#' @return A character vector of resolved principal-node names with the same
#'   length and order as `closest_vertex_values`. A zero-length input returns a
#'   zero-length character vector. Inputs are not modified.
#'
#' @details Input type resolves ambiguity when graph nodes themselves have
#'   numeric-looking names: numeric input always means indices, whereas a
#'   character vector matching node names is preserved literally. Mixed name
#'   and index representations are intentionally rejected.
#' @export
resolve_principal_node_names <- function(
    closest_vertex_values,
    principal_node_names
) {
    if (!is.character(principal_node_names) ||
        anyNA(principal_node_names) ||
        any(!nzchar(principal_node_names)) ||
        anyDuplicated(principal_node_names)) {
        stop("principal_node_names must contain unique, non-empty names.")
    }

    if (length(closest_vertex_values) == 0L) return(character())

    if (is.numeric(closest_vertex_values)) {
        if (anyNA(closest_vertex_values) || any(!is.finite(closest_vertex_values)) ||
            any(closest_vertex_values != floor(closest_vertex_values)) ||
            any(closest_vertex_values < 1) ||
            any(closest_vertex_values > length(principal_node_names))) {
            stop("Could not resolve Monocle principal-node indices.")
        }
        return(unname(principal_node_names[as.integer(closest_vertex_values)]))
    }

    closest_vertex_values <- as.character(closest_vertex_values)
    if (anyNA(closest_vertex_values) || any(!nzchar(closest_vertex_values))) {
        stop("closest_vertex_values contains missing or empty values.")
    }

    if (all(closest_vertex_values %in% principal_node_names)) {
        return(closest_vertex_values)
    }

    if (any(!grepl("^[0-9]+$", closest_vertex_values))) {
        stop("Could not resolve Monocle principal-node indices.")
    }
    vertex_indices <- suppressWarnings(as.integer(closest_vertex_values))
    if (anyNA(vertex_indices) || any(vertex_indices < 1L) ||
        any(vertex_indices > length(principal_node_names))) {
        stop("Could not resolve Monocle principal-node indices.")
    }

    unname(principal_node_names[vertex_indices])
}


#' Select two rooted paths from a Monocle principal graph
#'
#' @param cds A Monocle3 `cell_data_set` with a learned UMAP principal graph.
#' @param root_node Character scalar naming the shared root principal node.
#' @param AT2_1_endpoint Character scalar naming the AT2-1 endpoint node.
#' @param AT1_endpoint Character scalar naming the AT1 endpoint node.
#'
#' @return A list containing ordered root-to-endpoint node vectors
#'   `AT2_2_to_AT2_1` and `AT2_2_to_AT1`, their `shared_nodes`, the
#'   `last_shared_node`, and logical `nested_paths` flag.
#' @export
get_two_monocle_paths <- function(cds, root_node, AT2_1_endpoint, AT1_endpoint) {
    graph <- monocle3::principal_graph(cds)[["UMAP"]]
    if (is.null(graph)) stop("No UMAP principal graph was found in cds.")

    requested_nodes <- c(root_node, AT2_1_endpoint, AT1_endpoint)
    if (anyNA(requested_nodes) || any(!nzchar(requested_nodes))) {
        stop("Root and endpoint names must be non-empty character values.")
    }
    if (length(unique(requested_nodes)) != 3L) {
        stop("Choose three different nodes: one root and two endpoints.")
    }
    if (!all(requested_nodes %in% igraph::V(graph)$name)) {
        stop("One or more selected nodes are absent from the graph.")
    }

    get_path <- function(endpoint) {
        vertex_path <- igraph::shortest_paths(
            graph, from = root_node, to = endpoint, mode = "all",
            weights = NA, output = "vpath"
        )$vpath[[1L]]
        if (length(vertex_path) == 0L) {
            stop("No connected path from the root to ", endpoint, ".")
        }
        igraph::as_ids(vertex_path)
    }

    path_AT2_1 <- get_path(AT2_1_endpoint)
    path_AT1 <- get_path(AT1_endpoint)
    n_shared <- 0L
    for (i in seq_len(min(length(path_AT2_1), length(path_AT1)))) {
        if (path_AT2_1[i] != path_AT1[i]) break
        n_shared <- i
    }
    shared_nodes <- path_AT2_1[seq_len(n_shared)]
    after_shared <- function(path) {
        if (length(path) > n_shared) path[seq.int(n_shared + 1L, length(path))]
        else character()
    }
    later_overlap <- intersect(
        after_shared(path_AT2_1),
        after_shared(path_AT1)
    )
    if (length(later_overlap) > 0L) {
        stop(
            "Selected shortest paths diverge and later rejoin; choose ",
            "unambiguous terminal paths for two-branch visualization."
        )
    }
    nested_paths <- AT2_1_endpoint %in% path_AT1 || AT1_endpoint %in% path_AT2_1

    if (nested_paths) {
        warning(
            "One endpoint lies on the path to the other. These selections ",
            "describe a sequential route rather than separate terminal branches."
        )
    } else {
        message("The selected paths diverge after a shared segment.")
    }

    list(
        AT2_2_to_AT2_1 = path_AT2_1,
        AT2_2_to_AT1 = path_AT1,
        shared_nodes = shared_nodes,
        last_shared_node = tail(shared_nodes, 1L),
        nested_paths = nested_paths
    )
}


#' Plot two selected Monocle paths over cell-type UMAP coordinates
#'
#' @param cds A Monocle3 `cell_data_set` with UMAP coordinates and principal
#'   node coordinates.
#' @param trajectory_paths List returned by [get_two_monocle_paths()].
#' @param celltype_column Character scalar naming the cell-type column in
#'   `colData(cds)`.
#' @param celltype_colours Named colour vector covering every displayed label.
#' @param AT2_1_path_colour,AT1_path_colour,shared_colour Colours for the two
#'   distinct branches and shared trunk.
#' @param path_linewidth Positive numeric trajectory-line width.
#' @param arrow_position Numeric scalar strictly between zero and one giving
#'   the arrow endpoint as a fraction of branch length.
#' @param arrow_span Numeric scalar in `(0, 1]` giving arrow length as a
#'   fraction of branch length.
#' @param arrow_head_mm Positive numeric arrow-head length in millimetres.
#' @param arrow_angle Numeric arrow-head angle in degrees.
#' @param cell_size Positive numeric cell-point size passed to
#'   [monocle3::plot_cells()].
#'
#' @return A `ggplot` object showing cells, shared trunk, distinct branches,
#'   and directional arrows. The input object is not modified.
#' @export
plot_two_monocle_paths <- function(
    cds,
    trajectory_paths,
    celltype_column = "RNA_Anno_AAC",
    celltype_colours = MONOCLE_PATH_CELLTYPE_COLORS,
    AT2_1_path_colour = "#C98961",
    AT1_path_colour = "#43947A",
    shared_colour = "black",
    path_linewidth = 1.2,
    arrow_position = 0.70,
    arrow_span = 0.12,
    arrow_head_mm = 3.5,
    arrow_angle = 25,
    cell_size = 0.6
) {
    metadata <- as.data.frame(SummarizedExperiment::colData(cds))
    if (!celltype_column %in% colnames(metadata)) {
        stop("Cell-type column not found: ", celltype_column)
    }
    labels <- unique(as.character(metadata[[celltype_column]]))
    if (anyNA(labels) || !all(labels %in% names(celltype_colours))) {
        stop("celltype_colours must name every non-missing displayed label.")
    }

    path_AT2_1 <- as.character(trajectory_paths$AT2_2_to_AT2_1)
    path_AT1 <- as.character(trajectory_paths$AT2_2_to_AT1)
    if (length(path_AT2_1) < 2L || length(path_AT1) < 2L) {
        stop("Each trajectory must contain at least two nodes.")
    }
    if (path_AT2_1[1L] != path_AT1[1L]) {
        stop("Both trajectories must start at the same root node.")
    }
    if (length(arrow_position) != 1L || !is.finite(arrow_position) ||
        arrow_position <= 0 || arrow_position >= 1) {
        stop("arrow_position must be between 0 and 1.")
    }
    if (length(arrow_span) != 1L || !is.finite(arrow_span) ||
        arrow_span <= 0 || arrow_span > 1) {
        stop("arrow_span must be greater than 0 and at most 1.")
    }
    positive_values <- c(path_linewidth, arrow_head_mm, cell_size)
    if (any(!is.finite(positive_values)) || any(positive_values <= 0)) {
        stop("Line width, arrow-head size, and cell size must be positive.")
    }

    node_coordinates <- t(cds@principal_graph_aux[["UMAP"]]$dp_mst)
    requested_nodes <- unique(c(path_AT2_1, path_AT1))
    if (is.null(rownames(node_coordinates)) || ncol(node_coordinates) < 2L ||
        !all(requested_nodes %in% rownames(node_coordinates))) {
        stop("Path nodes do not match two-dimensional principal-node coordinates.")
    }
    if (any(!is.finite(node_coordinates[requested_nodes, 1:2, drop = FALSE]))) {
        stop("Principal-node coordinates contain non-finite values.")
    }

    n_shared <- 0L
    for (i in seq_len(min(length(path_AT2_1), length(path_AT1)))) {
        if (path_AT2_1[i] != path_AT1[i]) break
        n_shared <- i
    }
    shared_path <- path_AT2_1[seq_len(n_shared)]
    branch_AT2_1 <- path_AT2_1[seq.int(n_shared, length(path_AT2_1))]
    branch_AT1 <- path_AT1[seq.int(n_shared, length(path_AT1))]
    if (length(branch_AT2_1) < 2L || length(branch_AT1) < 2L) {
        warning("One path ends within the shared trunk; its arrow is omitted.")
    }

    make_path_data <- function(path) {
        coordinates <- node_coordinates[path, 1:2, drop = FALSE]
        data.frame(x = coordinates[, 1L], y = coordinates[, 2L])
    }
    make_arrow_data <- function(path) {
        empty <- data.frame(x = numeric(), y = numeric())
        if (length(path) < 2L) return(empty)
        coordinates <- node_coordinates[path, 1:2, drop = FALSE]
        segment_lengths <- sqrt(rowSums(
            (coordinates[-1L, , drop = FALSE] -
                coordinates[-nrow(coordinates), , drop = FALSE])^2
        ))
        distances <- c(0, cumsum(segment_lengths))
        keep <- !duplicated(distances)
        distances <- distances[keep]
        coordinates <- coordinates[keep, , drop = FALSE]
        if (length(distances) < 2L) return(empty)
        arrow_end <- arrow_position * tail(distances, 1L)
        arrow_start <- max(0, arrow_end - arrow_span * tail(distances, 1L))
        selected <- sort(unique(c(
            arrow_start,
            distances[distances > arrow_start & distances < arrow_end],
            arrow_end
        )))
        data.frame(
            x = stats::approx(distances, coordinates[, 1L], xout = selected)$y,
            y = stats::approx(distances, coordinates[, 2L], xout = selected)$y
        )
    }
    add_path <- function(plot, path, colour, arrow = FALSE) {
        path_data <- if (arrow) make_arrow_data(path) else make_path_data(path)
        if (nrow(path_data) < 2L) return(plot)
        arrow_spec <- if (arrow) grid::arrow(
            angle = arrow_angle, length = grid::unit(arrow_head_mm, "mm"),
            ends = "last", type = "closed"
        ) else NULL
        plot + ggplot2::geom_path(
            data = path_data,
            mapping = ggplot2::aes(x = x, y = y, group = 1),
            inherit.aes = FALSE, colour = colour, linewidth = path_linewidth,
            lineend = if (arrow) "butt" else "round", linejoin = "round",
            arrow = arrow_spec, arrow.fill = colour
        )
    }

    p <- monocle3::plot_cells(
        cds, reduction_method = "UMAP", color_cells_by = celltype_column,
        show_trajectory_graph = FALSE, label_cell_groups = FALSE,
        label_branch_points = FALSE, label_leaves = FALSE,
        cell_size = cell_size
    ) + ggplot2::scale_colour_manual(values = celltype_colours)
    p <- add_path(p, shared_path, shared_colour)
    p <- add_path(p, branch_AT2_1, AT2_1_path_colour)
    p <- add_path(p, branch_AT1, AT1_path_colour)
    p <- add_path(p, branch_AT2_1, AT2_1_path_colour, arrow = TRUE)
    p <- add_path(p, branch_AT1, AT1_path_colour, arrow = TRUE)
    p + ggplot2::labs(title = "Selected AT2-2 trajectories")
}


#' Plot selected Monocle paths over a pseudotime-coloured UMAP
#'
#' @param cds A rooted Monocle3 `cell_data_set` with finite pseudotime values.
#' @param trajectory_paths List returned by [get_two_monocle_paths()].
#' @param arrow_position,arrow_span,arrow_head_mm,cell_size Plot controls passed
#'   to [plot_two_monocle_paths()].
#' @param celltype_column Character scalar naming the cell-type metadata used
#'   while constructing the reusable path layers.
#' @param celltype_colours Named colour vector covering that metadata column.
#' @param pseudotime_colours Colour vector for the continuous pseudotime scale.
#' @param title Character scalar plot title.
#'
#' @return A `ggplot` object with pseudotime-coloured cells and the selected
#'   path and arrow layers. The input object is not modified.
#' @export
plot_two_monocle_paths_pseudotime <- function(
    cds,
    trajectory_paths,
    arrow_position = 0.80,
    arrow_span = 0.2,
    arrow_head_mm = 3,
    cell_size = 0.6,
    celltype_column = "RNA_Anno_AAC",
    celltype_colours = MONOCLE_PATH_CELLTYPE_COLORS,
    pseudotime_colours = MONOCLE_PSEUDOTIME_COLORS,
    title = "Selected AT2-2 trajectories"
) {
    pseudotime_values <- monocle3::pseudotime(cds)
    if (!any(is.finite(pseudotime_values))) {
        stop("No finite pseudotime values; run order_cells() with a root first.")
    }
    trajectory_plot <- plot_two_monocle_paths(
        cds = cds, trajectory_paths = trajectory_paths,
        arrow_position = arrow_position, arrow_span = arrow_span,
        arrow_head_mm = arrow_head_mm, cell_size = cell_size,
        celltype_column = celltype_column,
        celltype_colours = celltype_colours
    )
    trajectory_layers <- Filter(
        function(layer) inherits(layer$geom, "GeomPath") ||
            inherits(layer$geom, "GeomSegment") ||
            inherits(layer$geom, "GeomCurve") || inherits(layer$geom, "GeomLine"),
        trajectory_plot$layers
    )
    if (length(trajectory_layers) == 0L) {
        stop("No trajectory lines or arrows found in the original plot.")
    }
    p <- monocle3::plot_cells(
        cds, reduction_method = "UMAP", color_cells_by = "pseudotime",
        show_trajectory_graph = FALSE, label_cell_groups = FALSE,
        label_branch_points = FALSE, label_leaves = FALSE, label_roots = FALSE,
        cell_size = cell_size
    )
    for (layer in trajectory_layers) p <- p + layer
    p + ggplot2::scale_colour_gradientn(
        colours = pseudotime_colours, na.value = "grey80", name = "Pseudotime"
    ) + ggplot2::labs(title = title, x = "UMAP 1", y = "UMAP 2") +
        ggplot2::theme(legend.position = "right")
}


#' Split a finite-pseudotime Monocle path by genotype
#'
#' @param path_cds A Monocle3 `cell_data_set` with a `Pseudotime` column.
#' @param genotype_column Character scalar naming the genotype metadata column.
#' @param wt_label,cko_label Character labels identifying WT and cKO cells.
#'
#' @return A named list with `WT` and `cKO` cell-data-set subsets. Cells with
#'   non-finite pseudotime or missing genotype are excluded; the input is not
#'   modified.
#' @export
split_path_by_genotype <- function(
    path_cds,
    genotype_column = "Genotype",
    wt_label = "WT",
    cko_label = "cKO"
) {
    metadata <- as.data.frame(SummarizedExperiment::colData(path_cds))
    required <- c("Pseudotime", genotype_column)
    if (!all(required %in% colnames(metadata))) {
        stop("Missing required metadata: ", paste(setdiff(required, colnames(metadata)), collapse = ", "))
    }
    if (identical(wt_label, cko_label)) stop("wt_label and cko_label must differ.")
    keep <- is.finite(metadata$Pseudotime) & !is.na(metadata[[genotype_column]])
    path_cds <- path_cds[, keep]
    genotype <- as.character(SummarizedExperiment::colData(path_cds)[[genotype_column]])
    unknown <- setdiff(unique(genotype), c(wt_label, cko_label))
    if (length(unknown) > 0L) {
        warning("Excluding other genotype labels: ", paste(unknown, collapse = ", "))
    }
    list(
        WT = path_cds[, genotype == wt_label],
        cKO = path_cds[, genotype == cko_label]
    )
}


#' Check path composition and pseudotime coverage
#'
#' @param path_cds A Monocle3 `cell_data_set` containing path cells.
#' @param celltype_column Character scalar naming the cell-type metadata column.
#' @param genotype_column Character scalar naming the genotype metadata column.
#' @param pseudotime_column Character scalar naming numeric pseudotime metadata.
#' @param verbose Logical scalar; whether to print the cell-type-by-genotype
#'   table.
#'
#' @return A data frame with genotype, finite-pseudotime cell count, and
#'   minimum, median, and maximum pseudotime. The input is not modified.
#' @export
check_path <- function(
    path_cds,
    celltype_column = "RNA_Anno_AAC",
    genotype_column = "Genotype",
    pseudotime_column = "Pseudotime",
    verbose = TRUE
) {
    metadata <- as.data.frame(SummarizedExperiment::colData(path_cds))
    required <- c(celltype_column, genotype_column, pseudotime_column)
    if (!all(required %in% colnames(metadata))) {
        stop("Missing required metadata: ", paste(setdiff(required, colnames(metadata)), collapse = ", "))
    }
    if (!is.numeric(metadata[[pseudotime_column]])) stop("Pseudotime must be numeric.")
    if (isTRUE(verbose)) {
        print(table(
            CellType = metadata[[celltype_column]],
            Genotype = metadata[[genotype_column]], useNA = "ifany"
        ))
    }
    finite <- is.finite(metadata[[pseudotime_column]]) & !is.na(metadata[[genotype_column]])
    use <- metadata[finite, , drop = FALSE]
    if (nrow(use) == 0L) stop("No cells have finite pseudotime and genotype.")
    groups <- split(use[[pseudotime_column]], as.character(use[[genotype_column]]))
    do.call(rbind, lapply(names(groups), function(group) {
        values <- groups[[group]]
        data.frame(
            Genotype = group, n_cells = length(values),
            pseudotime_min = min(values), pseudotime_median = stats::median(values),
            pseudotime_max = max(values), row.names = NULL
        )
    }))
}


#' Save a Monocle object while preserving Seurat-associated auxiliary entries
#'
#' @param cds_object A Monocle3 `cell_data_set` to save.
#' @param directory_path Character scalar naming a new output directory.
#' @param verify Logical scalar; whether to reload and compare identifiers,
#'   UMAP coordinates, principal graph, and cell metadata before returning.
#'
#' @return Invisibly returns `directory_path`. The function writes the Monocle
#'   directory and a sibling `_seurat_aux.rds` file containing legacy
#'   `gene_loadings` and `prop_var_expl` entries when present.
#' @export
save_monocle_compatible <- function(cds_object, directory_path, verify = TRUE) {
    if (!is.character(directory_path) || length(directory_path) != 1L ||
        is.na(directory_path) || !nzchar(directory_path)) {
        stop("directory_path must be a non-empty character scalar.")
    }
    auxiliary_file <- paste0(directory_path, "_seurat_aux.rds")
    if (dir.exists(directory_path) || file.exists(auxiliary_file)) {
        stop("Output already exists; use a new location: ", directory_path)
    }
    parent_directory <- dirname(directory_path)
    dir.create(parent_directory, recursive = TRUE, showWarnings = FALSE)
    staging_directory <- tempfile(
        pattern = paste0(".", basename(directory_path), "_staging_"),
        tmpdir = parent_directory
    )
    staging_auxiliary <- paste0(staging_directory, "_seurat_aux.rds")
    on.exit({
        if (dir.exists(staging_directory)) {
            unlink(staging_directory, recursive = TRUE, force = TRUE)
        }
        if (file.exists(staging_auxiliary)) unlink(staging_auxiliary, force = TRUE)
    }, add = TRUE)
    cds_save <- cds_object
    legacy_names <- intersect(
        c("gene_loadings", "prop_var_expl"), names(cds_save@reduce_dim_aux)
    )
    legacy_aux <- as.list(cds_save@reduce_dim_aux[legacy_names])
    for (entry in legacy_names) cds_save@reduce_dim_aux[[entry]] <- NULL

    monocle3::save_monocle_objects(
        cds = cds_save, directory_path = staging_directory,
        archive_control = list(archive_type = "none"),
        comment = basename(directory_path)
    )
    saveRDS(legacy_aux, staging_auxiliary)

    if (isTRUE(verify)) {
        restored <- load_monocle_compatible(staging_directory)
        checks <- c(
            identical(rownames(restored), rownames(cds_object)),
            identical(colnames(restored), colnames(cds_object)),
            isTRUE(all.equal(
                SingleCellExperiment::reducedDim(restored, "UMAP"),
                SingleCellExperiment::reducedDim(cds_object, "UMAP")
            )),
            isTRUE(all.equal(restored@principal_graph, cds_object@principal_graph)),
            isTRUE(all.equal(
                SummarizedExperiment::colData(restored),
                SummarizedExperiment::colData(cds_object)
            )),
            all(vapply(legacy_names, function(entry) {
                isTRUE(all.equal(
                    restored@reduce_dim_aux[[entry]],
                    cds_object@reduce_dim_aux[[entry]]
                ))
            }, logical(1)))
        )
        rm(restored)
        gc(verbose = FALSE)
        if (!all(checks)) stop("Saved Monocle object failed verification.")
    }

    if (!file.rename(staging_auxiliary, auxiliary_file)) {
        stop("Could not move the auxiliary file into its final location.")
    }
    if (!file.rename(staging_directory, directory_path)) {
        file.rename(auxiliary_file, staging_auxiliary)
        stop("Could not move the Monocle directory into its final location.")
    }
    message(if (isTRUE(verify)) "Saved and checked: " else "Saved: ", directory_path)
    invisible(directory_path)
}


#' Load a Monocle object and restore saved auxiliary entries
#'
#' @param directory_path Character scalar naming a directory previously written
#'   by [save_monocle_compatible()].
#'
#' @return The restored Monocle3 `cell_data_set`, with saved legacy
#'   `reduce_dim_aux` entries reattached when the sibling auxiliary file exists.
#' @export
load_monocle_compatible <- function(directory_path) {
    if (!dir.exists(directory_path)) stop("Directory not found: ", directory_path)
    cds_restored <- monocle3::load_monocle_objects(directory_path = directory_path)
    auxiliary_file <- paste0(directory_path, "_seurat_aux.rds")
    if (file.exists(auxiliary_file)) {
        auxiliary_data <- readRDS(auxiliary_file)
        if (!is.list(auxiliary_data)) stop("Auxiliary file must contain a named list.")
        for (entry_name in names(auxiliary_data)) {
            cds_restored@reduce_dim_aux[[entry_name]] <- auxiliary_data[[entry_name]]
        }
    }
    cds_restored
}


#' Test genes for nonlinear association with Monocle pseudotime
#'
#' @param path_cds A Monocle3 `cell_data_set` with raw `counts` and numeric
#'   `Pseudotime` in `colData`.
#' @param path_label Character scalar recorded in messages and result rows.
#' @param sample_column `NULL` or a character scalar naming a sample column to
#'   include as a fixed adjustment term when more than one level is observed.
#' @param spline_df Integer degrees of freedom for the natural-spline basis.
#' @param min_cells_expressed Integer minimum detected-cell count per gene.
#' @param min_pct_expressed Numeric minimum detected-cell fraction in `[0, 1]`.
#' @param fdr_cutoff Numeric Benjamini-Hochberg threshold in `[0, 1]`.
#' @param cores Positive integer number of cores passed to Monocle model fits.
#'
#' @return A list containing the filtered `cds`, complete `results`,
#'   `significant` results, `gene_filter`, full and reduced model tables,
#'   formula strings, and a `settings` provenance list.
#'
#' @details The likelihood-ratio comparison tests whether the natural-spline
#'   pseudotime terms improve a negative-binomial model beyond the optional
#'   sample adjustment. Cells are observations; repeated biological samples
#'   require careful interpretation because a fixed sample term does not by
#'   itself make cells independent biological replicates.
#' @export
run_monocle_Q1 <- function(
    path_cds,
    path_label = "Pseudotime trajectory",
    sample_column = NULL,
    spline_df = 3,
    min_cells_expressed = 20,
    min_pct_expressed = 0.05,
    fdr_cutoff = 0.05,
    cores = 1
) {
    integer_values <- c(
        spline_df = spline_df, min_cells_expressed = min_cells_expressed,
        cores = cores
    )
    if (any(!is.finite(integer_values)) || any(integer_values != as.integer(integer_values)) ||
        any(integer_values <= 0)) stop("spline_df, min_cells_expressed, and cores must be positive integers.")
    if (!is.finite(min_pct_expressed) || min_pct_expressed < 0 || min_pct_expressed > 1 ||
        !is.finite(fdr_cutoff) || fdr_cutoff < 0 || fdr_cutoff > 1) {
        stop("min_pct_expressed and fdr_cutoff must lie between 0 and 1.")
    }

    metadata <- as.data.frame(SummarizedExperiment::colData(path_cds))
    if (!"Pseudotime" %in% colnames(metadata)) {
        stop("Missing Pseudotime column; define rooted pseudotime first.")
    }
    if (!is.numeric(metadata$Pseudotime)) stop("Pseudotime must be numeric.")
    if (!"counts" %in% SummarizedExperiment::assayNames(path_cds)) {
        stop("path_cds must contain a counts assay.")
    }
    keep_cells <- is.finite(metadata$Pseudotime)
    cds_use <- path_cds[, keep_cells]
    if (ncol(cds_use) < 30L) stop("Fewer than 30 cells have finite pseudotime.")
    metadata <- as.data.frame(SummarizedExperiment::colData(cds_use))
    if (length(unique(metadata$Pseudotime)) <= spline_df) {
        stop("Insufficient distinct pseudotime values for spline_df.")
    }

    cds_use <- monocle3::estimate_size_factors(cds_use)
    counts <- SummarizedExperiment::assay(cds_use, "counts")
    n_expressed <- as.numeric(Matrix::rowSums(counts > 0))
    gene_filter <- data.frame(
        id = rownames(cds_use), n_cells_expressed = n_expressed,
        pct_expressed = n_expressed / ncol(cds_use), stringsAsFactors = FALSE
    )
    gene_filter$tested <- gene_filter$n_cells_expressed >= min_cells_expressed &
        gene_filter$pct_expressed >= min_pct_expressed
    tested_genes <- gene_filter$id[gene_filter$tested]
    if (length(tested_genes) == 0L) stop("No genes passed the expression filters.")
    cds_use <- monocle3::detect_genes(cds_use[tested_genes, ], min_expr = 0)
    if (!"gene_short_name" %in% colnames(SummarizedExperiment::rowData(cds_use))) {
        SummarizedExperiment::rowData(cds_use)$gene_short_name <- rownames(cds_use)
    }

    spline_basis <- splines::ns(
        metadata$Pseudotime, df = spline_df, intercept = FALSE
    )
    spline_columns <- paste0("PT_spline_", seq_len(ncol(spline_basis)))
    for (j in seq_along(spline_columns)) {
        SummarizedExperiment::colData(cds_use)[[spline_columns[j]]] <- spline_basis[, j]
    }
    adjustment_terms <- character()
    if (!is.null(sample_column)) {
        if (!is.character(sample_column) || length(sample_column) != 1L ||
            !sample_column %in% colnames(metadata)) {
            stop("sample_column must name a column in colData(path_cds).")
        }
        sample_values <- metadata[[sample_column]]
        if (anyNA(sample_values)) stop("Sample identifiers contain missing values.")
        sample_values <- droplevels(factor(sample_values))
        if (nlevels(sample_values) > 1L) {
            SummarizedExperiment::colData(cds_use)$Sample_ID <- sample_values
            adjustment_terms <- "Sample_ID"
        }
    }
    full_formula <- paste("~", paste(c(adjustment_terms, spline_columns), collapse = " + "))
    reduced_formula <- if (length(adjustment_terms)) "~ Sample_ID" else "~ 1"
    model_metadata <- as.data.frame(SummarizedExperiment::colData(cds_use))
    design <- stats::model.matrix(stats::as.formula(full_formula), data = model_metadata)
    if (qr(design)$rank < ncol(design)) {
        stop("The model is rank deficient; check pseudotime coverage and sample confounding.")
    }
    if (nrow(design) <= ncol(design)) stop("Insufficient cells for the specified model.")

    message(path_label, ": ", ncol(cds_use), " cells; ", nrow(cds_use), " genes")
    message("Full model: ", full_formula)
    message("Reduced model: ", reduced_formula)
    full_models <- monocle3::fit_models(
        cds_use, model_formula_str = full_formula,
        expression_family = "negbinomial", cores = cores, verbose = TRUE
    )
    reduced_models <- monocle3::fit_models(
        cds_use, model_formula_str = reduced_formula,
        expression_family = "negbinomial", cores = cores, verbose = TRUE
    )
    results <- monocle3::compare_models(full_models, reduced_models)
    if (!"id" %in% colnames(results)) {
        if ("gene_id" %in% colnames(results)) {
            results$id <- results$gene_id
        } else stop("No gene identifier column returned by compare_models().")
    }
    if (!"p_value" %in% colnames(results)) {
        stop("compare_models() did not return a p_value column.")
    }
    results$id <- as.character(results$id)
    if (!all(results$id %in% gene_filter$id)) {
        stop("Result gene identifiers do not match input genes.")
    }
    results$path <- path_label
    results$q_value <- stats::p.adjust(results$p_value, method = "BH")
    results$significant <- is.finite(results$q_value) & results$q_value < fdr_cutoff
    results <- merge(
        results, gene_filter[, c("id", "pct_expressed")], by = "id",
        all.x = TRUE, sort = FALSE
    )
    results <- results[order(results$q_value, results$p_value), , drop = FALSE]
    rownames(results) <- NULL
    message("Valid tests: ", sum(is.finite(results$p_value)), " / ", nrow(results))
    message("Significant pseudotime-associated genes: ", sum(results$significant, na.rm = TRUE))

    list(
        cds = cds_use, results = results,
        significant = results[results$significant %in% TRUE, , drop = FALSE],
        gene_filter = gene_filter, full_models = full_models,
        reduced_models = reduced_models, full_formula = full_formula,
        reduced_formula = reduced_formula,
        settings = list(
            path_label = path_label, sample_column = sample_column,
            spline_df = spline_df, min_cells_expressed = min_cells_expressed,
            min_pct_expressed = min_pct_expressed, fdr_cutoff = fdr_cutoff,
            expression_family = "negbinomial",
            spline_attributes = attributes(spline_basis)
        )
    )
}


#' Build a fitted-expression heatmap along Monocle pseudotime
#'
#' @param Q1_result List returned by [run_monocle_Q1()].
#' @param genes Character vector of fitted gene identifiers to display.
#' @param title Character scalar used as the heatmap column title.
#' @param celltype_column Character scalar naming cell type in `colData`.
#' @param celltype_colours Named colour vector covering displayed cell types.
#' @param row_order `NULL` or an ordered character vector of gene identifiers.
#' @param label_genes `NULL` or gene identifiers/symbols to label explicitly.
#' @param highlight_genes Gene identifiers/symbols labelled in red italics.
#' @param z_limit Positive numeric symmetric row-z-score colour limit.
#' @param pseudotime_range `NULL` or a strictly increasing numeric length-two
#'   range shared across comparable heatmaps.
#' @param sample_level `NULL` or the fitted `Sample_ID` level held fixed for
#'   visualization; the most frequent sample is used when omitted.
#' @param gene_fontsize Positive numeric annotation-label font size.
#' @param heatmap_height_cm,heatmap_width_cm Positive numeric heatmap size in
#'   centimetres.
#'
#' @return A list containing the `heatmap`, row-scaled `z_matrix`, unscaled
#'   `predicted_expression`, ordered `cell_metadata`, `gene_order`, displayed
#'   `gene_symbols`, `failed_predictions`, `constant_genes`, and the
#'   `reference_sample` used for adjusted prediction.
#'
#' @details Predictions are visualization summaries from the fitted full
#'   models, ordered by observed pseudotime. They are not independent tests or
#'   substitutes for the likelihood-ratio results in `Q1_result$results`.
#' @export
make_Q1_pseudotime_heatmap <- function(
    Q1_result,
    genes,
    title,
    celltype_column = "RNA_Anno_AAC",
    celltype_colours = MONOCLE_HEATMAP_CELLTYPE_COLORS,
    row_order = NULL,
    label_genes = NULL,
    highlight_genes = c("Cd44", "Itgb1", "Itga9", "Sdc1", "Itgav", "Plaur", "Itga3"),
    z_limit = 2,
    pseudotime_range = NULL,
    sample_level = NULL,
    gene_fontsize = 10,
    heatmap_height_cm = 9,
    heatmap_width_cm = 11
) {
    required_elements <- c("cds", "full_models")
    if (!is.list(Q1_result) || !all(required_elements %in% names(Q1_result))) {
        stop("Q1_result must contain cds and full_models from run_monocle_Q1().")
    }
    positive_values <- c(z_limit, gene_fontsize, heatmap_height_cm, heatmap_width_cm)
    if (any(!is.finite(positive_values)) || any(positive_values <= 0)) {
        stop("z_limit, font size, and heatmap dimensions must be positive.")
    }
    genes <- unique(as.character(genes))
    genes <- genes[!is.na(genes) & nzchar(genes)]
    if (length(genes) == 0L) stop("genes must contain at least one identifier.")

    cds_use <- Q1_result$cds
    metadata <- as.data.frame(SummarizedExperiment::colData(cds_use))
    required_columns <- c("Pseudotime", celltype_column)
    if (!all(required_columns %in% colnames(metadata))) {
        stop("Missing Pseudotime or cell-type metadata.")
    }
    metadata <- metadata[colnames(cds_use), , drop = FALSE]
    metadata <- metadata[order(metadata$Pseudotime, rownames(metadata)), , drop = FALSE]
    if (any(!is.finite(metadata$Pseudotime))) stop("Pseudotime contains non-finite values.")
    cell_labels <- as.character(metadata[[celltype_column]])
    if (anyNA(cell_labels)) stop("Cell-type annotations contain missing values.")
    unknown_labels <- setdiff(unique(cell_labels), names(celltype_colours))
    if (length(unknown_labels)) {
        stop("Missing colors for: ", paste(unknown_labels, collapse = ", "))
    }

    models <- Q1_result$full_models
    if (!"model" %in% colnames(models)) stop("Q1_result does not contain fitted models.")
    if ("gene_id" %in% colnames(models)) {
        model_ids <- as.character(models$gene_id)
    } else if ("id" %in% colnames(models)) {
        model_ids <- as.character(models$id)
    } else stop("No id or gene_id column in full_models.")
    missing_genes <- setdiff(genes, model_ids)
    if (length(missing_genes)) message("Genes without models: ", paste(missing_genes, collapse = ", "))
    genes <- genes[genes %in% model_ids]
    if (length(genes) == 0L) stop("None of the requested genes has a fitted model.")

    prediction_metadata <- metadata
    prediction_metadata$Size_Factor <- 1
    reference_sample <- NULL
    if ("Sample_ID" %in% colnames(prediction_metadata)) {
        sample_levels <- levels(factor(metadata$Sample_ID))
        if (is.null(sample_level)) {
            sample_level <- names(sort(table(metadata$Sample_ID), decreasing = TRUE))[1L]
        }
        if (!sample_level %in% sample_levels) stop("sample_level is absent from the fitted dataset.")
        prediction_metadata$Sample_ID <- factor(
            rep(sample_level, nrow(prediction_metadata)), levels = sample_levels
        )
        reference_sample <- sample_level
        message("Predictions hold Sample_ID fixed at: ", sample_level)
    }

    predicted_expression <- matrix(
        NA_real_, nrow = length(genes), ncol = nrow(metadata),
        dimnames = list(genes, rownames(metadata))
    )
    prediction_errors <- rep(NA_character_, length(genes))
    for (i in seq_along(genes)) {
        gene_model <- models$model[[match(genes[i], model_ids)]]
        predicted_expression[i, ] <- tryCatch({
            values <- as.numeric(stats::predict(
                gene_model, newdata = prediction_metadata, type = "response"
            ))
            if (length(values) != nrow(metadata) || any(!is.finite(values)) || any(values < 0)) {
                stop("Invalid predicted expression values.")
            }
            values
        }, error = function(e) {
            prediction_errors[i] <<- conditionMessage(e)
            rep(NA_real_, nrow(metadata))
        })
    }
    failed <- !is.na(prediction_errors)
    failed_predictions <- data.frame(
        id = genes[failed], error = prediction_errors[failed], stringsAsFactors = FALSE
    )
    if (any(failed)) message("Dropping ", sum(failed), " genes with failed predictions.")
    predicted_expression <- predicted_expression[!failed, , drop = FALSE]
    if (nrow(predicted_expression) == 0L) stop("All predictions failed.")

    log_expression <- log1p(predicted_expression)
    row_sd <- apply(log_expression, 1L, stats::sd)
    variable_rows <- is.finite(row_sd) & row_sd > 1e-8
    constant_genes <- rownames(log_expression)[!variable_rows]
    log_expression <- log_expression[variable_rows, , drop = FALSE]
    predicted_expression <- predicted_expression[variable_rows, , drop = FALSE]
    if (nrow(log_expression) == 0L) stop("No variable fitted profiles remain.")
    z_matrix <- sweep(log_expression, 1L, rowMeans(log_expression), "-")
    z_matrix <- sweep(z_matrix, 1L, row_sd[variable_rows], "/")

    if (is.null(row_order)) {
        peak_positions <- max.col(z_matrix, ties.method = "first")
        gene_order <- rownames(z_matrix)[order(peak_positions, rownames(z_matrix))]
    } else {
        gene_order <- as.character(row_order)
        if (anyDuplicated(gene_order)) stop("row_order contains duplicated gene IDs.")
        unavailable <- setdiff(gene_order, rownames(z_matrix))
        if (length(unavailable)) message("Unavailable row-order genes: ", paste(unavailable, collapse = ", "))
        gene_order <- gene_order[gene_order %in% rownames(z_matrix)]
    }
    if (length(gene_order) == 0L) stop("No genes remain in the requested row order.")
    z_matrix <- z_matrix[gene_order, , drop = FALSE]
    predicted_expression <- predicted_expression[gene_order, , drop = FALSE]

    feature_metadata <- as.data.frame(SummarizedExperiment::rowData(cds_use))
    gene_symbols <- gene_order
    if ("gene_short_name" %in% colnames(feature_metadata)) {
        symbols <- as.character(feature_metadata[gene_order, "gene_short_name"])
        valid <- !is.na(symbols) & nzchar(symbols)
        gene_symbols[valid] <- symbols[valid]
    }
    if (is.null(pseudotime_range)) pseudotime_range <- range(metadata$Pseudotime)
    if (length(pseudotime_range) != 2L || any(!is.finite(pseudotime_range)) ||
        diff(pseudotime_range) <= 0) stop("Provide a valid increasing pseudotime_range.")

    expression_colors <- circlize::colorRamp2(
        seq(-z_limit, z_limit, length.out = 5L), viridisLite::viridis(5L)
    )
    pseudotime_colors <- circlize::colorRamp2(
        seq(pseudotime_range[1L], pseudotime_range[2L], length.out = 3L),
        c("#DCEAF0", "#9994BE", "#762A83")
    )
    top_annotation <- ComplexHeatmap::HeatmapAnnotation(
        CellType = cell_labels, Pseudotime = metadata$Pseudotime,
        col = list(CellType = celltype_colours, Pseudotime = pseudotime_colors),
        simple_anno_size = grid::unit(2.5, "mm"), gap = grid::unit(1, "mm"),
        border = FALSE, annotation_name_gp = grid::gpar(fontsize = 10)
    )
    if (is.null(label_genes)) {
        positions <- unique(round(seq(1, length(gene_order), length.out = min(15L, length(gene_order)))))
        label_genes <- unique(c(gene_symbols[positions], highlight_genes))
    }
    label_positions <- which(gene_symbols %in% label_genes | gene_order %in% label_genes)
    right_annotation <- NULL
    if (length(label_positions)) {
        highlighted <- gene_symbols[label_positions] %in% highlight_genes |
            gene_order[label_positions] %in% highlight_genes
        label_colors <- ifelse(highlighted, "#D73027", "black")
        right_annotation <- ComplexHeatmap::rowAnnotation(
            Genes = ComplexHeatmap::anno_mark(
                at = label_positions, labels = gene_symbols[label_positions], side = "right",
                labels_gp = grid::gpar(fontsize = gene_fontsize, fontface = "italic", col = label_colors),
                link_gp = grid::gpar(col = "#999999", lwd = 0.5)
            ), show_annotation_name = FALSE
        )
    }
    heatmap <- ComplexHeatmap::Heatmap(
        z_matrix, name = "Expression", col = expression_colors,
        top_annotation = top_annotation, right_annotation = right_annotation,
        cluster_rows = FALSE, cluster_columns = FALSE,
        show_row_names = FALSE, show_column_names = FALSE,
        rect_gp = grid::gpar(col = NA), border = FALSE,
        column_title = title,
        column_title_gp = grid::gpar(fontsize = 12, fontface = "bold"),
        heatmap_legend_param = list(title = "Row z-score", at = c(-z_limit, 0, z_limit)),
        height = grid::unit(heatmap_height_cm, "cm"),
        width = grid::unit(heatmap_width_cm, "cm"),
        use_raster = TRUE, raster_quality = 2
    )
    list(
        heatmap = heatmap, z_matrix = z_matrix,
        predicted_expression = predicted_expression, cell_metadata = metadata,
        gene_order = gene_order, gene_symbols = gene_symbols,
        failed_predictions = failed_predictions, constant_genes = constant_genes,
        reference_sample = reference_sample
    )
}


# =============================================================================
# Data loading and import
# =============================================================================


#' Import a featureCounts project with metadata and assignment QC
#'
#' Read a featureCounts gene-level count table, reconcile its sample columns
#' with study metadata, optionally merge external gene annotations and the
#' featureCounts summary file, and optionally construct an
#' [edgeR::DGEList()] object. Sample order is validated explicitly across the
#' returned count matrix, metadata, and QC table.
#'
#' Although this utility is stored in the shared R pipeline, featureCounts
#' gene-level matrices are normally used for bulk or pseudobulk RNA-seq rather
#' than cell-level single-cell matrices.
#'
#' @param fcounts_file Character scalar. Path to a tab-delimited featureCounts
#'   count file containing a `Geneid` column, standard featureCounts annotation
#'   columns, and one count column per sample.
#' @param summary_file `NULL` or a character scalar. Optional path to the
#'   featureCounts `.summary` file. When supplied, assignment metrics and all
#'   featureCounts status categories are parsed and aligned to the retained
#'   samples.
#' @param gene_feature_file `NULL` or a character scalar. Optional path to a
#'   whitespace-delimited, headerless gene-annotation file. The first three
#'   columns must be gene ID, gene type, and gene name; optional columns four
#'   through six are chromosome, start, and end. Further columns are retained
#'   as `annotation_extra_*`.
#' @param metadata A data frame or a character scalar giving a metadata file.
#'   CSV, tab-delimited text, and Excel (`.xlsx` or `.xls`) files are supported.
#'   Excel input requires the `readxl` package.
#' @param sample_col Character scalar. Name of the metadata column containing
#'   sample identifiers after featureCounts sample names have been cleaned.
#' @param strip_ensembl_version Logical scalar. If `TRUE`, remove a terminal
#'   numeric Ensembl version suffix such as `.5` from count-table and external
#'   annotation gene IDs.
#' @param sample_name_fun `NULL` or a function accepting and returning a
#'   character vector. It is applied to count-table and summary-file sample
#'   names. The default removes directory paths, STAR
#'   `_Aligned.sortedByCoord.out.bam` suffixes, and `.bam`, `.sam`, or `.cram`
#'   extensions.
#' @param strict Logical scalar. If `TRUE`, stop unless count-table and metadata
#'   sample sets match exactly. If `FALSE`, retain their intersection in count
#'   matrix order and report unmatched samples.
#' @param make_dge Logical scalar. Whether to construct an [edgeR::DGEList()]
#'   in the returned `dge` element. If edgeR is unavailable, a warning is
#'   issued and `dge` remains `NULL`.
#' @param add_all_fc_qc_to_metadata Logical scalar. When summary data are
#'   available, whether every `Unassigned_*` featureCounts status column should
#'   also be copied into the aligned metadata.
#' @param verbose Logical scalar. Whether to print progress, matching
#'   diagnostics, and an import summary.
#'
#' @return An object of class `featurecounts_project`, implemented as a named
#'   list with the following elements:
#'   \describe{
#'     \item{counts}{Numeric gene-by-sample count matrix.}
#'     \item{metadata}{Metadata aligned exactly to the count-matrix columns,
#'       with summary QC columns added when available.}
#'     \item{genes}{Gene annotation aligned exactly to the count-matrix rows.}
#'     \item{qc}{Per-sample featureCounts assignment QC table, or `NULL` when a
#'       usable summary was not supplied.}
#'     \item{featurecounts_summary}{Imported featureCounts summary data frame,
#'       or `NULL`.}
#'     \item{dge}{Optional [edgeR::DGEList()] object, or `NULL`.}
#'     \item{original_sample_names}{Original featureCounts sample column names
#'       for retained samples, aligned to `sample_names`.}
#'     \item{sample_names}{Cleaned sample names retained in the final object.}
#'   }
#'
#' @details
#' The function checks for duplicate gene IDs after optional Ensembl-version
#' removal, duplicate or empty cleaned sample names, missing or negative count
#' values, and ordering inconsistencies. Fractional counts are retained but
#' trigger a warning because they may indicate fractional featureCounts
#' assignment. Existing metadata columns with generated QC names may be
#' replaced.
#'
#' This function imports and validates counts but does not perform library-size
#' filtering, normalization, exploratory QC plots, design construction, or
#' differential-expression testing. Those decisions should reflect the study
#' design, biological replicates, strandedness, reference annotation, and
#' featureCounts configuration.
#'
#' @examples
#' \dontrun{
#' project <- read_featurecounts_project(
#'   fcounts_file = "counts/featureCounts.txt",
#'   summary_file = "counts/featureCounts.txt.summary",
#'   metadata = "metadata/samples.csv",
#'   gene_feature_file = "reference/gene_features.txt",
#'   sample_col = "SampleName"
#' )
#'
#' project$counts[, 1:3]
#' project$qc
#' }
#'
#' @export
read_featurecounts_project <- function(
    fcounts_file,
    summary_file = NULL,
    gene_feature_file = NULL,
    metadata,
    sample_col = "SampleName",
    strip_ensembl_version = TRUE,
    sample_name_fun = NULL,
    strict = TRUE,
    make_dge = TRUE,
    add_all_fc_qc_to_metadata = TRUE,
    verbose = TRUE
) {
    # -------------------------------------------------------------------------
    # Validate scalar arguments and input paths
    # -------------------------------------------------------------------------
    logical_arguments <- list(
        strip_ensembl_version = strip_ensembl_version,
        strict = strict,
        make_dge = make_dge,
        add_all_fc_qc_to_metadata = add_all_fc_qc_to_metadata,
        verbose = verbose
    )

    invalid_logical <- vapply(
        logical_arguments,
        function(x) length(x) != 1L || is.na(x) || !is.logical(x),
        logical(1)
    )
    if (any(invalid_logical)) {
        stop(
            "The following arguments must be non-missing logical scalars: ",
            paste(names(logical_arguments)[invalid_logical], collapse = ", ")
        )
    }

    if (!is.character(sample_col) ||
        length(sample_col) != 1L ||
        is.na(sample_col) ||
        sample_col == "") {
        stop("sample_col must be a non-empty character scalar.")
    }

    validate_input_file <- function(path, argument_name) {
        if (!is.character(path) ||
            length(path) != 1L ||
            is.na(path) ||
            path == "") {
            stop(argument_name, " must be a non-empty file path.")
        }
        if (!file.exists(path)) {
            stop(argument_name, " does not exist: ", path)
        }
        if (dir.exists(path)) {
            stop(argument_name, " must refer to a file, not a directory: ", path)
        }
        invisible(path)
    }

    validate_input_file(fcounts_file, "fcounts_file")
    if (!is.null(summary_file)) {
        validate_input_file(summary_file, "summary_file")
    }
    if (!is.null(gene_feature_file)) {
        validate_input_file(gene_feature_file, "gene_feature_file")
    }

    # -------------------------------------------------------------------------
    # Local helpers
    # -------------------------------------------------------------------------
    default_sample_name_fun <- function(x) {
        x <- basename(x)
        x <- sub(
            "_Aligned\\.sortedByCoord\\.out\\.bam$",
            "",
            x,
            ignore.case = TRUE
        )
        x <- sub(
            "\\.Aligned\\.sortedByCoord\\.out\\.bam$",
            "",
            x,
            ignore.case = TRUE
        )
        sub("\\.(bam|sam|cram)$", "", x, ignore.case = TRUE)
    }

    if (is.null(sample_name_fun)) {
        sample_name_fun <- default_sample_name_fun
    }
    if (!is.function(sample_name_fun)) {
        stop("sample_name_fun must be NULL or a function.")
    }

    clean_gene_id <- function(x) {
        x <- as.character(x)
        if (strip_ensembl_version) {
            x <- sub("\\.[0-9]+$", "", x)
        }
        x
    }

    clean_sample_names <- function(x, source_name) {
        cleaned <- sample_name_fun(x)
        if (length(cleaned) != length(x)) {
            stop("sample_name_fun changed the number of ", source_name, " names.")
        }
        cleaned <- as.character(cleaned)
        if (anyNA(cleaned) || any(cleaned == "")) {
            stop("Cleaning produced empty or NA ", source_name, " sample names.")
        }
        if (anyDuplicated(cleaned)) {
            duplicates <- unique(cleaned[duplicated(cleaned)])
            stop(
                "Cleaning created duplicate ", source_name, " sample names:\n",
                paste(duplicates, collapse = "\n")
            )
        }
        cleaned
    }

    read_metadata <- function(x) {
        if (is.data.frame(x)) {
            return(as.data.frame(
                x,
                stringsAsFactors = FALSE,
                check.names = FALSE
            ))
        }

        validate_input_file(x, "metadata")
        extension <- tolower(tools::file_ext(x))
        if (extension == "csv") {
            return(read.csv(
                x,
                stringsAsFactors = FALSE,
                check.names = FALSE
            ))
        }
        if (extension %in% c("xlsx", "xls")) {
            if (!requireNamespace("readxl", quietly = TRUE)) {
                stop(
                    "Package 'readxl' is required for Excel metadata.\n",
                    "Install with: install.packages('readxl')"
                )
            }
            return(as.data.frame(
                readxl::read_excel(x),
                stringsAsFactors = FALSE,
                check.names = FALSE
            ))
        }
        read.delim(
            x,
            header = TRUE,
            sep = "\t",
            stringsAsFactors = FALSE,
            check.names = FALSE
        )
    }

    # -------------------------------------------------------------------------
    # Read featureCounts output and construct the count matrix
    # -------------------------------------------------------------------------
    if (verbose) {
        message("1. Reading featureCounts count file...")
    }
    featurecounts <- read.delim(
        fcounts_file,
        header = TRUE,
        sep = "\t",
        comment.char = "#",
        check.names = FALSE,
        stringsAsFactors = FALSE
    )

    if (!"Geneid" %in% colnames(featurecounts)) {
        stop("'Geneid' column was not found in:\n", fcounts_file)
    }

    standard_columns <- c("Geneid", "Chr", "Start", "End", "Strand", "Length")
    annotation_columns <- intersect(standard_columns, colnames(featurecounts))
    count_columns <- setdiff(colnames(featurecounts), annotation_columns)
    if (length(count_columns) == 0L) {
        stop("No sample count columns were found.")
    }

    gene_ids <- clean_gene_id(featurecounts$Geneid)
    if (anyNA(gene_ids) || any(gene_ids == "")) {
        stop("Empty or NA gene IDs were found after cleaning.")
    }
    if (anyDuplicated(gene_ids)) {
        duplicates <- unique(gene_ids[duplicated(gene_ids)])
        stop(
            "Duplicated gene IDs after cleaning. Examples:\n",
            paste(head(duplicates, 10L), collapse = "\n")
        )
    }

    counts <- as.matrix(featurecounts[, count_columns, drop = FALSE])
    suppressWarnings(storage.mode(counts) <- "numeric")
    rownames(counts) <- gene_ids
    if (anyNA(counts)) {
        stop(
            "NA values were detected after converting sample columns to numeric ",
            "counts. Check for non-count columns or malformed values."
        )
    }
    if (any(counts < 0)) {
        stop("Negative values were detected in the count matrix.")
    }

    original_sample_names <- colnames(counts)
    cleaned_sample_names <- clean_sample_names(
        original_sample_names,
        "featureCounts"
    )
    original_names_by_cleaned <- stats::setNames(
        original_sample_names,
        cleaned_sample_names
    )
    colnames(counts) <- cleaned_sample_names

    # -------------------------------------------------------------------------
    # Read metadata and align shared samples in count-matrix order
    # -------------------------------------------------------------------------
    if (verbose) {
        message("2. Reading metadata...")
    }
    metadata_table <- read_metadata(metadata)
    if (!sample_col %in% colnames(metadata_table)) {
        stop("Metadata does not contain column: ", sample_col)
    }

    metadata_table[[sample_col]] <- as.character(metadata_table[[sample_col]])
    if (anyNA(metadata_table[[sample_col]]) ||
        any(metadata_table[[sample_col]] == "")) {
        stop("Metadata contains empty or NA sample identifiers.")
    }
    if (anyDuplicated(metadata_table[[sample_col]])) {
        duplicates <- unique(
            metadata_table[[sample_col]][duplicated(metadata_table[[sample_col]])]
        )
        stop(
            "Duplicated sample names were found in metadata:\n",
            paste(duplicates, collapse = "\n")
        )
    }

    counts_not_metadata <- setdiff(
        colnames(counts),
        metadata_table[[sample_col]]
    )
    metadata_not_counts <- setdiff(
        metadata_table[[sample_col]],
        colnames(counts)
    )
    if (verbose && length(counts_not_metadata) > 0L) {
        message(
            "\nSamples in featureCounts but not metadata:\n",
            paste(counts_not_metadata, collapse = "\n")
        )
    }
    if (verbose && length(metadata_not_counts) > 0L) {
        message(
            "\nSamples in metadata but not featureCounts:\n",
            paste(metadata_not_counts, collapse = "\n")
        )
    }
    if (strict &&
        (length(counts_not_metadata) > 0L || length(metadata_not_counts) > 0L)) {
        stop(
            "\nfeatureCounts and metadata sample names do not match.\n",
            "Use strict = FALSE to retain only samples present in both."
        )
    }

    common_samples <- colnames(counts)[
        colnames(counts) %in% metadata_table[[sample_col]]
    ]
    if (length(common_samples) == 0L) {
        stop("No matching samples between featureCounts and metadata.")
    }
    counts <- counts[, common_samples, drop = FALSE]
    retained_original_sample_names <- unname(
        original_names_by_cleaned[colnames(counts)]
    )
    metadata_table <- metadata_table[
        match(colnames(counts), metadata_table[[sample_col]]),
        ,
        drop = FALSE
    ]
    rownames(metadata_table) <- metadata_table[[sample_col]]

    # -------------------------------------------------------------------------
    # Build featureCounts and optional external gene annotation
    # -------------------------------------------------------------------------
    if (verbose) {
        message("3. Building gene annotation...")
    }
    genes <- data.frame(
        gene_id = gene_ids,
        stringsAsFactors = FALSE,
        check.names = FALSE
    )
    extra_annotation <- setdiff(annotation_columns, "Geneid")
    for (column in extra_annotation) {
        genes[[paste0("featureCounts_", column)]] <- featurecounts[[column]]
    }

    if (!is.null(gene_feature_file)) {
        if (verbose) {
            message("4. Reading external gene annotation...")
        }
        gene_features <- read.table(
            gene_feature_file,
            header = FALSE,
            sep = "",
            quote = "\"",
            comment.char = "",
            fill = TRUE,
            stringsAsFactors = FALSE,
            check.names = FALSE
        )
        if (ncol(gene_features) < 3L) {
            stop(
                "Gene feature file must contain at least gene_id, gene_type, ",
                "and gene_name."
            )
        }

        standard_names <- c("gene_id", "gene_type", "gene_name", "chr", "start", "end")
        named_columns <- min(ncol(gene_features), length(standard_names))
        colnames(gene_features)[seq_len(named_columns)] <-
            standard_names[seq_len(named_columns)]
        if (ncol(gene_features) > length(standard_names)) {
            extra_count <- ncol(gene_features) - length(standard_names)
            colnames(gene_features)[
                (length(standard_names) + 1L):ncol(gene_features)
            ] <- paste0("annotation_extra_", seq_len(extra_count))
        }

        gene_features$gene_id <- clean_gene_id(gene_features$gene_id)
        if (anyDuplicated(gene_features$gene_id)) {
            warning(
                "Duplicated gene IDs found in external annotation; ",
                "keeping the first occurrence."
            )
            gene_features <- gene_features[
                !duplicated(gene_features$gene_id),
                ,
                drop = FALSE
            ]
        }

        annotation_match <- match(genes$gene_id, gene_features$gene_id)
        annotation_fields <- setdiff(colnames(gene_features), "gene_id")
        for (column in annotation_fields) {
            genes[[column]] <- gene_features[[column]][annotation_match]
        }
    }
    rownames(genes) <- genes$gene_id

    # -------------------------------------------------------------------------
    # Import the optional featureCounts summary and construct sample QC
    # -------------------------------------------------------------------------
    featurecounts_summary <- NULL
    qc <- NULL
    if (!is.null(summary_file)) {
        if (verbose) {
            message("5. Reading featureCounts summary...")
        }
        featurecounts_summary <- read.delim(
            summary_file,
            header = TRUE,
            sep = "\t",
            check.names = FALSE,
            stringsAsFactors = FALSE
        )
        if (ncol(featurecounts_summary) < 2L) {
            stop("featureCounts summary must contain status and sample columns.")
        }
        colnames(featurecounts_summary)[1L] <- "Status"
        if (anyDuplicated(featurecounts_summary$Status)) {
            stop("Duplicated status rows were found in the featureCounts summary.")
        }

        colnames(featurecounts_summary)[-1L] <- clean_sample_names(
            colnames(featurecounts_summary)[-1L],
            "featureCounts summary"
        )
        summary_matrix <- as.matrix(
            featurecounts_summary[, -1L, drop = FALSE]
        )
        suppressWarnings(storage.mode(summary_matrix) <- "numeric")
        rownames(summary_matrix) <- featurecounts_summary$Status
        if (anyNA(summary_matrix)) {
            stop("Non-numeric or missing values were found in the summary counts.")
        }

        missing_summary <- setdiff(colnames(counts), colnames(summary_matrix))
        if (length(missing_summary) > 0L) {
            stop(
                "Samples in counts but missing from featureCounts summary:\n",
                paste(missing_summary, collapse = "\n")
            )
        }
        summary_matrix <- summary_matrix[, colnames(counts), drop = FALSE]

        if (!"Assigned" %in% rownames(summary_matrix)) {
            warning("'Assigned' was not found in the featureCounts summary.")
        } else {
            assigned_reads <- summary_matrix["Assigned", , drop = TRUE]
            total_input_reads <- colSums(summary_matrix, na.rm = TRUE)
            assignment_percent <- assigned_reads / total_input_reads * 100
            qc <- data.frame(
                SampleName = colnames(counts),
                Total_input_reads = as.numeric(
                    total_input_reads[colnames(counts)]
                ),
                Assigned_reads = as.numeric(assigned_reads[colnames(counts)]),
                Assignment_percent = as.numeric(
                    assignment_percent[colnames(counts)]
                ),
                Count_matrix_total = as.numeric(colSums(counts)),
                stringsAsFactors = FALSE,
                check.names = FALSE
            )
            rownames(qc) <- qc$SampleName

            status_categories <- setdiff(rownames(summary_matrix), "Assigned")
            for (status in status_categories) {
                qc[[status]] <- as.numeric(
                    summary_matrix[status, rownames(qc)]
                )
            }
            qc <- qc[colnames(counts), , drop = FALSE]

            core_qc_columns <- c(
                "Total_input_reads",
                "Assigned_reads",
                "Assignment_percent",
                "Count_matrix_total"
            )
            for (column in core_qc_columns) {
                metadata_table[[column]] <- qc[rownames(metadata_table), column]
            }
            if (add_all_fc_qc_to_metadata) {
                unassigned_columns <- grep(
                    "^Unassigned_",
                    colnames(qc),
                    value = TRUE
                )
                for (column in unassigned_columns) {
                    metadata_table[[column]] <- qc[
                        rownames(metadata_table),
                        column
                    ]
                }
            }
        }
    }

    # -------------------------------------------------------------------------
    # Validate final ordering and count characteristics
    # -------------------------------------------------------------------------
    if (verbose) {
        message("6. Validating object ordering...")
    }
    if (!identical(colnames(counts), rownames(metadata_table))) {
        stop("Internal error: counts and metadata are not in the same order.")
    }
    if (!is.null(qc) && !identical(colnames(counts), rownames(qc))) {
        stop("Internal error: counts and QC are not in the same order.")
    }
    if (!identical(rownames(counts), rownames(genes))) {
        stop("Internal error: counts and gene annotation are not in the same order.")
    }

    integer_like <- all(abs(counts - round(counts)) < 1e-8)
    if (!integer_like) {
        warning(
            "Count matrix contains non-integer values; check whether ",
            "featureCounts used fractional counting."
        )
    }

    # -------------------------------------------------------------------------
    # Optionally construct an edgeR object and return all aligned components
    # -------------------------------------------------------------------------
    dge <- NULL
    if (make_dge) {
        if (!requireNamespace("edgeR", quietly = TRUE)) {
            warning("Package 'edgeR' is not installed; skipping DGEList creation.")
        } else {
            dge <- edgeR::DGEList(
                counts = counts,
                samples = metadata_table,
                genes = genes
            )
        }
    }

    result <- list(
        counts = counts,
        metadata = metadata_table,
        genes = genes,
        qc = qc,
        featurecounts_summary = featurecounts_summary,
        dge = dge,
        original_sample_names = retained_original_sample_names,
        sample_names = colnames(counts)
    )
    class(result) <- c("featurecounts_project", "list")

    if (verbose) {
        message("")
        message("==============================================")
        message(" featureCounts import complete")
        message("==============================================")
        message("Genes:                   ", format(nrow(counts), big.mark = ","))
        message("Samples:                 ", ncol(counts))
        message("Integer count matrix:    ", integer_like)
        message(
            "Counts <-> metadata:     ",
            identical(colnames(counts), rownames(metadata_table))
        )
        message(
            "Counts <-> genes:        ",
            identical(rownames(counts), rownames(genes))
        )
        if (!is.null(qc)) {
            message(
                "Counts <-> QC:           ",
                identical(colnames(counts), rownames(qc))
            )
            message(
                "Mean assignment rate:    ",
                round(mean(metadata_table$Assignment_percent, na.rm = TRUE), 1L),
                "%"
            )
            message(
                "Min assignment rate:     ",
                round(min(metadata_table$Assignment_percent, na.rm = TRUE), 1L),
                "%"
            )
            message(
                "Max assignment rate:     ",
                round(max(metadata_table$Assignment_percent, na.rm = TRUE), 1L),
                "%"
            )
        }
        if (!is.null(gene_feature_file) && "gene_name" %in% colnames(genes)) {
            message(
                "Annotated gene symbols:  ",
                sum(!is.na(genes$gene_name) & genes$gene_name != ""),
                " / ",
                nrow(genes)
            )
        }
        message("==============================================")
        message("")
    }

    result
}

# =============================================================================
# Quality control and filtering
# =============================================================================


#' Check the internal consistency of a featureCounts project
#'
#' Audit the count matrix, metadata, gene annotation, and optional QC table
#' returned by [read_featurecounts_project()]. The function checks ordering,
#' identifier uniqueness, missing and non-finite values, negative counts, and
#' whether count values are integer-like. Assignment-rate summary statistics
#' are included when the metadata contains `Assignment_percent`.
#'
#' @param dat A `featurecounts_project` object, or a list with `counts`,
#'   `metadata`, and `genes` elements and an optional `qc` element. `counts`
#'   must be a numeric matrix with gene row names and sample column names;
#'   metadata and gene annotation must have row names.
#' @param tolerance Non-negative numeric scalar. Maximum absolute difference
#'   between a count and its rounded value for that count to be considered
#'   integer-like. The default allows negligible floating-point error.
#' @param verbose Logical scalar. Whether to print the formatted audit and
#'   assignment-rate summary. The structured result is returned regardless.
#'
#' @return Invisibly returns a named list with these elements:
#'   \describe{
#'     \item{valid}{Logical scalar indicating whether all structural and value
#'       checks pass. Integer-likeness is reported separately and does not make
#'       fractional featureCounts output structurally invalid.}
#'     \item{all_checks_pass}{Logical scalar indicating whether every
#'       applicable check, including integer-likeness, passes.}
#'     \item{checks}{Named logical vector of positive checks. The QC-order
#'       element is `NA` when `dat$qc` is `NULL`.}
#'     \item{assignment_summary}{The result of [summary()] for
#'       `metadata$Assignment_percent`, or `NULL` when that column is absent.}
#'   }
#'
#' @details
#' The audit is read-only and does not modify `dat`. A `FALSE` result identifies
#' a consistency issue but does not repair it. Fractional counts can be valid
#' when featureCounts was deliberately run with fractional assignment, so the
#' `valid` result excludes the integer-likeness check while
#' `all_checks_pass` includes it.
#'
#' @examples
#' \dontrun{
#' project <- read_featurecounts_project(
#'   fcounts_file = "counts/featureCounts.txt",
#'   metadata = "metadata/samples.csv"
#' )
#'
#' audit <- check_featurecounts_project(project)
#' audit$valid
#' audit$checks
#' }
#'
#' @export
check_featurecounts_project <- function(
    dat,
    tolerance = 1e-8,
    verbose = TRUE
) {
    # -------------------------------------------------------------------------
    # Validate the supplied project structure
    # -------------------------------------------------------------------------
    if (!is.list(dat)) {
        stop("dat must be a featurecounts_project object or compatible list.")
    }

    required_elements <- c("counts", "metadata", "genes")
    missing_elements <- setdiff(required_elements, names(dat))
    if (length(missing_elements) > 0L) {
        stop(
            "dat is missing required elements: ",
            paste(missing_elements, collapse = ", ")
        )
    }

    if (!is.matrix(dat$counts) || !is.numeric(dat$counts)) {
        stop("dat$counts must be a numeric matrix.")
    }
    if (is.null(rownames(dat$counts)) || is.null(colnames(dat$counts))) {
        stop("dat$counts must have gene row names and sample column names.")
    }
    if (!is.data.frame(dat$metadata) || is.null(rownames(dat$metadata))) {
        stop("dat$metadata must be a data frame with sample row names.")
    }
    if (!is.data.frame(dat$genes) || is.null(rownames(dat$genes))) {
        stop("dat$genes must be a data frame with gene row names.")
    }
    if (!is.null(dat$qc) &&
        (!is.data.frame(dat$qc) || is.null(rownames(dat$qc)))) {
        stop("dat$qc must be NULL or a data frame with sample row names.")
    }
    if (!is.numeric(tolerance) ||
        length(tolerance) != 1L ||
        is.na(tolerance) ||
        !is.finite(tolerance) ||
        tolerance < 0) {
        stop("tolerance must be a finite, non-negative numeric scalar.")
    }
    if (!is.logical(verbose) || length(verbose) != 1L || is.na(verbose)) {
        stop("verbose must be a non-missing logical scalar.")
    }

    # -------------------------------------------------------------------------
    # Calculate positive consistency checks
    # -------------------------------------------------------------------------
    counts_metadata_order <- identical(
        colnames(dat$counts),
        rownames(dat$metadata)
    )
    counts_qc_order <- if (is.null(dat$qc)) {
        NA
    } else {
        identical(colnames(dat$counts), rownames(dat$qc))
    }
    counts_genes_order <- identical(
        rownames(dat$counts),
        rownames(dat$genes)
    )
    sample_names_unique <- anyDuplicated(colnames(dat$counts)) == 0L
    gene_ids_unique <- anyDuplicated(rownames(dat$counts)) == 0L
    counts_complete <- !anyNA(dat$counts)
    counts_finite <- all(is.finite(dat$counts))
    counts_nonnegative <- if (counts_complete && counts_finite) {
        !any(dat$counts < 0)
    } else {
        NA
    }
    integer_like_counts <- if (counts_complete && counts_finite) {
        all(abs(dat$counts - round(dat$counts)) <= tolerance)
    } else {
        NA
    }

    checks <- c(
        counts_metadata_order = counts_metadata_order,
        counts_qc_order = counts_qc_order,
        counts_genes_order = counts_genes_order,
        sample_names_unique = sample_names_unique,
        gene_ids_unique = gene_ids_unique,
        counts_complete = counts_complete,
        counts_finite = counts_finite,
        counts_nonnegative = counts_nonnegative,
        integer_like_counts = integer_like_counts
    )

    structural_checks <- checks[names(checks) != "integer_like_counts"]
    valid <- all(structural_checks[!is.na(structural_checks)])
    all_checks_pass <- all(checks[!is.na(checks)])

    assignment_summary <- NULL
    if ("Assignment_percent" %in% colnames(dat$metadata)) {
        assignment_summary <- summary(dat$metadata$Assignment_percent)
    }

    # -------------------------------------------------------------------------
    # Print a human-readable audit matching the original interactive workflow
    # -------------------------------------------------------------------------
    if (verbose) {
        cat("====================================\n")
        cat("Checking featureCounts project\n")
        cat("====================================\n\n")
        cat(
            "counts <-> metadata order: ",
            counts_metadata_order,
            "\n",
            sep = ""
        )
        if (!is.null(dat$qc)) {
            cat(
                "counts <-> QC order:       ",
                counts_qc_order,
                "\n",
                sep = ""
            )
        }
        cat(
            "counts <-> genes order:    ",
            counts_genes_order,
            "\n",
            sep = ""
        )
        cat(
            "Duplicated sample names:   ",
            !sample_names_unique,
            "\n",
            sep = ""
        )
        cat(
            "Duplicated gene IDs:       ",
            !gene_ids_unique,
            "\n",
            sep = ""
        )
        cat(
            "NA values in counts:       ",
            !counts_complete,
            "\n",
            sep = ""
        )
        cat(
            "Non-finite counts:         ",
            !counts_finite,
            "\n",
            sep = ""
        )
        cat(
            "Negative counts:           ",
            !counts_nonnegative,
            "\n",
            sep = ""
        )
        cat(
            "Integer counts:            ",
            integer_like_counts,
            "\n",
            sep = ""
        )

        if (!is.null(assignment_summary)) {
            cat("\nAssignment rate:\n")
            print(assignment_summary)
        }
        cat("\n====================================\n")
    }

    result <- list(
        valid = valid,
        all_checks_pass = all_checks_pass,
        checks = checks,
        assignment_summary = assignment_summary
    )
    invisible(result)
}


# =============================================================================
# Project subsetting and manipulation
# =============================================================================


#' Subset a featureCounts project using sample metadata
#'
#' Select samples from a `featurecounts_project` with an expression evaluated
#' against its metadata, then subset the count matrix, metadata, optional QC,
#' and optional featureCounts summary in a synchronized order. All genes are
#' retained, and a new [edgeR::DGEList()] can be constructed for the selected
#' comparison.
#'
#' @param dat A `featurecounts_project` object, or a compatible list containing
#'   `counts`, `metadata`, and `genes`, with optional `qc` and
#'   `featurecounts_summary` elements. Count-matrix columns and metadata row
#'   names must be identical; count-matrix and gene-annotation row names must
#'   also be identical.
#' @param subset An unquoted expression evaluated in `dat$metadata` that returns
#'   one logical value per sample. For example,
#'   `Tissue == "Lung" & Genotype %in% c("WT", "EPX")`. Values from the
#'   calling environment may also be referenced. Missing results are treated as
#'   `FALSE`.
#' @param make_dge Logical scalar. Whether to build a new [edgeR::DGEList()]
#'   from the subset. Rebuilding rather than subsetting an existing DGEList
#'   resets its library information for the selected comparison. If edgeR is
#'   unavailable, a warning is issued and the returned `dge` is `NULL`.
#' @param drop_levels Logical scalar. Whether to remove unused levels from every
#'   factor column in the subset metadata.
#' @param verbose Logical scalar. Whether to print retained sample and gene
#'   counts together with the selected sample identifiers.
#'
#' @return A new object of class `featurecounts_project`, implemented as a
#'   named list with the following elements:
#'   \describe{
#'     \item{counts}{Gene-by-sample count matrix containing only selected
#'       samples and all input genes.}
#'     \item{metadata}{Selected sample metadata in count-matrix column order.}
#'     \item{genes}{Unfiltered gene annotation in count-matrix row order.}
#'     \item{qc}{Selected sample QC in count-matrix column order, or `NULL`.}
#'     \item{featurecounts_summary}{FeatureCounts status table restricted to
#'       selected sample columns, or `NULL`.}
#'     \item{dge}{New optional [edgeR::DGEList()] for the subset, or `NULL`.}
#'     \item{original_sample_names}{Original featureCounts sample column names
#'       for selected samples in `sample_names` order, or `NULL` when the input
#'       compatible list does not provide this provenance.}
#'     \item{sample_names}{Character vector of retained sample identifiers in
#'       count-matrix order.}
#'   }
#'
#' @details
#' This function does not filter genes. Retaining the complete gene set allows
#' expression filtering, such as [edgeR::filterByExpr()], to be performed later
#' for the specific design and comparison. The input object is not modified.
#'
#' @examples
#' \dontrun{
#' lung_project <- subset_featurecounts_project(
#'   project,
#'   Tissue == "Lung" & Genotype %in% c("WT", "EPX")
#' )
#'
#' lung_project$sample_names
#' lung_project$dge
#' }
#'
#' @export
subset_featurecounts_project <- function(
    dat,
    subset,
    make_dge = TRUE,
    drop_levels = TRUE,
    verbose = TRUE
) {
    # -------------------------------------------------------------------------
    # Validate the project components and their incoming order
    # -------------------------------------------------------------------------
    if (!is.list(dat)) {
        stop("dat must be a featurecounts_project object or compatible list.")
    }

    required_elements <- c("counts", "metadata", "genes")
    missing_elements <- setdiff(required_elements, names(dat))
    if (length(missing_elements) > 0L) {
        stop(
            "Missing components in dat: ",
            paste(missing_elements, collapse = ", ")
        )
    }

    logical_arguments <- list(
        make_dge = make_dge,
        drop_levels = drop_levels,
        verbose = verbose
    )
    invalid_logical <- vapply(
        logical_arguments,
        function(x) length(x) != 1L || is.na(x) || !is.logical(x),
        logical(1)
    )
    if (any(invalid_logical)) {
        stop(
            "The following arguments must be non-missing logical scalars: ",
            paste(names(logical_arguments)[invalid_logical], collapse = ", ")
        )
    }

    if (!is.matrix(dat$counts) || !is.numeric(dat$counts) ||
        is.null(colnames(dat$counts)) ||
        is.null(rownames(dat$counts))) {
        stop("dat$counts must be a numeric matrix with sample and gene names.")
    }
    if (!is.data.frame(dat$metadata) || is.null(rownames(dat$metadata))) {
        stop("dat$metadata must be a data frame with sample row names.")
    }
    if (!is.data.frame(dat$genes) || is.null(rownames(dat$genes))) {
        stop("dat$genes must be a data frame with gene row names.")
    }
    if (!identical(colnames(dat$counts), rownames(dat$metadata))) {
        stop("Input counts and metadata are not in the same sample order.")
    }
    if (!identical(rownames(dat$counts), rownames(dat$genes))) {
        stop("Input counts and gene annotation are not in the same gene order.")
    }
    if (anyDuplicated(colnames(dat$counts))) {
        stop("Input count matrix contains duplicated sample names.")
    }
    if (anyDuplicated(rownames(dat$counts))) {
        stop("Input count matrix contains duplicated gene IDs.")
    }
    if (!is.null(dat$qc)) {
        if (!is.data.frame(dat$qc) || is.null(rownames(dat$qc))) {
            stop("dat$qc must be NULL or a data frame with sample row names.")
        }
        if (!identical(colnames(dat$counts), rownames(dat$qc))) {
            stop("Input counts and QC are not in the same sample order.")
        }
    }
    if (!is.null(dat$sample_names) &&
        !identical(colnames(dat$counts), as.character(dat$sample_names))) {
        stop("dat$sample_names is not aligned with the count matrix.")
    }
    if (!is.null(dat$original_sample_names) &&
        length(dat$original_sample_names) != ncol(dat$counts)) {
        stop(
            "dat$original_sample_names must contain one value per count-matrix ",
            "column. Re-import legacy objects before subsetting."
        )
    }

    metadata <- dat$metadata

    # -------------------------------------------------------------------------
    # Evaluate the caller's expression against sample metadata
    # -------------------------------------------------------------------------
    if (missing(subset)) {
        stop("subset must be supplied as a metadata expression.")
    }
    subset_expression <- substitute(subset)
    keep <- eval(
        subset_expression,
        envir = metadata,
        enclos = parent.frame()
    )
    if (!is.logical(keep)) {
        stop("subset must return a logical vector.")
    }
    if (length(keep) != nrow(metadata)) {
        stop(
            "subset returned ",
            length(keep),
            " values but metadata contains ",
            nrow(metadata),
            " samples."
        )
    }

    keep[is.na(keep)] <- FALSE
    if (!any(keep)) {
        stop("No samples remain after subsetting.")
    }
    selected_samples <- rownames(metadata)[keep]

    # -------------------------------------------------------------------------
    # Subset metadata, counts, genes, and optional QC in a shared order
    # -------------------------------------------------------------------------
    metadata_subset <- metadata[selected_samples, , drop = FALSE]
    if (drop_levels) {
        metadata_subset[] <- lapply(metadata_subset, function(column) {
            if (is.factor(column)) {
                droplevels(column)
            } else {
                column
            }
        })
    }

    counts_subset <- dat$counts[, selected_samples, drop = FALSE]

    # Keep every gene until a design-aware filter is applied downstream.
    genes_subset <- dat$genes[rownames(counts_subset), , drop = FALSE]

    qc_subset <- NULL
    if (!is.null(dat$qc)) {
        qc_subset <- dat$qc[selected_samples, , drop = FALSE]
    }

    featurecounts_summary_subset <- NULL
    if (!is.null(dat$featurecounts_summary)) {
        featurecounts_summary <- dat$featurecounts_summary
        if (!is.data.frame(featurecounts_summary) ||
            !"Status" %in% colnames(featurecounts_summary)) {
            stop(
                "dat$featurecounts_summary must be NULL or a data frame ",
                "containing a Status column."
            )
        }
        if (anyDuplicated(colnames(featurecounts_summary))) {
            stop("dat$featurecounts_summary contains duplicated column names.")
        }
        missing_summary_samples <- setdiff(
            selected_samples,
            colnames(featurecounts_summary)
        )
        if (length(missing_summary_samples) > 0L) {
            stop(
                "Selected samples missing from featureCounts summary: ",
                paste(missing_summary_samples, collapse = ", ")
            )
        }
        featurecounts_summary_subset <- featurecounts_summary[
            ,
            c("Status", selected_samples),
            drop = FALSE
        ]
    }

    # -------------------------------------------------------------------------
    # Validate the subset before constructing downstream objects
    # -------------------------------------------------------------------------
    if (!identical(colnames(counts_subset), rownames(metadata_subset))) {
        stop("Internal error: subset counts and metadata order do not match.")
    }
    if (!is.null(qc_subset) &&
        !identical(colnames(counts_subset), rownames(qc_subset))) {
        stop("Internal error: subset counts and QC order do not match.")
    }
    if (!identical(rownames(counts_subset), rownames(genes_subset))) {
        stop("Internal error: subset counts and gene annotation order do not match.")
    }

    # -------------------------------------------------------------------------
    # Build a fresh DGEList so library information reflects selected samples
    # -------------------------------------------------------------------------
    dge_subset <- NULL
    if (make_dge) {
        if (!requireNamespace("edgeR", quietly = TRUE)) {
            warning("edgeR is not installed; DGEList was not generated.")
        } else {
            # Do not let library fields from a previous edgeR object override
            # values that must be recalculated from this subset's counts.
            dge_samples <- metadata_subset[
                ,
                setdiff(
                    colnames(metadata_subset),
                    c("lib.size", "norm.factors")
                ),
                drop = FALSE
            ]
            dge_subset <- edgeR::DGEList(
                counts = counts_subset,
                samples = dge_samples,
                genes = genes_subset
            )
        }
    }

    original_sample_names_subset <- NULL
    if (!is.null(dat$original_sample_names)) {
        selected_positions <- match(selected_samples, colnames(dat$counts))
        original_sample_names_subset <- as.character(
            dat$original_sample_names[selected_positions]
        )
    }

    result <- list(
        counts = counts_subset,
        metadata = metadata_subset,
        genes = genes_subset,
        qc = qc_subset,
        featurecounts_summary = featurecounts_summary_subset,
        dge = dge_subset,
        original_sample_names = original_sample_names_subset,
        sample_names = selected_samples
    )
    class(result) <- c("featurecounts_project", "list")

    if (verbose) {
        message("")
        message("==========================================")
        message(" featureCounts project subset")
        message("==========================================")
        message(
            "Samples retained: ",
            ncol(counts_subset),
            " / ",
            ncol(dat$counts)
        )
        message("Genes retained:   ", nrow(counts_subset))
        message("")
        message("Samples:")
        message(paste(selected_samples, collapse = "\n"))
        message("==========================================")
        message("")
    }

    result
}


#' Read a pseudobulk bundle exported from Python
#'
#' @param indir Directory containing `counts.mtx`, `metadata.tsv`, and
#'   `genes.tsv`. The optional `Pseudobulk_QC.csv` records groups excluded
#'   during aggregation as well as those retained.
#' @param verbose Whether to print dimensions, counts and metadata columns.
#' @return List with a dense numeric gene-by-sample `counts` matrix, aligned
#'   `metadata` and `genes` data frames, and `pseudobulk_qc` (NULL when absent).
#' @details Matrix Market does not carry axis names. The exported TSV order
#'   defines the matrix axes. Keep the three files together and preserve
#'   row order. Dense output matches the bulk pipeline's count interface.
#' @export



#' Read a pseudobulk bundle exported from Python
#'
#' @param indir Directory containing `counts.mtx`, `metadata.tsv`, and
#'   `genes.tsv`. May also contain `Pseudobulk_QC.csv`.
#' @param verbose Whether to report dimensions and the total count.
#' @return List with dense gene-by-sample `counts`, aligned sample
#'   `metadata` and `genes` data frames, and optional `pseudobulk_qc`.
#' @details Matrix Market carries no axis labels. Preserve the original
#'   exported order of both annotation tables. Requires Matrix.
#' @export
read_pseudobulk_project <- function(indir, verbose = TRUE) {
    if (!requireNamespace("Matrix", quietly = TRUE)) {
        stop("Package 'Matrix' is required.")
    }
    files <- file.path(indir, c("counts.mtx", "metadata.tsv", "genes.tsv"))
    missing <- files[!file.exists(files)]
    if (length(missing)) stop("Missing bundle files: ", paste(missing, collapse = ", "))

    read_axis <- function(path, id_col, extra_char = character()) {
        header <- names(utils::read.delim(path, nrows = 0L, check.names = FALSE,
                                          fileEncoding = "UTF-8"))
        if (!length(header) || header[1L] != id_col || anyDuplicated(header)) {
            stop("Invalid or duplicate column headers in ", path)
        }
        character_cols <- intersect(header, c(id_col, extra_char))
        classes <- stats::setNames(rep("character", length(character_cols)), character_cols)
        tab <- utils::read.delim(
            path, check.names = FALSE, colClasses = classes, na.strings = "",
            fileEncoding = "UTF-8", quote = "\"", comment.char = ""
        )
        ids <- tab[[id_col]]
        if (anyNA(ids) || any(!nzchar(trimws(ids))) || anyDuplicated(ids)) {
            stop("Missing, blank or duplicate identifiers in ", path)
        }
        tab[[id_col]] <- NULL
        rownames(tab) <- ids
        tab
    }

    counts <- as.matrix(Matrix::readMM(files[1L]))
    metadata <- read_axis(files[2L], "PseudobulkID")
    genes <- read_axis(files[3L], "FeatureID", c("gene_id", "gene_name"))
    if (!nrow(counts) || !ncol(counts) ||
        !identical(dim(counts), c(nrow(genes), nrow(metadata)))) {
        stop("Count dimensions do not match the gene and sample tables.")
    }
    dimnames(counts) <- list(rownames(genes), rownames(metadata))
    if (any(!is.finite(counts)) || any(counts < 0) || any(counts != floor(counts))) {
        stop("Counts must be finite non-negative integers.")
    }
    library_sizes <- colSums(counts)
    if (any(library_sizes == 0)) stop("A sample has zero total counts.")
    if ("total_counts" %in% names(metadata)) {
        recorded <- suppressWarnings(as.numeric(metadata$total_counts))
        if (any(!is.finite(recorded)) || any(library_sizes != recorded)) {
            stop("Library sizes do not match sample metadata.")
        }
    }
    qc_path <- file.path(indir, "Pseudobulk_QC.csv")
    qc <- if (file.exists(qc_path)) {
        utils::read.csv(qc_path, row.names = 1L, check.names = FALSE,
                        fileEncoding = "UTF-8")
    } else {
        NULL
    }
    if (verbose) {
        message("Read ", nrow(counts), " genes and ", ncol(counts),
                " samples (", sum(library_sizes), " total counts).")
    }
    list(counts = counts, metadata = metadata, genes = genes, pseudobulk_qc = qc)
}



#' Summarize raw counts across metadata-defined sample groups
#'
#' @param dat Project list with gene-by-sample `counts`, sample `metadata`
#'   with row names in count-column order, and optional `genes` annotations.
#' @param group_cols Distinct metadata column names defining grouping tuples.
#'   Groups appear in order of first occurrence.
#' @param method `"mean"` (default) for per-gene means or `"sum"` for totals.
#' @param verbose Whether to print the aggregation dimensions and metadata.
#' @return List with the aggregated `counts` matrix, aligned `metadata`,
#'   original `genes`, and `aggregation_method`. Metadata record
#'   `n_samples`, `total_counts`, and total and mean contributing cells
#'   when `n_cells` is supplied.
#' @details Group means are descriptive values. For count-based differential
#'   expression retain separate independent biological replicates.
#' @export
aggregate_raw_counts <- function(
    dat,
    group_cols = c("Study", "CellType"),
    method = c("mean", "sum"),
    verbose = TRUE
) {
    method <- match.arg(method)
    counts <- dat$counts
    metadata <- as.data.frame(dat$metadata)
    if (length(dim(counts)) != 2L || !nrow(counts) || !ncol(counts) ||
        is.null(colnames(counts)) || anyDuplicated(colnames(counts)) ||
        !identical(colnames(counts), rownames(metadata))) {
        stop("Provide a non-empty count matrix aligned to sample metadata.")
    }
    if (!is.character(group_cols) || !length(group_cols) || anyNA(group_cols) ||
        anyDuplicated(group_cols) || !all(group_cols %in% names(metadata))) {
        stop("group_cols must name distinct metadata columns.")
    }
    if (any(group_cols %in% c("n_samples", "total_counts", "n_cells", "mean_n_cells"))) {
        stop("Grouping columns must not use reserved summary names.")
    }
    keys <- metadata[, group_cols, drop = FALSE]
    if (anyNA(keys) || any(vapply(keys, function(x) any(!nzchar(trimws(x))), logical(1)))) {
        stop("Grouping columns contain missing or blank values.")
    }
    is_sparse <- inherits(counts, "sparseMatrix")
    values <- if (is_sparse && "x" %in% methods::slotNames(counts)) {
        counts@x
    } else {
        counts
    }
    if (any(!is.finite(values)) || any(values < 0)) {
        stop("Counts must be finite and non-negative.")
    }
    if ("n_cells" %in% names(metadata) &&
        (!is.numeric(metadata$n_cells) || any(!is.finite(metadata$n_cells)) ||
         any(metadata$n_cells < 0))) {
        stop("n_cells must contain finite non-negative values.")
    }

    # Build labels from distinct tuples and detect ambiguous combinations
    # such as c("a_b", "c") and c("a", "b_c") before aggregating.
    labels <- do.call(paste, c(unname(as.list(keys)), sep = "_"))
    first <- !duplicated(keys)
    group_levels <- labels[first]
    if (anyDuplicated(group_levels)) {
        stop("Grouping values produce ambiguous underscore-joined labels.")
    }
    indices <- split(seq_along(labels), factor(labels, levels = group_levels))
    counts_agg <- do.call(cbind, lapply(indices, function(idx) {
        mat <- counts[, idx, drop = FALSE]
        if (is_sparse) {
            totals <- Matrix::rowSums(mat)
        } else {
            totals <- rowSums(mat)
        }
        if (method == "mean") totals / length(idx) else totals
    }))
    dimnames(counts_agg) <- list(rownames(counts), group_levels)

    metadata_agg <- keys[first, , drop = FALSE]
    rownames(metadata_agg) <- group_levels
    metadata_agg$n_samples <- lengths(indices)
    if ("n_cells" %in% names(metadata)) {
        metadata_agg$n_cells <- vapply(indices, function(idx) sum(metadata$n_cells[idx]), numeric(1))
        metadata_agg$mean_n_cells <- metadata_agg$n_cells / metadata_agg$n_samples
    }
    metadata_agg$total_counts <- colSums(counts_agg)
    if (verbose) {
        message("Aggregation method: ", method, ". Samples: ", ncol(counts),
                " input, ", ncol(counts_agg), " grouped.")
        print(metadata_agg)
    }
    list(counts = counts_agg, metadata = metadata_agg, genes = dat$genes,
         aggregation_method = method)
}



# =============================================================================
# Shared bulk/pseudobulk expression preparation
# =============================================================================


#' Prepare normalized bulk or pseudobulk expression for reusable plots
#'
#' Validate a featureCounts-style project, optionally select samples, calculate
#' library-composition normalization factors, and produce one aligned log2-CPM
#' matrix that can be reused by multiple exploratory visualization functions.
#'
#' @param dat A list-like featureCounts project containing `counts`, `metadata`,
#'   and `genes`. `counts` must be a non-empty numeric gene-by-sample matrix or
#'   Matrix object. Count columns must be identical to metadata row names, and
#'   count rows must be identical to gene-annotation row names.
#' @param subset Optional unquoted logical expression evaluated within
#'   `dat$metadata`, with access to objects in the calling environment. It must
#'   return one value per sample; missing results are treated as `FALSE`.
#' @param prior_count Non-negative finite numeric scalar passed to
#'   [edgeR::cpm()] when calculating log2 counts per million.
#' @param norm_method One of `"TMM"`, `"TMMwsp"`, `"RLE"`,
#'   `"upperquartile"`, or `"none"`, passed to
#'   [edgeR::calcNormFactors()]. `"none"` retains library-size normalization
#'   while disabling an additional composition-normalization adjustment.
#' @param verbose Logical scalar. Whether to print the number of genes and
#'   samples, normalization label, prior count, and edgeR library summary.
#'
#' @return An object of class `bulk_expression_prepared`, implemented as a
#'   named list containing:
#'   \describe{
#'     \item{counts}{The original or subsetted raw count matrix.}
#'     \item{metadata}{Sample metadata aligned to count-matrix columns.}
#'     \item{genes}{Gene annotation aligned to count-matrix rows.}
#'     \item{dge}{The normalized [edgeR::DGEList()] object.}
#'     \item{logCPM}{The normalized gene-by-sample log2-CPM matrix.}
#'     \item{normalization}{A list containing the normalization `method`,
#'       `prior_count`, and human-readable `label`.}
#'   }
#'
#' @details
#' This function centralizes normalization for descriptive bulk RNA-seq and
#' replicate-aware pseudobulk visualizations. Prepare the subset once and pass
#' the returned object to [plot_bulk_violin()] or
#' [plot_gene_set_heatmap()] so both figures use exactly the same samples,
#' library factors, and prior count. Raw counts are retained unchanged in the
#' return object. This preparation does not filter genes, construct a design,
#' or replace design-aware differential-expression analysis. The `edgeR`
#' package is required.
#'
#' @examples
#' \dontrun{
#' bulk <- prepare_bulk_expression(
#'     project,
#'     subset = Tissue == "Lung",
#'     prior_count = 2,
#'     norm_method = "TMM"
#' )
#' bulk$logCPM
#' bulk$normalization
#' }
#'
#' @export
prepare_bulk_expression <- function(
    dat,
    subset = NULL,
    prior_count = 2,
    norm_method = c("TMM", "TMMwsp", "RLE", "upperquartile", "none"),
    verbose = TRUE
) {
    if (!requireNamespace("edgeR", quietly = TRUE)) {
        stop("Package `edgeR` is required.", call. = FALSE)
    }
    norm_method <- match.arg(norm_method)

    if (!is.logical(verbose) || length(verbose) != 1L || is.na(verbose)) {
        stop("`verbose` must be a single TRUE/FALSE value.", call. = FALSE)
    }
    if (!is.numeric(prior_count) || length(prior_count) != 1L ||
        is.na(prior_count) || !is.finite(prior_count) || prior_count < 0) {
        stop(
            "`prior_count` must be one finite non-negative number.",
            call. = FALSE
        )
    }
    if (!is.list(dat)) {
        stop("`dat` must be a list-like featureCounts project.", call. = FALSE)
    }
    required_objects <- c("counts", "metadata", "genes")
    missing_objects <- setdiff(required_objects, names(dat))
    if (length(missing_objects) > 0L) {
        stop(
            "`dat` is missing: ", paste(missing_objects, collapse = ", "),
            call. = FALSE
        )
    }

    counts <- dat$counts
    meta <- as.data.frame(dat$metadata)
    anno <- as.data.frame(dat$genes)
    if ((!is.matrix(counts) && !inherits(counts, "Matrix")) ||
        !is.numeric(counts) || nrow(counts) == 0L || ncol(counts) == 0L) {
        stop(
            "`dat$counts` must be a non-empty numeric matrix-like object.",
            call. = FALSE
        )
    }
    if (is.null(rownames(counts)) || is.null(colnames(counts)) ||
        is.null(rownames(meta)) || is.null(rownames(anno))) {
        stop(
            "Counts, metadata, and gene annotations require row/column names.",
            call. = FALSE
        )
    }
    if (anyDuplicated(rownames(counts)) || anyDuplicated(colnames(counts)) ||
        anyDuplicated(rownames(meta)) || anyDuplicated(rownames(anno))) {
        stop("Sample and gene identifiers must be unique.", call. = FALSE)
    }
    if (anyNA(counts) || any(!is.finite(counts)) || any(counts < 0)) {
        stop(
            "`dat$counts` must contain finite, non-negative values.",
            call. = FALSE
        )
    }
    if (!identical(colnames(counts), rownames(meta))) {
        stop(
            "colnames(dat$counts) and rownames(dat$metadata) must be ",
            "identical and in the same order.", call. = FALSE
        )
    }
    if (!identical(rownames(counts), rownames(anno))) {
        stop(
            "rownames(dat$counts) and rownames(dat$genes) must be identical ",
            "and in the same order.", call. = FALSE
        )
    }

    subset_expr <- substitute(subset)
    if (!identical(subset_expr, quote(NULL))) {
        keep_samples <- eval(
            subset_expr,
            envir = meta,
            enclos = parent.frame()
        )
        if (!is.logical(keep_samples) || length(keep_samples) != nrow(meta)) {
            stop(
                "`subset` must return one logical value per metadata row.",
                call. = FALSE
            )
        }
        keep_samples[is.na(keep_samples)] <- FALSE
        if (!any(keep_samples)) {
            stop("No samples remain after subsetting.", call. = FALSE)
        }
        meta <- meta[keep_samples, , drop = FALSE]
        counts <- counts[, rownames(meta), drop = FALSE]
    }

    library_sizes <- colSums(counts)
    if (any(!is.finite(library_sizes)) || any(library_sizes <= 0)) {
        stop(
            "At least one selected sample has library size <= 0.",
            call. = FALSE
        )
    }

    dge <- edgeR::DGEList(counts = counts)
    dge <- edgeR::calcNormFactors(dge, method = norm_method)
    logcpm <- edgeR::cpm(
        dge,
        log = TRUE,
        prior.count = prior_count,
        normalized.lib.sizes = TRUE
    )
    if (!identical(colnames(logcpm), rownames(meta)) ||
        !identical(rownames(logcpm), rownames(anno))) {
        stop(
            "Internal error: normalized expression is not aligned with ",
            "metadata and gene annotations.", call. = FALSE
        )
    }
    if (anyNA(logcpm) || any(!is.finite(logcpm))) {
        stop(
            "Internal error: normalized expression contains non-finite values.",
            call. = FALSE
        )
    }

    normalization_label <- if (norm_method == "TMM") {
        "TMM-normalized log2 CPM"
    } else if (norm_method == "none") {
        "library-size-normalized log2 CPM"
    } else {
        paste0(norm_method, "-normalized log2 CPM")
    }
    result <- list(
        counts = counts,
        metadata = meta,
        genes = anno,
        dge = dge,
        logCPM = logcpm,
        normalization = list(
            method = norm_method,
            prior_count = prior_count,
            label = normalization_label
        )
    )
    class(result) <- c("bulk_expression_prepared", "list")

    if (verbose) {
        message("")
        message("========================================")
        message(" Bulk RNA-seq expression preparation")
        message("========================================")
        message("Genes:          ", nrow(logcpm))
        message("Samples:        ", ncol(logcpm))
        message("Normalization:  ", normalization_label)
        message("Prior count:    ", prior_count)
        message("")
        message("Library sizes:")
        print(dge$samples)
        message("========================================")
    }

    result
}


# =============================================================================
# Pairwise differential expression
# =============================================================================


#' Prepare a two-group RNA-seq differential-expression comparison
#'
#' Validate and select samples, remove incomplete model rows, construct a
#' two-group design with optional covariates, and define a contrast for
#' `group2 - group1`. This internal helper centralizes the design semantics used
#' by [edgeR_pairwise()] and [limma_voom_pairwise()].
#'
#' @param dat A `featurecounts_project` or compatible list containing a numeric
#'   gene-by-sample `counts` matrix, sample `metadata`, and gene annotation
#'   `genes` data frame in matching orders.
#' @param group_col Character scalar naming the metadata column that defines the
#'   comparison groups.
#' @param group1 Character scalar naming the reference group.
#' @param group2 Character scalar naming the comparison group. Positive log-fold
#'   changes represent higher expression in `group2` than `group1`.
#' @param subset_expr `NULL` or a quoted expression that returns one logical
#'   value per metadata row. Missing values are treated as `FALSE`.
#' @param subset_env Environment used to resolve names in `subset_expr` that are
#'   not metadata columns.
#' @param covariates `NULL` or a character vector naming additional metadata
#'   variables to include in the model.
#' @param verbose Logical scalar. Whether to print the comparison, replicate
#'   counts, removed incomplete samples, and covariates.
#'
#' @return A list containing selected `counts`, `metadata`, and `genes`; the
#'   ordered group factor; design matrix; numeric `group2 - group1` contrast;
#'   group names and group-column name; and sample counts for both groups.
#'
#' @keywords internal
.prepare_pairwise_dat <- function(
    dat,
    group_col,
    group1,
    group2,
    subset_expr = NULL,
    subset_env = parent.frame(),
    covariates = NULL,
    verbose = TRUE
) {
    # -------------------------------------------------------------------------
    # Validate the project and comparison specification
    # -------------------------------------------------------------------------
    if (!is.list(dat)) {
        stop("dat must be a featurecounts_project object or compatible list.")
    }
    required_elements <- c("counts", "metadata", "genes")
    missing_elements <- setdiff(required_elements, names(dat))
    if (length(missing_elements) > 0L) {
        stop("dat is missing: ", paste(missing_elements, collapse = ", "))
    }
    if (!is.matrix(dat$counts) || !is.numeric(dat$counts) ||
        is.null(rownames(dat$counts)) || is.null(colnames(dat$counts))) {
        stop("dat$counts must be a numeric matrix with gene and sample names.")
    }
    if (anyNA(dat$counts) || any(!is.finite(dat$counts)) || any(dat$counts < 0)) {
        stop("dat$counts must contain finite, non-missing, non-negative values.")
    }
    if (anyDuplicated(rownames(dat$counts)) ||
        anyDuplicated(colnames(dat$counts))) {
        stop("dat$counts must have unique gene and sample names.")
    }
    if (!is.data.frame(dat$metadata) || is.null(rownames(dat$metadata))) {
        stop("dat$metadata must be a data frame with sample row names.")
    }
    if (!is.data.frame(dat$genes) || is.null(rownames(dat$genes))) {
        stop("dat$genes must be a data frame with gene row names.")
    }
    if (!identical(colnames(dat$counts), rownames(dat$metadata))) {
        stop("dat$counts and dat$metadata are not in the same sample order.")
    }
    if (!identical(rownames(dat$counts), rownames(dat$genes))) {
        stop("dat$counts and dat$genes are not in the same gene order.")
    }

    comparison_values <- list(
        group_col = group_col,
        group1 = group1,
        group2 = group2
    )
    invalid_comparison <- vapply(
        comparison_values,
        function(x) !is.character(x) || length(x) != 1L || is.na(x) || x == "",
        logical(1)
    )
    if (any(invalid_comparison)) {
        stop(
            "The following arguments must be non-empty character scalars: ",
            paste(names(comparison_values)[invalid_comparison], collapse = ", ")
        )
    }
    if (identical(group1, group2)) {
        stop("group1 and group2 must be different.")
    }
    if (!group_col %in% colnames(dat$metadata)) {
        stop("group_col '", group_col, "' was not found in metadata.")
    }
    if (!is.null(covariates)) {
        if (!is.character(covariates) || anyNA(covariates) ||
            any(covariates == "") || anyDuplicated(covariates)) {
            stop("covariates must be NULL or unique, non-empty column names.")
        }
        if (group_col %in% covariates) {
            stop("group_col must not also be listed in covariates.")
        }
    }
    if (!is.environment(subset_env)) {
        stop("subset_env must be an environment.")
    }
    if (!is.logical(verbose) || length(verbose) != 1L || is.na(verbose)) {
        stop("verbose must be a non-missing logical scalar.")
    }

    counts <- dat$counts
    metadata <- dat$metadata
    genes <- dat$genes

    # -------------------------------------------------------------------------
    # Apply the optional metadata expression, then retain the requested pair
    # -------------------------------------------------------------------------
    if (is.null(subset_expr)) {
        keep_subset <- rep(TRUE, nrow(metadata))
    } else {
        keep_subset <- eval(
            subset_expr,
            envir = metadata,
            enclos = subset_env
        )
        if (!is.logical(keep_subset)) {
            stop("subset must evaluate to a logical vector.")
        }
        if (length(keep_subset) != nrow(metadata)) {
            stop(
                "subset returned ",
                length(keep_subset),
                " values but metadata contains ",
                nrow(metadata),
                " samples."
            )
        }
        keep_subset[is.na(keep_subset)] <- FALSE
    }

    keep_group <- as.character(metadata[[group_col]]) %in% c(group1, group2)
    keep <- keep_subset & keep_group
    if (!any(keep)) {
        stop("No samples remain after metadata and group selection.")
    }

    selected_samples <- rownames(metadata)[keep]
    metadata <- metadata[selected_samples, , drop = FALSE]
    counts <- counts[, selected_samples, drop = FALSE]

    # -------------------------------------------------------------------------
    # Remove samples missing any model variable
    # -------------------------------------------------------------------------
    variables_needed <- c(group_col, covariates)
    missing_variables <- setdiff(variables_needed, colnames(metadata))
    if (length(missing_variables) > 0L) {
        stop(
            "Variables missing from metadata: ",
            paste(missing_variables, collapse = ", ")
        )
    }

    complete_samples <- complete.cases(
        metadata[, variables_needed, drop = FALSE]
    )
    if (any(!complete_samples)) {
        if (verbose) {
            message(
                "Removing ",
                sum(!complete_samples),
                " sample(s) with missing model metadata."
            )
        }
        metadata <- metadata[complete_samples, , drop = FALSE]
        counts <- counts[, rownames(metadata), drop = FALSE]
    }

    group_values <- as.character(metadata[[group_col]])
    n_group1 <- sum(group_values == group1)
    n_group2 <- sum(group_values == group2)
    if (n_group1 == 0L) {
        stop("No complete samples were found for group1: ", group1)
    }
    if (n_group2 == 0L) {
        stop("No complete samples were found for group2: ", group2)
    }
    if (n_group1 < 2L || n_group2 < 2L) {
        warning(
            "One group contains fewer than two biological samples; ",
            "differential-expression inference may not be reliable."
        )
    }

    # -------------------------------------------------------------------------
    # Build a no-intercept group design and optional covariate columns
    # -------------------------------------------------------------------------
    group <- factor(group_values, levels = c(group1, group2))
    design_group <- cbind(
        G1 = as.numeric(group == group1),
        G2 = as.numeric(group == group2)
    )
    design <- design_group

    if (!is.null(covariates) && length(covariates) > 0L) {
        covariate_data <- droplevels(
            metadata[, covariates, drop = FALSE]
        )
        no_variation <- vapply(
            covariate_data,
            function(x) length(unique(x[!is.na(x)])) <= 1L,
            logical(1)
        )
        if (any(no_variation)) {
            stop(
                "These covariates have no variation within selected samples: ",
                paste(names(no_variation)[no_variation], collapse = ", ")
            )
        }

        covariate_design <- model.matrix(~ ., data = covariate_data)
        if ("(Intercept)" %in% colnames(covariate_design)) {
            covariate_design <- covariate_design[
                ,
                colnames(covariate_design) != "(Intercept)",
                drop = FALSE
            ]
        }
        reserved_columns <- intersect(
            colnames(covariate_design),
            colnames(design_group)
        )
        if (length(reserved_columns) > 0L) {
            stop(
                "Covariate design uses reserved columns: ",
                paste(reserved_columns, collapse = ", ")
            )
        }
        design <- cbind(design_group, covariate_design)
    }

    rownames(design) <- rownames(metadata)
    if (qr(design)$rank < ncol(design)) {
        stop(
            "Design matrix is not full rank. Check whether group and ",
            "covariates are confounded."
        )
    }

    contrast <- stats::setNames(rep(0, ncol(design)), colnames(design))
    contrast["G1"] <- -1
    contrast["G2"] <- 1
    genes <- genes[rownames(counts), , drop = FALSE]

    if (verbose) {
        message("")
        message("Comparison: ", group2, " vs ", group1)
        message(group1, ": n = ", n_group1)
        message(group2, ": n = ", n_group2)
        if (!is.null(covariates) && length(covariates) > 0L) {
            message("Covariates: ", paste(covariates, collapse = ", "))
        }
    }

    list(
        counts = counts,
        metadata = metadata,
        genes = genes,
        group = group,
        design = design,
        contrast = contrast,
        n_group1 = n_group1,
        n_group2 = n_group2,
        group1 = group1,
        group2 = group2,
        group_col = group_col
    )
}


#' Run a pairwise edgeR quasi-likelihood analysis
#'
#' Select two biological groups, optionally restrict samples and adjust for
#' covariates, filter genes for that comparison, apply TMM normalization, fit
#' an edgeR quasi-likelihood model, and return an annotated ranked table. The
#' contrast is always `group2 - group1`, so positive `logFC` means higher
#' expression in `group2`.
#'
#' @param dat A `featurecounts_project` or compatible list containing raw
#'   gene-by-sample counts, aligned sample metadata, and aligned gene
#'   annotation. Counts must be finite, non-missing, and non-negative.
#' @param group_col Character scalar naming the metadata grouping column.
#' @param group1 Character scalar naming the reference group.
#' @param group2 Character scalar naming the comparison group.
#' @param subset `NULL` or an unquoted metadata expression used to restrict
#'   samples before retaining `group1` and `group2`. Missing expression results
#'   are treated as `FALSE`.
#' @param covariates `NULL` or a character vector naming additional metadata
#'   variables in the design. Incomplete samples are removed and the final
#'   design must be full rank.
#' @param robust Logical scalar passed to [edgeR::estimateDisp()] and
#'   [edgeR::glmQLFit()] for robust empirical Bayes estimation.
#' @param fdr_cutoff Numeric scalar in `[0, 1]` used with `logfc_cutoff` to label
#'   genes in the returned `Direction` column. It does not remove result rows.
#' @param logfc_cutoff Non-negative numeric scalar giving the absolute log2-fold
#'   change required for a directional label. When zero, only strictly positive
#'   or negative significant effects receive directional labels.
#' @param verbose Logical scalar. Whether to print sample counts, filtering
#'   totals, covariates, and significant-gene summaries.
#' @param min.count,min.total.count Minimum count and total-count thresholds
#'   forwarded to [edgeR::filterByExpr()].
#' @param large.n,min.prop Large-group threshold and minimum proportion
#'   used by the expression filter.
#' @param force_keep_genes Optional character vector of IDs or symbols.
#'   Matching genes with positive total counts can bypass expression filtering.
#' @param force_keep_gene_col Gene annotation column used for symbol matching
#'   alongside count row IDs. If absent, only row IDs are matched.
#' @param filter_args Named list of additional filterByExpr arguments. The
#'   function controls the expression input, group, design and named thresholds.
#'
#' @return A named list containing `method`, comparison label, annotated
#'   `results`, filtered and normalized `dge`, fitted `fit`, quasi-likelihood
#'   `test`, `design`, numeric `contrast`, selected `metadata`, the original
#'   gene-length `keep_genes` filter, group names, and group sample counts.
#'   Also includes the unmodified filter mask (`keep_genes_filterByExpr`),
#'   IDs retained solely by override (`forced_keep_genes`), and
#'   `filter_parameters`. Results flag normal passes and overrides in
#'   `Passed_filterByExpr` and `Forced_keep`.
#'
#' @details
#' Expression filtering is performed with [edgeR::filterByExpr()] only after
#' the requested samples and model have been selected. Existing `group`,
#' `lib.size`, and `norm.factors` metadata columns are excluded when constructing
#' the DGEList, and the prepared comparison factor is stored as its group.
#' Annotation fields that conflict with fitted statistic names receive an
#' `annotation_` prefix so fitted statistics remain authoritative. Genes are
#' labelled `Up_<group2>`, `Up_<group1>`, or `NS`; the complete ranked table is
#' retained. Replication, batch adjustment, pairing variables, and other
#' covariates must reflect the study design. A warning is issued when a group
#' contains fewer than two samples.
#'
#' @examples
#' \dontrun{
#' result <- edgeR_pairwise(
#'   project,
#'   group_col = "Genotype",
#'   group1 = "WT",
#'   group2 = "cKO",
#'   subset = Tissue == "Lung",
#'   covariates = "Batch"
#' )
#'
#' head(result$results)
#' }
#'
#' @export
edgeR_pairwise <- function(
    dat,
    group_col,
    group1,
    group2,
    subset = NULL,
    covariates = NULL,
    robust = TRUE,
    fdr_cutoff = 0.05,
    logfc_cutoff = 0,
    verbose = TRUE,
    min.count = 10,
    min.total.count = 15,
    large.n = 10,
    min.prop = 0.7,
    force_keep_genes = NULL,
    force_keep_gene_col = "gene_name",
    filter_args = list()
) {
    if (!requireNamespace("edgeR", quietly = TRUE)) {
        stop("edgeR is required.")
    }

    logical_arguments <- list(robust = robust, verbose = verbose)
    invalid_logical <- vapply(
        logical_arguments,
        function(x) length(x) != 1L || is.na(x) || !is.logical(x),
        logical(1)
    )
    if (any(invalid_logical)) {
        stop(
            "The following arguments must be non-missing logical scalars: ",
            paste(names(logical_arguments)[invalid_logical], collapse = ", ")
        )
    }
    if (!is.numeric(fdr_cutoff) || length(fdr_cutoff) != 1L ||
        is.na(fdr_cutoff) || !is.finite(fdr_cutoff) ||
        fdr_cutoff < 0 || fdr_cutoff > 1) {
        stop("fdr_cutoff must be a finite numeric scalar between zero and one.")
    }
    if (!is.numeric(logfc_cutoff) || length(logfc_cutoff) != 1L ||
        is.na(logfc_cutoff) || !is.finite(logfc_cutoff) || logfc_cutoff < 0) {
        stop("logfc_cutoff must be a finite, non-negative numeric scalar.")
    }

    filter_parameters <- list(
        min.count = min.count, min.total.count = min.total.count,
        large.n = large.n, min.prop = min.prop
    )
    invalid_filter <- vapply(filter_parameters, function(x) {
        !is.numeric(x) || length(x) != 1L || !is.finite(x) || x < 0
    }, logical(1))
    if (any(invalid_filter)) {
        stop("Invalid filtering parameters: ",
             paste(names(filter_parameters)[invalid_filter], collapse = ", "))
    }
    if (large.n < 1 || min.prop > 1) {
        stop("large.n must be at least one and min.prop must be between zero and one.")
    }
    if (!is.list(filter_args) ||
        (length(filter_args) && (is.null(names(filter_args)) ||
         anyNA(names(filter_args)) || any(!nzchar(names(filter_args))) ||
         anyDuplicated(names(filter_args))))) {
        stop("filter_args must be a list with unique, non-empty argument names.")
    }
    conflicts <- intersect(names(filter_args), c("y", "design", "group", names(filter_parameters)))
    if (length(conflicts)) {
        stop("Reserved filtering arguments: ", paste(conflicts, collapse = ", "))
    }
    if (!is.null(force_keep_genes) &&
        (!is.character(force_keep_genes) || anyNA(force_keep_genes) ||
         any(!nzchar(trimws(force_keep_genes))))) {
        stop("force_keep_genes must contain non-missing, non-empty IDs or symbols.")
    }
    if (!is.character(force_keep_gene_col) || length(force_keep_gene_col) != 1L ||
        is.na(force_keep_gene_col) || !nzchar(force_keep_gene_col)) {
        stop("force_keep_gene_col must be a non-empty column name.")
    }
    filter_parameters <- c(filter_parameters, filter_args)

    subset_expression <- substitute(subset)
    if (identical(subset_expression, quote(NULL))) {
        subset_expression <- NULL
    }
    prep <- .prepare_pairwise_dat(
        dat = dat,
        group_col = group_col,
        group1 = group1,
        group2 = group2,
        subset_expr = subset_expression,
        subset_env = parent.frame(),
        covariates = covariates,
        verbose = verbose
    )

    dge_samples <- prep$metadata[
        ,
        setdiff(
            colnames(prep$metadata),
            c("group", "lib.size", "norm.factors")
        ),
        drop = FALSE
    ]
    dge <- edgeR::DGEList(
        counts = prep$counts,
        samples = dge_samples,
        group = prep$group,
        genes = prep$genes
    )
    n_genes_before <- nrow(dge)

    keep_expr <- do.call(edgeR::filterByExpr, c(list(y = dge, design = prep$design),
                                                filter_parameters))
    names(keep_expr) <- rownames(dge)

    # A forced gene bypasses the abundance threshold only if it was observed.
    force_keep <- stats::setNames(rep(FALSE, nrow(dge)), rownames(dge))
    if (length(force_keep_genes)) {
        matched <- rownames(dge) %in% force_keep_genes
        if (force_keep_gene_col %in% names(dge$genes)) {
            matched <- matched | as.character(dge$genes[[force_keep_gene_col]]) %in%
                force_keep_genes
        }
        force_keep[] <- matched & !keep_expr & rowSums(dge$counts) > 0
        if (verbose && !any(matched)) {
            warning("None of the requested force_keep_genes matched.", call. = FALSE)
        }
    }
    keep <- keep_expr | force_keep
    if (!any(keep)) {
        stop("No genes passed filterByExpr or qualified for forced retention.")
    }
    dge <- dge[keep, , keep.lib.sizes = FALSE]
    if (any(dge$samples$lib.size <= 0)) {
        stop("At least one selected sample has no counts after filtering.")
    }
    n_genes_after <- nrow(dge)
    dge <- edgeR::calcNormFactors(dge, method = "TMM")
    dge <- edgeR::estimateDisp(
        dge,
        design = prep$design,
        robust = robust
    )
    fit <- edgeR::glmQLFit(
        dge,
        design = prep$design,
        robust = robust
    )
    test <- edgeR::glmQLFTest(fit, contrast = prep$contrast)
    table <- edgeR::topTags(test, n = Inf, sort.by = "PValue")$table

    statistic_columns <- c("logFC", "logCPM", "F", "PValue", "FDR")
    missing_statistics <- setdiff(statistic_columns, colnames(table))
    if (length(missing_statistics) > 0L) {
        stop(
            "edgeR result is missing expected statistics: ",
            paste(missing_statistics, collapse = ", ")
        )
    }
    statistics <- table[, statistic_columns, drop = FALSE]
    gene_annotation <- prep$genes[rownames(statistics), , drop = FALSE]
    annotation_names <- colnames(gene_annotation)
    conflicting_annotation <- annotation_names %in%
        c(statistic_columns, "Direction", "Passed_filterByExpr", "Forced_keep")
    annotation_names[conflicting_annotation] <- paste0(
        "annotation_",
        annotation_names[conflicting_annotation]
    )
    colnames(gene_annotation) <- make.unique(annotation_names)
    results <- cbind(gene_annotation, statistics)

    results$Passed_filterByExpr <- unname(keep_expr[rownames(results)])
    results$Forced_keep <- unname(force_keep[rownames(results)])
    results$Direction <- "NS"
    significant <- !is.na(results$FDR) & results$FDR < fdr_cutoff
    if (logfc_cutoff == 0) {
        up_group2 <- significant & !is.na(results$logFC) & results$logFC > 0
        up_group1 <- significant & !is.na(results$logFC) & results$logFC < 0
    } else {
        up_group2 <- significant &
            !is.na(results$logFC) & results$logFC >= logfc_cutoff
        up_group1 <- significant &
            !is.na(results$logFC) & results$logFC <= -logfc_cutoff
    }
    results$Direction[which(up_group2)] <- paste0("Up_", prep$group2)
    results$Direction[which(up_group1)] <- paste0("Up_", prep$group1)

    if (verbose) {
        message("")
        message("edgeR QL analysis complete")
        message("Genes before filtering: ", n_genes_before)
        message("Genes passing filter:   ", sum(keep_expr))
        message("Genes force-retained:   ", sum(force_keep))
        message("Genes after filtering:  ", n_genes_after)
        message("FDR < ", fdr_cutoff, ": ", sum(significant))
        message(
            prep$group2,
            " up: ",
            sum(results$Direction == paste0("Up_", prep$group2))
        )
        message(
            prep$group1,
            " up: ",
            sum(results$Direction == paste0("Up_", prep$group1))
        )
    }

    list(
        method = "edgeR_QL",
        comparison = paste0(prep$group2, "_vs_", prep$group1),
        results = results,
        dge = dge,
        fit = fit,
        test = test,
        design = prep$design,
        contrast = prep$contrast,
        metadata = prep$metadata,
        keep_genes = keep,
        keep_genes_filterByExpr = keep_expr,
        forced_keep_genes = names(force_keep)[force_keep],
        filter_parameters = filter_parameters,
        group1 = prep$group1,
        group2 = prep$group2,
        n_group1 = prep$n_group1,
        n_group2 = prep$n_group2
    )
}


#' Run a pairwise limma-voom differential-expression analysis
#'
#' Select two biological groups, optionally restrict samples and adjust for
#' covariates, filter genes, apply TMM normalization and voom precision weights,
#' fit a limma model, and return an annotated ranked table. The contrast is
#' always `group2 - group1`, so positive `logFC` means higher expression in
#' `group2`.
#'
#' @inheritParams edgeR_pairwise
#' @param robust Logical scalar passed to [limma::eBayes()] for robust
#'   empirical Bayes estimation.
#' @param trend Logical scalar passed to [limma::eBayes()] to enable an
#'   intensity-dependent prior trend after voom.
#' @param voom_plot Logical scalar. Whether [limma::voom()] draws its
#'   mean-variance trend plot on the active graphics device.
#'
#' @return A named list containing `method`, comparison label, annotated
#'   `results`, filtered and normalized `dge`, voom object `voom`, empirical
#'   Bayes model `fit`, `design`, named contrast matrix, selected `metadata`, the
#'   original gene-length `keep_genes` filter, group names, and sample counts.
#'
#' @details
#' Genes are filtered with [edgeR::filterByExpr()] after sample selection, then
#' normalized with TMM before [limma::voom()]. Existing `group`, `lib.size`, and
#' `norm.factors` metadata fields are excluded from DGEList construction, and
#' the prepared comparison factor is stored as its group. Annotation fields
#' that conflict with fitted statistic names receive an `annotation_` prefix.
#' `adj.P.Val` is retained and copied to the standardized `FDR` result column.
#' Direction labels use the same thresholds and interpretation as
#' [edgeR_pairwise()]. Robust empirical Bayes estimation may require the
#' `statmod` package through limma.
#'
#' @examples
#' \dontrun{
#' result <- limma_voom_pairwise(
#'   project,
#'   group_col = "Genotype",
#'   group1 = "WT",
#'   group2 = "cKO",
#'   subset = Tissue == "Lung",
#'   covariates = "Batch"
#' )
#'
#' head(result$results)
#' }
#'
#' @export
limma_voom_pairwise <- function(
    dat,
    group_col,
    group1,
    group2,
    subset = NULL,
    covariates = NULL,
    robust = TRUE,
    trend = FALSE,
    voom_plot = FALSE,
    fdr_cutoff = 0.05,
    logfc_cutoff = 0,
    verbose = TRUE
) {
    if (!requireNamespace("edgeR", quietly = TRUE)) {
        stop("edgeR is required for DGEList construction, filtering, and TMM.")
    }
    if (!requireNamespace("limma", quietly = TRUE)) {
        stop("limma is required.")
    }

    logical_arguments <- list(
        robust = robust,
        trend = trend,
        voom_plot = voom_plot,
        verbose = verbose
    )
    invalid_logical <- vapply(
        logical_arguments,
        function(x) length(x) != 1L || is.na(x) || !is.logical(x),
        logical(1)
    )
    if (any(invalid_logical)) {
        stop(
            "The following arguments must be non-missing logical scalars: ",
            paste(names(logical_arguments)[invalid_logical], collapse = ", ")
        )
    }
    if (!is.numeric(fdr_cutoff) || length(fdr_cutoff) != 1L ||
        is.na(fdr_cutoff) || !is.finite(fdr_cutoff) ||
        fdr_cutoff < 0 || fdr_cutoff > 1) {
        stop("fdr_cutoff must be a finite numeric scalar between zero and one.")
    }
    if (!is.numeric(logfc_cutoff) || length(logfc_cutoff) != 1L ||
        is.na(logfc_cutoff) || !is.finite(logfc_cutoff) || logfc_cutoff < 0) {
        stop("logfc_cutoff must be a finite, non-negative numeric scalar.")
    }

    subset_expression <- substitute(subset)
    if (identical(subset_expression, quote(NULL))) {
        subset_expression <- NULL
    }
    prep <- .prepare_pairwise_dat(
        dat = dat,
        group_col = group_col,
        group1 = group1,
        group2 = group2,
        subset_expr = subset_expression,
        subset_env = parent.frame(),
        covariates = covariates,
        verbose = verbose
    )

    dge_samples <- prep$metadata[
        ,
        setdiff(
            colnames(prep$metadata),
            c("group", "lib.size", "norm.factors")
        ),
        drop = FALSE
    ]
    dge <- edgeR::DGEList(
        counts = prep$counts,
        samples = dge_samples,
        group = prep$group,
        genes = prep$genes
    )
    n_genes_before <- nrow(dge)

    keep <- edgeR::filterByExpr(dge, design = prep$design)
    if (!any(keep)) {
        stop("No genes passed edgeR::filterByExpr for this comparison.")
    }
    dge <- dge[keep, , keep.lib.sizes = FALSE]
    n_genes_after <- nrow(dge)
    dge <- edgeR::calcNormFactors(dge, method = "TMM")
    voom <- limma::voom(dge, design = prep$design, plot = voom_plot)
    fit <- limma::lmFit(voom, prep$design)

    comparison <- paste0(prep$group2, "_vs_", prep$group1)
    contrast_matrix <- matrix(
        prep$contrast,
        ncol = 1L,
        dimnames = list(colnames(prep$design), comparison)
    )
    fit <- limma::contrasts.fit(fit, contrasts = contrast_matrix)
    fit <- limma::eBayes(fit, robust = robust, trend = trend)
    table <- limma::topTable(fit, coef = 1L, number = Inf, sort.by = "P")

    statistic_columns <- c(
        "logFC",
        "AveExpr",
        "t",
        "P.Value",
        "adj.P.Val",
        "B"
    )
    missing_statistics <- setdiff(statistic_columns, colnames(table))
    if (length(missing_statistics) > 0L) {
        stop(
            "limma result is missing expected statistics: ",
            paste(missing_statistics, collapse = ", ")
        )
    }
    statistics <- table[, statistic_columns, drop = FALSE]
    gene_annotation <- prep$genes[rownames(statistics), , drop = FALSE]
    annotation_names <- colnames(gene_annotation)
    conflicting_annotation <- annotation_names %in%
        c(statistic_columns, "FDR", "Direction")
    annotation_names[conflicting_annotation] <- paste0(
        "annotation_",
        annotation_names[conflicting_annotation]
    )
    colnames(gene_annotation) <- make.unique(annotation_names)
    results <- cbind(gene_annotation, statistics)
    results$FDR <- results$adj.P.Val
    results$Direction <- "NS"

    significant <- !is.na(results$FDR) & results$FDR < fdr_cutoff
    if (logfc_cutoff == 0) {
        up_group2 <- significant & !is.na(results$logFC) & results$logFC > 0
        up_group1 <- significant & !is.na(results$logFC) & results$logFC < 0
    } else {
        up_group2 <- significant &
            !is.na(results$logFC) & results$logFC >= logfc_cutoff
        up_group1 <- significant &
            !is.na(results$logFC) & results$logFC <= -logfc_cutoff
    }
    results$Direction[which(up_group2)] <- paste0("Up_", prep$group2)
    results$Direction[which(up_group1)] <- paste0("Up_", prep$group1)

    if (verbose) {
        message("")
        message("limma-voom analysis complete")
        message("Genes before filtering: ", n_genes_before)
        message("Genes after filtering:  ", n_genes_after)
        message("FDR < ", fdr_cutoff, ": ", sum(significant))
        message(
            prep$group2,
            " up: ",
            sum(results$Direction == paste0("Up_", prep$group2))
        )
        message(
            prep$group1,
            " up: ",
            sum(results$Direction == paste0("Up_", prep$group1))
        )
    }

    list(
        method = "limma_voom",
        comparison = comparison,
        results = results,
        dge = dge,
        voom = voom,
        fit = fit,
        design = prep$design,
        contrast = contrast_matrix,
        metadata = prep$metadata,
        keep_genes = keep,
        group1 = prep$group1,
        group2 = prep$group2,
        n_group1 = prep$n_group1,
        n_group2 = prep$n_group2
    )
}


#' Compare two conditions within a single-cell population using limma
#'
#' @param data_mat Gene-by-cell natural-log1p normalized expression matrix.
#'   The exploratory limma fit converts it to log2 units.
#' @param counts_mat Raw non-negative gene-by-cell count matrix with exactly
#'   the same dimnames as `data_mat`. Sparse matrices are supported.
#' @param meta Cell metadata with row names matching matrix columns in order.
#' @param celltype Cell population to retain.
#' @param group1 Reference condition label.
#' @param group2 Comparison condition label. Positive logFC favours this group.
#' @param celltype_col,group_col,study_col Metadata columns identifying the
#'   population, condition and study, respectively.
#' @param replicate_col Metadata column identifying verified independent
#'   biological replicates within each study. `NULL` fits exploratory
#'   cell-level limma, which treats cells as observations.
#' @param min_cells Minimum cells per study-condition and per pseudobulk sample.
#' @param pct_expr_cutoff Minimum detected fraction in at least one group
#'   for an Up label. Detection is computed from raw counts.
#' @param expr_cutoff Minimum mean natural-log1p expression in at least one
#'   group for an Up label.
#' @param fdr_cutoff Maximum adjusted p-value for an Up label.
#' @param logfc_cutoff Minimum absolute log2 fold change for an Up label.
#' @param adjust_study Include a study fixed effect when multiple studies remain.
#'   Stops if the adjusted condition effect cannot be estimated.
#' @param robust Use robust limma empirical Bayes moderation.
#' @param verbose Print comparison and gene-classification summaries.
#' @param matched_studies_only Require both comparison groups in each
#'   retained study (default TRUE). FALSE also allows eligible single-group
#'   studies. An adjusted comparison still needs at least one matched study.
#' @return List containing the ranked `results`, per-gene `expression`
#'   summaries, retained cell `metadata` and `studies`, `method`, group
#'   labels, the fitted `design`, and `pseudobulk_metadata` when applicable.
#'   Also includes matched and unmatched study IDs, original and final
#'   study-by-condition cell tables, adjustment settings, a one-row
#'   `summary`, and `thresholds`. DE rows include threshold pass flags.
#' @details Pseudobulk sums raw counts per study, condition and replicate,
#'   requires two qualifying replicates per retained study-condition, and
#'   calls [limma_voom_pairwise()]. Replicate IDs shared across groups
#'   within a study require a paired design and are rejected here.
#'   Unmatched studies without adjustment may confound the contrast.
#'   Expression cutoffs annotate results after testing. The cell-level
#'   branch densifies the selected matrix and is exploratory.
#' @export
run_scrna_limma_pairwise <- function(
    data_mat,
    counts_mat,
    meta,
    celltype,

    group1 = "NCD",
    group2 = "HFD",

    celltype_col = "CellType",
    group_col = "Diet",
    study_col = "Study",

    # NULL: exploratory cell-level limma
    # Otherwise: pseudobulk limma-voom
    replicate_col = NULL,

    min_cells = 20,

    pct_expr_cutoff = 0.10,
    expr_cutoff = 0.20,

    fdr_cutoff = 0.10,
    logfc_cutoff = 0.10,

    adjust_study = TRUE,
    robust = TRUE,
    verbose = TRUE,

    # Study selection
    matched_studies_only = TRUE
) {
    # Validate input

    required_packages <- c(
        "Matrix",
        "limma",
        "dplyr",
        "tibble"
    )

    for (package in required_packages) {
        if (!requireNamespace(package, quietly = TRUE)) {
            stop(
                "Package '",
                package,
                "' is required."
            )
        }
    }

    for (value in list(celltype, group1, group2)) {
        if (
            !is.character(value) ||
            length(value) != 1L ||
            is.na(value) ||
            !nzchar(value)
        ) {
            stop(
                "celltype, group1, and group2 ",
                "must be non-empty strings."
            )
        }
    }

    if (group1 == group2) {
        stop("group1 and group2 must differ.")
    }

    if (
        !is.numeric(min_cells) ||
        length(min_cells) != 1L ||
        !is.finite(min_cells) ||
        min_cells < 1 ||
        min_cells != floor(min_cells)
    ) {
        stop("min_cells must be a positive integer.")
    }

    cutoffs <- list(
        pct_expr_cutoff = pct_expr_cutoff,
        expr_cutoff = expr_cutoff,
        fdr_cutoff = fdr_cutoff,
        logfc_cutoff = logfc_cutoff
    )

    for (name in names(cutoffs)) {
        value <- cutoffs[[name]]

        if (
            !is.numeric(value) ||
            length(value) != 1L ||
            !is.finite(value) ||
            value < 0 ||
            (
                name %in% c(
                    "pct_expr_cutoff",
                    "fdr_cutoff"
                ) && value > 1
            )
        ) {
            stop("Invalid cutoff: ", name)
        }
    }

    logical_arguments <- list(
        adjust_study = adjust_study,
        matched_studies_only = matched_studies_only,
        robust = robust,
        verbose = verbose
    )

    invalid_logical <- vapply(
        logical_arguments,
        function(x) {
            !is.logical(x) ||
                length(x) != 1L ||
                is.na(x)
        },
        logical(1)
    )

    if (any(invalid_logical)) {
        stop(
            "Invalid logical arguments: ",
            paste(
                names(logical_arguments)[invalid_logical],
                collapse = ", "
            )
        )
    }

    if (
        is.null(rownames(data_mat)) ||
        is.null(colnames(data_mat)) ||
        anyDuplicated(rownames(data_mat)) ||
        anyDuplicated(colnames(data_mat))
    ) {
        stop(
            "Matrices must have unique gene IDs ",
            "and cell IDs."
        )
    }

    meta <- as.data.frame(meta)

    required_cols <- c(
        celltype_col,
        group_col,
        study_col,
        replicate_col
    )

    missing_cols <- setdiff(
        required_cols,
        colnames(meta)
    )

    if (length(missing_cols)) {
        stop(
            "Missing metadata columns: ",
            paste(missing_cols, collapse = ", ")
        )
    }

    stopifnot(
        identical(
            dimnames(data_mat),
            dimnames(counts_mat)
        ),

        identical(
            colnames(data_mat),
            rownames(meta)
        )
    )

    # Subset cell population and comparison groups

    meta_i <- meta[

        meta[[celltype_col]] %in% celltype &

        meta[[group_col]] %in% c(group1, group2),

        ,
        drop = FALSE
    ]

    if (nrow(meta_i) == 0) {
        stop(
            "No cells found for: ",
            celltype
        )
    }

    meta_i$Group <- as.character(
        meta_i[[group_col]]
    )

    meta_i$Study <- as.character(
        meta_i[[study_col]]
    )

    meta_i <- meta_i[

        !is.na(meta_i$Study) &
        nzchar(meta_i$Study),

        ,
        drop = FALSE
    ]

    if (nrow(meta_i) == 0L) {
        stop("No cells with valid Study information.")
    }

    # Helper: select eligible study-condition combinations

    select_study_groups <- function(
        metadata,
        min_number,
        matched_only
    ) {
        study_tab <- table(
            metadata$Study,

            factor(
                metadata$Group,
                levels = c(group1, group2)
            )
        )

        if (nrow(study_tab) == 0L) {
            stop("No eligible studies.")
        }

        # Eligible study-condition combinations
        eligible <- study_tab >= min_number

        matched <- apply(
            eligible,
            1,
            all
        )

        # Require both groups within each study
        if (matched_only) {
            eligible[!matched, ] <- FALSE
        }

        study_idx <- match(
            metadata$Study,
            rownames(study_tab)
        )

        group_idx <- match(
            metadata$Group,
            colnames(study_tab)
        )

        keep <- eligible[
            cbind(study_idx, group_idx)
        ]

        keep[is.na(keep)] <- FALSE

        list(
            keep = keep,
            table = study_tab,

            matched_studies = rownames(
                study_tab
            )[matched],

            eligible_studies = rownames(
                study_tab
            )[rowSums(eligible) > 0]
        )
    }

    # Select studies based on cell numbers

    study_selection <- select_study_groups(
        metadata = meta_i,

        min_number = min_cells,

        matched_only = matched_studies_only
    )

    study_tab_original <- study_selection$table

    if (verbose) {
        cat("\n========================================\n")

        cat("Original study-condition cell numbers:\n")

        print(study_tab_original)
    }

    meta_i <- meta_i[
        study_selection$keep,
        ,
        drop = FALSE
    ]

    if (nrow(meta_i) == 0L) {
        stop(
            "No studies passed the cell-number ",
            "and study-selection criteria."
        )
    }

    # Prepare biological replicates, if available

    pb_meta <- NULL

    if (!is.null(replicate_col)) {
        if (!exists(
            "limma_voom_pairwise",
            mode = "function"
        )) {
            stop(
                "Please source limma_voom_pairwise() first."
            )
        }

        meta_i$Replicate <- as.character(
            meta_i[[replicate_col]]
        )

        meta_i <- meta_i[

            !is.na(meta_i$Replicate) &
            nzchar(meta_i$Replicate),

            ,
            drop = FALSE
        ]

        if (nrow(meta_i) == 0L) {
            stop("No valid biological replicate IDs.")
        }

        # Preserve existing protection against
        # ambiguous or paired replicate identifiers
        replicate_check <- meta_i |>
            dplyr::distinct(
                Study,
                Replicate,
                Group
            ) |>
            dplyr::count(
                Study,
                Replicate
            ) |>
            dplyr::filter(n > 1)

        if (nrow(replicate_check)) {
            print(replicate_check)

            stop(
                "Replicate identifiers occur in both groups. ",
                "Please verify sample identities or use ",
                "a paired-sample model."
            )
        }

        meta_i$PseudobulkID <- paste(
            meta_i$Study,
            meta_i$Group,
            meta_i$Replicate,
            sep = "__"
        )

        # Check tuple-to-ID uniqueness before removing low-cell samples.
        replicate_keys <- unique(meta_i[, c("Study", "Group", "Replicate", "PseudobulkID")])
        if (anyDuplicated(replicate_keys$PseudobulkID)) {
            stop("Study, group and replicate labels produce ambiguous pseudobulk IDs.")
        }

        pb_meta <- meta_i |>
            dplyr::group_by(
                PseudobulkID,
                Study,
                Group,
                Replicate
            ) |>
            dplyr::summarise(
                N_cells = dplyr::n(),
                .groups = "drop"
            ) |>
            dplyr::filter(
                N_cells >= min_cells
            ) |>
            as.data.frame()

        if (nrow(pb_meta) == 0L) {
            stop("No pseudobulk samples passed min_cells.")
        }

        # Require at least two independent biological
        # replicates per retained study-condition
        pb_selection <- select_study_groups(
            metadata = pb_meta,

            min_number = 2,

            matched_only = matched_studies_only
        )

        pb_meta <- pb_meta[
            pb_selection$keep,
            ,
            drop = FALSE
        ]

        if (nrow(pb_meta) == 0L) {
            stop(
                "Insufficient independent ",
                "biological replicates."
            )
        }

        if (anyDuplicated(pb_meta$PseudobulkID)) {
            stop("Duplicated pseudobulk identifiers.")
        }

        rownames(pb_meta) <- pb_meta$PseudobulkID

        meta_i <- meta_i[

            meta_i$PseudobulkID %in%
                rownames(pb_meta),

            ,
            drop = FALSE
        ]
    }

    # Summarize final study composition

    meta_i$Group <- factor(
        meta_i$Group,
        levels = c(group1, group2)
    )

    meta_i$Study <- droplevels(
        factor(meta_i$Study)
    )

    study_tab <- table(
        meta_i$Study,
        meta_i$Group
    )

    studies_use <- rownames(study_tab)

    matched_studies <- rownames(study_tab)[

        apply(
            study_tab > 0,
            1,
            all
        )
    ]

    unmatched_studies <- setdiff(
        studies_use,
        matched_studies
    )

    study_adjusted <- (
        adjust_study &&
        length(studies_use) > 1L
    )

    # Study adjustment requires at least one
    # study connecting both comparison groups
    if (
        study_adjusted &&
        length(matched_studies) == 0L
    ) {
        stop(
            "Study and Group are completely confounded. ",
            "The Study-adjusted group effect cannot ",
            "be independently estimated."
        )
    }

    if (
        adjust_study &&
        length(studies_use) == 1L
    ) {
        message(
            "Only one study retained. ",
            "Study adjustment is not necessary."
        )
    }

    if (
        study_adjusted &&
        length(unmatched_studies) > 0L
    ) {
        message(
            "The adjusted group contrast is identified ",
            "by matched studies: ",

            paste(
                matched_studies,
                collapse = ", "
            ),

            ". Unmatched studies contribute to ",
            "study-effect and residual-variance estimation."
        )
    }

    if (
        !adjust_study &&
        length(unmatched_studies) > 0L
    ) {
        warning(
            "Unmatched studies are included without ",
            "Study adjustment. Group effects may be ",
            "confounded by Study."
        )
    }

    # Extract expression and count matrices

    cells_use <- rownames(meta_i)

    data_i <- data_mat[
        ,
        cells_use,
        drop = FALSE
    ]

    counts_i <- counts_mat[
        ,
        cells_use,
        drop = FALSE
    ]

    # Validate only the retained population. Check stored values for sparse inputs.
    matrix_values <- function(x) {
        if (inherits(x, "sparseMatrix") && "x" %in% methods::slotNames(x)) x@x else x
    }
    normalized_values <- matrix_values(data_i)
    raw_values <- matrix_values(counts_i)
    if (any(!is.finite(normalized_values)) || any(normalized_values < 0)) {
        stop("Normalized expression must be finite and non-negative.")
    }
    if (any(!is.finite(raw_values)) || any(raw_values < 0) ||
        any(raw_values != floor(raw_values))) {
        stop("Raw counts must be finite non-negative integers.")
    }

    group1_idx <- which(
        meta_i$Group == group1
    )

    group2_idx <- which(
        meta_i$Group == group2
    )

    if (
        length(group1_idx) < min_cells ||
        length(group2_idx) < min_cells
    ) {
        stop(
            "Insufficient cells in one ",
            "or both comparison groups."
        )
    }

    # Calculate expression summaries

    # Mean_group1, Mean_group2 and Max_mean:
    # Original normalized natural-log1p expression
    #
    # Pct_group1, Pct_group2 and Max_pct:
    # Fraction of cells with raw counts > 0

    expression_summary <- data.frame(
        Gene = rownames(data_i),

        Mean_group1 = as.numeric(
            Matrix::rowMeans(
                data_i[
                    ,
                    group1_idx,
                    drop = FALSE
                ]
            )
        ),

        Mean_group2 = as.numeric(
            Matrix::rowMeans(
                data_i[
                    ,
                    group2_idx,
                    drop = FALSE
                ]
            )
        ),

        Pct_group1 = as.numeric(
            Matrix::rowMeans(
                counts_i[
                    ,
                    group1_idx,
                    drop = FALSE
                ] > 0
            )
        ),

        Pct_group2 = as.numeric(
            Matrix::rowMeans(
                counts_i[
                    ,
                    group2_idx,
                    drop = FALSE
                ] > 0
            )
        ),

        stringsAsFactors = FALSE
    )

    expression_summary$Max_pct <- pmax(
        expression_summary$Pct_group1,

        expression_summary$Pct_group2
    )

    expression_summary$Max_mean <- pmax(
        expression_summary$Mean_group1,

        expression_summary$Mean_group2
    )

    # Additional log2 expression summaries
    expression_summary$Mean_group1_log2 <-
        expression_summary$Mean_group1 / log(2)

    expression_summary$Mean_group2_log2 <-
        expression_summary$Mean_group2 / log(2)

    expression_summary$Max_mean_log2 <-
        expression_summary$Max_mean / log(2)

    # Display comparison information

    if (verbose) {
        cat("\n========================================\n")

        cat("CellType:", celltype, "\n")

        cat(
            "Comparison:",
            group2, "vs", group1, "\n"
        )

        cat(
            "Matched studies only:",
            matched_studies_only, "\n"
        )

        cat(
            "Study adjustment requested:",
            adjust_study, "\n"
        )

        cat(
            "Study adjustment performed:",
            study_adjusted, "\n"
        )

        cat(
            "Studies included:",
            paste(studies_use, collapse = ", "),
            "\n"
        )

        cat(
            "Matched studies:",
            paste(matched_studies, collapse = ", "),
            "\n"
        )

        cat(
            "Unmatched studies:",
            paste(unmatched_studies, collapse = ", "),
            "\n"
        )

        cat("\nFinal cell numbers:\n")

        print(study_tab)

        if (!is.null(pb_meta)) {
            cat("\nPseudobulk sample numbers:\n")

            print(
                table(
                    pb_meta$Study,
                    pb_meta$Group
                )
            )
        }

        cat("========================================\n")
    }

    # Helper: construct and validate design matrix

    build_design <- function(metadata) {
        metadata$Group <- factor(
            metadata$Group,
            levels = c(group1, group2)
        )

        metadata$Study <- droplevels(
            factor(metadata$Study)
        )

        if (study_adjusted) {
            design <- stats::model.matrix(
                ~ Group + Study,

                data = metadata,

                contrasts.arg = list(
                    Group = stats::contr.treatment(
                        c(group1, group2)
                    )
                )
            )

        } else {
            design <- stats::model.matrix(
                ~ Group,

                data = metadata,

                contrasts.arg = list(
                    Group = stats::contr.treatment(
                        c(group1, group2)
                    )
                )
            )
        }

        design_rank <- qr(design)$rank

        if (design_rank < ncol(design)) {
            stop(
                "Design matrix is not full rank. ",
                "Non-estimable coefficients: ",

                paste(
                    limma::nonEstimable(design),
                    collapse = ", "
                )
            )
        }

        if (nrow(design) <= design_rank) {
            stop(
                "No residual degrees of freedom ",
                "available for DE analysis."
            )
        }

        design
    }

    # Exploratory cell-level limma

    if (is.null(replicate_col)) {
        analysis_method <- "limma_cell_level"

        # Remove completely unexpressed genes
        keep_genes <- Matrix::rowSums(
            counts_i > 0
        ) > 0

        keep_genes[
            is.na(keep_genes)
        ] <- FALSE

        if (!any(keep_genes)) {
            stop(
                "No genes passed expression filtering."
            )
        }

        # Convert natural log1p expression to log2 units
        expr_use <- as.matrix(
            data_i[
                keep_genes,
                ,
                drop = FALSE
            ]

        ) / log(2)

        if (any(!is.finite(expr_use))) {
            stop(
                "Expression matrix contains ",
                "non-finite values."
            )
        }

        # Build design matrix
        design <- build_design(meta_i)

        stopifnot(
            identical(
                colnames(expr_use),
                rownames(design)
            )
        )

        if (verbose) {
            cat("\nDesign matrix columns:\n")

            print(colnames(design))

            cat(
                "Design rank:",
                qr(design)$rank,
                "/",
                ncol(design),
                "\n"
            )
        }

        # Fit limma
        fit <- limma::lmFit(
            expr_use,

            design
        )

        fit <- limma::eBayes(
            fit,

            trend = TRUE,

            robust = robust
        )

        # Second coefficient: group2 - group1
        de <- limma::topTable(
            fit,

            coef = 2,

            number = Inf,

            sort.by = "P"
        )

        de <- de |>
            tibble::rownames_to_column(
                "Gene"
            )

        if (verbose) {
            message(
                "Exploratory cell-level limma: ",
                "cells are not independent ",
                "biological replicates."
            )
        }

    # Pseudobulk limma-voom

    } else {
        analysis_method <- "limma_voom_pseudobulk"

        pb_factor <- factor(
            meta_i$PseudobulkID,

            levels = rownames(pb_meta)
        )

        aggregation_matrix <- Matrix::sparseMatrix(
            i = seq_len(nrow(meta_i)),

            j = as.integer(pb_factor),

            x = 1,

            dims = c(
                nrow(meta_i),
                nrow(pb_meta)
            ),

            dimnames = list(
                rownames(meta_i),
                rownames(pb_meta)
            )
        )

        pb_counts <- counts_i %*%
            aggregation_matrix

        pb_counts <- as.matrix(pb_counts)

        pb_meta <- pb_meta[

            colnames(pb_counts),

            ,
            drop = FALSE
        ]

        pb_meta$Study <- droplevels(
            factor(pb_meta$Study)
        )

        pb_meta$Group <- factor(
            pb_meta$Group,

            levels = c(group1, group2)
        )

        # Validate design before running limma-voom
        design_check <- build_design(pb_meta)

        pb_genes <- data.frame(
            gene_name = rownames(pb_counts),

            row.names = rownames(pb_counts),

            stringsAsFactors = FALSE
        )

        dat <- list(
            counts = pb_counts,

            metadata = pb_meta,

            genes = pb_genes
        )

        covariates_use <- if (study_adjusted) {
            "Study"

        } else {
            NULL
        }

        de_fit <- limma_voom_pairwise(
            dat = dat,

            group_col = "Group",

            group1 = group1,

            group2 = group2,

            covariates = covariates_use,

            robust = robust,

            fdr_cutoff = fdr_cutoff,

            logfc_cutoff = logfc_cutoff,

            verbose = verbose
        )

        de <- de_fit$results |>
            dplyr::mutate(
                Gene = as.character(gene_name)
            )

        design <- de_fit$design

        if (verbose) {
            cat("\nPseudobulk design matrix:\n")

            print(colnames(design))
        }
    }

    # Combine DE and expression evidence

    de <- de |>
        dplyr::left_join(
            expression_summary,

            by = "Gene"
        ) |>
        dplyr::mutate(
            CellType = celltype,

            Comparison = paste0(
                group2, "_vs_", group1
            ),

            Method = analysis_method,

            FDR = adj.P.Val,

            # Expression criteria
            PassPct = (
                !is.na(Max_pct) &

                Max_pct >= pct_expr_cutoff
            ),

            PassExpr = (
                !is.na(Max_mean) &

                Max_mean >= expr_cutoff
            ),

            # Statistical criteria
            PassFDR = (
                is.finite(FDR) & FDR >= 0 &
                FDR <= fdr_cutoff
            ),

            PassLogFC = (
                is.finite(logFC) &

                abs(logFC) >= logfc_cutoff
            ),

            PassAll = (
                PassPct &

                PassExpr &

                PassFDR &

                PassLogFC
            ),

            Direction = dplyr::case_when(
                PassAll &
                logFC > 0 ~

                    paste0("Up_", group2),

                PassAll &
                logFC < 0 ~

                    paste0("Up_", group1),

                TRUE ~ "NS"
            )
        ) |>
        dplyr::relocate(
            CellType,

            Comparison,

            Method,

            Gene,

            logFC,

            AveExpr,

            P.Value,

            FDR,

            Direction
        ) |>
        dplyr::arrange(
            FDR,

            dplyr::desc(abs(logFC))
        )

    # Generate summary

    direction_levels <- c(
        paste0("Up_", group1),

        "NS",

        paste0("Up_", group2)
    )

    direction_counts <- table(
        factor(
            de$Direction,

            levels = direction_levels
        )
    )

    summary_df <- data.frame(
        CellType = celltype,

        Comparison = paste0(
            group2, "_vs_", group1
        ),

        Method = analysis_method,

        N_cells = nrow(meta_i),

        N_group1 = length(group1_idx),

        N_group2 = length(group2_idx),

        N_studies = length(studies_use),

        N_matched_studies = length(
            matched_studies
        ),

        N_unmatched_studies = length(
            unmatched_studies
        ),

        Matched_studies_only = matched_studies_only,

        Study_adjustment_requested = adjust_study,

        Study_adjusted = study_adjusted,

        Design_rank = qr(design)$rank,

        Design_columns = ncol(design),

        Genes_input = nrow(data_i),

        Genes_tested = nrow(de),

        Genes_pass_pct = sum(de$PassPct),

        Genes_pass_expr = sum(de$PassExpr),

        Genes_pass_FDR = sum(de$PassFDR),

        Genes_pass_logFC = sum(de$PassLogFC),

        Genes_pass_all = sum(
            de$Direction != "NS"
        ),

        Group1_higher = as.integer(
            direction_counts[
                paste0("Up_", group1)
            ]
        ),

        NS = as.integer(
            direction_counts["NS"]
        ),

        Group2_higher = as.integer(
            direction_counts[
                paste0("Up_", group2)
            ]
        ),

        stringsAsFactors = FALSE
    )

    # Print results

    if (verbose) {
        cat("\n========================================\n")

        cat("Differential expression summary\n")

        cat("========================================\n")

        cat(
            "Total genes:",
            nrow(data_i), "\n"
        )

        cat(
            "Tested genes:",
            nrow(de), "\n"
        )

        cat(
            "Genes passing detection cutoff:",
            sum(de$PassPct), "\n"
        )

        cat(
            "Genes passing expression cutoff:",
            sum(de$PassExpr), "\n"
        )

        cat(
            "Genes passing FDR cutoff:",
            sum(de$PassFDR), "\n"
        )

        cat(
            "Genes passing logFC cutoff:",
            sum(de$PassLogFC), "\n"
        )

        cat(
            "Genes passing all criteria:",
            sum(de$Direction != "NS"), "\n"
        )

        cat("\n")

        print(direction_counts)

        cat("========================================\n")
    }

    # Return results

    expression_summary$CellType <- celltype

    list(
        results = de,

        expression = expression_summary,

        metadata = meta_i,

        studies = studies_use,

        matched_studies = matched_studies,

        unmatched_studies = unmatched_studies,

        study_table_original = study_tab_original,

        study_table = study_tab,

        method = analysis_method,

        group1 = group1,

        group2 = group2,

        matched_studies_only = matched_studies_only,

        adjust_study = adjust_study,

        study_adjusted = study_adjusted,

        pseudobulk_metadata = pb_meta,

        design = design,

        summary = summary_df,

        thresholds = list(
            pct_expr_cutoff = pct_expr_cutoff,

            expr_cutoff = expr_cutoff,

            fdr_cutoff = fdr_cutoff,

            logfc_cutoff = logfc_cutoff,

            expr_col = "Max_mean",

            pct_col = "Max_pct"
        )
    )
}


# Internal collector shared by the public edgeR collector and plotter.
.collect_pairwise_results <- function(
    de_list,
    name_sep,
    logfc_col,
    padj_col,
    allow_data_frames = FALSE,
    require_names = TRUE
) {
    if (!is.list(de_list) || length(de_list) == 0L) {
        stop("de_list must be a non-empty list of pairwise result objects.")
    }
    list_names <- names(de_list)
    if (is.null(list_names)) {
        if (require_names) {
            stop("de_list must be named so analyses can be identified.")
        }
        list_names <- paste0("Analysis_", seq_along(de_list))
    }
    if (length(list_names) != length(de_list) || anyNA(list_names) ||
        any(!nzchar(list_names)) || anyDuplicated(list_names)) {
        stop("de_list names must be unique, non-missing, and non-empty.")
    }

    collected <- lapply(seq_along(de_list), function(index) {
        analysis_name <- list_names[index]
        object <- de_list[[index]]
        is_pairwise_object <- is.list(object) &&
            "results" %in% names(object) && is.data.frame(object$results)
        if (is_pairwise_object) {
            result <- object$results
        } else if (allow_data_frames && is.data.frame(object)) {
            result <- object
        } else {
            stop(
                "'", analysis_name,
                "' does not look like an edgeR_pairwise result object."
            )
        }
        missing_statistics <- setdiff(c(logfc_col, padj_col), colnames(result))
        if (length(missing_statistics) > 0L) {
            stop(
                "Analysis '", analysis_name, "' is missing columns: ",
                paste(missing_statistics, collapse = ", ")
            )
        }
        if (!is.numeric(result[[logfc_col]]) ||
            !is.numeric(result[[padj_col]])) {
            stop(
                "Analysis '", analysis_name, "' must contain numeric ",
                logfc_col, " and ", padj_col, " columns."
            )
        }
        observed_padj <- result[[padj_col]][!is.na(result[[padj_col]])]
        if (any(!is.finite(observed_padj)) ||
            any(observed_padj < 0 | observed_padj > 1)) {
            stop(
                "Analysis '", analysis_name, "' contains invalid ",
                padj_col, " values; observed values must be finite and in [0, 1]."
            )
        }

        scalar_from_object <- function(field, fallback = NA_character_) {
            if (is_pairwise_object && field %in% names(object)) {
                value <- as.character(object[[field]])
                if (length(value) == 1L && !is.na(value) && nzchar(value)) {
                    return(value)
                }
            }
            if (field %in% colnames(result)) {
                value <- unique(as.character(result[[field]]))
                value <- value[!is.na(value) & nzchar(value)]
                if (length(value) == 1L) {
                    return(value)
                }
            }
            fallback
        }
        reference <- scalar_from_object("group1")
        if (is.na(reference)) {
            reference <- scalar_from_object("Reference")
        }
        comparison_group <- scalar_from_object("group2")
        if (is.na(comparison_group)) {
            comparison_group <- scalar_from_object("ComparisonGroup")
        }
        if (!allow_data_frames &&
            (is.na(reference) || is.na(comparison_group))) {
            stop(
                "Analysis '", analysis_name,
                "' must contain scalar group1 and group2 identifiers."
            )
        }
        comparison <- scalar_from_object("comparison")
        if (is.na(comparison)) {
            comparison <- scalar_from_object("Comparison")
        }
        if (is.na(comparison) && !is.na(reference) &&
            !is.na(comparison_group)) {
            comparison <- paste0(comparison_group, "_vs_", reference)
        }
        if (is.na(comparison)) {
            comparison <- analysis_name
        }

        parts <- strsplit(analysis_name, name_sep, fixed = TRUE)[[1]]
        sorting <- parts[1]
        result$Analysis <- analysis_name
        result$Reference <- reference
        result$ComparisonGroup <- comparison_group
        result$Comparison <- comparison
        result$Sorting <- sorting

        plotting_p <- result[[padj_col]]
        positive_p <- plotting_p[
            !is.na(plotting_p) & is.finite(plotting_p) & plotting_p > 0
        ]
        replacement <- if (length(positive_p) > 0L) {
            max(min(positive_p) / 10, .Machine$double.xmin)
        } else {
            .Machine$double.xmin
        }
        plotting_p[is.na(plotting_p)] <- 1
        plotting_p[plotting_p <= 0] <- replacement
        result$SignedSignificance <-
            -log10(plotting_p) * sign(result[[logfc_col]])
        result$GeneRowName <- rownames(result)
        rownames(result) <- NULL
        result
    })

    all_columns <- unique(unlist(lapply(collected, colnames), use.names = FALSE))
    collected <- lapply(collected, function(result) {
        missing_columns <- setdiff(all_columns, colnames(result))
        for (column in missing_columns) {
            result[[column]] <- NA
        }
        result[, all_columns, drop = FALSE]
    })
    output <- do.call(rbind, collected)
    rownames(output) <- NULL
    output
}


#' Collect named edgeR pairwise analyses into one result table
#'
#' Combine multiple [edgeR_pairwise()] return objects while recording analysis,
#' reference, comparison, and sorting identifiers. The function also calculates
#' a signed significance score, `-log10(FDR) * sign(logFC)`, for downstream
#' visualization. Positive values indicate higher expression in the comparison
#' group and negative values indicate higher expression in the reference group.
#'
#' @param de_list Non-empty named list of [edgeR_pairwise()] return objects.
#'   Every object must contain a data-frame `results` element with numeric `FDR`
#'   and `logFC` columns plus scalar `group1` and `group2` identifiers.
#' @param name_sep Non-empty character scalar separating fields in each analysis
#'   name. Text before the first separator is stored as `Sorting`; when the
#'   separator is absent, the complete analysis name is used.
#'
#' @return A data frame formed from all input result tables. Existing result
#'   columns are retained and the following columns are added or refreshed:
#'   `Analysis`, `Reference`, `ComparisonGroup`, `Comparison`, `Sorting`,
#'   `SignedSignificance`, and `GeneRowName`. Rows retain list and within-table
#'   order, and row names are reset.
#'
#' @details
#' FDR values must be missing or finite values in `[0, 1]`. Missing FDR values
#' are assigned a plotting value of one, while exact zeros use one tenth of the
#' smallest positive FDR across their own analysis, bounded below by machine
#' precision. These substitutions affect only `SignedSignificance`; the
#' original FDR column is unchanged. Result tables with different annotation
#' columns are combined by taking their union and filling absent fields with
#' `NA`.
#'
#' @examples
#' \dontrun{
#' combined <- collect_edgeR_pairwise(
#'     list(
#'         Myeloid__Treated_vs_Control = myeloid_result,
#'         Lymphoid__Treated_vs_Control = lymphoid_result
#'     )
#' )
#' head(combined)
#' }
#'
#' @export
collect_edgeR_pairwise <- function(de_list, name_sep = "__") {
    if (!is.character(name_sep) || length(name_sep) != 1L ||
        is.na(name_sep) || !nzchar(name_sep)) {
        stop("name_sep must be one non-empty character string.")
    }
    output <- .collect_pairwise_results(
        de_list = de_list,
        name_sep = name_sep,
        logfc_col = "logFC",
        padj_col = "FDR",
        allow_data_frames = FALSE,
        require_names = TRUE
    )
    output
}


# =============================================================================
# Normalization and feature selection
# =============================================================================


# =============================================================================
# Dimensionality reduction and clustering
# =============================================================================


# =============================================================================
# Visualization and export
# =============================================================================


#' Plot average expression versus fold change from edgeR results
#'
#' This MA plot shows each gene's logCPM and logFC. Positive logFC indicates
#' higher expression in group2 for the repository's pairwise edgeR results.
#' Up and Down classifications use FDR, absolute logFC, and optional logCPM
#' cutoffs. Non-significant genes are drawn behind significant genes.
#'
#' @param object [edgeR_pairwise()] output or results data frame with numeric
#'   `logFC`, `logCPM`, and `FDR` columns.
#' @param group1 Reference-group label. Defaults to the result object's
#'   `group1` or `"Group 1"` for a standalone table.
#' @param group2 Comparison-group label. Defaults to the result object's
#'   `group2` or `"Group 2"` for a standalone table.
#' @param fdr_cutoff Exclusive upper FDR threshold in [0, 1].
#' @param logfc_cutoff Inclusive minimum absolute log2 fold change.
#' @param logcpm_cutoff Inclusive minimum logCPM for significance, or
#'   `NULL` to omit the expression cutoff.
#' @param label_top Maximum number of significant genes labelled per direction,
#'   ordered by ascending FDR and then descending absolute logFC. Use zero
#'   to disable automatic labels.
#' @param label_genes Optional symbols, gene IDs, or row names to label
#'   regardless of significance.
#' @param gene_col Gene-symbol column. Gene IDs and row names provide fallbacks.
#' @param point_size Size of each gene point.
#' @param point_alpha Opacity of gene points.
#' @param label_size Text size of repelled gene labels.
#' @param cols Named colours for `Up`, `Down`, and `NS`.
#'   Defaults to [EDGER_MA_COLORS].
#' @param xlim,ylim Optional two-element display ranges for logCPM and logFC.
#'   Zooming retains the full plotting data and legend counts.
#' @param title Optional plot title. Defaults to group2 versus group1.
#' @param show_thresholds Whether to draw logFC and logCPM cutoff lines.
#' @param show_counts Whether to include classification counts in the legend.
#' @param seed Random seed for ggrepel label placement.
#' @return A ggplot object containing the plotted gene data and classifications.
#' @details Requires ggplot2, with ggrepel required when labelling is requested.
plot_edgeR_MA <- function(
    object,
    group1 = NULL,
    group2 = NULL,
    fdr_cutoff = 0.05,
    logfc_cutoff = 0.5,
    logcpm_cutoff = 1,
    label_top = 15,
    label_genes = NULL,
    gene_col = "gene_name",
    point_size = 1.4,
    point_alpha = 0.75,
    label_size = 3.5,
    cols = EDGER_MA_COLORS,
    xlim = NULL,
    ylim = NULL,
    title = NULL,
    show_thresholds = TRUE,
    show_counts = TRUE,
    seed = 1234
) {

    # --------------------------------------------------
    # 1. Check packages and parameters
    # --------------------------------------------------

    if (!requireNamespace("ggplot2", quietly = TRUE)) {
        stop("ggplot2 is required.")
    }

    if (!is.numeric(label_top) || length(label_top) != 1L ||
        !is.finite(label_top) || label_top < 0 || label_top != floor(label_top)) {
        stop("label_top must be a non-negative integer.")
    }

    if ((label_top > 0 || length(label_genes) > 0) &&
        !requireNamespace("ggrepel", quietly = TRUE)) {
        stop("ggrepel is required for gene labelling.")
    }

    if (!is.numeric(fdr_cutoff) ||
        length(fdr_cutoff) != 1L ||
        !is.finite(fdr_cutoff) ||
        fdr_cutoff < 0 ||
        fdr_cutoff > 1) {
        stop("fdr_cutoff must be between 0 and 1.")
    }

    if (!is.numeric(logfc_cutoff) ||
        length(logfc_cutoff) != 1L ||
        !is.finite(logfc_cutoff) ||
        logfc_cutoff < 0) {
        stop("logfc_cutoff must be non-negative.")
    }

    if (!is.null(logcpm_cutoff)) {

        if (!is.numeric(logcpm_cutoff) ||
            length(logcpm_cutoff) != 1L ||
            !is.finite(logcpm_cutoff)) {
            stop("logcpm_cutoff must be NULL or a finite number.")
        }
    }

    if (!all(c("Up", "Down", "NS") %in% names(cols))) {
        stop("cols must contain named colours: Up, Down and NS.")
    }

    # --------------------------------------------------
    # 2. Extract edgeR results
    # --------------------------------------------------

    if (is.data.frame(object)) {

        dat <- as.data.frame(object)

    } else if (is.list(object) &&
               is.data.frame(object$results)) {

        dat <- as.data.frame(object$results)

        if (is.null(group1)) {
            group1 <- object$group1
        }

        if (is.null(group2)) {
            group2 <- object$group2
        }

    } else {

        stop(
            "Provide an edgeR result object ",
            "or its results data.frame."
        )
    }

    if (is.null(group1)) group1 <- "Group 1"
    if (is.null(group2)) group2 <- "Group 2"

    required <- c("logFC", "logCPM", "FDR")

    missing_cols <- setdiff(required, colnames(dat))

    if (length(missing_cols)) {
        stop(
            "Missing columns: ",
            paste(missing_cols, collapse = ", ")
        )
    }

    if (!all(vapply(dat[required], is.numeric, logical(1)))) {
        stop("logFC, logCPM and FDR must be numeric.")
    }

    # --------------------------------------------------
    # 3. Prepare gene symbols
    # --------------------------------------------------

    if (gene_col %in% colnames(dat)) {

        dat$Symbol <- as.character(dat[[gene_col]])

    } else if ("gene_id" %in% colnames(dat)) {

        dat$Symbol <- as.character(dat$gene_id)

    } else {

        dat$Symbol <- rownames(dat)
    }

    missing_symbol <- is.na(dat$Symbol) |
        dat$Symbol == ""

    fallback <- if ("gene_id" %in% colnames(dat)) {
        as.character(dat$gene_id)
    } else {
        rownames(dat)
    }

    dat$Symbol[missing_symbol] <- fallback[missing_symbol]
    missing_symbol <- is.na(dat$Symbol) | dat$Symbol == ""
    dat$Symbol[missing_symbol] <- rownames(dat)[missing_symbol]

    # Unique identifier for each result row
    dat$.plot_id <- seq_len(nrow(dat))

    # --------------------------------------------------
    # 4. Remove invalid expression and logFC values
    # --------------------------------------------------

    dat <- dat[
        is.finite(dat$logFC) &
        is.finite(dat$logCPM),
        ,
        drop = FALSE
    ]

    if (!nrow(dat)) {
        stop("No valid genes available for plotting.")
    }

    # --------------------------------------------------
    # 5. Reclassify DE genes
    # --------------------------------------------------

    significant <- is.finite(dat$FDR) &
        dat$FDR < fdr_cutoff

    # Additional average expression cutoff
    if (!is.null(logcpm_cutoff)) {

        significant <- significant &
            dat$logCPM >= logcpm_cutoff
    }

    # Positive logFC = higher in group2
    # Negative logFC = higher in group1

    dat$Direction <- "NS"

    dat$Direction[
        significant &
        dat$logFC > 0 &
        dat$logFC >= logfc_cutoff
    ] <- "Up"

    dat$Direction[
        significant &
        dat$logFC < 0 &
        dat$logFC <= -logfc_cutoff
    ] <- "Down"

    dat$Direction <- factor(
        dat$Direction,
        levels = c("NS", "Down", "Up")
    )

    # Plot NS genes first, significant genes on top
    dat <- dat[
        order(dat$Direction),
        ,
        drop = FALSE
    ]

    # --------------------------------------------------
    # 6. Count DE genes
    # --------------------------------------------------

    n_up <- sum(dat$Direction == "Up")
    n_down <- sum(dat$Direction == "Down")
    n_ns <- sum(dat$Direction == "NS")

    if (show_counts) {

        legend_labels <- c(
            Up = paste0(
                group2, " higher (", n_up, ")"
            ),
            Down = paste0(
                group1, " higher (", n_down, ")"
            ),
            NS = paste0(
                "NS (", n_ns, ")"
            )
        )

    } else {

        legend_labels <- c(
            Up = paste0(group2, " higher"),
            Down = paste0(group1, " higher"),
            NS = "NS"
        )
    }

    # --------------------------------------------------
    # 7. Select genes for labelling
    # --------------------------------------------------

    select_top <- function(direction) {

        tmp <- dat[
            dat$Direction == direction,
            ,
            drop = FALSE
        ]

        # Prioritize FDR, followed by absolute logFC
        tmp <- tmp[
            order(tmp$FDR, -abs(tmp$logFC)),
            ,
            drop = FALSE
        ]

        head(tmp, label_top)
    }

    label_df <- dat[FALSE, , drop = FALSE]

    if (label_top > 0) {

        label_df <- rbind(
            select_top("Up"),
            select_top("Down")
        )
    }

    # Add manually selected genes
    # These can include non-significant genes

    if (length(label_genes) > 0) {

        matched <- dat$Symbol %in% label_genes

        if ("gene_id" %in% colnames(dat)) {

            matched <- matched |
                dat$gene_id %in% label_genes
        }

        matched <- matched |
            rownames(dat) %in% label_genes

        label_df <- rbind(
            label_df,
            dat[matched, , drop = FALSE]
        )
    }

    # Remove duplicated result rows
    label_df <- label_df[
        !duplicated(label_df$.plot_id),
        ,
        drop = FALSE
    ]

    # --------------------------------------------------
    # 8. Prepare plot title
    # --------------------------------------------------

    if (is.null(title)) {
        title <- paste(group2, "vs", group1)
    }

    # --------------------------------------------------
    # 9. Initialize MA plot
    # --------------------------------------------------

    p <- ggplot2::ggplot(
        dat,
        ggplot2::aes(
            x = logCPM,
            y = logFC,
            colour = Direction
        )
    ) +

        ggplot2::geom_hline(
            yintercept = 0,
            colour = "grey45",
            linewidth = 0.4
        )

    # --------------------------------------------------
    # 10. Add logFC and logCPM threshold lines
    # --------------------------------------------------

    if (show_thresholds && logfc_cutoff > 0) {

        p <- p +

            ggplot2::geom_hline(
                yintercept = c(
                    -logfc_cutoff,
                    logfc_cutoff
                ),
                linetype = "dashed",
                colour = "grey55",
                linewidth = 0.4
            )
    }

    if (show_thresholds && !is.null(logcpm_cutoff)) {

        p <- p +

            ggplot2::geom_vline(
                xintercept = logcpm_cutoff,
                linetype = "dashed",
                colour = "grey55",
                linewidth = 0.4
            )
    }

    # --------------------------------------------------
    # 11. Add points and plot styling
    # --------------------------------------------------

    p <- p +

        ggplot2::geom_point(
            size = point_size,
            alpha = point_alpha,
            stroke = 0
        ) +

        ggplot2::scale_colour_manual(
            values = cols,
            breaks = c("Up", "Down", "NS"),
            labels = function(breaks) unname(legend_labels[breaks]),
            drop = FALSE
        ) +

        ggplot2::labs(
            title = title,
            x = expression(Average~log[2]~CPM),
            y = expression(log[2]~fold~change),
            colour = NULL
        ) +

        ggplot2::theme_classic(base_size = 12) +

        ggplot2::theme(

            plot.title = ggplot2::element_text(
                size = 14,
                face = "bold",
                hjust = 0.5,
                colour = "black"
            ),

            axis.title = ggplot2::element_text(
                size = 12,
                colour = "black"
            ),

            axis.text = ggplot2::element_text(
                size = 11,
                colour = "black"
            ),

            axis.line = ggplot2::element_line(
                linewidth = 0.5,
                colour = "black"
            ),

            axis.ticks = ggplot2::element_line(
                linewidth = 0.5,
                colour = "black"
            ),

            legend.position = "top",

            legend.text = ggplot2::element_text(
                size = 10,
                colour = "black"
            ),

            legend.title = ggplot2::element_blank(),

            plot.margin = ggplot2::margin(
                10, 15, 10, 10
            )
        ) +

        ggplot2::guides(
            colour = ggplot2::guide_legend(
                override.aes = list(
                    size = 3,
                    alpha = 1
                )
            )
        )

    # --------------------------------------------------
    # 12. Add gene labels
    # --------------------------------------------------

    if (nrow(label_df) > 0) {

        p <- p +

            ggrepel::geom_text_repel(
                data = label_df,
                ggplot2::aes(label = Symbol),
                colour = "black",
                size = label_size,
                fontface = "italic",
                box.padding = 0.4,
                point.padding = 0.2,
                segment.colour = "grey55",
                segment.size = 0.3,
                min.segment.length = 0,
                max.overlaps = Inf,
                seed = seed,
                show.legend = FALSE
            )
    }

    # --------------------------------------------------
    # 13. Set axis limits without removing data
    # --------------------------------------------------

    p <- p +

        ggplot2::coord_cartesian(
            xlim = xlim,
            ylim = ylim
        )

    return(p)
}


#' Plot average expression versus fold change for limma results
#'
#' @param de limma topTable data frame or a list with a `results` data frame,
#'   such as [run_scrna_limma_pairwise()] or [limma_voom_pairwise()] output.
#'   Requires numeric `AveExpr`, `logFC`, and `FDR` or `adj.P.Val`.
#' @param group1,group2 Reference and comparison labels. If omitted, use the
#'   labels from `de` when available. Positive logFC favours group2.
#' @param title Plot title. Defaults to group2 versus group1.
#' @param pct_expr_cutoff Minimum detection fraction in [0, 1], or NULL.
#'   If the requested filter lacks a detection column, warn and skip it.
#' @param expr_cutoff Minimum expression in the selected column, or NULL.
#' @param fdr_cutoff Maximum FDR for a directional call.
#' @param logfc_cutoff Minimum absolute log2 fold change for a directional call.
#' @param pct_col Numeric detection-fraction column. Defaults to Max_pct, or
#'   the larger of Pct_group1 and Pct_group2 when both are available.
#' @param expr_col Numeric expression column. Defaults to Max_mean, the
#'   larger group mean when available, or AveExpr.
#' @param gene_col Gene label column. If omitted, checks known gene name
#'   columns before falling back to row names.
#' @param top_n Maximum automatic labels per direction. Zero disables them.
#' @param label_genes Optional gene labels to include regardless of filters.
#' @param label_by Rank automatic labels by absolute logFC or FDR.
#' @param exclude_ig_labels,exclude_mt_labels,exclude_ribo_labels Whether to
#'   exclude immunoglobulin, mitochondrial, or ribosomal genes from automatic
#'   labels, respectively.
#' @param color_up,color_down,color_ns Point colours for higher in group2,
#'   higher in group1, and unclassified genes. Defaults use EDGER_MA_COLORS.
#' @param point_size,point_alpha Point size and opacity.
#' @param label_size Size of repelled gene labels.
#' @param base_size,base_family Base theme font size and family.
#' @param show_counts Include direction counts in the legend.
#' @param show_zero_line Draw the zero fold-change line.
#' @param show_cutoff_lines Draw fold-change cutoffs and, when applicable,
#'   the expression cutoff if it uses the x-axis column.
#' @param show_subtitle Display active thresholds beneath the title.
#' @param xlim,ylim Optional coordinate ranges for visual zooming.
#' @param save Optional output filename passed to ggplot2::ggsave().
#' @param width,height Figure dimensions in inches when saving.
#' @param dpi Resolution for raster export.
#' @param verbose Print counts and report missing requested gene labels.
#' @return A ggplot with attributes `DE_summary` (one-row filter and
#'   direction counts), `DE_table` (plotted rows and filter flags),
#'   `DE_labels` (labelled rows), and `DE_thresholds` (thresholds and
#'   selected columns). Requires ggplot2 and ggrepel when drawing labels.
#' @export
plot_limma_MA <- function(
    de,
    group1 = "Group 1",
    group2 = "Group 2",
    title = NULL,

    # DE thresholds
    pct_expr_cutoff = NULL,
    expr_cutoff = 0.20,
    fdr_cutoff = 0.05,
    logfc_cutoff = 0.10,

    # Expression columns
    pct_col = NULL,
    expr_col = NULL,

    # Gene annotation
    gene_col = NULL,
    top_n = 8,
    label_genes = NULL,
    label_by = c("logFC", "FDR"),

    exclude_ig_labels = TRUE,
    exclude_mt_labels = FALSE,
    exclude_ribo_labels = FALSE,

    # Colors
    color_up = EDGER_MA_COLORS[["Up"]],
    color_down = EDGER_MA_COLORS[["Down"]],
    color_ns = EDGER_MA_COLORS[["NS"]],

    # Plot appearance
    point_size = 0.8,
    point_alpha = 0.7,
    label_size = 3,
    base_size = 11,
    base_family = "sans",

    # Plot options
    show_counts = TRUE,
    show_zero_line = TRUE,
    show_cutoff_lines = TRUE,
    show_subtitle = TRUE,
    xlim = NULL,
    ylim = NULL,

    # Save
    save = NULL,
    width = 7,
    height = 5.5,
    dpi = 300,

    verbose = TRUE
) {
    # Check packages and parameters

    if (!requireNamespace("ggplot2", quietly = TRUE)) {
        stop("Package 'ggplot2' is required.")
    }

    label_by <- match.arg(label_by)

    check_cutoff <- function(x, name, lower = 0, upper = Inf) {
        if (is.null(x)) {
            return(invisible(NULL))
        }

        if (
            !is.numeric(x) ||
            length(x) != 1L ||
            !is.finite(x) ||
            x < lower ||
            x > upper
        ) {
            stop("Invalid ", name, ".")
        }
    }

    check_cutoff(
        pct_expr_cutoff,
        "pct_expr_cutoff",
        upper = 1
    )

    check_cutoff(
        expr_cutoff,
        "expr_cutoff",
        lower = -Inf
    )

    check_cutoff(
        fdr_cutoff,
        "fdr_cutoff",
        upper = 1
    )

    check_cutoff(
        logfc_cutoff,
        "logfc_cutoff"
    )

    if (
        is.null(fdr_cutoff) ||
        is.null(logfc_cutoff)
    ) {
        stop("fdr_cutoff and logfc_cutoff cannot be NULL.")
    }

    if (
        length(top_n) != 1L ||
        !is.numeric(top_n) ||
        !is.finite(top_n) ||
        top_n < 0 ||
        top_n != floor(top_n)
    ) {
        stop("top_n must be a non-negative integer.")
    }

    # Extract limma DE results

    if (is.data.frame(de)) {
        dat <- as.data.frame(de)

    } else if (
        is.list(de) &&
        is.data.frame(de$results)
    ) {
        dat <- as.data.frame(de$results)

        # Retrieve comparison groups automatically
        if (
            missing(group1) &&
            !is.null(de$group1)
        ) {
            group1 <- de$group1
        }

        if (
            missing(group2) &&
            !is.null(de$group2)
        ) {
            group2 <- de$group2
        }

    } else {
        stop(
            "de must be a data frame ",
            "or a list containing $results."
        )
    }

    if (
        length(group1) != 1L ||
        length(group2) != 1L ||
        anyNA(c(group1, group2)) ||
        identical(as.character(group1), as.character(group2))
    ) {
        stop("group1 and group2 must be distinct group names.")
    }

    # Validate required columns

    required_columns <- c(
        "AveExpr",
        "logFC"
    )

    missing_columns <- setdiff(
        required_columns,
        colnames(dat)
    )

    if (length(missing_columns) > 0) {
        stop(
            "Missing columns: ",
            paste(missing_columns, collapse = ", ")
        )
    }

    # Automatically identify FDR column
    fdr_col <- if ("FDR" %in% colnames(dat)) {
        "FDR"

    } else if ("adj.P.Val" %in% colnames(dat)) {
        "adj.P.Val"

    } else {
        stop("Cannot find FDR or adj.P.Val.")
    }

    numeric_columns <- c(
        "AveExpr",
        "logFC",
        fdr_col
    )

    if (!all(vapply(
        dat[numeric_columns],
        is.numeric,
        logical(1)
    ))) {
        stop("AveExpr, logFC and FDR must be numeric.")
    }

    if (!nrow(dat)) stop("No genes are available for plotting.")
    dat$PlotFDR <- dat[[fdr_col]]

    # Identify detection-frequency column

    pct_filter_applied <- FALSE

    if (is.null(pct_col)) {
        if ("Max_pct" %in% colnames(dat)) {
            pct_col <- "Max_pct"

        } else if (
            all(
                c("Pct_group1", "Pct_group2") %in%
                    colnames(dat)
            )
        ) {
            dat$Max_pct <- pmax(
                dat$Pct_group1,
                dat$Pct_group2
            )

            pct_col <- "Max_pct"
        }
    }

    # Check whether detection filtering is requested
    if (!is.null(pct_expr_cutoff)) {
        if (
            !is.null(pct_col) &&
            pct_col %in% colnames(dat)
        ) {
            if (!is.numeric(dat[[pct_col]])) {
                stop("Detection-frequency column must be numeric.")
            }

            dat$PlotPct <- dat[[pct_col]]

            valid_pct <- dat$PlotPct[
                !is.na(dat$PlotPct)
            ]

            if (length(valid_pct) == 0L) {
                stop("Detection-frequency column contains only NA.")
            }

            if (any(
                !is.finite(valid_pct) |
                valid_pct < 0 |
                valid_pct > 1
            )) {
                stop(
                    "Detection frequency must be between 0 and 1."
                )
            }

            pct_filter_applied <- TRUE

        } else {
            warning(
                "pct_expr_cutoff was provided, but no detection ",
                "frequency column was found. ",
                "Detection-frequency filtering will be skipped."
            )
        }
    }

    # Identify average expression column

    expr_filter_applied <- !is.null(expr_cutoff)

    if (expr_filter_applied) {
        if (is.null(expr_col)) {
            if ("Max_mean" %in% colnames(dat)) {
                expr_col <- "Max_mean"

            } else if (
                all(
                    c("Mean_group1", "Mean_group2") %in%
                        colnames(dat)
                )
            ) {
                dat$Max_mean <- pmax(
                    dat$Mean_group1,
                    dat$Mean_group2
                )

                expr_col <- "Max_mean"

            } else {
                expr_col <- "AveExpr"
            }
        }

        if (!expr_col %in% colnames(dat)) {
            stop("Expression column not found: ", expr_col)
        }

        if (!is.numeric(dat[[expr_col]])) {
            stop("Expression column must be numeric.")
        }

        dat$PlotExpr <- dat[[expr_col]]
    }

    # Identify gene names

    if (is.null(gene_col)) {
        gene_candidates <- intersect(
            c(
                "Gene",
                "gene",
                "Symbol",
                "symbol",
                "gene_name",
                "GeneName",
                "gene_symbol",
                "GeneSymbol"
            ),
            colnames(dat)
        )

        if (length(gene_candidates) > 0) {
            gene_col <- gene_candidates[1]
        }
    }

    if (is.null(gene_col)) {
        dat$GeneLabel <- rownames(dat)

    } else {
        if (!gene_col %in% colnames(dat)) {
            stop("Gene column not found: ", gene_col)
        }

        dat$GeneLabel <- as.character(
            dat[[gene_col]]
        )
    }

    # Remove invalid plotting values

    n_input <- nrow(dat)

    dat <- dat[
        is.finite(dat$AveExpr) &
        is.finite(dat$logFC),
        ,
        drop = FALSE
    ]

    if (nrow(dat) == 0) {
        stop("No valid genes available for plotting.")
    }

    # Apply expression criteria

    # By default, all genes pass optional filters
    dat$PassPct <- TRUE
    dat$PassExpr <- TRUE

    # Detection frequency
    if (pct_filter_applied) {
        dat$PassPct <- (
            is.finite(dat$PlotPct) &
            dat$PlotPct >= pct_expr_cutoff
        )
    }

    # Average expression
    if (expr_filter_applied) {
        dat$PassExpr <- (
            is.finite(dat$PlotExpr) &
            dat$PlotExpr >= expr_cutoff
        )
    }

    dat$PassExpression <- (
        dat$PassPct &
        dat$PassExpr
    )

    # Apply statistical criteria

    dat$PassFDR <- (
        is.finite(dat$PlotFDR) &
        dat$PlotFDR >= 0 &
        dat$PlotFDR <= fdr_cutoff
    )

    dat$PassLogFC <- (
        abs(dat$logFC) >= logfc_cutoff
    )

    dat$PassSignificance <- (
        dat$PassFDR &
        dat$PassLogFC
    )

    dat$Significant <- (
        dat$PassExpression &
        dat$PassSignificance & dat$logFC != 0
    )

    # Define differential expression direction

    label_down <- paste0(group1, " higher")
    label_up <- paste0(group2, " higher")

    direction_levels <- c(
        label_down,
        "NS",
        label_up
    )

    dat$Direction <- "NS"

    dat$Direction[
        dat$Significant &
        dat$logFC > 0
    ] <- label_up

    dat$Direction[
        dat$Significant &
        dat$logFC < 0
    ] <- label_down

    dat$Direction <- factor(
        dat$Direction,
        levels = direction_levels
    )

    # Summarize DE gene numbers

    direction_counts <- table(dat$Direction)

    n_down <- as.integer(
        direction_counts[label_down]
    )

    n_ns <- as.integer(
        direction_counts["NS"]
    )

    n_up <- as.integer(
        direction_counts[label_up]
    )

    legend_labels <- direction_levels

    if (show_counts) {
        legend_labels <- paste0(
            direction_levels,
            " (",
            format(
                as.integer(direction_counts),
                big.mark = ",",
                trim = TRUE
            ),
            ")"
        )
    }

    colors <- stats::setNames(
        c(
            color_down,
            color_ns,
            color_up
        ),
        direction_levels
    )

    # Plot NS genes first, then significant genes
    dat <- dat[
        order(dat$Direction != "NS"),
        ,
        drop = FALSE
    ]

    # Prepare automatic gene labels

    label_candidates <- dat[
        dat$Direction != "NS" &
        !is.na(dat$GeneLabel) &
        nzchar(dat$GeneLabel),
        ,
        drop = FALSE
    ]

    # Exclude immunoglobulin genes from automatic labels
    if (exclude_ig_labels) {
        label_candidates <- label_candidates[
            !grepl(
                "^Ig[hkli]|^Igj$|^Jchain$",
                label_candidates$GeneLabel,
                ignore.case = TRUE
            ),
            ,
            drop = FALSE
        ]
    }

    # Exclude mitochondrial genes from automatic labels
    if (exclude_mt_labels) {
        label_candidates <- label_candidates[
            !grepl(
                "^mt-",
                label_candidates$GeneLabel,
                ignore.case = TRUE
            ),
            ,
            drop = FALSE
        ]
    }

    # Exclude cytosolic ribosomal protein genes from labels
    if (exclude_ribo_labels) {
        label_candidates <- label_candidates[
            !grepl(
                "^Rp[sl][0-9]|^Rpsa$",
                label_candidates$GeneLabel,
                ignore.case = TRUE
            ),
            ,
            drop = FALSE
        ]
    }

    # Select top genes from each direction

    label_dat <- dat[0, , drop = FALSE]

    if (
        top_n > 0 &&
        nrow(label_candidates) > 0
    ) {
        top_down <- label_candidates[
            label_candidates$Direction == label_down,
            ,
            drop = FALSE
        ]

        top_up <- label_candidates[
            label_candidates$Direction == label_up,
            ,
            drop = FALSE
        ]

        if (label_by == "logFC") {
            top_down <- top_down[
                order(
                    top_down$logFC,
                    top_down$PlotFDR
                ),
                ,
                drop = FALSE
            ]

            top_up <- top_up[
                order(
                    -top_up$logFC,
                    top_up$PlotFDR
                ),
                ,
                drop = FALSE
            ]

        } else if (label_by == "FDR") {
            top_down <- top_down[
                order(
                    top_down$PlotFDR,
                    -abs(top_down$logFC)
                ),
                ,
                drop = FALSE
            ]

            top_up <- top_up[
                order(
                    top_up$PlotFDR,
                    -abs(top_up$logFC)
                ),
                ,
                drop = FALSE
            ]
        }

        label_dat <- rbind(
            head(top_down, top_n),
            head(top_up, top_n)
        )
    }

    # Add manually selected genes

    if (!is.null(label_genes)) {
        manual_labels <- dat[
            dat$GeneLabel %in% label_genes,
            ,
            drop = FALSE
        ]

        label_dat <- rbind(
            label_dat,
            manual_labels
        )

        missing_labels <- setdiff(
            label_genes,
            dat$GeneLabel
        )

        if (
            verbose &&
            length(missing_labels) > 0
        ) {
            message(
                "Requested genes not found: ",
                paste(missing_labels, collapse = ", ")
            )
        }
    }

    label_dat <- label_dat[
        !duplicated(label_dat$GeneLabel),
        ,
        drop = FALSE
    ]

    # Prepare title and subtitle

    if (is.null(title)) {
        title <- paste(
            group2,
            "vs",
            group1
        )
    }

    statistical_text <- paste0(
        "FDR <= ", fdr_cutoff,
        " | |logFC| >= ", logfc_cutoff
    )

    expression_text <- character(0)

    if (pct_filter_applied) {
        expression_text <- c(
            expression_text,
            paste0(
                pct_col,
                " >= ",
                pct_expr_cutoff * 100,
                "%"
            )
        )
    }

    if (expr_filter_applied) {
        expression_text <- c(
            expression_text,
            paste0(
                expr_col,
                " >= ",
                expr_cutoff
            )
        )
    }

    subtitle <- NULL

    if (show_subtitle) {
        subtitle <- statistical_text

        if (length(expression_text) > 0) {
            subtitle <- paste(
                statistical_text,
                paste(
                    expression_text,
                    collapse = " | "
                ),
                sep = "\n"
            )
        }
    }

    # Initialize MA plot

    p <- ggplot2::ggplot(
        dat,
        ggplot2::aes(
            x = AveExpr,
            y = logFC
        )
    )

    # Zero line
    if (show_zero_line) {
        p <- p +
            ggplot2::geom_hline(
                yintercept = 0,
                color = "grey40",
                linewidth = 0.4
            )
    }

    # Add cutoff lines

    if (show_cutoff_lines) {
        # logFC thresholds
        if (logfc_cutoff > 0) {
            p <- p +
                ggplot2::geom_hline(
                    yintercept = c(
                        -logfc_cutoff,
                        logfc_cutoff
                    ),
                    linetype = "dashed",
                    color = "grey55",
                    linewidth = 0.35
                )
        }

        # Only draw a vertical expression threshold
        # when filtering is based on the x-axis variable
        if (
            expr_filter_applied &&
            identical(expr_col, "AveExpr")
        ) {
            p <- p +
                ggplot2::geom_vline(
                    xintercept = expr_cutoff,
                    linetype = "dashed",
                    color = "grey55",
                    linewidth = 0.35
                )
        }
    }

    # Add gene points

    p <- p +
        ggplot2::geom_point(
            ggplot2::aes(
                color = Direction
            ),
            size = point_size,
            alpha = point_alpha
        ) +
        ggplot2::scale_color_manual(
            values = colors,
            breaks = direction_levels,
            labels = legend_labels,
            drop = FALSE
        )

    # Add gene labels

    if (nrow(label_dat) > 0) {
        if (!requireNamespace("ggrepel", quietly = TRUE)) {
            stop("Package 'ggrepel' is required for gene labels.")
        }
        p <- p +
            ggrepel::geom_text_repel(
                data = label_dat,

                ggplot2::aes(
                    label = GeneLabel
                ),

                size = label_size,
                color = "black",
                fontface = "italic",
                family = base_family,

                box.padding = 0.4,
                point.padding = 0.2,

                segment.color = "grey60",
                segment.size = 0.25,

                min.segment.length = 0,
                max.overlaps = Inf,

                force = 1.5,
                seed = 1234,

                show.legend = FALSE
            )
    }

    # Plot theme

    p <- p +
        ggplot2::labs(
            title = title,
            subtitle = subtitle,
            x = "Average log2 expression",
            y = expression(log[2] * " fold change"),
            color = NULL
        ) +
        ggplot2::coord_cartesian(
            xlim = xlim,
            ylim = ylim
        ) +
        ggplot2::theme_classic(
            base_size = base_size,
            base_family = base_family
        ) +
        ggplot2::theme(
            plot.title = ggplot2::element_text(
                face = "bold",
                size = base_size + 2,
                hjust = 0.5
            ),

            plot.subtitle = ggplot2::element_text(
                size = base_size - 2,
                color = "grey40",
                hjust = 0.5
            ),

            axis.title = ggplot2::element_text(
                color = "black",
                size = base_size
            ),

            axis.text = ggplot2::element_text(
                color = "black",
                size = base_size - 1
            ),

            axis.line = ggplot2::element_line(
                color = "black",
                linewidth = 0.5
            ),

            axis.ticks = ggplot2::element_line(
                color = "black",
                linewidth = 0.4
            ),

            legend.position = "top",

            legend.text = ggplot2::element_text(
                size = base_size - 2
            ),

            legend.key = ggplot2::element_blank(),

            panel.grid = ggplot2::element_blank(),

            plot.margin = ggplot2::margin(
                8, 10, 8, 8
            )
        ) +
        ggplot2::guides(
            color = ggplot2::guide_legend(
                override.aes = list(
                    size = 3,
                    alpha = 1
                )
            )
        )

    # Generate summary

    summary_df <- data.frame(
        Comparison = paste0(
            group2,
            "_vs_",
            group1
        ),

        Genes_input = n_input,
        Genes_plotted = nrow(dat),

        Pass_detection = sum(dat$PassPct),
        Pass_expression = sum(dat$PassExpr),

        Pass_expression_filters = sum(
            dat$PassExpression
        ),

        Pass_FDR = sum(dat$PassFDR),
        Pass_logFC = sum(dat$PassLogFC),

        Pass_all_filters = n_down + n_up,

        Group1_higher = n_down,
        NS = n_ns,
        Group2_higher = n_up,

        Detection_filter_applied = pct_filter_applied,
        Expression_filter_applied = expr_filter_applied,

        stringsAsFactors = FALSE
    )

    # Print summary

    if (verbose) {
        message(
            "\n============================================"
        )

        message("Limma MA plot")

        message(
            "============================================"
        )

        message(
            "Comparison:      ",
            group2, " vs ", group1
        )

        message(
            "Genes plotted:   ",
            format(nrow(dat), big.mark = ",")
        )

        message(
            "FDR cutoff:      ",
            fdr_cutoff
        )

        message(
            "logFC cutoff:    ",
            logfc_cutoff
        )

        if (pct_filter_applied) {
            message(
                "Detection cutoff: ",
                pct_expr_cutoff * 100,
                "% (", pct_col, ")"
            )

        } else {
            message(
                "Detection cutoff: Not applied"
            )
        }

        if (expr_filter_applied) {
            message(
                "Expression cutoff: ",
                expr_cutoff,
                " (", expr_col, ")"
            )

        } else {
            message(
                "Expression cutoff: Not applied"
            )
        }

        message("")

        message(
            "Genes passing expression filters: ",
            sum(dat$PassExpression)
        )

        message(
            "Genes passing statistical filters: ",
            sum(dat$PassSignificance)
        )

        message(
            "Genes passing all filters: ",
            n_down + n_up
        )

        message("")

        message(label_down, ": ", n_down)
        message("NS: ", n_ns)
        message(label_up, ": ", n_up)

        message("")

        message(
            "Genes labeled: ",
            nrow(label_dat)
        )

        message(
            "============================================\n"
        )
    }

    # Save plot

    if (!is.null(save)) {
        dir.create(
            dirname(save),
            recursive = TRUE,
            showWarnings = FALSE
        )

        ggplot2::ggsave(
            filename = save,
            plot = p,
            width = width,
            height = height,
            units = "in",
            dpi = dpi,
            bg = "white"
        )
    }

    # Attach additional information to ggplot object

    attr(p, "DE_summary") <- summary_df

    attr(p, "DE_table") <- dat

    attr(p, "DE_labels") <- label_dat

    attr(p, "DE_thresholds") <- list(
        pct_expr_cutoff = pct_expr_cutoff,
        expr_cutoff = expr_cutoff,
        fdr_cutoff = fdr_cutoff,
        logfc_cutoff = logfc_cutoff,

        pct_col = pct_col,
        expr_col = expr_col,

        pct_filter_applied = pct_filter_applied,
        expr_filter_applied = expr_filter_applied
    )

    return(p)
}



#' Plot a principal-component analysis of bulk or pseudobulk RNA-seq samples
#'
#' Prepare a validated featureCounts project for exploratory sample-level PCA,
#' optionally filter low-expression genes with [edgeR::filterByExpr()], apply
#' TMM library normalization, select the most variable log2-CPM genes, and
#' create a publication-style `ggplot2` scatter plot. Optional shapes, convex
#' hulls, sample labels, custom factor orders, palettes, and figure export are
#' supported.
#'
#' @param dat A `featurecounts_project`-like named list containing `counts`, a
#'   numeric gene-by-sample raw-count matrix, and `metadata`, a data frame whose
#'   row names are identical to the count-matrix column names and order.
#' @param color_by Character scalar. Metadata column used to colour samples and,
#'   when `filter_genes = TRUE`, define biological groups for
#'   [edgeR::filterByExpr()].
#' @param shape_by `NULL` or a character scalar. Optional metadata column used
#'   to map plotting symbols.
#' @param subset An optional unquoted logical expression evaluated within
#'   `dat$metadata`, for example `Tissue == "Lung" & Condition != "Control"`.
#'   Missing results are treated as `FALSE`. The default retains every sample.
#' @param n_variable_genes Positive integer. Maximum number of genes with the
#'   largest variance in log2 CPM to use as PCA features.
#' @param filter_genes Logical scalar. Whether to remove low-expression genes
#'   using [edgeR::filterByExpr()] with `color_by` as its grouping factor.
#' @param normalize Logical scalar. Whether to calculate TMM normalization
#'   factors and use normalized library sizes for log2-CPM calculation.
#' @param pc_x,pc_y Distinct positive integers identifying the principal
#'   components to plot on the horizontal and vertical axes.
#' @param point_size Positive numeric scalar controlling point size.
#' @param point_alpha Numeric scalar between zero and one controlling point
#'   transparency.
#' @param hull Logical scalar. Whether to draw filled convex hulls around colour
#'   groups having at least three samples and three unique coordinate pairs.
#' @param hull_alpha Numeric scalar between zero and one controlling convex-hull
#'   fill transparency.
#' @param hull_linewidth Non-negative numeric scalar controlling convex-hull
#'   border width.
#' @param label_samples Logical scalar. Whether to label individual samples with
#'   `ggrepel`; this option requires the `ggrepel` package.
#' @param label_col Character scalar. Column in the assembled PCA data used for
#'   labels. The default `"SampleName"` falls back to count-matrix sample names
#'   when that metadata column is absent.
#' @param color_order `NULL` or a unique character vector giving the desired
#'   order of colour groups. Every observed group must be included.
#' @param shape_order `NULL` or a unique character vector giving the desired
#'   order of shape groups. Every observed group must be included.
#' @param colors `NULL` or a character vector of colours. An unnamed vector is
#'   assigned in `color_order`; a named vector must contain every observed
#'   colour group. By default, `BULK_PCA_MACARON_COLORS` is used for up to 15
#'   groups and `grDevices::hcl.colors(..., palette = "Pastel 1")` thereafter.
#' @param shapes `NULL` or a vector of plotting symbols. An unnamed vector is
#'   assigned in `shape_order`; a named vector must contain every observed shape
#'   group. The default supports up to eight groups.
#' @param title `NULL` or a character scalar used as the plot title.
#' @param width,height Positive numeric scalars giving saved figure dimensions
#'   in inches.
#' @param save `NULL` or a character scalar giving an output figure path. PDF
#'   files use `grDevices::cairo_pdf`; other formats are written at 300 dpi.
#' @param verbose Logical scalar. Whether to print a concise PCA summary.
#'
#' @return A named list with the following elements:
#'   \describe{
#'     \item{plot}{The assembled `ggplot` object.}
#'     \item{pca}{The fitted `prcomp` object.}
#'     \item{pca_data}{Sample scores joined to aligned sample metadata.}
#'     \item{logCPM}{The filtered gene-by-sample log2-CPM matrix.}
#'     \item{variable_genes}{Gene identifiers used as PCA features.}
#'     \item{gene_variance}{Named, decreasingly sorted log2-CPM variances for
#'       all retained genes.}
#'     \item{variance_explained}{Percentage of variance explained by each
#'       available principal component.}
#'     \item{dge}{The filtered and optionally TMM-normalized `DGEList`.}
#'     \item{keep_genes}{Logical vector aligned to the original count rows,
#'       identifying genes retained by expression filtering.}
#'     \item{colors}{Named colour vector used in the plot.}
#'     \item{shapes}{Named shape vector used in the plot, or `NULL`.}
#'   }
#'
#' @details
#' PCA is exploratory and sample-level: supplied counts must represent bulk
#' libraries or replicate-aware pseudobulk profiles, not individual cells.
#' The function does not modify `dat`. If `save` is supplied, the figure is
#' written as a side effect. At least three selected samples and two retained
#' genes are required.
#'
#' @examples
#' \dontrun{
#' pca_result <- plot_bulk_pca(
#'     project,
#'     color_by = "Genotype",
#'     shape_by = "Batch",
#'     subset = Tissue == "Lung",
#'     color_order = c("WT", "cKO"),
#'     hull = TRUE,
#'     label_samples = TRUE,
#'     save = "outputs/lung_pca.pdf"
#' )
#' pca_result$plot
#' }
#'
#' @export
plot_bulk_pca <- function(
    dat,
    color_by = "Sorting",
    shape_by = NULL,
    subset = NULL,
    n_variable_genes = 5000,
    filter_genes = TRUE,
    normalize = TRUE,
    pc_x = 1,
    pc_y = 2,
    point_size = 3.2,
    point_alpha = 0.85,
    hull = FALSE,
    hull_alpha = 0.10,
    hull_linewidth = 0.6,
    label_samples = FALSE,
    label_col = "SampleName",
    color_order = NULL,
    shape_order = NULL,
    colors = NULL,
    shapes = NULL,
    title = NULL,
    width = 6,
    height = 5,
    save = NULL,
    verbose = TRUE
) {
    if (!requireNamespace("edgeR", quietly = TRUE)) {
        stop("Package 'edgeR' is required.")
    }
    if (!requireNamespace("ggplot2", quietly = TRUE)) {
        stop("Package 'ggplot2' is required.")
    }
    if (isTRUE(label_samples) &&
        !requireNamespace("ggrepel", quietly = TRUE)) {
        stop("Package 'ggrepel' is required when label_samples = TRUE.")
    }

    required <- c("counts", "metadata")
    missing_required <- setdiff(required, names(dat))
    if (length(missing_required) > 0L) {
        stop("dat is missing: ", paste(missing_required, collapse = ", "))
    }

    counts <- dat$counts
    meta <- dat$metadata
    if (!is.matrix(counts) || !is.numeric(counts)) {
        stop("dat$counts must be a numeric matrix.")
    }
    if (!is.data.frame(meta)) {
        stop("dat$metadata must be a data frame.")
    }
    if (is.null(rownames(counts)) || is.null(colnames(counts)) ||
        anyNA(rownames(counts)) || anyNA(colnames(counts)) ||
        any(!nzchar(rownames(counts))) || any(!nzchar(colnames(counts))) ||
        anyDuplicated(rownames(counts)) || anyDuplicated(colnames(counts))) {
        stop("dat$counts must have unique, non-empty gene and sample names.")
    }
    if (!identical(colnames(counts), rownames(meta))) {
        stop(
            "dat$counts columns and dat$metadata rows are not in identical ",
            "sample order."
        )
    }
    if (anyNA(counts) || any(!is.finite(counts)) || any(counts < 0)) {
        stop("dat$counts must contain finite, non-negative values without NA.")
    }

    scalar_character <- function(x) {
        is.character(x) && length(x) == 1L && !is.na(x) && nzchar(x)
    }
    scalar_logical <- function(x) {
        is.logical(x) && length(x) == 1L && !is.na(x)
    }
    if (!scalar_character(color_by) || !color_by %in% colnames(meta)) {
        stop("color_by must name one metadata column.")
    }
    if (!is.null(shape_by) &&
        (!scalar_character(shape_by) || !shape_by %in% colnames(meta))) {
        stop("shape_by must be NULL or name one metadata column.")
    }
    if (!scalar_character(label_col)) {
        stop("label_col must be one non-empty character string.")
    }
    if (!is.null(title) && !scalar_character(title)) {
        stop("title must be NULL or one non-empty character string.")
    }
    if (!is.null(save) && !scalar_character(save)) {
        stop("save must be NULL or one non-empty character path.")
    }
    logical_arguments <- list(
        filter_genes = filter_genes,
        normalize = normalize,
        hull = hull,
        label_samples = label_samples,
        verbose = verbose
    )
    invalid_logical <- names(logical_arguments)[
        !vapply(logical_arguments, scalar_logical, logical(1))
    ]
    if (length(invalid_logical) > 0L) {
        stop(
            paste(invalid_logical, collapse = ", "),
            " must be non-missing logical scalars."
        )
    }
    if (length(n_variable_genes) != 1L || is.na(n_variable_genes) ||
        !is.numeric(n_variable_genes) || !is.finite(n_variable_genes) ||
        n_variable_genes < 1 ||
        n_variable_genes != round(n_variable_genes)) {
        stop("n_variable_genes must be a positive integer.")
    }
    for (pc_name in c("pc_x", "pc_y")) {
        pc_value <- get(pc_name)
        if (length(pc_value) != 1L || is.na(pc_value) ||
            !is.numeric(pc_value) || !is.finite(pc_value) || pc_value < 1 ||
            pc_value != round(pc_value)) {
            stop(pc_name, " must be a positive integer.")
        }
    }
    if (pc_x == pc_y) {
        stop("pc_x and pc_y must identify different principal components.")
    }
    numeric_values <- list(
        point_size = point_size,
        point_alpha = point_alpha,
        hull_alpha = hull_alpha,
        hull_linewidth = hull_linewidth,
        width = width,
        height = height
    )
    numeric_ranges <- list(
        point_size = c(0, Inf),
        point_alpha = c(0, 1),
        hull_alpha = c(0, 1),
        hull_linewidth = c(0, Inf),
        width = c(0, Inf),
        height = c(0, Inf)
    )
    for (argument_name in names(numeric_values)) {
        value <- numeric_values[[argument_name]]
        supported_range <- numeric_ranges[[argument_name]]
        lower <- supported_range[1]
        upper <- supported_range[2]
        if (length(value) != 1L || is.na(value) || !is.finite(value) ||
            value < lower || value > upper ||
            (argument_name %in% c("point_size", "width", "height") &&
                value == 0)) {
            stop(argument_name, " is outside its supported numeric range.")
        }
    }

    subset_expr <- substitute(subset)
    if (!identical(subset_expr, quote(NULL))) {
        keep_samples <- eval(subset_expr, envir = meta, enclos = parent.frame())
        if (!is.logical(keep_samples) || length(keep_samples) != nrow(meta)) {
            stop("subset must evaluate to one logical value per metadata row.")
        }
        keep_samples[is.na(keep_samples)] <- FALSE
        if (!any(keep_samples)) {
            stop("No samples remain after applying subset.")
        }
        meta <- meta[keep_samples, , drop = FALSE]
        counts <- counts[, rownames(meta), drop = FALSE]
    }
    if (ncol(counts) < 3L) {
        stop("At least 3 samples are required for PCA.")
    }
    if (anyNA(meta[[color_by]])) {
        stop("color_by contains missing values in the selected samples.")
    }
    if (!is.null(shape_by) && anyNA(meta[[shape_by]])) {
        stop("shape_by contains missing values in the selected samples.")
    }

    make_ordered_factor <- function(values, requested_order, argument_name) {
        observed <- unique(as.character(values))
        if (any(!nzchar(observed))) {
            stop(argument_name, " contains empty group labels.")
        }
        if (is.null(requested_order)) {
            return(factor(as.character(values), levels = observed))
        }
        if (!is.character(requested_order) || anyNA(requested_order) ||
            any(!nzchar(requested_order)) || anyDuplicated(requested_order)) {
            stop(argument_name, "_order must contain unique, non-empty labels.")
        }
        missing_levels <- setdiff(observed, requested_order)
        if (length(missing_levels) > 0L) {
            stop(
                argument_name,
                "_order is missing observed groups: ",
                paste(missing_levels, collapse = ", ")
            )
        }
        factor(as.character(values), levels = requested_order)
    }
    if (!is.null(shape_by) && identical(shape_by, color_by)) {
        if (!is.null(color_order) && !is.null(shape_order) &&
            !identical(color_order, shape_order)) {
            stop(
                "color_order and shape_order must be identical when color_by ",
                "and shape_by name the same metadata column."
            )
        }
        shared_order <- if (!is.null(color_order)) color_order else shape_order
        meta[[color_by]] <- make_ordered_factor(
            meta[[color_by]], shared_order, "color/shape"
        )
    } else {
        meta[[color_by]] <- make_ordered_factor(
            meta[[color_by]], color_order, "color"
        )
    }
    if (!is.null(shape_by) && !identical(shape_by, color_by)) {
        meta[[shape_by]] <- make_ordered_factor(
            meta[[shape_by]], shape_order, "shape"
        )
    }

    dge <- edgeR::DGEList(counts = counts)
    n_genes_before <- nrow(dge)
    if (filter_genes) {
        keep_genes <- edgeR::filterByExpr(dge, group = meta[[color_by]])
        dge <- dge[keep_genes, , keep.lib.sizes = FALSE]
    } else {
        keep_genes <- rep(TRUE, nrow(dge))
        names(keep_genes) <- rownames(dge)
    }
    n_genes_after <- nrow(dge)
    if (n_genes_after < 2L) {
        stop("Too few genes remain after filtering.")
    }
    if (normalize) {
        dge <- edgeR::calcNormFactors(dge, method = "TMM")
    }
    logcpm <- edgeR::cpm(
        dge,
        log = TRUE,
        prior.count = 2,
        normalized.lib.sizes = normalize
    )

    gene_variance <- apply(logcpm, 1L, stats::var, na.rm = TRUE)
    gene_variance[!is.finite(gene_variance)] <- 0
    gene_variance <- sort(gene_variance, decreasing = TRUE)
    n_variable_genes <- min(as.integer(n_variable_genes), length(gene_variance))
    variable_genes <- names(gene_variance)[seq_len(n_variable_genes)]
    pca_input <- logcpm[variable_genes, , drop = FALSE]
    pca <- stats::prcomp(t(pca_input), center = TRUE, scale. = FALSE)
    total_component_variance <- sum(pca$sdev^2)
    if (!is.finite(total_component_variance) || total_component_variance <= 0) {
        stop("PCA has no positive finite variance to display.")
    }
    variance_explained <- 100 * pca$sdev^2 / total_component_variance
    if (max(pc_x, pc_y) > ncol(pca$x)) {
        stop(
            "Requested PC does not exist. Available PCs: 1-",
            ncol(pca$x)
        )
    }

    pca_df <- as.data.frame(pca$x, check.names = FALSE)
    pca_df$PCA_sample_name <- rownames(pca_df)
    meta_tmp <- meta[pca_df$PCA_sample_name, , drop = FALSE]
    score_name_collisions <- intersect(colnames(meta_tmp), colnames(pca$x))
    if (length(score_name_collisions) > 0L) {
        stop(
            "Metadata column names conflict with PCA score columns: ",
            paste(score_name_collisions, collapse = ", ")
        )
    }
    meta_tmp$PCA_sample_name <- NULL
    pca_df <- cbind(pca_df, meta_tmp)

    color_levels <- levels(droplevels(meta[[color_by]]))
    if (is.null(colors)) {
        if (length(color_levels) <= length(BULK_PCA_MACARON_COLORS)) {
            colors <- BULK_PCA_MACARON_COLORS[seq_along(color_levels)]
        } else {
            colors <- grDevices::hcl.colors(
                length(color_levels), palette = "Pastel 1"
            )
        }
        names(colors) <- color_levels
    } else {
        if (!is.character(colors) || length(colors) == 0L || anyNA(colors)) {
            stop("colors must be a non-empty vector without missing values.")
        }
        if (is.null(names(colors))) {
            if (length(colors) < length(color_levels)) {
                stop("Not enough colors supplied. Need ", length(color_levels), ".")
            }
            colors <- colors[seq_along(color_levels)]
            names(colors) <- color_levels
        } else {
            if (anyDuplicated(names(colors))) {
                stop("Named colors must have unique names.")
            }
            missing_colors <- setdiff(color_levels, names(colors))
            if (length(missing_colors) > 0L) {
                stop("Missing colors for: ", paste(missing_colors, collapse = ", "))
            }
            colors <- colors[color_levels]
        }
    }

    shape_levels <- NULL
    if (!is.null(shape_by)) {
        shape_levels <- levels(droplevels(meta[[shape_by]]))
        if (is.null(shapes)) {
            default_shapes <- c(16, 17, 15, 18, 8, 3, 7, 4)
            if (length(shape_levels) > length(default_shapes)) {
                stop("Too many shape groups; supply shapes manually.")
            }
            shapes <- default_shapes[seq_along(shape_levels)]
            names(shapes) <- shape_levels
        } else {
            if (!is.atomic(shapes) || length(shapes) == 0L || anyNA(shapes)) {
                stop("shapes must be a non-empty vector without missing values.")
            }
            if (is.null(names(shapes))) {
                if (length(shapes) < length(shape_levels)) {
                    stop("Not enough shapes supplied. Need ", length(shape_levels), ".")
                }
                shapes <- shapes[seq_along(shape_levels)]
                names(shapes) <- shape_levels
            } else {
                if (anyDuplicated(names(shapes))) {
                    stop("Named shapes must have unique names.")
                }
                missing_shapes <- setdiff(shape_levels, names(shapes))
                if (length(missing_shapes) > 0L) {
                    stop("Missing shapes for: ", paste(missing_shapes, collapse = ", "))
                }
                shapes <- shapes[shape_levels]
            }
        }
    }

    x_col <- paste0("PC", pc_x)
    y_col <- paste0("PC", pc_y)
    x_lab <- paste0(x_col, " (", round(variance_explained[pc_x], 1), "%)")
    y_lab <- paste0(y_col, " (", round(variance_explained[pc_y], 1), "%)")
    p <- ggplot2::ggplot(
        pca_df,
        ggplot2::aes(
            x = .data[[x_col]],
            y = .data[[y_col]],
            colour = .data[[color_by]]
        )
    )

    if (hull) {
        hull_list <- lapply(
            split(pca_df, pca_df[[color_by]], drop = TRUE),
            function(df) {
                if (nrow(df) < 3L) {
                    return(NULL)
                }
                coordinates <- unique(df[, c(x_col, y_col), drop = FALSE])
                if (nrow(coordinates) < 3L) {
                    return(NULL)
                }
                df[grDevices::chull(df[[x_col]], df[[y_col]]), , drop = FALSE]
            }
        )
        hull_list <- hull_list[
            !vapply(hull_list, is.null, logical(1))
        ]
        if (length(hull_list) > 0L) {
            hull_df <- do.call(rbind, hull_list)
            rownames(hull_df) <- NULL
            p <- p +
                ggplot2::geom_polygon(
                    data = hull_df,
                    mapping = ggplot2::aes(
                        x = .data[[x_col]],
                        y = .data[[y_col]],
                        group = .data[[color_by]],
                        fill = .data[[color_by]]
                    ),
                    inherit.aes = FALSE,
                    alpha = hull_alpha,
                    colour = NA,
                    show.legend = FALSE
                ) +
                ggplot2::geom_polygon(
                    data = hull_df,
                    mapping = ggplot2::aes(
                        x = .data[[x_col]],
                        y = .data[[y_col]],
                        group = .data[[color_by]],
                        colour = .data[[color_by]]
                    ),
                    inherit.aes = FALSE,
                    fill = NA,
                    linewidth = hull_linewidth,
                    show.legend = FALSE
                )
        }
    }

    if (is.null(shape_by)) {
        p <- p + ggplot2::geom_point(
            size = point_size, alpha = point_alpha, stroke = 0.4
        )
    } else {
        p <- p + ggplot2::geom_point(
            mapping = ggplot2::aes(shape = .data[[shape_by]]),
            size = point_size,
            alpha = point_alpha,
            stroke = 0.6
        )
    }

    if (label_samples) {
        if (!label_col %in% colnames(pca_df)) {
            if (identical(label_col, "SampleName")) {
                pca_df$SampleName <- pca_df$PCA_sample_name
            } else {
                stop("label_col '", label_col, "' was not found in metadata.")
            }
        }
        p <- p + ggrepel::geom_text_repel(
            data = pca_df,
            mapping = ggplot2::aes(
                x = .data[[x_col]],
                y = .data[[y_col]],
                label = .data[[label_col]]
            ),
            inherit.aes = FALSE,
            size = 2.6,
            box.padding = 0.35,
            point.padding = 0.25,
            segment.linewidth = 0.3,
            max.overlaps = Inf,
            show.legend = FALSE
        )
    }

    p <- p + ggplot2::scale_colour_manual(
        values = colors, breaks = color_levels, drop = FALSE
    )
    if (hull) {
        p <- p + ggplot2::scale_fill_manual(
            values = colors, breaks = color_levels, drop = FALSE
        )
    }
    if (!is.null(shape_by)) {
        p <- p + ggplot2::scale_shape_manual(
            values = shapes, breaks = shape_levels, drop = FALSE
        )
    }

    p <- p +
        ggplot2::labs(
            x = x_lab,
            y = y_lab,
            colour = color_by,
            shape = shape_by,
            title = title
        ) +
        ggplot2::theme_classic(base_size = 10) +
        ggplot2::theme(
            panel.grid = ggplot2::element_blank(),
            axis.line = ggplot2::element_line(linewidth = 0.55, colour = "black"),
            axis.ticks = ggplot2::element_line(linewidth = 0.45, colour = "black"),
            axis.ticks.length = grid::unit(2, "mm"),
            axis.text = ggplot2::element_text(colour = "black", size = 9),
            axis.title = ggplot2::element_text(colour = "black", size = 10),
            plot.title = ggplot2::element_text(
                hjust = 0.5, size = 11, face = "bold", colour = "black"
            ),
            legend.title = ggplot2::element_text(size = 9, colour = "black"),
            legend.text = ggplot2::element_text(size = 8, colour = "black"),
            legend.key = ggplot2::element_blank(),
            legend.background = ggplot2::element_blank(),
            plot.margin = ggplot2::margin(5.5, 5.5, 5.5, 5.5)
        )

    if (!is.null(save)) {
        if (grepl("\\.pdf$", save, ignore.case = TRUE)) {
            ggplot2::ggsave(
                filename = save,
                plot = p,
                width = width,
                height = height,
                units = "in",
                device = grDevices::cairo_pdf
            )
        } else {
            ggplot2::ggsave(
                filename = save,
                plot = p,
                width = width,
                height = height,
                units = "in",
                dpi = 300
            )
        }
    }

    if (verbose) {
        message("")
        message("========================================")
        message(" Bulk RNA-seq PCA")
        message("========================================")
        message("Samples:                ", ncol(counts))
        message("Genes before filtering: ", n_genes_before)
        message("Genes after filtering:  ", n_genes_after)
        message("Genes used for PCA:     ", nrow(pca_input))
        message(x_col, ":                    ", round(variance_explained[pc_x], 1), "%")
        message(y_col, ":                    ", round(variance_explained[pc_y], 1), "%")
        message("Color:                  ", color_by)
        if (!is.null(shape_by)) {
            message("Shape:                  ", shape_by)
        }
        message("========================================")
        message("")
    }

    list(
        plot = p,
        pca = pca,
        pca_data = pca_df,
        logCPM = logcpm,
        variable_genes = variable_genes,
        gene_variance = gene_variance,
        variance_explained = variance_explained,
        dge = dge,
        keep_genes = keep_genes,
        colors = colors,
        shapes = if (!is.null(shape_by)) shapes else NULL
    )
}


#' Plot sample-level quality metrics for a bulk RNA-seq project
#'
#' Calculate count-matrix library sizes, validate requested sample-level QC
#' metrics, and create one faceted point plot per metric. Plots are combined
#' with a shared colour legend and can optionally include within-facet group
#' lines, sample labels, custom group ordering, custom colours, and figure
#' export.
#'
#' @param dat A `featurecounts_project`-like named list containing `counts`, a
#'   numeric gene-by-sample count matrix, and `metadata`, a data frame whose row
#'   names are identical to the count-matrix column names and order.
#' @param metrics Non-empty character vector naming numeric metadata columns to
#'   plot. `"LibrarySize"` is calculated from `colSums(dat$counts)` and replaces
#'   any existing metadata column with that name. Duplicate metric names are
#'   plotted once, in order of first appearance.
#' @param color_by Character scalar naming a categorical metadata column used
#'   to colour points and optional connecting lines.
#' @param facet_by Character scalar naming a categorical metadata column used
#'   to create sample panels within every metric plot.
#' @param sample_col Character scalar naming the sample-label metadata column.
#'   If absent, it is created from metadata row names. Values must be unique and
#'   non-missing. The reserved name `"LibrarySize"` is not supported here.
#' @param color_order `NULL` or a unique character vector giving the desired
#'   colour-group order. Every observed group must be included.
#' @param colors `NULL` or a character vector of colours. An unnamed vector is
#'   assigned in `color_order`; a named vector must contain every observed
#'   colour group. By default, `BULK_QC_MACARON_COLORS` is used for up to 12
#'   groups and `grDevices::hcl.colors(..., palette = "Pastel 1")` thereafter.
#' @param point_size Positive numeric scalar controlling point size.
#' @param point_alpha Numeric scalar between zero and one controlling point
#'   transparency.
#' @param label_samples Logical scalar. Whether to label points using
#'   `ggrepel`; this option requires the `ggrepel` package.
#' @param label_size Positive numeric scalar controlling sample-label text size.
#' @param connect_samples Logical scalar. Whether to connect samples belonging
#'   to the same colour group within each facet, following the displayed sample
#'   order. Use only when that ordering has a meaningful interpretation.
#' @param ncol Positive integer giving the number of columns in the combined
#'   patchwork layout.
#' @param width,height Positive numeric scalars giving saved figure dimensions
#'   in inches.
#' @param save `NULL` or a character scalar giving an output figure path. PDF
#'   files use `grDevices::cairo_pdf`; other formats are written at 300 dpi.
#' @param verbose Logical scalar. Whether to print the sample count and the
#'   observed assignment-rate range when available.
#'
#' @return A named list with the following elements:
#'   \describe{
#'     \item{plot}{The combined `patchwork` figure.}
#'     \item{plots}{A named list of individual `ggplot` objects, one per unique
#'       requested metric.}
#'     \item{metadata}{A sorted copy of the aligned metadata containing the
#'       calculated `LibrarySize` column and plotting factor levels.}
#'     \item{colors}{The named colour vector used in every panel.}
#'   }
#'
#' @details
#' This function summarizes available featureCounts and count-matrix QC fields;
#' it does not alter `dat` or apply exclusion thresholds. Missing metric values
#' are permitted, but each requested metric must contain at least one finite
#' value. If `save` is supplied, the combined figure is written as a side
#' effect. Required packages are `ggplot2`, `patchwork`, and `scales`, with
#' `ggrepel` additionally required for labels.
#'
#' @examples
#' \dontrun{
#' qc_result <- plot_bulk_qc(
#'     project,
#'     color_by = "Condition",
#'     facet_by = "Sorting",
#'     color_order = c("Control", "Treated"),
#'     label_samples = TRUE,
#'     save = "outputs/bulk_sample_qc.pdf"
#' )
#' qc_result$plot
#' qc_result$metadata
#' }
#'
#' @export
plot_bulk_qc <- function(
    dat,
    metrics = c(
        "Total_input_reads",
        "Assigned_reads",
        "LibrarySize",
        "Assignment_percent"
    ),
    color_by = "Condition",
    facet_by = "Sorting",
    sample_col = "SampleName",
    color_order = NULL,
    colors = NULL,
    point_size = 3.0,
    point_alpha = 0.9,
    label_samples = FALSE,
    label_size = 2.5,
    connect_samples = FALSE,
    ncol = 2,
    width = 10,
    height = 7,
    save = NULL,
    verbose = TRUE
) {
    required_packages <- c("ggplot2", "patchwork", "scales")
    missing_packages <- required_packages[
        !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
    ]
    if (length(missing_packages) > 0L) {
        stop(
            "Required package(s) not installed: ",
            paste(missing_packages, collapse = ", ")
        )
    }
    if (isTRUE(label_samples) &&
        !requireNamespace("ggrepel", quietly = TRUE)) {
        stop("Package 'ggrepel' is required when label_samples = TRUE.")
    }

    required_elements <- c("counts", "metadata")
    missing_elements <- setdiff(required_elements, names(dat))
    if (length(missing_elements) > 0L) {
        stop("dat is missing: ", paste(missing_elements, collapse = ", "))
    }
    counts <- dat$counts
    meta <- dat$metadata
    if (!is.matrix(counts) || !is.numeric(counts)) {
        stop("dat$counts must be a numeric matrix.")
    }
    if (!is.data.frame(meta)) {
        stop("dat$metadata must be a data frame.")
    }
    if (is.null(colnames(counts)) || anyNA(colnames(counts)) ||
        any(!nzchar(colnames(counts))) || anyDuplicated(colnames(counts))) {
        stop("dat$counts must have unique, non-empty sample column names.")
    }
    if (!identical(colnames(counts), rownames(meta))) {
        stop(
            "dat$counts columns and dat$metadata rows are not in identical ",
            "sample order."
        )
    }
    if (anyNA(counts) || any(!is.finite(counts)) || any(counts < 0)) {
        stop("dat$counts must contain finite, non-negative values without NA.")
    }
    if (base::ncol(counts) == 0L) {
        stop("dat must contain at least one sample.")
    }

    scalar_character <- function(x) {
        is.character(x) && length(x) == 1L && !is.na(x) && nzchar(x)
    }
    scalar_logical <- function(x) {
        is.logical(x) && length(x) == 1L && !is.na(x)
    }
    if (!is.character(metrics) || length(metrics) == 0L || anyNA(metrics) ||
        any(!nzchar(metrics))) {
        stop("metrics must be a non-empty character vector without missing values.")
    }
    metrics <- unique(metrics)
    column_arguments <- list(
        color_by = color_by,
        facet_by = facet_by,
        sample_col = sample_col
    )
    invalid_columns <- names(column_arguments)[
        !vapply(column_arguments, scalar_character, logical(1))
    ]
    if (length(invalid_columns) > 0L) {
        stop(
            paste(invalid_columns, collapse = ", "),
            " must be non-empty character scalars."
        )
    }
    if (identical(sample_col, "LibrarySize")) {
        stop("sample_col cannot use the reserved calculated column 'LibrarySize'.")
    }
    if (!is.null(save) && !scalar_character(save)) {
        stop("save must be NULL or one non-empty character path.")
    }
    logical_arguments <- list(
        label_samples = label_samples,
        connect_samples = connect_samples,
        verbose = verbose
    )
    invalid_logical <- names(logical_arguments)[
        !vapply(logical_arguments, scalar_logical, logical(1))
    ]
    if (length(invalid_logical) > 0L) {
        stop(
            paste(invalid_logical, collapse = ", "),
            " must be non-missing logical scalars."
        )
    }
    numeric_values <- list(
        point_size = point_size,
        point_alpha = point_alpha,
        label_size = label_size,
        width = width,
        height = height
    )
    numeric_ranges <- list(
        point_size = c(0, Inf),
        point_alpha = c(0, 1),
        label_size = c(0, Inf),
        width = c(0, Inf),
        height = c(0, Inf)
    )
    for (argument_name in names(numeric_values)) {
        value <- numeric_values[[argument_name]]
        supported_range <- numeric_ranges[[argument_name]]
        if (length(value) != 1L || !is.numeric(value) || is.na(value) ||
            !is.finite(value) || value < supported_range[1] ||
            value > supported_range[2] ||
            (argument_name != "point_alpha" && value == 0)) {
            stop(argument_name, " is outside its supported numeric range.")
        }
    }
    if (length(ncol) != 1L || !is.numeric(ncol) || is.na(ncol) ||
        !is.finite(ncol) || ncol < 1 || ncol != round(ncol)) {
        stop("ncol must be a positive integer.")
    }
    ncol <- as.integer(ncol)

    if (!sample_col %in% colnames(meta)) {
        meta[[sample_col]] <- rownames(meta)
    }
    meta[[sample_col]] <- as.character(meta[[sample_col]])
    if (anyNA(meta[[sample_col]]) || any(!nzchar(meta[[sample_col]])) ||
        anyDuplicated(meta[[sample_col]])) {
        stop("sample_col must contain unique, non-empty sample identifiers.")
    }
    meta$LibrarySize <- as.numeric(colSums(counts))

    required_columns <- unique(c(metrics, color_by, facet_by, sample_col))
    missing_columns <- setdiff(required_columns, colnames(meta))
    if (length(missing_columns) > 0L) {
        stop(
            "These variables are missing from metadata: ",
            paste(missing_columns, collapse = ", ")
        )
    }
    if (identical(color_by, "LibrarySize") ||
        identical(facet_by, "LibrarySize")) {
        stop("color_by and facet_by must name categorical metadata columns.")
    }
    metric_group_overlap <- intersect(metrics, c(color_by, facet_by))
    if (length(metric_group_overlap) > 0L) {
        stop(
            "QC metrics cannot also be used as categorical grouping columns: ",
            paste(metric_group_overlap, collapse = ", ")
        )
    }
    if (anyNA(meta[[color_by]]) || anyNA(meta[[facet_by]])) {
        stop("color_by and facet_by cannot contain missing values.")
    }
    if (any(!nzchar(as.character(meta[[color_by]]))) ||
        any(!nzchar(as.character(meta[[facet_by]])))) {
        stop("color_by and facet_by cannot contain empty group labels.")
    }
    invalid_metrics <- metrics[
        !vapply(meta[metrics], is.numeric, logical(1))
    ]
    if (length(invalid_metrics) > 0L) {
        stop(
            "Requested metrics must be numeric: ",
            paste(invalid_metrics, collapse = ", ")
        )
    }
    nonfinite_metrics <- metrics[
        vapply(
            meta[metrics],
            function(x) any(!is.finite(x[!is.na(x)])),
            logical(1)
        )
    ]
    if (length(nonfinite_metrics) > 0L) {
        stop(
            "Requested metrics contain non-finite values: ",
            paste(nonfinite_metrics, collapse = ", ")
        )
    }
    empty_metrics <- metrics[
        vapply(meta[metrics], function(x) all(is.na(x)), logical(1))
    ]
    if (length(empty_metrics) > 0L) {
        stop(
            "Requested metrics contain no observed values: ",
            paste(empty_metrics, collapse = ", ")
        )
    }

    observed_colors <- unique(as.character(meta[[color_by]]))
    if (is.null(color_order)) {
        color_order <- observed_colors
    } else {
        if (!is.character(color_order) || anyNA(color_order) ||
            any(!nzchar(color_order)) || anyDuplicated(color_order)) {
            stop("color_order must contain unique, non-empty labels.")
        }
        missing_levels <- setdiff(observed_colors, color_order)
        if (length(missing_levels) > 0L) {
            stop(
                "color_order is missing observed groups: ",
                paste(missing_levels, collapse = ", ")
            )
        }
    }
    meta[[color_by]] <- factor(
        as.character(meta[[color_by]]), levels = color_order
    )
    color_levels <- levels(droplevels(meta[[color_by]]))

    if (is.null(colors)) {
        if (length(color_levels) <= length(BULK_QC_MACARON_COLORS)) {
            colors <- BULK_QC_MACARON_COLORS[seq_along(color_levels)]
        } else {
            colors <- grDevices::hcl.colors(
                length(color_levels), palette = "Pastel 1"
            )
        }
        names(colors) <- color_levels
    } else {
        if (!is.character(colors) || length(colors) == 0L || anyNA(colors)) {
            stop("colors must be a non-empty character vector without NA.")
        }
        if (is.null(names(colors))) {
            if (length(colors) < length(color_levels)) {
                stop("Not enough colors supplied. Need ", length(color_levels), ".")
            }
            colors <- colors[seq_along(color_levels)]
            names(colors) <- color_levels
        } else {
            if (anyDuplicated(names(colors))) {
                stop("Named colors must have unique names.")
            }
            missing_colors <- setdiff(color_levels, names(colors))
            if (length(missing_colors) > 0L) {
                stop("Missing colors for: ", paste(missing_colors, collapse = ", "))
            }
            colors <- colors[color_levels]
        }
    }

    meta <- meta[
        order(meta[[facet_by]], meta[[color_by]], meta[[sample_col]]),
        ,
        drop = FALSE
    ]
    cell_theme <- ggplot2::theme_classic(base_size = 10) +
        ggplot2::theme(
            panel.grid = ggplot2::element_blank(),
            axis.line = ggplot2::element_line(colour = "black", linewidth = 0.5),
            axis.ticks = ggplot2::element_line(colour = "black", linewidth = 0.4),
            axis.text = ggplot2::element_text(colour = "black", size = 8),
            axis.title = ggplot2::element_text(colour = "black", size = 9),
            strip.background = ggplot2::element_blank(),
            strip.text = ggplot2::element_text(
                face = "bold", colour = "black", size = 9
            ),
            legend.title = ggplot2::element_text(size = 9),
            legend.text = ggplot2::element_text(size = 8),
            legend.key = ggplot2::element_blank(),
            plot.title = ggplot2::element_text(
                face = "bold", size = 10, hjust = 0.5
            ),
            plot.margin = ggplot2::margin(5.5, 5.5, 5.5, 5.5)
        )
    metric_titles <- c(
        Total_input_reads = "Total input reads",
        Assigned_reads = "Assigned reads",
        LibrarySize = "Count matrix library size",
        Assignment_percent = "Assignment rate (%)"
    )

    plot_list <- list()
    for (metric in metrics) {
        plot_data <- meta
        plot_data$SamplePlot <- factor(
            plot_data[[sample_col]], levels = unique(plot_data[[sample_col]])
        )
        plot <- ggplot2::ggplot(
            plot_data,
            ggplot2::aes(
                x = SamplePlot,
                y = .data[[metric]],
                colour = .data[[color_by]]
            )
        )
        if (connect_samples) {
            plot <- plot + ggplot2::geom_line(
                ggplot2::aes(group = .data[[color_by]]),
                linewidth = 0.4,
                alpha = 0.45
            )
        }
        plot <- plot + ggplot2::geom_point(
            size = point_size,
            alpha = point_alpha,
            stroke = 0.3
        )
        if (label_samples) {
            plot <- plot + ggrepel::geom_text_repel(
                ggplot2::aes(label = .data[[sample_col]]),
                size = label_size,
                box.padding = 0.25,
                point.padding = 0.2,
                max.overlaps = Inf,
                show.legend = FALSE
            )
        }
        plot <- plot +
            ggplot2::facet_wrap(
                stats::reformulate(facet_by), scales = "free_x"
            ) +
            ggplot2::scale_colour_manual(
                values = colors, breaks = color_levels, drop = FALSE
            )
        if (metric %in% c(
            "Total_input_reads", "Assigned_reads", "LibrarySize"
        )) {
            plot <- plot + ggplot2::scale_y_continuous(
                labels = scales::label_number(
                    scale_cut = scales::cut_short_scale()
                ),
                expand = ggplot2::expansion(mult = c(0.05, 0.12))
            )
        } else {
            plot <- plot + ggplot2::scale_y_continuous(
                expand = ggplot2::expansion(mult = c(0.05, 0.12))
            )
        }
        pretty_title <- if (metric %in% names(metric_titles)) {
            metric_titles[[metric]]
        } else {
            metric
        }
        plot <- plot +
            ggplot2::labs(
                x = NULL,
                y = pretty_title,
                colour = color_by,
                title = pretty_title
            ) +
            cell_theme +
            ggplot2::theme(
                axis.text.x = ggplot2::element_blank(),
                axis.ticks.x = ggplot2::element_blank()
            )
        plot_list[[metric]] <- plot
    }

    combined <- patchwork::wrap_plots(
        plot_list, ncol = ncol, guides = "collect"
    ) & ggplot2::theme(legend.position = "right")
    if (!is.null(save)) {
        if (grepl("\\.pdf$", save, ignore.case = TRUE)) {
            ggplot2::ggsave(
                filename = save,
                plot = combined,
                width = width,
                height = height,
                units = "in",
                device = grDevices::cairo_pdf
            )
        } else {
            ggplot2::ggsave(
                filename = save,
                plot = combined,
                width = width,
                height = height,
                units = "in",
                dpi = 300
            )
        }
    }

    if (verbose) {
        message("")
        message("======================================")
        message(" Bulk RNA-seq sample QC")
        message("======================================")
        message("Samples: ", nrow(meta))
        assignment_values <- if (
            "Assignment_percent" %in% colnames(meta) &&
            is.numeric(meta$Assignment_percent)
        ) {
            meta$Assignment_percent[is.finite(meta$Assignment_percent)]
        } else {
            numeric(0)
        }
        if (length(assignment_values) > 0L) {
            message(
                "Assignment rate: ",
                round(min(assignment_values), 1),
                "% - ",
                round(max(assignment_values), 1),
                "%"
            )
        }
        message("======================================")
    }

    list(
        plot = combined,
        plots = plot_list,
        metadata = meta,
        colors = colors
    )
}


#' Plot featureCounts expression with Seurat-style violins
#'
#' Each observation is one sample in the featureCounts project. CPM uses
#' effective library sizes estimated by edgeR over all input genes. The
#' logCPM option plots log2(CPM + 1). A temporary Seurat object holds only the
#' selected features.
#'
#' @param object FeatureCounts project list with a gene-by-sample count matrix
#'   (`counts`), sample `metadata`, and row-aligned `genes` annotation.
#' @param features Character vector of count row IDs or `genes$gene_name`
#'   symbols. IDs take precedence. Missing features warn and ambiguous symbols
#'   require an explicit ID.
#' @param group.by Name of the sample metadata column defining violin groups.
#' @param split.by Optional metadata column used to split violins. Use
#'   `"ident"` to split by the temporary object's active identities.
#' @param group.order Optional ordering listing every observed group once.
#' @param expression Expression scale, one of `"logCPM"`, `"CPM"`, or
#'   `"counts"`.
#' @param norm.method Library normalization method for
#'   [edgeR::calcNormFactors()] when using CPM or logCPM.
#' @param cols Optional Seurat-compatible group or split colour vector.
#' @param pt.size Point size for individual sample values.
#' @param alpha Opacity of sample points.
#' @param adjust Violin density bandwidth multiplier.
#' @param ncol Number of columns for combined feature panels.
#' @param sort Whether to order groups by mean expression. Seurat also
#'   accepts `"increasing"` or `"decreasing"`.
#' @param y.max Optional upper limit on the expression axis.
#' @param same.y.lims Whether feature panels share expression-axis limits.
#' @param split.plot Whether to render split groups in one violin shape.
#' @param stack Whether to stack feature panels.
#' @param flip Whether to flip the plot orientation.
#' @param fill.by Fill mapping for stacked plots, `"feature"` or `"ident"`.
#' @param combine Whether to combine feature panels into one plot.
#' @param add.noise Whether Seurat adds small plotting noise (default false).
#' @param ... Additional arguments to [Seurat::VlnPlot()], such as `raster`.
#' @return A Seurat combined plot when `combine = TRUE`, or a list of ggplot
#'   objects when false. The input project is unchanged.
#' @details Requires Seurat and SeuratObject with layer support. Normalized
#'   expression also requires edgeR. Plot values summarize expression at the
#'   sample level.
VlnPlot_fc <- function(
    object,
    features,
    group.by,
    split.by = NULL,
    group.order = NULL,
    expression = c("logCPM", "CPM", "counts"),
    norm.method = "TMM",
    cols = NULL,
    pt.size = NULL,
    alpha = 1,
    adjust = 1,
    ncol = NULL,
    sort = FALSE,
    y.max = NULL,
    same.y.lims = FALSE,
    split.plot = FALSE,
    stack = FALSE,
    flip = FALSE,
    fill.by = "feature",
    combine = TRUE,
    add.noise = FALSE,
    ...
) {

    # --------------------------------------------------
    # 1. Check packages and input object
    # --------------------------------------------------

    if (!requireNamespace("Seurat", quietly = TRUE)) {
        stop("Package 'Seurat' is required.")
    }

    if (!requireNamespace("SeuratObject", quietly = TRUE)) {
        stop("Package 'SeuratObject' is required.")
    }

    expression <- match.arg(expression)

    required <- c("counts", "metadata", "genes")

    missing_fields <- setdiff(required, names(object))

    if (length(missing_fields)) {
        stop(
            "Missing object components: ",
            paste(missing_fields, collapse = ", ")
        )
    }

    if (!is.list(object)) {
        stop("object must be a featureCounts project list.")
    }

    counts <- object$counts
    meta <- as.data.frame(object$metadata)
    genes <- as.data.frame(object$genes)

    # --------------------------------------------------
    # 2. Validate sample and gene ordering
    # --------------------------------------------------

    if (is.null(rownames(counts)) || is.null(colnames(counts)) ||
        anyDuplicated(rownames(counts)) || anyDuplicated(colnames(counts))) {
        stop("Counts must have unique gene and sample names.")
    }

    if (!identical(colnames(counts), rownames(meta))) {
        stop("Counts and metadata are not aligned.")
    }

    if (!identical(rownames(counts), rownames(genes))) {
        stop("Counts and gene annotation are not aligned.")
    }

    if (length(group.by) != 1L || is.na(group.by) ||
        !group.by %in% colnames(meta)) {
        stop("Metadata column not found: ", group.by)
    }

    if (!is.null(split.by) &&
        (length(split.by) != 1L || is.na(split.by) ||
         !split.by %in% c("ident", colnames(meta)))) {
        stop("Metadata column not found: ", split.by)
    }

    # --------------------------------------------------
    # 3. Match features by Ensembl ID or gene symbol
    # --------------------------------------------------

    features <- unique(as.character(features))

    if (!length(features) || anyNA(features) ||
        any(features == "")) {
        stop("Provide valid gene symbols or Ensembl IDs.")
    }

    gene_ids <- rownames(counts)

    gene_symbols <- if ("gene_name" %in% colnames(genes)) {
        as.character(genes$gene_name)
    } else {
        rep(NA_character_, nrow(genes))
    }

    feature_index <- vapply(
        features,
        function(feature) {

            # First match Ensembl ID
            idx <- match(feature, gene_ids)

            if (!is.na(idx)) {
                return(idx)
            }

            # Then match gene symbol
            idx <- which(
                !is.na(gene_symbols) &
                gene_symbols == feature
            )

            if (length(idx) > 1L) {
                stop(
                    "Multiple gene IDs found for ", feature,
                    ": ", paste(gene_ids[idx], collapse = ", "),
                    ". Please specify an Ensembl ID."
                )
            }

            if (length(idx) == 0L) {
                return(NA_integer_)
            }

            idx
        },
        integer(1)
    )

    missing_features <- features[is.na(feature_index)]

    if (length(missing_features)) {
        warning(
            "Features not found: ",
            paste(missing_features, collapse = ", ")
        )
    }

    keep <- !is.na(feature_index)

    features <- features[keep]
    feature_index <- feature_index[keep]

    if (!length(features)) {
        stop("None of the requested features were found.")
    }

    # Seurat automatically modifies certain feature names
    if (any(grepl("[_|]", features))) {
        stop("Use gene symbols or IDs without '_' or '|'.")
    }

    if (any(features %in% colnames(meta))) {
        stop("Requested feature names overlap metadata columns.")
    }

    # --------------------------------------------------
    # 4. Extract raw counts
    # --------------------------------------------------

    selected_counts <- counts[
        feature_index, ,
        drop = FALSE
    ]

    rownames(selected_counts) <- features

    # --------------------------------------------------
    # 5. Calculate normalized expression
    #    Normalization uses ALL genes, not just features
    # --------------------------------------------------

    if (expression == "counts") {

        plot_matrix <- selected_counts

    } else {

        if (!requireNamespace("edgeR", quietly = TRUE)) {
            stop("Package 'edgeR' is required for normalization.")
        }

        if (any(colSums(counts) <= 0)) {
            stop("One or more samples have zero library size.")
        }

        dge <- edgeR::DGEList(counts = counts)

        dge <- edgeR::calcNormFactors(
            dge,
            method = norm.method
        )

        effective_lib_sizes <-
            dge$samples$lib.size *
            dge$samples$norm.factors

        plot_matrix <- sweep(
            selected_counts,
            MARGIN = 2,
            STATS = effective_lib_sizes,
            FUN = "/"
        ) * 1e6

        if (expression == "logCPM") {
            plot_matrix <- log2(plot_matrix + 1)
        }
    }

    # --------------------------------------------------
    # 6. Set group ordering
    # --------------------------------------------------

    group_values <- as.character(meta[[group.by]])

    if (anyNA(group_values) || any(group_values == "")) {
        stop("Missing group labels in: ", group.by)
    }

    if (!is.null(group.order)) {

        if (anyDuplicated(group.order) ||
            !setequal(unique(group_values), group.order)) {
            stop(
                "group.order must contain each observed group ",
                "exactly once."
            )
        }

        meta[[group.by]] <- factor(
            group_values,
            levels = group.order
        )

    } else if (is.factor(meta[[group.by]])) {

        meta[[group.by]] <- droplevels(meta[[group.by]])

    } else {

        meta[[group.by]] <- factor(group_values)

    }

    if (!is.null(split.by) && split.by != "ident") {

        if (anyNA(meta[[split.by]])) {
            stop("Missing split labels in: ", split.by)
        }

        meta[[split.by]] <- if (is.factor(meta[[split.by]])) {
            droplevels(meta[[split.by]])
        } else {
            factor(meta[[split.by]])
        }
    }

    # --------------------------------------------------
    # 7. Create a temporary Seurat object
    # --------------------------------------------------

    seu <- SeuratObject::CreateSeuratObject(
        counts = selected_counts,
        meta.data = meta,
        assay = "RNA",
        min.cells = 0,
        min.features = 0,
        project = "FeatureCounts"
    )

    if (expression != "counts") {
        seu <- SeuratObject::SetAssayData(
            object = seu,
            assay = "RNA",
            layer = "data",
            new.data = plot_matrix
        )
    }

    seu <- SeuratObject::`Idents<-`(
        seu,
        value = meta[[group.by]]
    )

    # --------------------------------------------------
    # 8. Use the original Seurat VlnPlot engine
    # --------------------------------------------------

    p <- Seurat::VlnPlot(
        object = seu,
        features = features,
        assay = "RNA",
        layer = if (expression == "counts") "counts" else "data",
        group.by = group.by,
        split.by = split.by,
        cols = cols,
        pt.size = pt.size,
        alpha = alpha,
        adjust = adjust,
        ncol = ncol,
        sort = sort,
        y.max = y.max,
        same.y.lims = same.y.lims,
        split.plot = split.plot,
        stack = stack,
        flip = flip,
        fill.by = fill.by,
        combine = combine,
        add.noise = add.noise,
        ...
    )

    return(p)
}


#' Plot bulk or pseudobulk log2-CPM distributions and comparisons
#'
#' @param bulk Prepared expression from [prepare_bulk_expression()], with
#'   aligned `logCPM`, `metadata`, and `genes`.
#' @param genes Gene symbols or stable IDs in display order. Multiple matches
#'   use the row with the highest mean expression.
#' @param group_by Metadata column defining x-axis groups.
#' @param split_by Optional metadata column defining split violins or facets.
#' @param gene_col,gene_id_col Preferred gene-symbol and stable-ID columns.
#' @param group_order,split_order Optional display orders. Observed values
#'   omitted from the supplied order are appended.
#' @param colors,palette Named or ordered colour vector. Supply either.
#'   Colours map to splits in dodge mode and groups otherwise.
#' @param violin_width,violin_alpha,violin_linewidth Violin width, opacity,
#'   and outline width, respectively.
#' @param violin_scale Width normalization passed to ggplot2.
#' @param trim Whether to trim the density to the observed range.
#' @param boxplot Whether to show an overlaid boxplot.
#' @param box_width,box_linewidth Boxplot width and outline width.
#' @param show_points Whether to show individual sample or replicate points.
#' @param point_size,point_alpha,jitter_width Point size, opacity, and
#'   horizontal jitter width.
#' @param facet_ncol Optional number of columns when genes wrap.
#' @param free_y Allow separate y-axis limits across gene panels.
#' @param italic_gene_title Italicize gene titles.
#' @param rotate_x Angle of the x-axis labels in degrees.
#' @param y_title,title Axis label and optional plot title.
#' @param width,height Saved figure size in inches. Height defaults to an
#'   estimate from the panel layout.
#' @param save Optional output figure path.
#' @param verbose Print group sizes and comparison counts.
#' @param replicate_col Optional metadata column identifying independent
#'   biological replicates. Repeated observations are averaged within each
#'   gene, group and split. If omitted, each sample is an observation.
#' @param comparisons A list of label pairs, a single pair, or NULL for all
#'   pairs. Compares splits within groups in dodge mode and groups within
#'   each split panel in facet mode.
#' @param show_stats Compute and annotate comparisons. FALSE returns an empty
#'   statistics table alongside the plot.
#' @param use_stars Use significance stars instead of numeric p-value labels.
#' @param p_adjust_method Method passed to stats::p.adjust. Adjustment is
#'   across all valid tests in this call. Defaults to "none".
#' @param hide_ns Hide brackets with adjusted p-values at or above 0.05.
#' @param min_replicates Minimum observations per side for a test.
#' @param split_layout Use `"dodge"` for side-by-side violins or `"facet"`
#'   for separate split columns.
#' @param dodge_width Total width allocated to split positions.
#' @param show_legend Show the colour legend. NULL shows it in dodge mode.
#' @param title_size,axis_label_size,xtick_size,ytick_size,legend_title_size,legend_text_size
#'   Font sizes for titles, axis labels, tick labels and legend text.
#' @param stats_text_size Font size of comparison labels in points.
#' @param bracket_linewidth Line width of the comparison brackets.
#' @param bracket_spacing,bracket_height,bracket_offset,bracket_text_gap
#'   Bracket spacing, height, offset from data, and text gap, each relative
#'   to the expression range.
#' @param figsize Optional width and height in inches overriding both values.
#' @param stat_method Two-sided, unpaired test. The default `"wilcox.test"`
#'   compares ranks. Choose `"t.test"` for Welch's comparison of means
#'   without assuming equal group variances.
#' @return A list containing `plot` (ggplot) and `stats` (data frame). Each
#'   comparison reports the gene, stratum, group labels, sample sizes, means
#'   and medians. `Test` identifies the method and `Statistic` contains the
#'   Wilcoxon W or Welch t statistic. `p_value` is raw, `FDR` uses BH and
#'   `p_adjusted` uses the selected `Adjustment` for the displayed `Label`.
#'   See `Test_status` for skipped comparisons, including Welch tests where
#'   both groups have zero variance.
#' @details Tests are unpaired and exploratory. Comparisons sharing replicate
#'   IDs across groups are skipped when replicate_col is supplied. Use a
#'   study-design-aware model for differential expression.
#' @export
plot_bulk_violin <- function(
    bulk,
    genes,
    # Grouping
    group_by = "Sorting",
    split_by = NULL,
    # Gene annotation
    gene_col = "gene_name",
    gene_id_col = "gene_id",
    # Category order
    group_order = NULL,
    split_order = NULL,
    # Colors
    colors = NULL,
    # Violin appearance
    violin_width = 0.85,
    violin_alpha = 0.65,
    violin_linewidth = 0.45,
    violin_scale = c("width", "area", "count"),
    trim = TRUE,
    # Boxplot
    boxplot = TRUE,
    box_width = 0.16,
    box_linewidth = 0.4,
    # Individual points
    show_points = TRUE,
    point_size = 2.2,
    point_alpha = 0.9,
    jitter_width = 0.08,
    # Facets
    facet_ncol = NULL,
    free_y = FALSE,
    italic_gene_title = TRUE,
    # Axis
    rotate_x = 45,
    y_title = expression(log[2] ~ CPM),
    title = NULL,
    # Output
    width = 7,
    height = NULL,
    save = NULL,
    verbose = TRUE,
    # Statistics
    replicate_col = NULL,
    comparisons = NULL,
    show_stats = TRUE,
    use_stars = FALSE,
    p_adjust_method = "none",
    hide_ns = FALSE,
    min_replicates = 2L,
    # Additional appearance
    palette = NULL,
    split_layout = c("dodge", "facet"),
    dodge_width = 0.85,
    show_legend = NULL,
    # Font sizes
    title_size = 14,
    axis_label_size = 12,
    xtick_size = 11,
    ytick_size = 10,
    legend_title_size = 11,
    legend_text_size = 10,
    # Statistical annotation
    stats_text_size = 8,
    bracket_linewidth = 0.5,
    bracket_spacing = 0.11,
    bracket_height = 0.025,
    bracket_offset = 0.05,
    bracket_text_gap = 0.018,
    # Figure dimensions
    figsize = NULL,
    # Statistical method
    stat_method = c("wilcox.test", "t.test")

) {
    # 1. Check dependencies

    if (!requireNamespace("ggplot2", quietly = TRUE)) {
        stop("Package 'ggplot2' is required.")
    }

    violin_scale <- match.arg(violin_scale)

    split_layout <- match.arg(split_layout)

    stat_method <- match.arg(stat_method)

    p_adjust_method <- match.arg(
        p_adjust_method,
        stats::p.adjust.methods
    )

    test_name <- switch(
        stat_method,
        "wilcox.test" = "Wilcoxon rank-sum",
        "t.test" = "Welch two-sample t-test"
    )

    # 2. Check bulk expression object

    required_objects <- c(
        "logCPM",
        "metadata",
        "genes"
    )

    if (
        !is.list(bulk) ||
        !all(required_objects %in% names(bulk))
    ) {
        stop(
            "'bulk' must be the output of ",
            "prepare_bulk_expression()."
        )
    }

    if (
        length(min_replicates) != 1L ||
        !is.finite(min_replicates) ||
        min_replicates < 2 ||
        min_replicates != floor(min_replicates)
    ) {
        stop("min_replicates must be an integer >= 2.")
    }

    logcpm <- bulk$logCPM

    meta <- as.data.frame(bulk$metadata)

    anno <- as.data.frame(bulk$genes)

    if (!is.matrix(logcpm) || !is.numeric(logcpm)) {
        stop("bulk$logCPM must be a numeric matrix.")
    }

    if (
        is.null(rownames(logcpm)) ||
        is.null(colnames(logcpm))
    ) {
        stop("Expression matrix must have row and column names.")
    }

    if (!identical(colnames(logcpm), rownames(meta))) {
        stop(
            "Expression matrix and metadata are not aligned."
        )
    }

    if (!identical(rownames(logcpm), rownames(anno))) {
        stop(
            "Expression matrix and gene annotation are not aligned."
        )
    }

    if (
        anyDuplicated(rownames(logcpm)) ||
        anyDuplicated(colnames(logcpm))
    ) {
        stop("Gene and sample identifiers must be unique.")
    }

    # 3. Check metadata columns

    required_columns <- unique(
        c(
            group_by,
            split_by,
            replicate_col
        )
    )

    missing_columns <- setdiff(
        required_columns,
        colnames(meta)
    )

    if (length(missing_columns)) {
        stop(
            "Missing metadata columns: ",
            paste(missing_columns, collapse = ", ")
        )
    }

    if (!is.null(split_by) && identical(group_by, split_by)) {
        stop("group_by and split_by must be different.")
    }

    if (
        !is.null(replicate_col) &&
        replicate_col %in% c(group_by, split_by)
    ) {
        stop("replicate_col must differ from grouping columns.")
    }

    # 4. Figure dimensions

    if (!is.null(figsize)) {
        if (
            length(figsize) != 2L ||
            any(!is.finite(figsize)) ||
            any(figsize <= 0)
        ) {
            stop(
                "figsize must contain width and height in inches."
            )
        }

        width <- figsize[1]
        height <- figsize[2]
    }

    # 5. Prepare gene annotation

    gene_ids <- if (gene_id_col %in% colnames(anno)) {
        as.character(anno[[gene_id_col]])
    } else {
        rownames(anno)
    }

    bad_ids <- is.na(gene_ids) | !nzchar(gene_ids)

    gene_ids[bad_ids] <- rownames(anno)[bad_ids]

    gene_names <- if (gene_col %in% colnames(anno)) {
        as.character(anno[[gene_col]])
    } else {
        gene_ids
    }

    bad_names <- is.na(gene_names) | !nzchar(gene_names)

    gene_names[bad_names] <- gene_ids[bad_names]

    genes <- unique(as.character(genes))

    genes <- genes[
        !is.na(genes) & nzchar(genes)
    ]

    if (!length(genes)) {
        stop("No genes provided.")
    }

    # 6. Extract expression for requested genes

    expression_list <- list()

    for (gene in genes) {
        idx <- unique(
            c(
                which(gene_names == gene),
                which(gene_ids == gene),
                which(rownames(logcpm) == gene)
            )
        )

        if (!length(idx)) {
            warning(
                "Gene not found: ",
                gene,
                call. = FALSE
            )

            next
        }

        # Multiple gene IDs for the same gene symbol
        # Select the row with highest mean expression

        if (length(idx) > 1L) {
            mean_exp <- rowMeans(
                logcpm[idx, , drop = FALSE],
                na.rm = TRUE
            )

            mean_exp[!is.finite(mean_exp)] <- -Inf

            idx <- idx[which.max(mean_exp)]

            if (verbose) {
                message(
                    gene,
                    ": multiple matches, using ",
                    gene_ids[idx]
                )
            }
        }

        df <- data.frame(
            SampleID = colnames(logcpm),
            Gene = gene,
            GeneName = gene_names[idx],
            GeneID = gene_ids[idx],
            Expression = as.numeric(logcpm[idx, ]),
            Group = as.character(meta[[group_by]]),
            stringsAsFactors = FALSE
        )

        df$Split <- if (!is.null(split_by)) {
            as.character(meta[[split_by]])
        } else {
            "All"
        }

        df$Replicate <- if (!is.null(replicate_col)) {
            as.character(meta[[replicate_col]])
        } else {
            df$SampleID
        }

        expression_list[[gene]] <- df
    }

    if (!length(expression_list)) {
        stop("None of the requested genes were found.")
    }

    plot_df <- do.call(
        rbind,
        expression_list
    )

    rownames(plot_df) <- NULL

    genes_found <- names(expression_list)

    # 7. Remove invalid observations

    keep <- (
        is.finite(plot_df$Expression) &

        !is.na(plot_df$Group) &
        nzchar(plot_df$Group) &

        !is.na(plot_df$Split) &
        nzchar(plot_df$Split) &

        !is.na(plot_df$Replicate) &
        nzchar(plot_df$Replicate)
    )

    if (any(!keep)) {
        warning(
            sum(!keep),
            " observations removed due to invalid expression or metadata.",
            call. = FALSE
        )
    }

    plot_df <- plot_df[
        keep,
        ,
        drop = FALSE
    ]

    if (!nrow(plot_df)) {
        stop("No valid observations remain.")
    }

    genes_found <- genes_found[
        genes_found %in% plot_df$Gene
    ]

    # 8. Set category order

    get_levels <- function(
        values,
        requested_order = NULL
    ) {
        observed <- unique(as.character(values))

        if (is.null(requested_order)) {
            return(observed)
        }

        requested_order <- unique(
            as.character(requested_order)
        )

        requested_order <- requested_order[
            requested_order %in% observed
        ]

        c(
            requested_order,
            setdiff(observed, requested_order)
        )
    }

    group_levels <- get_levels(
        plot_df$Group,
        group_order
    )

    split_levels <- get_levels(
        plot_df$Split,
        split_order
    )

    # 9. Aggregate repeated biological replicates

    if (!is.null(replicate_col)) {
        plot_df <- stats::aggregate(
            Expression ~ Gene + GeneName + GeneID +
                Group + Split + Replicate,
            data = plot_df,
            FUN = mean
        )

        plot_df$SampleID <- plot_df$Replicate
    }

    plot_df$Gene <- factor(
        plot_df$Gene,
        levels = genes_found
    )

    plot_df$Group <- factor(
        plot_df$Group,
        levels = group_levels
    )

    plot_df$Split <- factor(
        plot_df$Split,
        levels = split_levels
    )

    # 10. Determine plotting layout

    dodged <- (
        !is.null(split_by) &&
        split_layout == "dodge"
    )

    faceted <- (
        !is.null(split_by) &&
        split_layout == "facet"
    )

    color_levels <- if (dodged) {
        split_levels
    } else {
        group_levels
    }

    plot_df$ColorGroup <- if (dodged) {
        plot_df$Split
    } else {
        plot_df$Group
    }

    plot_df$ColorGroup <- factor(
        plot_df$ColorGroup,
        levels = color_levels
    )

    if (is.null(show_legend)) {
        show_legend <- dodged
    }

    # 11. Define colors

    if (!is.null(palette)) {
        if (!is.null(colors)) {
            stop("Supply either colors or palette.")
        }

        colors <- palette
    }

    if (is.null(colors)) {
        macaron_colors <- BULK_VIOLIN_MACARON_COLORS

        if (length(color_levels) <= length(macaron_colors)) {
            colors <- macaron_colors[
                seq_along(color_levels)
            ]
        } else {
            colors <- grDevices::hcl.colors(
                length(color_levels),
                palette = "Pastel 1"
            )
        }

        names(colors) <- color_levels
    } else {
        if (is.null(names(colors))) {
            if (length(colors) < length(color_levels)) {
                stop("Insufficient colors supplied.")
            }

            colors <- colors[
                seq_along(color_levels)
            ]

            names(colors) <- color_levels
        } else {
            missing_colors <- setdiff(
                color_levels,
                names(colors)
            )

            if (length(missing_colors)) {
                stop(
                    "Missing colors for: ",
                    paste(missing_colors, collapse = ", ")
                )
            }

            colors <- colors[color_levels]
        }
    }

    # 12. Calculate x-axis positions

    n_splits <- length(split_levels)

    offsets <- if (dodged) {
        (
            seq_len(n_splits) -
            (n_splits + 1) / 2
        ) * dodge_width / n_splits
    } else {
        rep(0, n_splits)
    }

    names(offsets) <- split_levels

    plot_df$X <- match(
        as.character(plot_df$Group),
        group_levels
    )

    if (dodged) {
        plot_df$X <- plot_df$X +
            unname(
                offsets[as.character(plot_df$Split)]
            )
    }

    plot_df$ViolinGroup <- interaction(
        as.integer(plot_df$Gene),
        as.integer(plot_df$Group),
        as.integer(plot_df$Split),
        drop = TRUE
    )

    violin_width_use <- if (dodged) {
        min(violin_width, dodge_width) / n_splits
    } else {
        violin_width
    }

    box_width_use <- if (dodged) {
        box_width / n_splits
    } else {
        box_width
    }

    jitter_width_use <- if (dodged) {
        jitter_width / n_splits
    } else {
        jitter_width
    }

    # 13. Define statistical comparisons

    comparison_levels <- if (dodged) {
        split_levels
    } else {
        group_levels
    }

    comparison_column <- if (dodged) {
        "Split"
    } else {
        "Group"
    }

    stratum_column <- if (dodged) {
        "Group"
    } else {
        "Split"
    }

    stratum_levels <- if (dodged) {
        group_levels
    } else {
        split_levels
    }

    # All pairwise comparisons by default

    if (is.null(comparisons)) {
        comparisons <- if (
            length(comparison_levels) >= 2L
        ) {
            utils::combn(
                comparison_levels,
                2,
                simplify = FALSE
            )
        } else {
            list()
        }
    }

    # Allow a single comparison

    if (
        is.character(comparisons) &&
        length(comparisons) == 2L
    ) {
        comparisons <- list(comparisons)
    }

    if (show_stats) {
        valid_comparisons <- is.list(comparisons) &&
            all(
                vapply(
                    comparisons,
                    function(x) {
                        length(x) == 2L &&
                        !anyNA(x) &&
                        length(unique(x)) == 2L &&
                        all(x %in% comparison_levels)
                    },
                    logical(1)
                )
            )

        if (!valid_comparisons) {
            stop(
                "comparisons must contain pairs of ",
                "observed condition labels."
            )
        }

        comparison_keys <- vapply(
            comparisons,
            function(x) {
                paste(
                    sort(match(x, comparison_levels)),
                    collapse = ":"
                )
            },
            character(1)
        )

        if (anyDuplicated(comparison_keys)) {
            stop("Duplicate statistical comparisons.")
        }
    }

    # 14. Perform statistical tests

    stats_list <- list()

    paired_detected <- FALSE

    if (show_stats && length(comparisons)) {
        for (gene in genes_found) {
            for (stratum in stratum_levels) {
                sub_df <- plot_df[

                    as.character(plot_df$Gene) == gene &

                    as.character(
                        plot_df[[stratum_column]]
                    ) == stratum,
                    ,
                    drop = FALSE
                ]

                for (comparison in comparisons) {
                    g1 <- comparison[1]
                    g2 <- comparison[2]

                    df1 <- sub_df[

                        as.character(
                            sub_df[[comparison_column]]
                        ) == g1,
                        ,
                        drop = FALSE
                    ]

                    df2 <- sub_df[

                        as.character(
                            sub_df[[comparison_column]]
                        ) == g2,
                        ,
                        drop = FALSE
                    ]

                    v1 <- df1$Expression
                    v2 <- df2$Expression

                    n1 <- length(v1)
                    n2 <- length(v2)

                    p_value <- NA_real_
                    statistic <- NA_real_

                    test_status <- "OK"

                    # ----------------------------------------
                    # Check for shared biological replicates
                    # ----------------------------------------

                    shared_replicates <- intersect(
                        df1$Replicate,
                        df2$Replicate
                    )

                    if (
                        !is.null(replicate_col) &&
                        length(shared_replicates)
                    ) {
                        paired_detected <- TRUE

                        test_status <- "Paired samples"
                    } else if (
                        n1 < min_replicates ||
                        n2 < min_replicates
                    ) {
                        test_status <- "Insufficient replicates"
                    } else if (
                        stat_method == "wilcox.test" &&
                        length(unique(c(v1, v2))) == 1L
                    ) {
                        # All observations are identical

                        p_value <- 1

                        statistic <- n1 * n2 / 2
                    } else {
                        # ------------------------------------
                        # Select statistical method
                        # ------------------------------------

                        test <- tryCatch(
                            {
                                if (stat_method == "t.test") {
                                    # Welch two-sample t-test

                                    if (
                                        stats::var(v1) == 0 &&
                                        stats::var(v2) == 0
                                    ) {
                                        stop(
                                            "Zero variance in both groups"
                                        )
                                    }

                                    stats::t.test(
                                        v1,
                                        v2,
                                        alternative = "two.sided",
                                        paired = FALSE,
                                        var.equal = FALSE
                                    )
                                } else if (
                                    stat_method == "wilcox.test"
                                ) {
                                    # Wilcoxon rank-sum test

                                    exact_test <- (
                                        n1 < 50 &&
                                        n2 < 50 &&

                                        !anyDuplicated(
                                            c(v1, v2)
                                        )
                                    )

                                    stats::wilcox.test(
                                        v1,
                                        v2,
                                        alternative = "two.sided",
                                        paired = FALSE,
                                        exact = exact_test,
                                        correct = TRUE
                                    )
                                }
                            },
                            error = function(e) e
                        )

                        # ------------------------------------
                        # Extract statistical results
                        # ------------------------------------

                        if (inherits(test, "error")) {
                            test_status <- paste(
                                "Skipped:",
                                conditionMessage(test)
                            )
                        } else if (!is.finite(test$p.value)) {
                            test_status <- "Non-finite P value"
                        } else {
                            p_value <- test$p.value

                            statistic <- unname(
                                test$statistic
                            )
                        }
                    }

                    # ----------------------------------------
                    # Calculate bracket positions
                    # ----------------------------------------

                    if (dodged) {
                        group_position <- match(
                            stratum,
                            group_levels
                        )

                        x1 <- group_position +
                            unname(offsets[g1])

                        x2 <- group_position +
                            unname(offsets[g2])
                    } else {
                        x1 <- match(g1, group_levels)

                        x2 <- match(g2, group_levels)
                    }

                    # ----------------------------------------
                    # Store results
                    # ----------------------------------------

                    stats_list[[
                        length(stats_list) + 1L
                    ]] <- data.frame(
                        Gene = gene,
                        Stratum = stratum,
                        Group1 = g1,
                        Group2 = g2,
                        n1 = n1,
                        n2 = n2,
                        Mean1 = if (n1) {
                            mean(v1)
                        } else {
                            NA_real_
                        },
                        Mean2 = if (n2) {
                            mean(v2)
                        } else {
                            NA_real_
                        },
                        Median1 = if (n1) {
                            median(v1)
                        } else {
                            NA_real_
                        },
                        Median2 = if (n2) {
                            median(v2)
                        } else {
                            NA_real_
                        },
                        Statistic = statistic,
                        p_value = p_value,
                        Test_status = test_status,
                        xmin = min(x1, x2),
                        xmax = max(x1, x2),
                        stringsAsFactors = FALSE
                    )
                }
            }
        }
    }

    if (paired_detected) {
        warning(
            "Shared biological replicate IDs detected. ",
            "Affected unpaired comparisons were skipped. ",
            "Check replicate IDs or use a paired analysis.",
            call. = FALSE
        )
    }

    # 15. Combine statistical results

    stats_df <- if (length(stats_list)) {
        do.call(
            rbind,
            stats_list
        )
    } else {
        data.frame(
            Gene = character(),
            Stratum = character(),
            Group1 = character(),
            Group2 = character(),
            n1 = integer(),
            n2 = integer(),
            Mean1 = numeric(),
            Mean2 = numeric(),
            Median1 = numeric(),
            Median2 = numeric(),
            Statistic = numeric(),
            p_value = numeric(),
            Test_status = character(),
            xmin = numeric(),
            xmax = numeric()
        )
    }

    # 16. Multiple testing correction

    stats_df$FDR <- rep(
        NA_real_,
        nrow(stats_df)
    )

    stats_df$p_adjusted <- rep(
        NA_real_,
        nrow(stats_df)
    )

    valid_tests <- which(
        is.finite(stats_df$p_value)
    )

    if (length(valid_tests)) {
        # Always calculate BH FDR for reference

        stats_df$FDR[valid_tests] <- stats::p.adjust(
            stats_df$p_value[valid_tests],
            method = "BH"
        )

        # Selected correction method for plotting

        stats_df$p_adjusted[valid_tests] <-
            stats::p.adjust(
                stats_df$p_value[valid_tests],
                method = p_adjust_method
            )
    }

    # 17. Format statistical labels

    format_stat <- function(p) {
        if (is.na(p)) {
            return("NA")
        }

        if (use_stars) {
            if (p < 0.0001) return("****")
            if (p < 0.001)  return("***")
            if (p < 0.01)   return("**")
            if (p < 0.05)   return("*")

            return("ns")
        }

        prefix <- if (
            p_adjust_method %in% c("BH", "fdr")
        ) {
            "FDR"
        } else if (p_adjust_method == "none") {
            "p"
        } else {
            "adj. p"
        }

        if (p < 0.0001) {
            return(
                paste0(prefix, " < 0.0001")
            )
        }

        paste0(
            prefix,
            " = ",
            format(
                p,
                digits = 2,
                trim = TRUE
            )
        )
    }

    stats_df$Label <- vapply(
        stats_df$p_adjusted,
        format_stat,
        character(1)
    )

    insufficient <- (
        stats_df$Test_status ==
            "Insufficient replicates"
    )

    stats_df$Label[insufficient] <- paste0(
        "n < ",
        min_replicates
    )

    stats_df$Gene <- factor(
        stats_df$Gene,
        levels = genes_found
    )

    # 18. Select statistical annotations

    annotation_df <- stats_df[

        is.finite(stats_df$p_adjusted),
        ,
        drop = FALSE
    ]

    if (hide_ns) {
        annotation_df <- annotation_df[

            annotation_df$p_adjusted < 0.05,
            ,
            drop = FALSE
        ]
    }

    if (faceted) {
        annotation_df$Split <- factor(
            annotation_df$Stratum,
            levels = split_levels
        )
    }

    # 19. Calculate statistical bracket heights

    annotation_df$y <- rep(
        NA_real_,
        nrow(annotation_df)
    )

    annotation_df$y_top <- rep(
        NA_real_,
        nrow(annotation_df)
    )

    annotation_df$y_text <- rep(
        NA_real_,
        nrow(annotation_df)
    )

    if (nrow(annotation_df)) {
        for (gene in genes_found) {
            values <- if (free_y) {
                plot_df$Expression[
                    as.character(plot_df$Gene) == gene
                ]
            } else {
                plot_df$Expression
            }

            y_range <- diff(range(values))

            if (!is.finite(y_range) || y_range <= 0) {
                y_range <- max(
                    abs(values),
                    1
                ) * 0.1
            }

            y_max <- max(values)

            for (stratum in stratum_levels) {
                idx <- which(
                    as.character(
                        annotation_df$Gene
                    ) == gene &

                    annotation_df$Stratum == stratum
                )

                if (!length(idx)) {
                    next
                }

                # Shorter comparisons below longer ones

                idx <- idx[

                    order(
                        annotation_df$xmax[idx] -
                        annotation_df$xmin[idx]
                    )
                ]

                for (j in seq_along(idx)) {
                    i <- idx[j]

                    annotation_df$y[i] <-

                        y_max +

                        y_range * (
                            bracket_offset +

                            (j - 1) * bracket_spacing
                        )

                    annotation_df$y_top[i] <-

                        annotation_df$y[i] +

                        y_range * bracket_height

                    annotation_df$y_text[i] <-

                        annotation_df$y_top[i] +

                        y_range * bracket_text_gap
                }
            }
        }
    }

    # 20. Generate violin plot

    violin_n <- ave(
        plot_df$Expression,
        plot_df$ViolinGroup,
        FUN = length
    )

    violin_df <- plot_df[

        violin_n >= 2L,
        ,
        drop = FALSE
    ]

    p <- ggplot2::ggplot(
        plot_df,
        ggplot2::aes(
            x = X,
            y = Expression,
            fill = ColorGroup,
            group = ViolinGroup
        )
    )

    if (nrow(violin_df)) {
        p <- p +

            ggplot2::geom_violin(
                data = violin_df,
                width = violin_width_use,
                alpha = violin_alpha,
                linewidth = violin_linewidth,
                scale = violin_scale,
                trim = trim,
                position = "identity",
                colour = "black"
            )
    }

    # 21. Add boxplots

    if (boxplot) {
        p <- p +

            ggplot2::geom_boxplot(
                width = box_width_use,
                linewidth = box_linewidth,
                outlier.shape = NA,
                position = "identity",
                fill = "white",
                colour = "black",
                show.legend = FALSE
            )
    }

    # 22. Add individual sample points

    if (show_points) {
        p <- p +

            ggplot2::geom_point(
                position = ggplot2::position_jitter(
                    width = jitter_width_use,
                    height = 0,
                    seed = 123
                ),
                shape = 21,
                size = point_size,
                alpha = point_alpha,
                colour = "black",
                stroke = 0.3,
                show.legend = FALSE
            )
    }

    # 23. Add statistical brackets

    if (show_stats && nrow(annotation_df)) {
        p <- p +

            # Horizontal bracket

            ggplot2::geom_segment(
                data = annotation_df,
                ggplot2::aes(
                    x = xmin,
                    xend = xmax,
                    y = y_top,
                    yend = y_top
                ),
                inherit.aes = FALSE,
                linewidth = bracket_linewidth
            ) +

            # Left vertical bracket

            ggplot2::geom_segment(
                data = annotation_df,
                ggplot2::aes(
                    x = xmin,
                    xend = xmin,
                    y = y,
                    yend = y_top
                ),
                inherit.aes = FALSE,
                linewidth = bracket_linewidth
            ) +

            # Right vertical bracket

            ggplot2::geom_segment(
                data = annotation_df,
                ggplot2::aes(
                    x = xmax,
                    xend = xmax,
                    y = y,
                    yend = y_top
                ),
                inherit.aes = FALSE,
                linewidth = bracket_linewidth
            ) +

            # Statistical labels

            ggplot2::geom_text(
                data = annotation_df,
                ggplot2::aes(
                    x = (xmin + xmax) / 2,
                    y = y_text,
                    label = Label
                ),
                inherit.aes = FALSE,
                size = stats_text_size / 2.845,
                vjust = 0
            )
    }

    # 24. Facet by gene or split

    scale_setting <- if (free_y) {
        "free_y"
    } else {
        "fixed"
    }

    n_genes <- length(genes_found)

    facet_columns <- if (is.null(facet_ncol)) {
        min(n_genes, 4L)
    } else {
        facet_ncol
    }

    if (faceted) {
        p <- p +

            ggplot2::facet_grid(
                Gene ~ Split,
                scales = scale_setting
            )
    } else if (n_genes > 1L) {
        p <- p +

            ggplot2::facet_wrap(
                ~ Gene,
                ncol = facet_columns,
                scales = scale_setting
            )
    }

    if (
        is.null(title) &&
        n_genes == 1L &&
        !faceted
    ) {
        title <- genes_found[1]
    }

    legend_title <- if (dodged) {
        split_by
    } else {
        group_by
    }

    # 25. Publication-style theme

    p <- p +

        ggplot2::scale_fill_manual(
            values = colors,
            drop = FALSE
        ) +

        ggplot2::scale_x_continuous(
            breaks = seq_along(group_levels),
            labels = group_levels,
            expand = ggplot2::expansion(
                add = 0.5
            )
        ) +

        ggplot2::scale_y_continuous(
            expand = ggplot2::expansion(
                mult = c(0.04, 0.10)
            )
        ) +

        ggplot2::labs(
            x = NULL,
            y = y_title,
            fill = legend_title,
            title = title
        ) +

        ggplot2::theme_classic() +

        ggplot2::theme(
            panel.grid = ggplot2::element_blank(),
            axis.line = ggplot2::element_line(
                colour = "black",
                linewidth = 0.5
            ),
            axis.ticks = ggplot2::element_line(
                colour = "black",
                linewidth = 0.5
            ),
            axis.ticks.length = grid::unit(
                2,
                "pt"
            ),
            axis.title.x = ggplot2::element_text(
                size = axis_label_size,
                colour = "black"
            ),
            axis.title.y = ggplot2::element_text(
                size = axis_label_size,
                colour = "black"
            ),
            axis.text.x = ggplot2::element_text(
                size = xtick_size,
                angle = rotate_x,
                hjust = if (rotate_x == 0) 0.5 else 1,
                colour = "black"
            ),
            axis.text.y = ggplot2::element_text(
                size = ytick_size,
                colour = "black"
            ),
            strip.background = ggplot2::element_blank(),
            strip.text.x = ggplot2::element_text(
                size = title_size,
                face = if (
                    italic_gene_title && !faceted
                ) "italic" else "bold",
                colour = "black"
            ),
            strip.text.y = ggplot2::element_text(
                size = title_size,
                face = if (
                    italic_gene_title && faceted
                ) "italic" else "bold",
                colour = "black"
            ),
            plot.title = ggplot2::element_text(
                size = title_size,
                face = if (
                    italic_gene_title &&
                    n_genes == 1L &&
                    identical(title, genes_found[1])
                ) "italic" else "bold",
                hjust = 0.5,
                colour = "black"
            ),
            legend.position = if (show_legend) {
                "right"
            } else {
                "none"
            },
            legend.title = ggplot2::element_text(
                size = legend_title_size
            ),
            legend.text = ggplot2::element_text(
                size = legend_text_size
            ),
            panel.spacing = grid::unit(
                1,
                "lines"
            ),
            plot.margin = ggplot2::margin(
                8, 8, 8, 8
            )
        )

    # 26. Save plot

    if (is.null(height)) {
        height <- if (faceted) {
            max(
                3.5,
                n_genes * 2.5
            )
        } else {
            max(
                3.5,
                ceiling(n_genes / facet_columns) * 3
            )
        }
    }

    if (!is.null(save)) {
        dir.create(
            dirname(save),
            recursive = TRUE,
            showWarnings = FALSE
        )

        save_args <- list(
            filename = save,
            plot = p,
            width = width,
            height = height,
            units = "in"
        )

        if (
            grepl("\\.pdf$", save, ignore.case = TRUE) &&
            capabilities("cairo")
        ) {
            save_args$device <- grDevices::cairo_pdf
        } else {
            save_args$dpi <- 300
        }

        do.call(
            ggplot2::ggsave,
            save_args
        )
    }

    # 27. Prepare final statistical table

    stats_df$Stratum_variable <- rep(
        if (dodged) {
            group_by
        } else if (!is.null(split_by)) {
            split_by
        } else {
            "All"
        },
        nrow(stats_df)
    )

    stats_df$Comparison_variable <- rep(
        if (dodged) split_by else group_by,
        nrow(stats_df)
    )

    stats_df$Test <- rep(
        test_name,
        nrow(stats_df)
    )

    stats_df$Adjustment <- rep(
        p_adjust_method,
        nrow(stats_df)
    )

    stats_df <- stats_df[, c(
        "Gene",
        "Stratum_variable",
        "Stratum",
        "Comparison_variable",
        "Group1",
        "Group2",
        "n1",
        "n2",
        "Mean1",
        "Mean2",
        "Median1",
        "Median2",
        "Statistic",
        "p_value",
        "FDR",
        "p_adjusted",
        "Label",
        "Test",
        "Adjustment",
        "Test_status"
    ), drop = FALSE]

    rownames(stats_df) <- NULL

    # 28. Verbose summary

    if (verbose) {
        message("========================================")
        message("Bulk RNA-seq violin plot")
        message("========================================")

        message(
            "Genes: ",
            paste(genes_found, collapse = ", ")
        )

        message("Group by: ", group_by)

        message(
            "Split by: ",
            if (is.null(split_by)) "None" else split_by
        )

        message("Split layout: ", split_layout)

        message("Expression: log2 CPM")

        message("Statistical test: ", test_name)

        message(
            "Statistical adjustment: ",
            p_adjust_method
        )

        message("")

        message("Sample / replicate numbers:")

        print(
            table(
                plot_df$Group,
                plot_df$Split,
                plot_df$Gene
            )
        )

        message("")

        message(
            "Statistical comparisons: ",
            nrow(stats_df)
        )

        message(
            "Valid tests: ",
            length(valid_tests)
        )

        message("========================================")
    }

    # 29. Return results

    return(
        list(
            plot = p,
            stats = stats_df
        )
    )
}


#' Plot expression programs as a gene-set heatmap
#'
#' Resolve ordered gene sets against a prepared bulk-expression object,
#' optionally aggregate samples by metadata combinations, and display the
#' selected genes in named row slices.
#'
#' @param bulk A `bulk_expression_prepared` object returned by
#'   [prepare_bulk_expression()]. Its `logCPM`, `metadata`, `genes`, and `dge`
#'   components must retain identical sample and gene ordering.
#' @param gene_sets Named non-empty list of character vectors containing gene
#'   symbols or stable IDs. List order defines row-slice order. When the same
#'   expression row appears in multiple sets, its first set assignment wins.
#' @param gene_col Character scalar naming the preferred gene-symbol column in
#'   `bulk$genes`. Stable IDs are used when this column is absent or blank.
#' @param gene_id_col Character scalar naming the preferred stable-ID column in
#'   `bulk$genes`. Annotation row names are used when this column is absent.
#' @param aggregate_by `NULL` or a unique character vector naming metadata
#'   columns whose combinations define aggregated heatmap columns.
#' @param aggregate_fun Function used to combine replicate expression values
#'   within each aggregate group. It must accept a numeric vector and
#'   `na.rm = TRUE`, and return one finite numeric value.
#' @param factor_orders `NULL` or a named list mapping metadata columns to
#'   unique character vectors defining their level order. Observed values not
#'   listed are appended in first-seen order.
#' @param order_by `NULL` or a unique character vector naming metadata columns
#'   used for explicit heatmap-column ordering after optional aggregation.
#' @param annotation_cols `NULL` or a unique character vector naming metadata
#'   columns shown above the heatmap.
#' @param annotation_colors `NULL` or a named list of annotation colour maps
#'   passed to [ComplexHeatmap::HeatmapAnnotation()].
#' @param show_annotation_name Logical scalar. Whether top-annotation names are
#'   displayed.
#' @param show_annotation_legend Logical scalar. Whether top-annotation legends
#'   are displayed.
#' @param row_zscore Logical scalar. Whether each selected gene is standardized
#'   across displayed columns. Zero-variance genes are removed before scaling.
#' @param z_cap `NULL` or a positive numeric scalar used to cap row z-scores
#'   symmetrically. It is ignored when `row_zscore = FALSE`.
#' @param col_fun `NULL` or a colour-mapping function accepted by
#'   [ComplexHeatmap::Heatmap()]. The default uses
#'   `GENE_SET_HEATMAP_COLORS` across the observed or capped range.
#' @param preserve_gene_order Logical scalar. Whether to force the requested
#'   gene order and disable row clustering. Set to `FALSE` for `cluster_rows`
#'   to take effect.
#' @param cluster_rows Logical scalar. Whether rows are clustered when
#'   `preserve_gene_order = FALSE`.
#' @param cluster_row_slices Logical scalar. Whether named gene-set slices are
#'   clustered relative to one another.
#' @param cluster_columns Logical scalar. Whether displayed columns are
#'   clustered. Enabling this can override the visible `order_by` arrangement.
#' @param show_row_dend,show_column_dend Logical scalars controlling row and
#'   column dendrogram display.
#' @param clustering_distance_rows Character scalar or distance function passed
#'   to [ComplexHeatmap::Heatmap()] for row clustering.
#' @param clustering_method_rows Character scalar naming the row-clustering
#'   linkage method.
#' @param show_row_names Logical scalar. Whether gene labels are displayed.
#' @param row_names_italic Logical scalar. Whether gene labels use italic text.
#' @param row_names_fontsize Positive numeric scalar controlling gene-label
#'   text size.
#' @param show_row_titles Logical scalar. Whether gene-set names are displayed
#'   as row-slice titles.
#' @param row_title_fontsize Positive numeric scalar controlling gene-set title
#'   text size.
#' @param row_gap_mm Non-negative numeric scalar controlling space between
#'   gene-set slices in millimetres.
#' @param show_column_names Logical scalar. Whether sample or aggregate column
#'   labels are displayed.
#' @param column_names_fontsize Positive numeric scalar controlling column-label
#'   text size.
#' @param column_names_rot Numeric scalar giving the column-label rotation in
#'   degrees.
#' @param border Logical scalar. Whether to draw a heatmap border.
#' @param cell_border Character scalar specifying cell-border colour.
#' @param cell_border_lwd Non-negative numeric scalar controlling cell-border
#'   line width.
#' @param use_raster Logical scalar passed to [ComplexHeatmap::Heatmap()].
#' @param heatmap_name Non-empty character scalar used as the heatmap name.
#' @param heatmap_legend_title Non-empty character scalar used as the heatmap
#'   legend title.
#' @param width Positive numeric scalar giving saved figure width in inches.
#' @param height `NULL` or a positive numeric scalar giving saved figure height
#'   in inches. The default scales with the number of displayed genes.
#' @param save `NULL` or a character scalar giving an output path. PDF files use
#'   `grDevices::cairo_pdf`; other paths are written as 300-dpi PNG files.
#' @param draw_plot Logical scalar. Whether to draw the heatmap on the current
#'   graphics device in addition to any saved output.
#' @param verbose Logical scalar. Whether to report gene, column, program,
#'   normalization, aggregation, scaling, and missing-gene summaries.
#'
#' @return Invisibly returns a named list containing:
#'   \describe{
#'     \item{heatmap}{The assembled `ComplexHeatmap::Heatmap` object.}
#'     \item{matrix}{The displayed matrix after optional aggregation, row
#'       standardization, and capping.}
#'     \item{expression}{The selected prepared log2-CPM matrix after optional
#'       aggregation and before row standardization.}
#'     \item{logCPM}{The complete prepared log2-CPM matrix before gene
#'       selection.}
#'     \item{gene_mapping}{Requested set, requested gene, resolved symbol,
#'       stable ID, source count row, and unique display name for every plotted
#'       gene.}
#'     \item{missing_genes}{Requested gene-set members that could not be
#'       resolved, with their originating gene-set names.}
#'     \item{metadata}{Metadata aligned to displayed heatmap columns.}
#'     \item{row_split}{Gene-set factor aligned to displayed matrix rows.}
#'     \item{col_fun}{The colour-mapping function used by the heatmap.}
#'     \item{dge}{The prepared [edgeR::DGEList()] object.}
#'     \item{normalization}{The normalization settings inherited from `bulk`.}
#'   }
#'
#' @details
#' Prepare raw sample-level bulk RNA-seq counts or replicate-aware pseudobulk
#' counts with [prepare_bulk_expression()] before calling this function. This
#' keeps normalization and sample selection consistent across reusable plots.
#' When aggregation is requested, any
#' metadata fields used for ordering or annotation must be constant within
#' every aggregate group; otherwise the function stops rather than displaying
#' a misleading annotation. This heatmap is descriptive and does not replace
#' design-aware differential-expression analysis or biological replication
#' checks. The supplied object is not modified. Required packages are
#' `ComplexHeatmap` and `circlize`.
#'
#' @examples
#' \dontrun{
#' programs <- list(
#'     Stemness = c("GATA2", "KIT", "PROM1"),
#'     Myeloid = c("SPI1", "CEBPA", "MPO")
#' )
#' bulk <- prepare_bulk_expression(
#'     project,
#'     subset = Condition != "Excluded"
#' )
#' program_heatmap <- plot_gene_set_heatmap(
#'     bulk,
#'     gene_sets = programs,
#'     aggregate_by = c("Condition", "Sorting"),
#'     factor_orders = list(Condition = c("Control", "Treated")),
#'     annotation_cols = c("Condition", "Sorting"),
#'     save = "outputs/gene_set_heatmap.pdf"
#' )
#' program_heatmap$gene_mapping
#' program_heatmap$matrix
#' }
#'
#' @export
plot_gene_set_heatmap <- function(
    bulk,
    gene_sets,
    gene_col = "gene_name",
    gene_id_col = "gene_id",
    aggregate_by = NULL,
    aggregate_fun = mean,
    factor_orders = NULL,
    order_by = NULL,
    annotation_cols = NULL,
    annotation_colors = NULL,
    show_annotation_name = FALSE,
    show_annotation_legend = TRUE,
    row_zscore = TRUE,
    z_cap = 2.5,
    col_fun = NULL,
    preserve_gene_order = TRUE,
    cluster_rows = FALSE,
    cluster_row_slices = FALSE,
    cluster_columns = FALSE,
    show_row_dend = FALSE,
    show_column_dend = FALSE,
    clustering_distance_rows = "euclidean",
    clustering_method_rows = "ward.D2",
    show_row_names = TRUE,
    row_names_italic = TRUE,
    row_names_fontsize = 9,
    show_row_titles = TRUE,
    row_title_fontsize = 9,
    row_gap_mm = 2,
    show_column_names = TRUE,
    column_names_fontsize = 8,
    column_names_rot = 45,
    border = TRUE,
    cell_border = "white",
    cell_border_lwd = 0.4,
    use_raster = FALSE,
    heatmap_name = "Row z-score",
    heatmap_legend_title = "Expression\nrow z-score",
    width = 8,
    height = NULL,
    save = NULL,
    draw_plot = TRUE,
    verbose = TRUE
) {
    required_packages <- c("ComplexHeatmap", "circlize")
    missing_packages <- required_packages[!vapply(
        required_packages,
        requireNamespace,
        logical(1),
        quietly = TRUE
    )]
    if (length(missing_packages) > 0L) {
        stop(
            "Please install required package(s): ",
            paste(missing_packages, collapse = ", "), call. = FALSE
        )
    }

    scalar_text <- function(x) {
        is.character(x) && length(x) == 1L && !is.na(x) && nzchar(x)
    }
    if (!scalar_text(gene_col) || !scalar_text(gene_id_col) ||
        !scalar_text(heatmap_name) || !scalar_text(heatmap_legend_title) ||
        !scalar_text(cell_border) ||
        (!is.null(save) && !scalar_text(save))) {
        stop("Column, display, and path arguments must be non-empty strings.",
             call. = FALSE)
    }
    if (!is.function(aggregate_fun)) {
        stop("`aggregate_fun` must be a function.", call. = FALSE)
    }
    if (!is.null(col_fun) && !is.function(col_fun)) {
        stop("`col_fun` must be NULL or a colour-mapping function.",
             call. = FALSE)
    }
    if (!(scalar_text(clustering_distance_rows) ||
        is.function(clustering_distance_rows)) ||
        !scalar_text(clustering_method_rows)) {
        stop("Row clustering distance and method arguments are invalid.",
             call. = FALSE)
    }

    logical_arguments <- list(
        show_annotation_name = show_annotation_name,
        show_annotation_legend = show_annotation_legend,
        row_zscore = row_zscore,
        preserve_gene_order = preserve_gene_order,
        cluster_rows = cluster_rows,
        cluster_row_slices = cluster_row_slices,
        cluster_columns = cluster_columns,
        show_row_dend = show_row_dend,
        show_column_dend = show_column_dend,
        show_row_names = show_row_names,
        row_names_italic = row_names_italic,
        show_row_titles = show_row_titles,
        show_column_names = show_column_names,
        border = border,
        use_raster = use_raster,
        draw_plot = draw_plot,
        verbose = verbose
    )
    invalid_logical <- names(logical_arguments)[!vapply(
        logical_arguments,
        function(x) is.logical(x) && length(x) == 1L && !is.na(x),
        logical(1)
    )]
    if (length(invalid_logical) > 0L) {
        stop(
            "These arguments must be single TRUE/FALSE values: ",
            paste(invalid_logical, collapse = ", "), call. = FALSE
        )
    }
    numeric_arguments <- list(
        row_names_fontsize = row_names_fontsize,
        row_title_fontsize = row_title_fontsize,
        row_gap_mm = row_gap_mm,
        column_names_fontsize = column_names_fontsize,
        column_names_rot = column_names_rot,
        cell_border_lwd = cell_border_lwd,
        width = width
    )
    invalid_numeric <- names(numeric_arguments)[!vapply(
        numeric_arguments,
        function(x) is.numeric(x) && length(x) == 1L &&
            !is.na(x) && is.finite(x),
        logical(1)
    )]
    if (length(invalid_numeric) > 0L) {
        stop(
            "These arguments must be finite numeric scalars: ",
            paste(invalid_numeric, collapse = ", "), call. = FALSE
        )
    }
    if (row_names_fontsize <= 0 ||
        row_title_fontsize <= 0 || row_gap_mm < 0 ||
        column_names_fontsize <= 0 || cell_border_lwd < 0 || width <= 0) {
        stop("Display values are outside allowed ranges.",
             call. = FALSE)
    }
    if (!is.null(height) && (!is.numeric(height) || length(height) != 1L ||
        is.na(height) || !is.finite(height) || height <= 0)) {
        stop("`height` must be NULL or a positive numeric scalar.", call. = FALSE)
    }
    if (!is.null(z_cap) && (!is.numeric(z_cap) || length(z_cap) != 1L ||
        is.na(z_cap) || !is.finite(z_cap) || z_cap <= 0)) {
        stop("`z_cap` must be NULL or a positive numeric scalar.", call. = FALSE)
    }

    if (!is.list(bulk)) {
        stop(
            "`bulk` must be the output of prepare_bulk_expression().",
            call. = FALSE
        )
    }
    required_objects <- c("logCPM", "metadata", "genes", "dge")
    missing_objects <- setdiff(required_objects, names(bulk))
    if (length(missing_objects) > 0L) {
        stop(
            "`bulk` is missing: ", paste(missing_objects, collapse = ", "),
            ". Run prepare_bulk_expression() first.",
            call. = FALSE
        )
    }
    logcpm <- bulk$logCPM
    meta <- as.data.frame(bulk$metadata)
    anno <- as.data.frame(bulk$genes)
    dge <- bulk$dge
    normalization_label <- if (!is.null(bulk$normalization$label)) {
        bulk$normalization$label
    } else {
        "precomputed log2 CPM"
    }
    if ((!is.matrix(logcpm) && !inherits(logcpm, "Matrix")) ||
        !is.numeric(logcpm) || nrow(logcpm) == 0L || ncol(logcpm) == 0L) {
        stop("`bulk$logCPM` must be a non-empty numeric matrix-like object.",
             call. = FALSE)
    }
    if (is.null(rownames(logcpm)) || is.null(colnames(logcpm)) ||
        is.null(rownames(meta)) || is.null(rownames(anno))) {
        stop("Expression, metadata, and annotations require row/column names.",
             call. = FALSE)
    }
    if (anyDuplicated(rownames(logcpm)) || anyDuplicated(colnames(logcpm)) ||
        anyDuplicated(rownames(meta)) || anyDuplicated(rownames(anno))) {
        stop("Sample and gene identifiers must be unique.", call. = FALSE)
    }
    if (anyNA(logcpm) || any(!is.finite(logcpm))) {
        stop("`bulk$logCPM` must contain finite values.",
             call. = FALSE)
    }
    if (!identical(colnames(logcpm), rownames(meta))) {
        stop("Expression columns and metadata rows are not aligned.",
             call. = FALSE)
    }
    if (!identical(rownames(logcpm), rownames(anno))) {
        stop("Expression rows and gene annotation rows are not aligned.",
             call. = FALSE)
    }

    if (!is.list(gene_sets) || length(gene_sets) == 0L ||
        is.null(names(gene_sets)) || anyNA(names(gene_sets)) ||
        any(!nzchar(names(gene_sets))) || anyDuplicated(names(gene_sets))) {
        stop("`gene_sets` must be a non-empty list with unique names.",
             call. = FALSE)
    }
    gene_sets <- lapply(gene_sets, function(genes) {
        genes <- unique(as.character(genes))
        genes[!is.na(genes) & nzchar(genes)]
    })
    empty_sets <- names(gene_sets)[lengths(gene_sets) == 0L]
    if (length(empty_sets) > 0L) {
        stop(
            "Gene sets cannot be empty after cleaning: ",
            paste(empty_sets, collapse = ", "), call. = FALSE
        )
    }

    if (!is.null(factor_orders)) {
        if (!is.list(factor_orders) || is.null(names(factor_orders)) ||
            anyNA(names(factor_orders)) || any(!nzchar(names(factor_orders))) ||
            anyDuplicated(names(factor_orders))) {
            stop("`factor_orders` must be NULL or a uniquely named list.",
                 call. = FALSE)
        }
        missing_factor_columns <- setdiff(names(factor_orders), colnames(meta))
        if (length(missing_factor_columns) > 0L) {
            stop(
                "factor_orders column(s) not found: ",
                paste(missing_factor_columns, collapse = ", "), call. = FALSE
            )
        }
        for (column in names(factor_orders)) {
            requested_levels <- factor_orders[[column]]
            if (!is.character(requested_levels) || anyNA(requested_levels) ||
                any(!nzchar(requested_levels)) || anyDuplicated(requested_levels)) {
                stop("Every factor order must contain unique non-empty strings.",
                     call. = FALSE)
            }
            observed_levels <- unique(as.character(meta[[column]]))
            if (anyNA(observed_levels) || any(!nzchar(observed_levels))) {
                stop("Ordered metadata fields cannot contain missing values.",
                     call. = FALSE)
            }
            levels_use <- c(
                requested_levels, setdiff(observed_levels, requested_levels)
            )
            levels_use <- levels_use[levels_use %in% observed_levels]
            meta[[column]] <- factor(
                as.character(meta[[column]]), levels = levels_use
            )
        }
    }

    anno$.GeneID <- if (gene_id_col %in% colnames(anno)) {
        as.character(anno[[gene_id_col]])
    } else {
        rownames(anno)
    }
    bad_ids <- is.na(anno$.GeneID) | !nzchar(anno$.GeneID)
    anno$.GeneID[bad_ids] <- rownames(anno)[bad_ids]
    anno$.GeneName <- if (gene_col %in% colnames(anno)) {
        as.character(anno[[gene_col]])
    } else {
        anno$.GeneID
    }
    bad_names <- is.na(anno$.GeneName) | !nzchar(anno$.GeneName)
    anno$.GeneName[bad_names] <- anno$.GeneID[bad_names]

    mapping_rows <- list()
    mapping_index <- 0L
    missing_gene_rows <- list()
    for (set_name in names(gene_sets)) {
        for (gene in gene_sets[[set_name]]) {
            candidates <- which(anno$.GeneName == gene | anno$.GeneID == gene)
            if (length(candidates) == 0L) {
                missing_gene_rows[[length(missing_gene_rows) + 1L]] <- data.frame(
                    GeneSet = set_name,
                    RequestedGene = gene,
                    stringsAsFactors = FALSE
                )
                warning("Gene not found: ", gene, " [", set_name, "]",
                        call. = FALSE)
                next
            }
            if (length(candidates) > 1L) {
                mean_expression <- rowMeans(
                    logcpm[candidates, , drop = FALSE], na.rm = TRUE
                )
                candidates <- candidates[which.max(mean_expression)]
                if (verbose) {
                    message(
                        "Gene ", gene, " matched multiple rows; using ",
                        anno$.GeneID[candidates]
                    )
                }
            }
            mapping_index <- mapping_index + 1L
            mapping_rows[[mapping_index]] <- data.frame(
                GeneSet = set_name,
                RequestedGene = gene,
                GeneName = anno$.GeneName[candidates],
                GeneID = anno$.GeneID[candidates],
                MatrixRow = rownames(anno)[candidates],
                stringsAsFactors = FALSE
            )
        }
    }
    if (length(mapping_rows) == 0L) {
        stop("None of the requested genes were found.", call. = FALSE)
    }
    gene_mapping <- do.call(rbind, mapping_rows)
    rownames(gene_mapping) <- NULL
    duplicated_rows <- duplicated(gene_mapping$MatrixRow)
    if (any(duplicated_rows) && verbose) {
        message(sum(duplicated_rows), " duplicate gene-set assignment(s) removed.")
    }
    gene_mapping <- gene_mapping[!duplicated_rows, , drop = FALSE]

    expression_matrix <- logcpm[gene_mapping$MatrixRow, , drop = FALSE]
    display_names <- make.unique(gene_mapping$GeneName)
    rownames(expression_matrix) <- display_names
    gene_mapping$DisplayName <- display_names

    character_columns <- function(x, argument) {
        if (is.null(x)) {
            return(NULL)
        }
        if (!is.character(x) || length(x) == 0L || anyNA(x) ||
            any(!nzchar(x)) || anyDuplicated(x)) {
            stop("`", argument, "` must contain unique non-empty names.",
                 call. = FALSE)
        }
        x
    }
    aggregate_by <- character_columns(aggregate_by, "aggregate_by")
    order_by <- character_columns(order_by, "order_by")
    annotation_cols <- character_columns(annotation_cols, "annotation_cols")
    if (!is.null(annotation_colors) && is.null(annotation_cols)) {
        stop("`annotation_colors` requires `annotation_cols`.", call. = FALSE)
    }
    requested_metadata <- unique(c(aggregate_by, order_by, annotation_cols))
    missing_metadata <- setdiff(requested_metadata, colnames(meta))
    if (length(missing_metadata) > 0L) {
        stop(
            "Requested metadata column(s) not found: ",
            paste(missing_metadata, collapse = ", "), call. = FALSE
        )
    }

    if (!is.null(aggregate_by)) {
        label_parts <- lapply(meta[aggregate_by], as.character)
        invalid_aggregate_values <- vapply(
            label_parts,
            function(x) anyNA(x) || any(!nzchar(x)),
            logical(1)
        )
        if (any(invalid_aggregate_values)) {
            stop("Aggregation columns cannot contain missing or empty values.",
                 call. = FALSE)
        }
        group_labels <- do.call(paste, c(label_parts, sep = " | "))
        first_group_rows <- which(!duplicated(group_labels))
        ordering_data <- meta[first_group_rows, aggregate_by, drop = FALSE]
        group_order_index <- do.call(
            order, c(ordering_data, list(na.last = TRUE))
        )
        group_levels <- group_labels[first_group_rows][group_order_index]

        aggregate_one_group <- function(group_label) {
            sample_indices <- which(group_labels == group_label)
            if (length(sample_indices) == 1L) {
                return(as.numeric(expression_matrix[, sample_indices]))
            }
            vapply(seq_len(nrow(expression_matrix)), function(row_index) {
                value <- aggregate_fun(
                    expression_matrix[row_index, sample_indices], na.rm = TRUE
                )
                if (!is.numeric(value) || length(value) != 1L ||
                    is.na(value) || !is.finite(value)) {
                    stop(
                        "`aggregate_fun` must return one finite numeric value ",
                        "per gene and group.", call. = FALSE
                    )
                }
                as.numeric(value)
            }, numeric(1))
        }
        aggregated_columns <- lapply(group_levels, aggregate_one_group)
        matrix_plot <- do.call(cbind, aggregated_columns)
        rownames(matrix_plot) <- rownames(expression_matrix)
        colnames(matrix_plot) <- group_levels

        metadata_fields <- unique(c(aggregate_by, order_by, annotation_cols))
        aggregate_metadata_rows <- lapply(group_levels, function(group_label) {
            sample_indices <- which(group_labels == group_label)
            for (column in metadata_fields) {
                values <- meta[[column]][sample_indices]
                observed <- unique(as.character(values[!is.na(values)]))
                if (length(observed) != 1L || anyNA(values)) {
                    stop(
                        "Metadata column '", column,
                        "' is not constant within aggregate group '",
                        group_label, "'.", call. = FALSE
                    )
                }
            }
            output <- meta[sample_indices[1L], metadata_fields, drop = FALSE]
            output$.HeatmapID <- group_label
            output
        })
        column_metadata <- do.call(rbind, aggregate_metadata_rows)
        rownames(column_metadata) <- group_levels
    } else {
        matrix_plot <- expression_matrix
        column_metadata <- meta
        column_metadata$.HeatmapID <- rownames(column_metadata)
    }

    if (!is.null(order_by)) {
        if (anyNA(column_metadata[order_by])) {
            stop("Ordering columns cannot contain missing values.", call. = FALSE)
        }
        order_index <- do.call(
            order, c(column_metadata[order_by], list(na.last = TRUE))
        )
        column_metadata <- column_metadata[order_index, , drop = FALSE]
        matrix_plot <- matrix_plot[
            , column_metadata$.HeatmapID, drop = FALSE
        ]
    }

    if (row_zscore) {
        if (ncol(matrix_plot) < 2L) {
            stop("At least two displayed columns are required for row z-scores.",
                 call. = FALSE)
        }
        row_sd <- apply(matrix_plot, 1L, stats::sd)
        keep_gene <- is.finite(row_sd) & row_sd > 0
        if (any(!keep_gene)) {
            warning(
                sum(!keep_gene),
                " gene(s) had zero or undefined variance and were removed.",
                call. = FALSE
            )
            matrix_plot <- matrix_plot[keep_gene, , drop = FALSE]
            gene_mapping <- gene_mapping[keep_gene, , drop = FALSE]
        }
        if (nrow(matrix_plot) == 0L) {
            stop("No variable genes remain for row z-scoring.", call. = FALSE)
        }
        matrix_scaled <- t(scale(t(matrix_plot)))
    } else {
        matrix_scaled <- matrix_plot
    }
    if (row_zscore && !is.null(z_cap)) {
        matrix_scaled <- pmax(pmin(matrix_scaled, z_cap), -z_cap)
    }

    gene_set_order <- names(gene_sets)
    row_split <- factor(gene_mapping$GeneSet, levels = gene_set_order)
    cluster_rows_use <- if (preserve_gene_order) FALSE else cluster_rows

    top_annotation <- NULL
    if (!is.null(annotation_cols)) {
        if (!is.null(annotation_colors) &&
            (!is.list(annotation_colors) || is.null(names(annotation_colors)) ||
             anyNA(names(annotation_colors)) || any(!nzchar(names(annotation_colors))))) {
            stop("`annotation_colors` must be NULL or a named list.",
                 call. = FALSE)
        }
        annotation_data <- column_metadata[, annotation_cols, drop = FALSE]
        annotation_arguments <- list(
            df = annotation_data,
            show_annotation_name = show_annotation_name,
            show_legend = show_annotation_legend
        )
        if (!is.null(annotation_colors)) {
            annotation_arguments$col <- annotation_colors
        }
        top_annotation <- do.call(
            ComplexHeatmap::HeatmapAnnotation, annotation_arguments
        )
    }

    legend_breaks <- NULL
    if (is.null(col_fun)) {
        if (row_zscore) {
            color_limit <- if (is.null(z_cap)) max(abs(matrix_scaled)) else z_cap
            if (!is.finite(color_limit) || color_limit == 0) {
                color_limit <- 1
            }
            legend_breaks <- c(
                -color_limit, -0.4 * color_limit, 0,
                0.4 * color_limit, color_limit
            )
            col_fun <- circlize::colorRamp2(
                legend_breaks, GENE_SET_HEATMAP_COLORS
            )
        } else {
            expression_range <- range(matrix_scaled)
            if (diff(expression_range) == 0) {
                expression_range <- expression_range + c(-1, 1)
            }
            color_breaks <- seq(
                expression_range[1L], expression_range[2L], length.out = 5L
            )
            col_fun <- circlize::colorRamp2(
                color_breaks, GENE_SET_HEATMAP_COLORS
            )
        }
    }

    heatmap_legend_parameters <- list(
        title = heatmap_legend_title,
        title_gp = grid::gpar(fontsize = 10, fontface = "bold"),
        labels_gp = grid::gpar(fontsize = 9)
    )
    if (!is.null(legend_breaks)) {
        heatmap_legend_parameters$at <- legend_breaks
    }
    row_title_value <- if (show_row_titles) levels(row_split) else NULL
    heatmap <- ComplexHeatmap::Heatmap(
        matrix_scaled,
        name = heatmap_name,
        col = col_fun,
        top_annotation = top_annotation,
        split = row_split,
        row_title = row_title_value,
        row_title_gp = grid::gpar(
            fontsize = row_title_fontsize, fontface = "bold"
        ),
        row_gap = grid::unit(row_gap_mm, "mm"),
        cluster_rows = cluster_rows_use,
        cluster_row_slices = cluster_row_slices,
        clustering_distance_rows = clustering_distance_rows,
        clustering_method_rows = clustering_method_rows,
        show_row_dend = show_row_dend,
        show_row_names = show_row_names,
        row_names_gp = grid::gpar(
            fontsize = row_names_fontsize,
            fontface = if (row_names_italic) "italic" else "plain"
        ),
        cluster_columns = cluster_columns,
        show_column_dend = show_column_dend,
        show_column_names = show_column_names,
        column_names_rot = column_names_rot,
        column_names_gp = grid::gpar(fontsize = column_names_fontsize),
        border = border,
        rect_gp = grid::gpar(col = cell_border, lwd = cell_border_lwd),
        use_raster = use_raster,
        heatmap_legend_param = heatmap_legend_parameters
    )

    if (is.null(height)) {
        height <- max(5, nrow(matrix_scaled) * 0.23 + 2)
    }
    draw_heatmap <- function() {
        ComplexHeatmap::draw(
            heatmap,
            heatmap_legend_side = "right",
            annotation_legend_side = "right"
        )
    }
    if (!is.null(save)) {
        save_heatmap <- function() {
            if (grepl("\\.pdf$", save, ignore.case = TRUE)) {
                grDevices::cairo_pdf(filename = if (is.null(save)) NA else save, width = width, height = height)
            } else {
                grDevices::png(
                    filename = save,
                    width = width,
                    height = height,
                    units = "in",
                    res = 300
                )
            }
            on.exit(grDevices::dev.off(), add = TRUE)
            draw_heatmap()
        }
        save_heatmap()
    }
    if (draw_plot) {
        draw_heatmap()
    }

    missing_gene_data <- if (length(missing_gene_rows) == 0L) {
        data.frame(GeneSet = character(0), RequestedGene = character(0))
    } else {
        do.call(rbind, missing_gene_rows)
    }
    rownames(missing_gene_data) <- NULL
    if (verbose) {
        message("")
        message("==========================================")
        message(" Gene-set expression heatmap")
        message("==========================================")
        message("Genes plotted:       ", nrow(matrix_scaled))
        message("Columns plotted:     ", ncol(matrix_scaled))
        message("Gene programs:       ", length(unique(gene_mapping$GeneSet)))
        if (is.null(aggregate_by)) {
            message("Expression level:    individual samples")
        } else {
            message("Aggregated by:       ", paste(aggregate_by, collapse = " + "))
        }
        message("Normalization:        ", normalization_label)
        if (row_zscore) {
            message("Scaling:             row z-score")
            message(
                "Z-score cap:         ",
                if (is.null(z_cap)) "none" else paste0("+/-", z_cap)
            )
        }
        message("")
        message("Genes per program:")
        print(table(gene_mapping$GeneSet))
        if (nrow(missing_gene_data) > 0L) {
            message("")
            message("Missing genes:")
            print(missing_gene_data)
        }
        message("==========================================")
    }

    invisible(list(
        heatmap = heatmap,
        matrix = matrix_scaled,
        expression = matrix_plot,
        logCPM = logcpm,
        gene_mapping = gene_mapping,
        missing_genes = missing_gene_data,
        metadata = column_metadata,
        row_split = row_split,
        col_fun = col_fun,
        dge = dge,
        normalization = bulk$normalization
    ))
}


#' Plot differential-expression genes as group-mean expression
#'
#' @param de_result DE data frame, edgeR TopTags, or list with a `results`
#'   data frame. Gene identifiers must match expression row names.
#' @param object Seurat object. Supply this or the `expr` and `meta` pair.
#' @param group_col Metadata column defining the heatmap groups.
#' @param group_order Distinct group labels in display order.
#' @param gene_col Gene identifier column. Autodetected or taken from row names.
#' @param logfc_col Column containing log fold changes.
#' @param fdr_col Adjusted p-value column. Autodetected if NULL.
#' @param direction_col Column with DE direction labels, if present.
#' @param direction_order Optional order of the displayed direction blocks.
#' @param positive_group Group corresponding to positive logFC when inferring
#'   direction for two groups. Defaults to the second group.
#' @param fdr_cutoff,logfc_cutoff Maximum adjusted p-value and minimum absolute
#'   fold change on the log scale. NULL disables the respective cutoff.
#' @param expr_cutoff,expr_col Optional minimum abundance and its DE column.
#' @param n_genes_per_direction Optional maximum selected genes per direction.
#' @param exclude_directions Direction labels to exclude, case-insensitively.
#' @param order_by Initial ranking by absolute logFC or adjusted p-value.
#' @param cluster_rows Whether to cluster genes within each direction.
#' @param clustering_distance,clustering_method Distance and linkage used
#'   when ordering genes within each direction block.
#' @param assay,layer Assay and expression layer or slot for Seurat input.
#' @param mean_expression Use `"log1p_mean"` to back-transform normalized
#'   natural-log1p values, take linear means, and reapply log1p;
#'   `"linear_mean"` returns linear means; `"as_is"` averages input values.
#'   Defaults to log1p_mean for Seurat and as_is for matrix input.
#' @param row_scaling Transformation applied to group means by gene. One of
#'   `"zscore"`, `"center"`, `"none"`, or `"minmax"`.
#' @param colour_limit Optional positive limit used to map values to colours.
#' @param colours Ordered colour vector. Defaults to GROUP_DE_HEATMAP_COLORS.
#' @param show_gene_names,show_column_names,show_direction,show_legend Include
#'   row labels, group names, direction titles, and the legend, respectively.
#' @param row_font_size,column_font_size,direction_font_size Font sizes in points.
#' @param column_names_rot Rotation of group labels in degrees.
#' @param row_gap Gap between direction blocks in millimetres.
#' @param cell_height,cell_width Heatmap cell dimensions in millimetres.
#' @param heatmap_name Legend title. Defaults to a label for the scaling mode.
#' @param draw_heatmap Whether to draw the ComplexHeatmap immediately.
#' @param verbose Whether to print gene filters and group counts.
#' @param expr Numeric genes-by-cells or genes-by-samples expression matrix.
#'   Supports sparse Matrix objects. Row and column identifiers must be unique.
#' @param meta Data frame keyed by observation ID in its row names. Every
#'   expression column must have a metadata row. Row order may differ.
#' @return Invisibly, a list with the ComplexHeatmap, plotted values, unscaled
#'   group means, selected DE rows, group sizes, unmatched genes and colour
#'   function. Columns represent groups for either input mode.
#' @export
plot_DE_heatmap <- function(
    de_result,
    object = NULL,
    group_col,
    group_order,

    # DE result columns
    gene_col = NULL,
    logfc_col = "logFC",
    fdr_col = NULL,
    direction_col = "Direction",
    direction_order = NULL,
    positive_group = NULL,

    # Gene filtering
    fdr_cutoff = 0.05,
    logfc_cutoff = 0,
    expr_cutoff = NULL,
    expr_col = NULL,
    n_genes_per_direction = NULL,
    exclude_directions = c(
        "NS",
        "Not significant",
        "Non-significant",
        "Unchanged"
    ),

    # Gene ordering and clustering
    order_by = c("logFC", "adj.p"),
    cluster_rows = TRUE,
    clustering_distance = c(
        "pearson",
        "spearman",
        "euclidean"
    ),
    clustering_method = "ward.D2",

    # Expression extraction
    assay = "RNA",
    layer = "data",
    mean_expression = c(
        "log1p_mean",
        "linear_mean",
        "as_is"
    ),

    # Row scaling
    row_scaling = c(
        "zscore",
        "center",
        "none",
        "minmax"
    ),

    # Colour settings
    colour_limit = NULL,
    colours = GROUP_DE_HEATMAP_COLORS,

    # Heatmap appearance
    show_gene_names = FALSE,
    show_column_names = TRUE,
    show_direction = FALSE,
    show_legend = TRUE,

    row_font_size = 8,
    column_font_size = 11,
    column_names_rot = 90,
    direction_font_size = 10,

    row_gap = 0,
    cell_height = 2,
    cell_width = 10,
    heatmap_name = NULL,

    # Output
    draw_heatmap = TRUE,
    verbose = TRUE,
    expr = NULL,
    meta = NULL
) {

    # Check packages and arguments

    from_seurat <- !is.null(object)
    if (from_seurat && (!is.null(expr) || !is.null(meta))) {
        stop("Supply either object or the expr and meta pair.")
    }
    if (!from_seurat && (is.null(expr) || is.null(meta))) {
        stop("Supply a Seurat object or both expr and meta.")
    }
    if (from_seurat && !inherits(object, "Seurat")) {
        stop("object must be a Seurat object.")
    }
    if (missing(mean_expression) && !from_seurat) mean_expression <- "as_is"
    packages <- c("Matrix", "ComplexHeatmap", "circlize")
    if (from_seurat) packages <- c(packages, "SeuratObject")
    for (pkg in packages) {
        if (!requireNamespace(pkg, quietly = TRUE)) {
            stop(pkg, " is required.")
        }
    }

    order_by <- match.arg(order_by)
    row_scaling <- match.arg(row_scaling)
    mean_expression <- match.arg(mean_expression)
    clustering_distance <- match.arg(clustering_distance)

    group_order <- as.character(group_order)

    if (
        length(group_order) < 2L ||
        anyDuplicated(group_order) ||
        anyNA(group_order)
    ) {
        stop("Provide at least two distinct groups.")
    }

    if (is.null(positive_group)) {
        positive_group <- group_order[2]
    }

    if (
        length(positive_group) != 1L ||
        !positive_group %in% group_order
    ) {
        stop("positive_group must occur in group_order.")
    }

    if (!is.null(n_genes_per_direction)) {

        if (
            length(n_genes_per_direction) != 1L ||
            !is.finite(n_genes_per_direction) ||
            n_genes_per_direction < 1 ||
            n_genes_per_direction %% 1 != 0
        ) {
            stop(
                "n_genes_per_direction must be ",
                "a positive integer."
            )
        }
    }

    # Prepare limma or edgeR results

    # Support edgeR TopTags objects
    if (inherits(de_result, "TopTags")) {
        de_result <- de_result$table
    }

    if (!is.data.frame(de_result) && is.list(de_result) &&
        is.data.frame(de_result$results)) {
        de_result <- de_result$results
    }
    de <- as.data.frame(de_result)

    if (!nrow(de)) {
        stop("The DE result is empty.")
    }

    if (!logfc_col %in% colnames(de)) {
        stop("Cannot find logFC column: ", logfc_col)
    }

    # 2.1. Identify adjusted P value column

    if (is.null(fdr_col)) {

        candidates <- intersect(
            c(
                "adj.P.Val",
                "FDR",
                "padj",
                "p_val_adj",
                "adj.P"
            ),
            colnames(de)
        )

        if (!length(candidates)) {
            stop("Cannot identify adjusted P value column.")
        }

        fdr_col <- candidates[1]
    }

    if (!fdr_col %in% colnames(de)) {
        stop(
            "Cannot find adjusted P value column: ",
            fdr_col
        )
    }

    # 2.2. Identify expression abundance column

    if (is.null(expr_col)) {

        candidates <- intersect(
            c("AveExpr", "logCPM"),
            colnames(de)
        )

        if (length(candidates)) {
            expr_col <- candidates[1]
        }
    }

    # 2.3. Identify gene names

    if (is.null(gene_col)) {

        candidates <- intersect(
            c(
                "Symbol",
                "Gene",
                "gene",
                "gene_name",
                "gene_symbol",
                "symbol",
                "GeneSymbol",
                "Geneid"
            ),
            colnames(de)
        )

        if (length(candidates)) {
            gene_col <- candidates[1]
        }
    }

    if (is.null(gene_col)) {

        if (identical(
            rownames(de),
            as.character(seq_len(nrow(de)))
        )) {
            stop(
                "Cannot identify gene names. ",
                "Please specify gene_col."
            )
        }

        de$.gene <- rownames(de)

    } else {

        if (!gene_col %in% colnames(de)) {
            stop("Cannot find gene column: ", gene_col)
        }

        de$.gene <- as.character(de[[gene_col]])
    }

    de$.gene <- trimws(de$.gene)

    de$.logFC <- as.numeric(
        as.character(de[[logfc_col]])
    )

    de$.FDR <- as.numeric(
        as.character(de[[fdr_col]])
    )

    # Prepare Direction information

    original_direction_order <- NULL

    if (direction_col %in% colnames(de)) {

        # Preserve the existing Direction factor levels
        if (is.factor(de[[direction_col]])) {

            original_direction_order <- trimws(
                levels(de[[direction_col]])
            )
        }

        de$.Direction <- trimws(
            as.character(de[[direction_col]])
        )

    } else {

        # Infer Direction from logFC if absent
        if (length(group_order) != 2L) {
            stop(
                "Direction must be provided when ",
                "plotting more than two groups."
            )
        }

        negative_group <- setdiff(
            group_order,
            positive_group
        )

        de$.Direction <- ifelse(

            de$.logFC > 0,
            paste0(positive_group, " higher"),

            ifelse(
                de$.logFC < 0,
                paste0(negative_group, " higher"),
                "NS"
            )
        )

        original_direction_order <- paste0(
            group_order,
            " higher"
        )
    }

    # Filter differential expression results

    keep <- (
        !is.na(de$.gene) &
        nzchar(de$.gene) &
        is.finite(de$.logFC) &
        is.finite(de$.FDR) &
        !is.na(de$.Direction) &
        nzchar(de$.Direction) &
        !tolower(de$.Direction) %in%
            tolower(exclude_directions)
    )

    # Adjusted P value cutoff
    if (!is.null(fdr_cutoff)) {
        keep <- keep & de$.FDR <= fdr_cutoff
    }

    # Absolute logFC cutoff
    if (!is.null(logfc_cutoff)) {

        keep <- keep &
            abs(de$.logFC) >= logfc_cutoff
    }

    # Expression abundance cutoff
    if (!is.null(expr_cutoff)) {

        if (
            is.null(expr_col) ||
            !expr_col %in% colnames(de)
        ) {
            stop(
                "expr_cutoff was provided, but ",
                "no abundance column was found."
            )
        }

        abundance <- as.numeric(
            as.character(de[[expr_col]])
        )

        keep <- keep &
            is.finite(abundance) &
            abundance >= expr_cutoff
    }

    de <- de[which(keep), , drop = FALSE]

    if (!nrow(de)) {
        stop("No genes remain after DE filtering.")
    }

    # Resolve either source to the same gene-by-observation matrix and metadata.
    if (from_seurat) {
        metadata <- object[[]]
        if (!assay %in% names(object@assays)) stop("Cannot find assay: ", assay)
        expression_matrix <- if (utils::packageVersion("SeuratObject") >= "5.0.0") {
            SeuratObject::GetAssayData(object, assay = assay, layer = layer)
        } else {
            SeuratObject::GetAssayData(object, assay = assay, slot = layer)
        }
    } else {
        if (!is.data.frame(meta)) stop("meta must be a data frame.")
        metadata <- meta
        expression_matrix <- expr
    }
    if ((!is.matrix(expression_matrix) || !is.numeric(expression_matrix)) &&
        !inherits(expression_matrix, "dMatrix")) {
        stop("Expression must be a numeric matrix or numeric Matrix object.")
    }
    gene_ids <- rownames(expression_matrix)
    observation_ids <- colnames(expression_matrix)
    valid_ids <- function(ids) {
        length(ids) > 0L && !anyNA(ids) && all(nzchar(ids)) && !anyDuplicated(ids)
    }
    if (!valid_ids(gene_ids) || !valid_ids(observation_ids) ||
        !valid_ids(rownames(metadata))) {
        stop("Expression and metadata must have unique, non-empty identifiers.")
    }
    if (!all(observation_ids %in% rownames(metadata))) {
        stop("Some expression columns have no matching metadata row.")
    }
    if (!group_col %in% names(metadata)) {
        stop("Cannot find metadata column: ", group_col)
    }

    missing_genes <- setdiff(
        unique(de$.gene),
        rownames(expression_matrix)
    )

    de <- de[
        de$.gene %in% rownames(expression_matrix),
        ,
        drop = FALSE
    ]

    if (!nrow(de)) {
        stop(
            "None of the DE genes were found ",
            "in the expression matrix."
        )
    }

    # Determine Direction block order

    available_directions <- unique(de$.Direction)

    if (is.null(direction_order)) {

        if (!is.null(original_direction_order)) {

            direction_order <- c(

                intersect(
                    original_direction_order,
                    available_directions
                ),

                setdiff(
                    available_directions,
                    original_direction_order
                )
            )

        } else {

            direction_order <- available_directions
        }

    } else {

        direction_order <- as.character(direction_order)

        if (anyDuplicated(direction_order)) {
            stop(
                "direction_order contains ",
                "duplicated labels."
            )
        }

        missing_directions <- setdiff(
            available_directions,
            direction_order
        )

        if (length(missing_directions)) {

            stop(
                "direction_order does not include: ",
                paste(
                    missing_directions,
                    collapse = ", "
                )
            )
        }

        direction_order <- intersect(
            direction_order,
            available_directions
        )
    }

    de$.Direction <- factor(
        de$.Direction,
        levels = direction_order
    )

    # Initial gene ordering within Direction

    if (order_by == "logFC") {

        # Largest absolute logFC first
        idx <- order(
            de$.Direction,
            -abs(de$.logFC),
            de$.FDR,
            de$.gene
        )

    } else {

        # Smallest adjusted P value first
        idx <- order(
            de$.Direction,
            de$.FDR,
            -abs(de$.logFC),
            de$.gene
        )
    }

    de <- de[idx, , drop = FALSE]

    # 7.1. Remove duplicated genes

    duplicated_genes <- unique(
        de$.gene[duplicated(de$.gene)]
    )

    de <- de[
        !duplicated(de$.gene),
        ,
        drop = FALSE
    ]

    # 7.2. Select top N genes per Direction

    if (!is.null(n_genes_per_direction)) {

        idx <- split(
            seq_len(nrow(de)),
            de$.Direction,
            drop = TRUE
        )

        idx <- unlist(

            lapply(
                idx,
                head,
                n = n_genes_per_direction
            ),

            use.names = FALSE
        )

        de <- de[idx, , drop = FALSE]
    }

    de$.Direction <- droplevels(de$.Direction)

    genes <- de$.gene

    # Match cells and metadata

    cells <- intersect(
        colnames(expression_matrix),
        rownames(metadata)
    )

    cell_groups <- as.character(
        metadata[cells, group_col, drop = TRUE]
    )

    keep_cells <- (
        !is.na(cell_groups) &
        cell_groups %in% group_order
    )

    cells <- cells[keep_cells]

    cell_groups <- cell_groups[keep_cells]

    cell_counts <- table(

        factor(
            cell_groups,
            levels = group_order
        )
    )

    if (any(cell_counts == 0)) {

        stop(
            "No observations found for: ",
            paste(
                names(cell_counts)[cell_counts == 0],
                collapse = ", "
            )
        )
    }

    expression_matrix <- expression_matrix[
        genes,
        cells,
        drop = FALSE
    ]

    # Calculate mean expression by metadata group

    # Available options:
    #
    # log1p_mean:
    # log1p(mean(expm1(expression)))
    #
    # linear_mean:
    # mean(expm1(expression))
    #
    # as_is:
    # mean(expression)

    if (any(!is.finite(expression_matrix))) {
        stop("Selected expression contains non-finite values.")
    }
    if (mean_expression != "as_is") {
        if ((from_seurat && layer != "data") || any(expression_matrix < 0)) {

            stop(
                "log1p_mean and linear_mean assume ",
                "log1p-normalised expression. ",
                "For other layers use ",
                "mean_expression = 'as_is'."
            )
        }

        # Preserve sparse matrices
        if (inherits(
            expression_matrix,
            "sparseMatrix"
        )) {

            expression_matrix <- methods::as(
                expression_matrix,
                "dgCMatrix"
            )

            expression_matrix@x <- expm1(
                expression_matrix@x
            )

        } else {

            expression_matrix <- expm1(
                as.matrix(expression_matrix)
            )
        }
    }

    mean_mat <- do.call(

        cbind,

        lapply(group_order, function(g) {

            x <- expression_matrix[
                ,
                cell_groups == g,
                drop = FALSE
            ]

            if (inherits(x, "Matrix")) {

                Matrix::rowMeans(x)

            } else {

                rowMeans(x)
            }
        })
    )

    rownames(mean_mat) <- genes
    colnames(mean_mat) <- group_order

    if (mean_expression == "log1p_mean") {
        mean_mat <- log1p(mean_mat)
    }

    if (any(!is.finite(mean_mat))) {
        stop(
            "Mean expression matrix contains ",
            "non-finite values."
        )
    }

    # Row scaling

    scaled_mat <- switch(

        row_scaling,

        # ----------------------------------------------------
        # No scaling
        # ----------------------------------------------------

        "none" = mean_mat,

        # ----------------------------------------------------
        # Row centering
        # ----------------------------------------------------

        "center" = {

            sweep(
                mean_mat,
                1,
                rowMeans(mean_mat),
                FUN = "-"
            )
        },

        # ----------------------------------------------------
        # Conventional row Z-score
        # ----------------------------------------------------

        "zscore" = {

            row_sd <- apply(
                mean_mat,
                1,
                stats::sd
            )

            row_sd[
                !is.finite(row_sd) |
                row_sd == 0
            ] <- 1

            centered <- sweep(
                mean_mat,
                1,
                rowMeans(mean_mat),
                FUN = "-"
            )

            sweep(
                centered,
                1,
                row_sd,
                FUN = "/"
            )
        },

        # ----------------------------------------------------
        # Min-max scaling: 0-1
        # ----------------------------------------------------

        "minmax" = {

            row_min <- apply(
                mean_mat,
                1,
                min
            )

            row_max <- apply(
                mean_mat,
                1,
                max
            )

            row_range <- row_max - row_min

            row_range[row_range == 0] <- 1

            shifted <- sweep(
                mean_mat,
                1,
                row_min,
                FUN = "-"
            )

            sweep(
                shifted,
                1,
                row_range,
                FUN = "/"
            )
        }
    )

    # For a sequential BuPu palette, negative values
    # are displayed using the lowest colour.
    #
    # The original signed values remain in scaled_mat.

    plot_mat <- scaled_mat

    # plot_mat[plot_mat < 0] <- 0

    # Hierarchical clustering within Direction blocks

    cluster_gene_block <- function(
        mat,
        distance = "pearson",
        method = "ward.D2"
    ) {

        # No clustering required for one gene
        if (nrow(mat) <= 1L) {
            return(seq_len(nrow(mat)))
        }

        # ----------------------------------------------------
        # Pearson / Spearman correlation clustering
        # ----------------------------------------------------

        if (distance %in% c("pearson", "spearman")) {

            row_sd <- apply(
                mat,
                1,
                stats::sd
            )

            # Constant expression profiles cannot
            # be used for correlation clustering
            valid <- which(
                is.finite(row_sd) &
                row_sd > 0
            )

            invalid <- setdiff(
                seq_len(nrow(mat)),
                valid
            )

            if (length(valid) <= 1L) {
                return(c(valid, invalid))
            }

            # Gene-gene correlation matrix
            cor_mat <- stats::cor(

                t(
                    mat[
                        valid,
                        ,
                        drop = FALSE
                    ]
                ),

                method = distance
            )

            # Convert correlation into Euclidean
            # chord distance:
            #
            # sqrt(2 * (1 - correlation))
            #
            # Appropriate for Ward.D2 clustering

            dist_mat <- 2 * (1 - cor_mat)

            # Avoid numerical precision errors
            dist_mat[dist_mat < 0] <- 0

            diag(dist_mat) <- 0

            dist_obj <- stats::as.dist(
                sqrt(dist_mat)
            )

            if (any(!is.finite(dist_obj))) {
                stop(
                    "Non-finite correlation ",
                    "distances encountered."
                )
            }

            # Preserve initial DE ordering if all
            # expression profiles are equivalent
            if (all(
                as.numeric(dist_obj) < 1e-7
            )) {
                return(c(valid, invalid))
            }

            hc <- stats::hclust(
                dist_obj,
                method = method
            )

            # Constant-expression genes are appended
            # after the clustered genes
            return(
                c(
                    valid[hc$order],
                    invalid
                )
            )
        }

        # ----------------------------------------------------
        # Euclidean distance clustering
        # ----------------------------------------------------

        dist_obj <- stats::dist(
            mat,
            method = "euclidean"
        )

        if (all(
            as.numeric(dist_obj) < 1e-7
        )) {
            return(seq_len(nrow(mat)))
        }

        hc <- stats::hclust(
            dist_obj,
            method = method
        )

        return(hc$order)
    }

    # 11.1. Perform clustering

    if (cluster_rows) {

        if (
            ncol(mean_mat) == 2L &&
            clustering_distance %in%
                c("pearson", "spearman")
        ) {

            warning(
                "Correlation clustering with only ",
                "two groups has limited resolution. ",
                "Consider Euclidean distance or ",
                "ordering by logFC."
            )
        }

        # Split genes according to Direction
        direction_indices <- split(
            seq_len(nrow(mean_mat)),
            de$.Direction,
            drop = TRUE
        )

        # Cluster independently within each Direction
        clustered_order <- unlist(

            lapply(
                direction_indices,
                function(idx) {

                    local_order <- cluster_gene_block(

                        mat = mean_mat[
                            idx,
                            ,
                            drop = FALSE
                        ],

                        distance = clustering_distance,
                        method = clustering_method
                    )

                    idx[local_order]
                }
            ),

            use.names = FALSE
        )

        # Synchronise DE result and all matrices
        de <- de[
            clustered_order,
            ,
            drop = FALSE
        ]

        mean_mat <- mean_mat[
            clustered_order,
            ,
            drop = FALSE
        ]

        scaled_mat <- scaled_mat[
            clustered_order,
            ,
            drop = FALSE
        ]

        plot_mat <- plot_mat[
            clustered_order,
            ,
            drop = FALSE
        ]

        # Final clustered gene order
        genes <- de$.gene
    }

    # Define colour scale

    signed_scale <- row_scaling %in% c(
        "center",
        "zscore"
    )

    # Automatically determine colour limit
    if (is.null(colour_limit)) {

        colour_limit <- if (signed_scale) {

            max(abs(plot_mat), na.rm = TRUE)

        } else {

            max(plot_mat, na.rm = TRUE)
        }

        if (!is.finite(colour_limit) || colour_limit <= 0) {
            colour_limit <- 1
        }
    }

    if (
        length(colour_limit) != 1L ||
        !is.finite(colour_limit) ||
        colour_limit <= 0
    ) {
        stop("colour_limit must be a positive number.")
    }

    # Define colour range
    colour_min <- if (signed_scale) {
        -colour_limit
    } else {
        0
    }

    col_fun <- circlize::colorRamp2(
        seq(
            colour_min,
            colour_limit,
            length.out = length(colours)
        ),
        colours
    )

    # Legend title
    if (is.null(heatmap_name)) {

        heatmap_name <- switch(
            row_scaling,
            "none"   = "Mean expression",
            "center" = "Centered expression",
            "zscore" = "Row Z-score",
            "minmax" = "Relative expression"
        )
    }

    # Prepare ordered gene information

    gene_table <- data.frame(

        Heatmap_order = seq_len(nrow(de)),

        Gene = de$.gene,

        Direction = as.character(
            de$.Direction
        ),

        logFC = de$.logFC,

        adj.P = de$.FDR,

        stringsAsFactors = FALSE
    )

    # Add original mean expression of each group
    gene_table <- cbind(
        gene_table,
        as.data.frame(mean_mat)
    )

    rownames(gene_table) <- NULL

    genes_by_direction <- split(
        genes,
        de$.Direction,
        drop = TRUE
    )

    # Check consistency before plotting
    stopifnot(

        identical(
            genes,
            rownames(mean_mat)
        ),

        identical(
            genes,
            rownames(scaled_mat)
        ),

        identical(
            genes,
            rownames(plot_mat)
        ),

        identical(
            genes,
            gene_table$Gene
        )
    )

    # Generate ComplexHeatmap

    ht <- ComplexHeatmap::Heatmap(

        plot_mat,

        name = heatmap_name,
        col = col_fun,

        # ----------------------------------------------------
        # Clustering
        # ----------------------------------------------------

        # Hierarchical clustering has already
        # been performed in Section 11.
        #
        # Disable further clustering to preserve
        # the calculated order.

        cluster_rows = FALSE,
        cluster_columns = FALSE,

        cluster_row_slices = FALSE,
        cluster_column_slices = FALSE,

        show_row_dend = FALSE,
        show_column_dend = FALSE,

        row_order = seq_len(
            nrow(plot_mat)
        ),

        column_order = seq_len(
            ncol(plot_mat)
        ),

        # ----------------------------------------------------
        # Direction blocks
        # ----------------------------------------------------

        row_split = de$.Direction,

        row_title = if (show_direction) {
            levels(de$.Direction)
        } else {
            NULL
        },

        row_title_rot = 0,

        row_title_gp = grid::gpar(
            fontsize = direction_font_size,
            fontface = "plain"
        ),

        row_gap = grid::unit(
            row_gap,
            "mm"
        ),

        # ----------------------------------------------------
        # Gene names
        # ----------------------------------------------------

        show_row_names = show_gene_names,

        row_names_gp = grid::gpar(
            fontsize = row_font_size
        ),

        # ----------------------------------------------------
        # Column names
        # ----------------------------------------------------

        show_column_names = show_column_names,

        column_names_gp = grid::gpar(
            fontsize = column_font_size
        ),

        column_names_rot = column_names_rot,

        column_names_side = "bottom",

        # ----------------------------------------------------
        # Cell appearance
        # ----------------------------------------------------

        rect_gp = grid::gpar(
            col = NA
        ),

        border = FALSE,

        # ----------------------------------------------------
        # Heatmap dimensions
        # ----------------------------------------------------

        height = grid::unit(
            nrow(plot_mat) * cell_height,
            "mm"
        ),

        width = grid::unit(
            ncol(plot_mat) * cell_width,
            "mm"
        ),

        # ----------------------------------------------------
        # Legend
        # ----------------------------------------------------

        show_heatmap_legend = show_legend,

        heatmap_legend_param = list(

            title = heatmap_name,

            title_gp = grid::gpar(
                fontsize = 10,
                fontface = "plain"
            ),

            labels_gp = grid::gpar(
                fontsize = 9
            ),

            legend_height = grid::unit(
                25,
                "mm"
            )
        ),

        use_raster = FALSE
    )

    # Draw heatmap

    ht_drawn <- NULL

    if (draw_heatmap) {

        ht_drawn <- ComplexHeatmap::draw(

            ht,

            heatmap_legend_side = "right"
        )

        # Verify actual displayed row order
        displayed_order <- unlist(

            ComplexHeatmap::row_order(
                ht_drawn
            ),

            use.names = FALSE
        )

        stopifnot(

            identical(
                as.integer(displayed_order),
                seq_len(nrow(plot_mat))
            )
        )
    }

    # Summary

    if (verbose) {

        message(
            "\n========== DE heatmap =========="
        )

        message(
            "Total genes: ",
            length(genes)
        )

        message(
            "Initial ordering: ",
            order_by
        )

        message(
            "Row clustering: ",
            cluster_rows
        )

        if (cluster_rows) {

            message(
                "Clustering distance: ",
                clustering_distance
            )

            message(
                "Clustering method: ",
                clustering_method
            )
        }

        message(
            "Row scaling: ",
            row_scaling
        )

        message(
            "Mean expression: ",
            mean_expression
        )

        message(
            "Colour limit: ",
            round(colour_limit, 4)
        )

        message(
            "\nGenes per Direction:"
        )

        print(
            table(de$.Direction)
        )

        message(
            "\nObservations per group:"
        )

        print(cell_counts)

        if (length(missing_genes)) {

            message(
                "\nGenes not found in expression: ",
                length(missing_genes)
            )
        }

        if (length(duplicated_genes)) {

            message(
                "Duplicated genes removed: ",
                length(duplicated_genes)
            )
        }

        message(
            "================================"
        )
    }

    # Return results

    invisible(list(
        heatmap = ht,
        plot_matrix = plot_mat,
        group_means = mean_mat,
        selected_de = de,
        group_counts = cell_counts,
        missing_genes = missing_genes,
        col_fun = col_fun
    ))
}


#' Plot signed Manhattan-style summaries of pairwise differential expression
#'
#' Combine one or more pairwise differential-expression results and display
#' every tested gene by an x-axis ordering and signed adjusted-p-value score.
#' Positive values denote higher expression in the comparison group; negative
#' values denote higher expression in the reference group. Comparisons are
#' shown in columns and can additionally be faceted by sorting or cell group.
#'
#' @param de_list A non-empty list of [edgeR_pairwise()] objects or result data
#'   frames. List names identify analyses. Alternatively, a data frame returned
#'   by [collect_edgeR_pairwise()] can be supplied directly.
#' @param name_sep Non-empty character scalar separating fields in analysis
#'   names. Text before the first separator is used as `Sorting` when collecting
#'   a list.
#' @param gene_col Character scalar naming the preferred gene-label column.
#'   Missing or empty labels fall back to the gene key.
#' @param gene_id_col Character scalar naming the preferred stable gene-ID
#'   column. When absent, original result row names are used.
#' @param logfc_col Character scalar naming the numeric log2-fold-change column.
#' @param padj_col Character scalar naming the numeric adjusted-p-value column.
#'   Observed values must be finite and between zero and one.
#' @param sorting_order `NULL` or a unique character vector ordering sorting
#'   groups. Observed groups omitted from the vector are appended in first-seen
#'   order.
#' @param comparison_order `NULL` or a unique character vector ordering raw
#'   comparison identifiers. Omitted observed comparisons are appended.
#' @param comparison_labels `NULL`, an unnamed character vector aligned to
#'   `comparison_order`, or a named character vector mapping raw comparisons to
#'   unique display labels.
#' @param gene_order Character scalar selecting x-axis order: `"mean_logFC"`
#'   uses each gene's mean effect across all panels; `"alphabetical"` sorts by
#'   gene label; `"input"` keeps first appearance; and `"panel_logFC"` orders
#'   effects independently within each sorting-by-comparison panel.
#' @param fdr_cutoff Numeric scalar in `(0, 1]` defining adjusted-p-value
#'   significance and the optional horizontal threshold lines.
#' @param logfc_cutoff Non-negative numeric scalar defining the minimum absolute
#'   log2 fold change for significant-direction labels. A value of zero uses
#'   strictly positive or negative effects.
#' @param colors `NULL` or a character colour vector. Unnamed values are assigned
#'   in display-label order. Named values may use either raw comparison names or
#'   display labels. The default uses `SIGNED_MANHATTAN_MACARON_COLORS` for up
#'   to 12 comparisons and a pastel HCL palette thereafter.
#' @param ns_alpha,sig_alpha Numeric scalars in `[0, 1]` controlling opacity for
#'   non-significant and significant genes.
#' @param point_size Positive numeric scalar controlling point size.
#' @param rasterized Logical scalar. Whether to use `ggrastr` point layers;
#'   when `ggrastr` is unavailable, a warning is issued and vector points are
#'   used.
#' @param raster_dpi Positive integer passed to `ggrastr` as raster resolution.
#' @param label_top_up,label_top_down Non-negative integers giving the maximum
#'   number of positive- and negative-effect genes labelled per panel, ranked
#'   first by smallest adjusted p-value and then by larger absolute effect in
#'   the requested direction.
#' @param label_genes `NULL` or a character vector of additional gene labels or
#'   stable IDs to label in every matching panel.
#' @param label_only_significant Logical scalar. Whether automatic top-gene
#'   labels are restricted to genes meeting both cutoffs. Manually requested
#'   genes are not restricted.
#' @param label_size Positive numeric scalar controlling gene-label text size.
#' @param italic_gene_labels Logical scalar. Whether gene labels use italic text.
#' @param cap_y `NULL` or a positive numeric scalar. Scores outside
#'   `[-cap_y, cap_y]` are clipped for display and marked in the returned
#'   `Capped` column; uncapped values remain in `SignedLogFDR`.
#' @param show_capped_triangles Logical scalar. When `cap_y` is used, whether
#'   upward and downward open triangles should mark genes clipped at the upper
#'   and lower display boundaries.
#' @param facet_by_sorting Logical scalar. When multiple sorting groups are
#'   present, whether to use sorting rows and comparison columns.
#' @param facet_ncol `NULL` or a positive integer controlling comparison columns
#'   when `facet_wrap()` is used. The default places all comparisons in one row.
#' @param facet_scales One of `"fixed"`, `"free"`, `"free_x"`, or `"free_y"`.
#' @param show_zero_line,show_fdr_line Logical scalars controlling the neutral
#'   zero reference and symmetric adjusted-p-value cutoff lines.
#' @param title `NULL` or a character scalar used as the plot title.
#' @param x_title Character scalar used as the x-axis title.
#' @param width Positive numeric scalar giving saved figure width in inches.
#' @param height `NULL` or a positive numeric scalar giving saved figure height
#'   in inches. The default is 4 inches for a single row or at least 2.4
#'   inches per sorting row.
#' @param save `NULL` or a character scalar giving an output figure path. PDF
#'   files use `grDevices::cairo_pdf`; other formats are written at 300 dpi.
#' @param verbose Logical scalar. Whether to print analysis counts, cutoffs, and
#'   a per-panel significance summary.
#'
#' @return A named list containing:
#'   \describe{
#'     \item{plot}{The assembled `ggplot` object.}
#'     \item{data}{The complete plotting data with gene keys, display labels,
#'       x positions, signed scores, significance classes, and cap indicators.}
#'     \item{labels}{Rows selected for gene labelling.}
#'     \item{summary}{Per-sorting/per-comparison counts of tested, significant,
#'       comparison-up, reference-up, and capped genes.}
#'     \item{label_summary}{Per-panel counts of selected labels, or an empty
#'       data frame when no genes are labelled.}
#'     \item{colors}{Named colours used for displayed comparisons.}
#'     \item{comparison_labels}{Named raw-to-display comparison mapping.}
#'     \item{fdr_cutoff}{Adjusted-p-value cutoff used by the plot.}
#'     \item{logfc_cutoff}{Absolute log2-fold-change cutoff used by the plot.}
#'     \item{cap_y}{The requested signed-score display cap, or `NULL`.}
#'   }
#'
#' @details
#' Exact adjusted p-values of zero are replaced only for plotting by one tenth
#' of the smallest positive value in the combined data, bounded by machine
#' precision. Original adjusted p-values and fold changes are retained. The
#' signed display is a compact exploratory overview across analyses; effect
#' sizes, uncertainty, replication, model design, and full result tables remain
#' necessary for biological interpretation. Required packages are `ggplot2`
#' and, when labels are requested, `ggrepel`.
#'
#' @examples
#' \dontrun{
#' signed_plot <- plot_signed_manhattan(
#'     list(
#'         Myeloid__Treated_vs_Control = myeloid_result,
#'         Lymphoid__Treated_vs_Control = lymphoid_result
#'     ),
#'     comparison_order = "Treated_vs_Control",
#'     comparison_labels = c(Treated_vs_Control = "Treated vs Control"),
#'     label_top_up = 5,
#'     label_top_down = 5,
#'     cap_y = 25,
#'     save = "outputs/signed_manhattan.pdf"
#' )
#' signed_plot$plot
#' signed_plot$summary
#' }
#'
#' @export
plot_signed_manhattan <- function(
    de_list,
    name_sep = "__",
    gene_col = "gene_name",
    gene_id_col = "gene_id",
    logfc_col = "logFC",
    padj_col = "FDR",
    sorting_order = NULL,
    comparison_order = NULL,
    comparison_labels = NULL,
    gene_order = c("alphabetical", "mean_logFC", "input", "panel_logFC"),
    fdr_cutoff = 0.05,
    logfc_cutoff = 0,
    colors = NULL,
    ns_alpha = 0.20,
    sig_alpha = 0.85,
    point_size = 0.5,
    rasterized = FALSE,
    raster_dpi = 300,
    label_top_up = 5,
    label_top_down = 5,
    label_genes = NULL,
    label_only_significant = TRUE,
    label_size = 2.4,
    italic_gene_labels = TRUE,
    cap_y = NULL,
    show_capped_triangles = TRUE,
    facet_by_sorting = TRUE,
    facet_ncol = NULL,
    facet_scales = "fixed",
    show_zero_line = TRUE,
    show_fdr_line = TRUE,
    title = NULL,
    x_title = "Genes",
    width = 11,
    height = NULL,
    save = NULL,
    verbose = TRUE
) {
    gene_order <- match.arg(gene_order)
    if (!requireNamespace("ggplot2", quietly = TRUE)) {
        stop("Package 'ggplot2' is required.")
    }

    scalar_character <- function(x) {
        is.character(x) && length(x) == 1L && !is.na(x) && nzchar(x)
    }
    scalar_logical <- function(x) {
        is.logical(x) && length(x) == 1L && !is.na(x)
    }
    column_arguments <- list(
        name_sep = name_sep,
        gene_col = gene_col,
        gene_id_col = gene_id_col,
        logfc_col = logfc_col,
        padj_col = padj_col,
        x_title = x_title
    )
    invalid_columns <- names(column_arguments)[
        !vapply(column_arguments, scalar_character, logical(1))
    ]
    if (length(invalid_columns) > 0L) {
        stop(
            paste(invalid_columns, collapse = ", "),
            " must be non-empty character scalars."
        )
    }
    if (!is.null(title) && !scalar_character(title)) {
        stop("title must be NULL or one non-empty character string.")
    }
    if (!is.null(save) && !scalar_character(save)) {
        stop("save must be NULL or one non-empty character path.")
    }
    logical_arguments <- list(
        rasterized = rasterized,
        label_only_significant = label_only_significant,
        italic_gene_labels = italic_gene_labels,
        show_capped_triangles = show_capped_triangles,
        facet_by_sorting = facet_by_sorting,
        show_zero_line = show_zero_line,
        show_fdr_line = show_fdr_line,
        verbose = verbose
    )
    invalid_logical <- names(logical_arguments)[
        !vapply(logical_arguments, scalar_logical, logical(1))
    ]
    if (length(invalid_logical) > 0L) {
        stop(
            paste(invalid_logical, collapse = ", "),
            " must be non-missing logical scalars."
        )
    }
    validate_positive <- function(value, argument_name, allow_null = FALSE) {
        if (allow_null && is.null(value)) {
            return(invisible(NULL))
        }
        if (!is.numeric(value) || length(value) != 1L || is.na(value) ||
            !is.finite(value) || value <= 0) {
            stop(argument_name, " must be a positive finite numeric scalar.")
        }
        invisible(NULL)
    }
    validate_positive(point_size, "point_size")
    validate_positive(label_size, "label_size")
    validate_positive(width, "width")
    validate_positive(height, "height", allow_null = TRUE)
    validate_positive(cap_y, "cap_y", allow_null = TRUE)
    for (alpha_name in c("ns_alpha", "sig_alpha")) {
        alpha <- get(alpha_name)
        if (!is.numeric(alpha) || length(alpha) != 1L || is.na(alpha) ||
            !is.finite(alpha) || alpha < 0 || alpha > 1) {
            stop(alpha_name, " must be a finite numeric scalar in [0, 1].")
        }
    }
    if (!is.numeric(fdr_cutoff) || length(fdr_cutoff) != 1L ||
        is.na(fdr_cutoff) || !is.finite(fdr_cutoff) ||
        fdr_cutoff <= 0 || fdr_cutoff > 1) {
        stop("fdr_cutoff must be a finite numeric scalar in (0, 1].")
    }
    if (!is.numeric(logfc_cutoff) || length(logfc_cutoff) != 1L ||
        is.na(logfc_cutoff) || !is.finite(logfc_cutoff) || logfc_cutoff < 0) {
        stop("logfc_cutoff must be a finite non-negative numeric scalar.")
    }
    integer_arguments <- list(
        raster_dpi = raster_dpi,
        label_top_up = label_top_up,
        label_top_down = label_top_down
    )
    for (argument_name in names(integer_arguments)) {
        value <- integer_arguments[[argument_name]]
        minimum <- if (argument_name == "raster_dpi") 1 else 0
        if (!is.numeric(value) || length(value) != 1L || is.na(value) ||
            !is.finite(value) || value < minimum || value != round(value)) {
            stop(argument_name, " has an invalid integer value.")
        }
    }
    if (!is.null(facet_ncol) &&
        (!is.numeric(facet_ncol) || length(facet_ncol) != 1L ||
            is.na(facet_ncol) || !is.finite(facet_ncol) ||
            facet_ncol < 1 || facet_ncol != round(facet_ncol))) {
        stop("facet_ncol must be NULL or a positive integer.")
    }
    facet_scales <- match.arg(
        facet_scales, c("fixed", "free", "free_x", "free_y")
    )
    if (!is.null(label_genes) &&
        (!is.character(label_genes) || anyNA(label_genes) ||
            any(!nzchar(label_genes)))) {
        stop("label_genes must be NULL or non-empty character identifiers.")
    }

    use_labels <- label_top_up > 0 || label_top_down > 0 ||
        !is.null(label_genes)
    if (use_labels && !requireNamespace("ggrepel", quietly = TRUE)) {
        stop("Package 'ggrepel' is required for gene labels.")
    }
    if (rasterized && !requireNamespace("ggrastr", quietly = TRUE)) {
        warning("ggrastr is not installed; using normal ggplot2 points instead.")
        rasterized <- FALSE
    }

    if (is.data.frame(de_list)) {
        df <- de_list
        required_collection <- c(
            "Analysis", "Sorting", "Reference", "ComparisonGroup", "Comparison"
        )
        missing_collection <- setdiff(required_collection, colnames(df))
        if (length(missing_collection) > 0L) {
            stop(
                "A collected data frame is missing columns: ",
                paste(missing_collection, collapse = ", ")
            )
        }
        analysis_count <- length(unique(df$Analysis))
    } else {
        df <- .collect_pairwise_results(
            de_list = de_list,
            name_sep = name_sep,
            logfc_col = logfc_col,
            padj_col = padj_col,
            allow_data_frames = TRUE,
            require_names = FALSE
        )
        analysis_count <- length(de_list)
    }
    missing_statistics <- setdiff(c(logfc_col, padj_col), colnames(df))
    if (length(missing_statistics) > 0L) {
        stop(
            "Combined results are missing columns: ",
            paste(missing_statistics, collapse = ", ")
        )
    }
    if (!is.numeric(df[[logfc_col]]) || !is.numeric(df[[padj_col]])) {
        stop("logfc_col and padj_col must identify numeric columns.")
    }
    observed_padj <- df[[padj_col]][!is.na(df[[padj_col]])]
    if (any(!is.finite(observed_padj)) ||
        any(observed_padj < 0 | observed_padj > 1)) {
        stop("Observed adjusted p-values must be finite and in [0, 1].")
    }
    df <- df[
        is.finite(df[[logfc_col]]) & !is.na(df[[padj_col]]),
        ,
        drop = FALSE
    ]
    if (nrow(df) == 0L) {
        stop("No rows with finite log fold changes and observed FDR remain.")
    }

    gene_key <- if (gene_id_col %in% colnames(df)) {
        as.character(df[[gene_id_col]])
    } else if ("GeneRowName" %in% colnames(df)) {
        as.character(df$GeneRowName)
    } else {
        rownames(df)
    }
    bad_key <- is.na(gene_key) | !nzchar(gene_key)
    gene_key[bad_key] <- paste0(
        as.character(df$Analysis[bad_key]), "__row_", which(bad_key)
    )
    gene_label <- if (gene_col %in% colnames(df)) {
        as.character(df[[gene_col]])
    } else {
        gene_key
    }
    bad_label <- is.na(gene_label) | !nzchar(gene_label)
    gene_label[bad_label] <- gene_key[bad_label]
    df$.GeneKey <- gene_key
    df$.GeneLabel <- gene_label

    positive_fdr <- df[[padj_col]][df[[padj_col]] > 0]
    replacement_fdr <- if (length(positive_fdr) > 0L) {
        max(min(positive_fdr) / 10, .Machine$double.xmin)
    } else {
        .Machine$double.xmin
    }
    df$.PlotFDR <- df[[padj_col]]
    df$.PlotFDR[df$.PlotFDR <= 0] <- replacement_fdr
    df$SignedLogFDR <- -log10(df$.PlotFDR) * sign(df[[logfc_col]])
    df$Significance <- "NS"
    significant <- df[[padj_col]] < fdr_cutoff
    if (logfc_cutoff == 0) {
        up <- significant & df[[logfc_col]] > 0
        down <- significant & df[[logfc_col]] < 0
    } else {
        up <- significant & df[[logfc_col]] >= logfc_cutoff
        down <- significant & df[[logfc_col]] <= -logfc_cutoff
    }
    df$Significance[up] <- "Up"
    df$Significance[down] <- "Down"

    validate_order <- function(requested, observed, argument_name) {
        if (is.null(requested)) {
            return(observed)
        }
        if (!is.character(requested) || anyNA(requested) ||
            any(!nzchar(requested)) || anyDuplicated(requested)) {
            stop(argument_name, " must contain unique, non-empty labels.")
        }
        c(requested, setdiff(observed, requested))
    }
    observed_sorting <- unique(as.character(df$Sorting))
    observed_comparison <- unique(as.character(df$Comparison))
    if (anyNA(observed_sorting) || any(!nzchar(observed_sorting)) ||
        anyNA(observed_comparison) || any(!nzchar(observed_comparison))) {
        stop("Sorting and Comparison identifiers must be non-missing and non-empty.")
    }
    sorting_order <- validate_order(
        sorting_order, observed_sorting, "sorting_order"
    )
    comparison_order <- validate_order(
        comparison_order, observed_comparison, "comparison_order"
    )
    df$Sorting <- factor(df$Sorting, levels = sorting_order)
    df$Comparison <- factor(df$Comparison, levels = comparison_order)

    if (is.null(comparison_labels)) {
        label_map <- stats::setNames(comparison_order, comparison_order)
    } else if (is.null(names(comparison_labels))) {
        if (!is.character(comparison_labels) || anyNA(comparison_labels) ||
            length(comparison_labels) != length(comparison_order) ||
            any(!nzchar(comparison_labels))) {
            stop(
                "Unnamed comparison_labels must provide one non-empty label ",
                "per comparison_order value."
            )
        }
        label_map <- stats::setNames(comparison_labels, comparison_order)
    } else {
        if (!is.character(comparison_labels) || anyNA(comparison_labels) ||
            any(!nzchar(comparison_labels)) ||
            anyNA(names(comparison_labels)) ||
            any(!nzchar(names(comparison_labels))) ||
            anyDuplicated(names(comparison_labels))) {
            stop("Named comparison_labels must contain valid unique names.")
        }
        label_map <- comparison_labels
        missing_labels <- setdiff(comparison_order, names(label_map))
        label_map[missing_labels] <- missing_labels
        label_map <- label_map[comparison_order]
    }
    comparison_display_order <- unname(label_map[comparison_order])
    if (anyDuplicated(comparison_display_order)) {
        stop("comparison_labels must produce unique display labels.")
    }
    df$ComparisonLabel <- factor(
        unname(label_map[as.character(df$Comparison)]),
        levels = comparison_display_order
    )
    display_levels <- levels(df$ComparisonLabel)

    if (is.null(colors)) {
        if (length(display_levels) <= length(SIGNED_MANHATTAN_MACARON_COLORS)) {
            colors <- SIGNED_MANHATTAN_MACARON_COLORS[seq_along(display_levels)]
        } else {
            colors <- grDevices::hcl.colors(
                length(display_levels), palette = "Pastel 1"
            )
        }
        names(colors) <- display_levels
    } else {
        if (!is.character(colors) || length(colors) == 0L || anyNA(colors)) {
            stop("colors must be a non-empty character vector without NA.")
        }
        if (is.null(names(colors))) {
            if (length(colors) < length(display_levels)) {
                stop("Not enough colors supplied. Need ", length(display_levels), ".")
            }
            colors <- colors[seq_along(display_levels)]
            names(colors) <- display_levels
        } else {
            if (anyNA(names(colors)) || any(!nzchar(names(colors))) ||
                anyDuplicated(names(colors))) {
                stop("Named colors must have unique, non-empty names.")
            }
            if (all(comparison_order %in% names(colors)) &&
                !all(display_levels %in% names(colors))) {
                colors <- colors[comparison_order]
                names(colors) <- comparison_display_order
            }
            missing_colors <- setdiff(display_levels, names(colors))
            if (length(missing_colors) > 0L) {
                stop("Missing colors for: ", paste(missing_colors, collapse = ", "))
            }
            colors <- colors[display_levels]
        }
    }

    if (gene_order == "alphabetical") {
        gene_labels <- tapply(df$.GeneLabel, df$.GeneKey, function(x) x[1])
        gene_key_order <- names(sort(tolower(gene_labels)))
        df$GeneIndex <- match(df$.GeneKey, gene_key_order)
    } else if (gene_order == "mean_logFC") {
        gene_means <- tapply(df[[logfc_col]], df$.GeneKey, mean, na.rm = TRUE)
        gene_key_order <- names(sort(gene_means, decreasing = FALSE))
        df$GeneIndex <- match(df$.GeneKey, gene_key_order)
    } else if (gene_order == "input") {
        gene_key_order <- unique(df$.GeneKey)
        df$GeneIndex <- match(df$.GeneKey, gene_key_order)
    } else {
        df$GeneIndex <- NA_integer_
        panel_indices <- split(
            seq_len(nrow(df)),
            interaction(df$Sorting, df$ComparisonLabel, drop = TRUE)
        )
        for (indices in panel_indices) {
            ordered_indices <- indices[
                order(df[[logfc_col]][indices], decreasing = FALSE)
            ]
            df$GeneIndex[ordered_indices] <- seq_along(ordered_indices)
        }
    }

    df$SignedLogFDR_plot <- df$SignedLogFDR
    df$Capped <- FALSE
    if (!is.null(cap_y)) {
        df$Capped <- abs(df$SignedLogFDR) > cap_y
        df$SignedLogFDR_plot <- pmax(pmin(df$SignedLogFDR, cap_y), -cap_y)
    }

    df$.row_id <- seq_len(nrow(df))
    panel_indices <- split(
        seq_len(nrow(df)),
        interaction(df$Sorting, df$ComparisonLabel, drop = TRUE)
    )
    label_rows <- integer(0)
    for (indices in panel_indices) {
        candidates <- if (label_only_significant) {
            indices[df$Significance[indices] != "NS"]
        } else {
            indices
        }
        positive <- candidates[df[[logfc_col]][candidates] > 0]
        negative <- candidates[df[[logfc_col]][candidates] < 0]
        if (label_top_up > 0 && length(positive) > 0L) {
            positive <- positive[
                order(df[[padj_col]][positive], -df[[logfc_col]][positive])
            ]
            label_rows <- c(label_rows, head(positive, label_top_up))
        }
        if (label_top_down > 0 && length(negative) > 0L) {
            negative <- negative[
                order(df[[padj_col]][negative], df[[logfc_col]][negative])
            ]
            label_rows <- c(label_rows, head(negative, label_top_down))
        }
    }
    if (!is.null(label_genes)) {
        label_rows <- c(
            label_rows,
            df$.row_id[
                df$.GeneLabel %in% label_genes | df$.GeneKey %in% label_genes
            ]
        )
    }
    label_rows <- unique(label_rows[!is.na(label_rows)])
    label_df <- df[df$.row_id %in% label_rows, , drop = FALSE]

    plot <- ggplot2::ggplot(
        df,
        ggplot2::aes(x = GeneIndex, y = SignedLogFDR_plot)
    )
    if (show_zero_line) {
        plot <- plot + ggplot2::geom_hline(
            yintercept = 0, linewidth = 0.4, colour = "#777777"
        )
    }
    if (show_fdr_line) {
        fdr_line <- -log10(fdr_cutoff)
        plot <- plot + ggplot2::geom_hline(
            yintercept = c(-fdr_line, fdr_line),
            linewidth = 0.3,
            linetype = "dashed",
            colour = "#A0A0A0"
        )
    }
    non_significant <- df[df$Significance == "NS", , drop = FALSE]
    significant_data <- df[df$Significance != "NS", , drop = FALSE]
    if (rasterized) {
        plot <- plot +
            ggrastr::geom_point_rast(
                data = non_significant,
                ggplot2::aes(colour = ComparisonLabel),
                size = point_size,
                alpha = ns_alpha,
                raster.dpi = raster_dpi
            ) +
            ggrastr::geom_point_rast(
                data = significant_data,
                ggplot2::aes(colour = ComparisonLabel),
                size = point_size * 1.2,
                alpha = sig_alpha,
                raster.dpi = raster_dpi
            )
    } else {
        plot <- plot +
            ggplot2::geom_point(
                data = non_significant,
                ggplot2::aes(colour = ComparisonLabel),
                size = point_size,
                alpha = ns_alpha,
                stroke = 0
            ) +
            ggplot2::geom_point(
                data = significant_data,
                ggplot2::aes(colour = ComparisonLabel),
                size = point_size * 1.2,
                alpha = sig_alpha,
                stroke = 0
            )
    }
    if (!is.null(cap_y) && show_capped_triangles) {
        capped_up <- df[df$Capped & df$SignedLogFDR > 0, , drop = FALSE]
        capped_down <- df[df$Capped & df$SignedLogFDR < 0, , drop = FALSE]
        if (nrow(capped_up) > 0L) {
            plot <- plot + ggplot2::geom_point(
                data = capped_up,
                mapping = ggplot2::aes(
                    x = GeneIndex,
                    y = SignedLogFDR_plot,
                    colour = ComparisonLabel
                ),
                inherit.aes = FALSE,
                shape = 24,
                size = point_size * 2.2,
                stroke = 0.35,
                fill = "white"
            )
        }
        if (nrow(capped_down) > 0L) {
            plot <- plot + ggplot2::geom_point(
                data = capped_down,
                mapping = ggplot2::aes(
                    x = GeneIndex,
                    y = SignedLogFDR_plot,
                    colour = ComparisonLabel
                ),
                inherit.aes = FALSE,
                shape = 25,
                size = point_size * 2.2,
                stroke = 0.35,
                fill = "white"
            )
        }
    }

    n_sorting <- length(unique(as.character(df$Sorting)))
    if (facet_by_sorting && n_sorting > 1L) {
        plot <- plot + ggplot2::facet_grid(
            Sorting ~ ComparisonLabel, scales = facet_scales
        )
    } else {
        if (is.null(facet_ncol)) {
            facet_ncol <- length(display_levels)
        }
        plot <- plot + ggplot2::facet_wrap(
            ~ComparisonLabel,
            ncol = as.integer(facet_ncol),
            scales = facet_scales
        )
    }
    plot <- plot + ggplot2::scale_colour_manual(
        values = colors, drop = FALSE
    )
    if (nrow(label_df) > 0L) {
        plot <- plot + ggrepel::geom_text_repel(
            data = label_df,
            ggplot2::aes(
                x = GeneIndex,
                y = SignedLogFDR_plot,
                label = .GeneLabel
            ),
            inherit.aes = FALSE,
            colour = "black",
            size = label_size,
            fontface = if (italic_gene_labels) "italic" else "plain",
            box.padding = 0.35,
            point.padding = 0.20,
            force = 1.5,
            force_pull = 0.3,
            min.segment.length = 0,
            segment.linewidth = 0.25,
            segment.colour = "#777777",
            max.overlaps = Inf,
            seed = 123,
            show.legend = FALSE
        )
    }
    plot <- plot +
        ggplot2::scale_y_continuous(
            expand = ggplot2::expansion(mult = c(0.12, 0.12))
        ) +
        ggplot2::coord_cartesian(clip = "off")

    y_axis_title <- if (identical(padj_col, "FDR") &&
        identical(logfc_col, "logFC")) {
        expression(-log[10](FDR) %*% sign(logFC))
    } else {
        paste0("-log10(", padj_col, ") x sign(", logfc_col, ")")
    }
    plot <- plot +
        ggplot2::labs(
            x = x_title,
            y = y_axis_title,
            colour = NULL,
            title = title
        ) +
        ggplot2::theme_classic(base_size = 9) +
        ggplot2::theme(
            panel.grid = ggplot2::element_blank(),
            axis.line = ggplot2::element_line(colour = "black", linewidth = 0.5),
            axis.ticks = ggplot2::element_line(colour = "black", linewidth = 0.4),
            axis.ticks.length = grid::unit(1.5, "mm"),
            axis.text.y = ggplot2::element_text(colour = "black", size = 7.5),
            axis.text.x = ggplot2::element_blank(),
            axis.ticks.x = ggplot2::element_blank(),
            axis.title = ggplot2::element_text(colour = "black", size = 9),
            strip.background = ggplot2::element_blank(),
            strip.text.x = ggplot2::element_text(
                colour = "black", face = "bold", size = 8.5
            ),
            strip.text.y = ggplot2::element_text(
                colour = "black", face = "bold", size = 8.5
            ),
            plot.title = ggplot2::element_text(
                colour = "black", face = "bold", size = 10, hjust = 0
            ),
            legend.position = "none",
            plot.margin = ggplot2::margin(8, 14, 8, 8)
        )

    if (is.null(height)) {
        height <- if (facet_by_sorting && n_sorting > 1L) {
            max(4, n_sorting * 2.4)
        } else {
            4
        }
    }
    if (!is.null(save)) {
        if (grepl("\\.pdf$", save, ignore.case = TRUE)) {
            ggplot2::ggsave(
                filename = save,
                plot = plot,
                width = width,
                height = height,
                units = "in",
                device = grDevices::cairo_pdf
            )
        } else {
            ggplot2::ggsave(
                filename = save,
                plot = plot,
                width = width,
                height = height,
                units = "in",
                dpi = 300
            )
        }
    }

    summary_indices <- split(
        seq_len(nrow(df)),
        interaction(df$Sorting, df$ComparisonLabel, drop = TRUE)
    )
    summary_df <- do.call(rbind, lapply(summary_indices, function(indices) {
        data.frame(
            Sorting = as.character(df$Sorting[indices[1]]),
            Comparison = as.character(df$Comparison[indices[1]]),
            Genes_tested = length(indices),
            Significant = sum(df$Significance[indices] != "NS"),
            Up_comparison = sum(df$Significance[indices] == "Up"),
            Up_reference = sum(df$Significance[indices] == "Down"),
            Capped = sum(df$Capped[indices]),
            stringsAsFactors = FALSE
        )
    }))
    rownames(summary_df) <- NULL

    if (nrow(label_df) > 0L) {
        label_summary_indices <- split(
            seq_len(nrow(label_df)),
            interaction(
                label_df$Sorting,
                label_df$ComparisonLabel,
                drop = TRUE
            )
        )
        label_summary <- do.call(
            rbind,
            lapply(label_summary_indices, function(indices) {
                data.frame(
                    Sorting = as.character(label_df$Sorting[indices[1]]),
                    ComparisonLabel = as.character(
                        label_df$ComparisonLabel[indices[1]]
                    ),
                    Labels = length(indices),
                    stringsAsFactors = FALSE
                )
            })
        )
        rownames(label_summary) <- NULL
    } else {
        label_summary <- data.frame()
    }

    if (verbose) {
        message("")
        message("============================================")
        message(" Signed Manhattan plot")
        message("============================================")
        message("Analyses:            ", analysis_count)
        message("Sorting populations: ", n_sorting)
        message("Comparisons:         ", length(unique(df$Comparison)))
        message("FDR cutoff:          ", fdr_cutoff)
        message("logFC cutoff:        ", logfc_cutoff)
        message("Gene order:          ", gene_order)
        if (!is.null(cap_y)) {
            message("Y-axis cap:          +/-", cap_y)
        }
        message("Genes labeled:       ", nrow(label_df))
        message("")
        print(summary_df)
        if (nrow(label_summary) > 0L) {
            message("")
            message("Labels per panel:")
            print(label_summary)
        }
        message("============================================")
    }

    list(
        plot = plot,
        data = df,
        labels = label_df,
        summary = summary_df,
        label_summary = label_summary,
        colors = colors,
        comparison_labels = label_map,
        fdr_cutoff = fdr_cutoff,
        logfc_cutoff = logfc_cutoff,
        cap_y = cap_y
    )
}


# =============================================================================
# Sample-level TF activity and differential activity for bulk RNA-seq
# =============================================================================
# Requires: edgeR, decoupleR, limma; statmod for robust limma moderation.
# No package installation, network downloads or file writes occur on source().
# References:
# https://saezlab.github.io/decoupleR/reference/run_ulm.html
# https://saezlab.github.io/decoupleR/articles/tf_bk.html
#
# Intended input: prepare_bulk_expression() output (logCPM, metadata, genes, dge).
# Scores use one shared gene universe and network across the selected samples.
# Gene filtering subsets the existing normalized logCPM; it does not renormalize.
# ULM enrichment p-values are not differential-activity p-values.


#' Infer sample-level TF activity from prepared bulk expression
#'
#' @param bulk List with logCPM, metadata and genes; dge is needed for filtering.
#' @param network Signed TF-target data frame, e.g. mouse/human CollecTRI.
#' @param group_cols Metadata columns defining groups for filterByExpr.
#'   For factorial experiments use all biological grouping columns.
#' @param gene_col Gene-symbol column of bulk$genes; NULL uses gene row names.
#' @param source_col,target_col,weight_col Network column names.
#' @param filter_genes Use edgeR::filterByExpr on the supplied dge.
#' @param min_count,min_total_count Passed to edgeR::filterByExpr.
#' @param duplicate_genes Keep highest mean-logCPM row per symbol, or stop.
#' @param center Center each gene across ALL selected samples before scoring.
#'   FALSE follows the direct normalized-expression workflow. TRUE produces
#'   relative activities; use one fixed centering reference for all comparisons.
#' @param min_targets Minimum distinct measured targets per regulator.
#' @param verbose Print processing counts.
#' @return List containing activity_matrix (TF x sample), activity_long,
#'   metadata, network, coverage, logCPM, gene_map, QC and provenance.
#' @export
infer_bulk_tf_activity <- function(
    bulk,
    network,
    group_cols = NULL,
    gene_col = "gene_name",
    source_col = "source",
    target_col = "target",
    weight_col = "mor",
    filter_genes = TRUE,
    min_count = 10,
    min_total_count = 15,
    duplicate_genes = c("highest_mean", "error"),
    center = FALSE,
    min_targets = 10L,
    verbose = TRUE
) {
    # ------------------------------------------------------------
    # Dependencies and input checks
    # ------------------------------------------------------------
    if (!requireNamespace("decoupleR", quietly = TRUE)) {
        stop("decoupleR is required.", call. = FALSE)
    }
    duplicate_genes <- match.arg(duplicate_genes)
    for (value in list(filter_genes, center, verbose)) {
        if (!is.logical(value) || length(value) != 1L || is.na(value)) {
            stop("filter_genes, center and verbose must be logical scalars.")
        }
    }
    if (!is.numeric(min_targets) || length(min_targets) != 1L ||
        !is.finite(min_targets) || min_targets < 2 || min_targets != floor(min_targets)) {
        stop("min_targets must be an integer >= 2.")
    }
    for (value in list(min_count, min_total_count)) {
        if (!is.numeric(value) || length(value) != 1L ||
            !is.finite(value) || value < 0) stop("Count thresholds must be >= 0.")
    }
    if (!is.list(bulk) || !all(c("logCPM", "metadata", "genes") %in% names(bulk))) {
        stop("bulk must contain logCPM, metadata and genes.")
    }
    mat <- as.matrix(bulk$logCPM)
    meta <- as.data.frame(bulk$metadata)
    anno <- as.data.frame(bulk$genes)
    if (!is.numeric(mat) || nrow(mat) < 3L || ncol(mat) < 3L ||
        any(!is.finite(mat))) stop("logCPM must be finite and numeric, with >=3 genes/samples.")
    if (is.null(rownames(mat)) || is.null(colnames(mat)) ||
        anyNA(rownames(mat)) || anyNA(colnames(mat)) ||
        any(rownames(mat) == "") || any(colnames(mat) == "") ||
        anyDuplicated(rownames(mat)) || anyDuplicated(colnames(mat))) {
        stop("logCPM must have unique, nonmissing gene and sample names.")
    }
    if (anyDuplicated(rownames(meta)) || anyDuplicated(rownames(anno)) ||
        !setequal(colnames(mat), rownames(meta)) ||
        !setequal(rownames(mat), rownames(anno))) {
        stop("Expression, metadata and annotation identifiers do not match uniquely.")
    }
    meta <- meta[colnames(mat), , drop = FALSE]
    anno <- anno[rownames(mat), , drop = FALSE]
    n_input <- nrow(mat)

    # ------------------------------------------------------------
    # One shared expression filter across all samples
    # ------------------------------------------------------------
    keep <- rep(TRUE, nrow(mat))
    names(keep) <- rownames(mat)
    if (filter_genes) {
        if (!requireNamespace("edgeR", quietly = TRUE)) stop("edgeR is required.")
        if (is.null(bulk$dge) || !inherits(bulk$dge, "DGEList")) {
            stop("Filtering requires bulk$dge as an edgeR DGEList.")
        }
        if (is.null(group_cols) || !is.character(group_cols) ||
            !length(group_cols) || anyNA(group_cols) ||
            anyDuplicated(group_cols) || !all(group_cols %in% colnames(meta))) {
            stop("Provide valid group_cols for expression filtering.")
        }
        group_df <- meta[, group_cols, drop = FALSE]
        if (anyNA(group_df)) stop("Filtering group columns contain missing values.")
        if (any(vapply(group_df, function(x) any(trimws(as.character(x)) == ""), logical(1)))) {
            stop("Filtering group columns contain blank values.")
        }
        # Integer codes avoid collisions when group labels contain separators.
        filter_group <- do.call(interaction, c(lapply(group_df, function(x) as.integer(factor(x))),
                                               list(drop = TRUE, lex.order = TRUE)))
        dge <- bulk$dge
        if (!identical(rownames(dge), rownames(mat)) ||
            !identical(colnames(dge), colnames(mat))) {
            stop("bulk$dge and logCPM must have identical gene/sample order.")
        }
        keep <- edgeR::filterByExpr(dge, group = filter_group,
                                    min.count = min_count,
                                    min.total.count = min_total_count)
        names(keep) <- rownames(mat)
        if (!any(keep)) stop("No genes passed expression filtering.")
    }
    mat <- mat[keep, , drop = FALSE]
    anno <- anno[rownames(mat), , drop = FALSE]
    n_filtered <- nrow(mat)

    # ------------------------------------------------------------
    # Map to unique gene symbols without selecting by significance
    # ------------------------------------------------------------
    if (is.null(gene_col)) {
        symbols <- rownames(mat)
    } else {
        if (!is.character(gene_col) || length(gene_col) != 1L ||
            is.na(gene_col) || !gene_col %in% colnames(anno)) {
            stop("gene_col is absent from bulk$genes.")
        }
        symbols <- trimws(as.character(anno[[gene_col]]))
    }
    valid <- !is.na(symbols) & nzchar(symbols)
    gene_map <- data.frame(GeneID = rownames(mat), Symbol = symbols,
                           MeanLogCPM = rowMeans(mat), stringsAsFactors = FALSE)
    gene_map <- gene_map[valid, , drop = FALSE]
    n_annotated <- nrow(gene_map)
    if (!n_annotated) stop("No valid gene symbols remain.")
    if (duplicate_genes == "error" && anyDuplicated(gene_map$Symbol)) {
        stop("Duplicated gene symbols; use duplicate_genes='highest_mean' or resolve manually.")
    }
    gene_map <- gene_map[order(-gene_map$MeanLogCPM, gene_map$GeneID), , drop = FALSE]
    gene_map <- gene_map[!duplicated(gene_map$Symbol), , drop = FALSE]
    mat <- mat[gene_map$GeneID, , drop = FALSE]
    rownames(mat) <- gene_map$Symbol
    if (nrow(mat) < 3L) stop("Too few uniquely annotated genes for ULM.")

    # ------------------------------------------------------------
    # Validate network and measure regulon coverage
    # ------------------------------------------------------------
    net_cols <- c(source_col, target_col, weight_col)
    if (!is.data.frame(network) || length(net_cols) != 3L ||
        anyNA(net_cols) || anyDuplicated(net_cols) ||
        !all(net_cols %in% colnames(network))) stop("Invalid network columns.")
    raw_weight <- network[[weight_col]]
    if (!is.numeric(raw_weight)) stop("Network weights must be numeric.")
    net <- data.frame(source = trimws(as.character(network[[source_col]])),
                      target = trimws(as.character(network[[target_col]])),
                      mor = raw_weight, stringsAsFactors = FALSE)
    if (anyNA(net) || any(!is.finite(net$mor)) ||
        any(net$source == "") || any(net$target == "")) {
        stop("Network contains missing/blank identifiers or nonfinite weights.")
    }
    net <- unique(net[net$mor != 0, , drop = FALSE])
    if (!nrow(net)) stop("No nonzero network edges.")
    if (anyDuplicated(net[c("source", "target")])) {
        stop("Conflicting weights for a TF-target pair; resolve before scoring.")
    }
    tf_names <- unique(net$source)
    coverage <- data.frame(
        TF = tf_names,
        Targets_network = as.integer(table(factor(net$source, levels = tf_names))),
        Targets_measured = as.integer(table(factor(
            net$source[net$target %in% rownames(mat)], levels = tf_names))),
        stringsAsFactors = FALSE
    )
    coverage$Coverage_fraction <- coverage$Targets_measured / coverage$Targets_network
    coverage$Eligible <- coverage$Targets_measured >= min_targets
    if (!any(coverage$Eligible)) {
        stop("No TF has sufficient targets. Check species, gene symbols and filtering.")
    }
    net_used <- net[net$source %in% coverage$TF[coverage$Eligible] &
                    net$target %in% rownames(mat), , drop = FALSE]

    # ------------------------------------------------------------
    # Infer all samples using the SAME matrix background and network
    # ------------------------------------------------------------
    scoring_mat <- if (center) sweep(mat, 1L, rowMeans(mat), "-") else mat
    if (any(apply(scoring_mat, 2L, stats::sd) == 0)) {
        stop("A sample has no expression variation after preprocessing.")
    }
    acts <- as.data.frame(decoupleR::run_ulm(
        mat = scoring_mat, network = net_used,
        .source = "source", .target = "target", .mor = "mor",
        center = FALSE, minsize = as.integer(min_targets)
    ))
    if (!all(c("source", "condition", "score", "p_value") %in% names(acts)) ||
        any(!is.finite(acts$score))) stop("ULM returned invalid scores.")
    acts$source <- as.character(acts$source)
    acts$condition <- as.character(acts$condition)
    eligible_tfs <- coverage$TF[coverage$Eligible]
    if (!setequal(acts$source, eligible_tfs) ||
        !setequal(acts$condition, colnames(mat)) ||
        anyDuplicated(acts[c("source", "condition")]) ||
        nrow(acts) != length(eligible_tfs) * ncol(mat)) {
        stop("ULM did not return one score for every eligible TF/sample pair.")
    }
    activity_matrix <- matrix(NA_real_, length(eligible_tfs), ncol(mat),
                              dimnames = list(eligible_tfs, colnames(mat)))
    index <- cbind(match(acts$source, eligible_tfs), match(acts$condition, colnames(mat)))
    activity_matrix[index] <- acts$score
    activity_long <- data.frame(TF = acts$source, Sample = acts$condition,
                                Activity = acts$score, ULM_PValue = acts$p_value)
    qc <- data.frame(Input_genes = n_input, Filtered_genes = n_filtered,
                      Annotated_rows = n_annotated, Unique_symbols = nrow(mat),
                      Duplicate_symbols_removed = n_annotated - nrow(mat),
                      Genes_matching_network = sum(rownames(mat) %in% net$target),
                      TFs_scored = nrow(activity_matrix), Samples = ncol(mat))
    if (verbose) {
        message("\n====================================")
        message("Sample-level TF activity complete")
        message("====================================")
        print(qc, row.names = FALSE)
    }
    result <- list(
        method = "ULM", activity_matrix = activity_matrix,
        activity_long = activity_long, metadata = meta,
        coverage = coverage, network = net, network_used = net_used,
        logCPM = mat, gene_map = gene_map, keep_genes = keep, qc = qc,
        settings = list(group_cols = group_cols, gene_col = gene_col,
                         filter_genes = filter_genes, min_count = min_count,
                         min_total_count = min_total_count,
                         duplicate_genes = duplicate_genes,
                         center = center, min_targets = min_targets,
                         normalization = bulk$normalization),
        session = utils::sessionInfo()
    )
    class(result) <- c("bulk_tf_activity", "list")
    result
}


#' Test differential activity between two groups using limma
#'
#' Positive DeltaActivity means higher activity in group2 than group1.
#' Scores are continuous activities, so coefficients are NOT log fold changes.
#' @param tf Output from infer_bulk_tf_activity.
#' @param group_col,group1,group2 Metadata group column, reference and comparison.
#' @param subset Optional expression evaluated in metadata and caller scope.
#' @param covariates Character vector of batch/other adjustment columns.
#' @param block_col Verified subject-ID column for duplicateCorrelation.
#' @param robust,trend Passed to limma::eBayes; trend=FALSE is the default.
#' @param fdr_cutoff BH FDR threshold for Direction annotation.
#' @param delta_cutoff Additional descriptive effect threshold; this does not
#'   change the null hypothesis of the limma test (zero activity difference).
#' @param verbose Logical scalar. Whether to report sample counts, tested TFs,
#'   excluded constant TFs, and the number passing the FDR cutoff.
#' @return results, fitted model, design, contrast, selected metadata, dropped
#'   constant TFs, groups, sample counts, covariates and block correlation.
#' @export
limma_tf_pairwise <- function(
    tf,
    group_col,
    group1,
    group2,
    subset = NULL,
    covariates = NULL,
    block_col = NULL,
    robust = TRUE,
    trend = FALSE,
    fdr_cutoff = 0.05,
    delta_cutoff = 0,
    verbose = TRUE
) {
    if (!requireNamespace("limma", quietly = TRUE)) stop("limma is required.")
    if (!is.list(tf) || !all(c("activity_matrix", "metadata") %in% names(tf))) {
        stop("tf must contain activity_matrix and metadata.")
    }
    for (value in list(robust, trend, verbose)) {
        if (!is.logical(value) || length(value) != 1L || is.na(value)) {
            stop("robust, trend and verbose must be logical scalars.")
        }
    }
    if (robust && !requireNamespace("statmod", quietly = TRUE)) {
        stop("statmod is required when robust=TRUE.")
    }
    if (!is.numeric(fdr_cutoff) || length(fdr_cutoff) != 1L ||
        !is.finite(fdr_cutoff) || fdr_cutoff < 0 || fdr_cutoff > 1) stop("Invalid fdr_cutoff.")
    if (!is.numeric(delta_cutoff) || length(delta_cutoff) != 1L ||
        !is.finite(delta_cutoff) || delta_cutoff < 0) stop("Invalid delta_cutoff.")
    for (value in list(group_col, group1, group2)) {
        if (length(value) != 1L || is.na(value) || !nzchar(as.character(value))) {
            stop("Group column and labels must be nonmissing scalars.")
        }
    }
    group_col <- as.character(group_col)
    group1 <- as.character(group1)
    group2 <- as.character(group2)
    if (group1 == group2) stop("group1 and group2 must differ.")
    meta <- as.data.frame(tf$metadata)
    mat <- as.matrix(tf$activity_matrix)
    if (!is.numeric(mat) || any(!is.finite(mat)) ||
        is.null(rownames(mat)) || is.null(colnames(mat)) ||
        anyDuplicated(rownames(mat)) || anyDuplicated(colnames(mat)) ||
        anyDuplicated(rownames(meta)) || !setequal(colnames(mat), rownames(meta))) {
        stop("Activity matrix and metadata must be finite, unique and aligned.")
    }
    meta <- meta[colnames(mat), , drop = FALSE]
    if (!group_col %in% names(meta)) stop("group_col is absent from metadata.")
    subset_expr <- substitute(subset)
    selected <- rep(TRUE, nrow(meta))
    if (!identical(subset_expr, quote(NULL))) {
        selected <- eval(subset_expr, envir = meta, enclos = parent.frame())
        if (!is.logical(selected) || length(selected) != nrow(meta) || anyNA(selected)) {
            stop("subset must return one nonmissing logical value per sample.")
        }
    }
    group_values <- as.character(meta[[group_col]])
    selected <- selected & !is.na(group_values) & group_values %in% c(group1, group2)
    meta <- meta[selected, , drop = FALSE]
    mat <- mat[, rownames(meta), drop = FALSE]
    group_values <- as.character(meta[[group_col]])
    n1 <- sum(group_values == group1)
    n2 <- sum(group_values == group2)
    if (min(n1, n2) < 2L) stop("At least two biological samples per group are required.")

    # ------------------------------------------------------------
    # Build model; internal covariate names also support spaces in metadata names
    # ------------------------------------------------------------
    if (!is.null(covariates) && (!is.character(covariates) || anyNA(covariates) ||
        anyDuplicated(covariates) || !all(covariates %in% names(meta)))) {
        stop("Invalid covariate columns.")
    }
    if (group_col %in% covariates) stop("Do not include group_col as a covariate.")
    model_data <- data.frame(.group = factor(
        ifelse(group_values == group1, "reference", "comparison"),
        levels = c("reference", "comparison")), row.names = rownames(meta))
    internal_covariates <- character()
    for (i in seq_along(covariates)) {
        value <- meta[[covariates[i]]]
        if (anyNA(value)) stop("Missing covariate values: ", covariates[i])
        if (is.character(value) || is.factor(value) || is.logical(value)) {
            if (any(trimws(as.character(value)) == "")) stop("Blank covariate values.")
            value <- droplevels(factor(value))
        } else if (!is.numeric(value) || any(!is.finite(value))) {
            stop("Covariates must be finite numeric or categorical columns.")
        }
        if (length(unique(value)) < 2L) {
            stop("Covariate is constant in selected samples: ", covariates[i],
                 ". Omit it from this comparison.")
        }
        nm <- paste0(".covariate", i)
        model_data[[nm]] <- value
        internal_covariates <- c(internal_covariates, nm)
    }
    design <- stats::model.matrix(
        stats::reformulate(c(".group", internal_covariates)), data = model_data
    )
    if (qr(design)$rank < ncol(design)) {
        stop("Design is rank deficient: check group/batch confounding.")
    }
    if (nrow(design) <= ncol(design)) stop("No residual degrees of freedom.")
    comparison_coef <- match(".groupcomparison", colnames(design))
    if (is.na(comparison_coef)) stop("Internal error: group coefficient not found.")
    contrast <- matrix(0, ncol(design), 1L,
                        dimnames = list(colnames(design), paste0(group2, "_vs_", group1)))
    contrast[comparison_coef, 1L] <- 1
    variable <- apply(mat, 1L, stats::sd) > 0
    dropped_tfs <- rownames(mat)[!variable]
    mat <- mat[variable, , drop = FALSE]
    if (nrow(mat) < 2L) stop("Fewer than two variable TFs remain for limma moderation.")

    # ------------------------------------------------------------
    # Optional repeated-subject correlation
    # ------------------------------------------------------------
    block <- NULL
    correlation <- NULL
    if (!is.null(block_col)) {
        if (!is.character(block_col) || length(block_col) != 1L ||
            is.na(block_col) || !block_col %in% names(meta)) stop("Invalid block_col.")
        if (block_col %in% covariates) stop("Do not model the same column as covariate and block.")
        value <- as.character(meta[[block_col]])
        if (anyNA(value) || any(trimws(value) == "")) stop("Missing/blank subject IDs.")
        block <- factor(value)
        if (sum(table(block) >= 2L) < 2L) stop("At least two repeated subjects are required.")
        if (nrow(design) < ncol(design) + 2L) {
            stop("duplicateCorrelation requires at least two residual degrees of freedom.")
        }
        if (!requireNamespace("statmod", quietly = TRUE)) stop("statmod is required for blocking.")
        correlation <- limma::duplicateCorrelation(mat, design, block = block)$consensus.correlation
        if (!is.finite(correlation)) stop("Could not estimate a finite block correlation.")
        fit <- limma::lmFit(mat, design, block = block, correlation = correlation)
    } else {
        fit <- limma::lmFit(mat, design)
    }
    fit <- limma::contrasts.fit(fit, contrasts = contrast)
    fit <- limma::eBayes(fit, robust = robust, trend = trend)
    x <- limma::topTable(fit, coef = 1L, number = Inf, sort.by = "P")
    results <- data.frame(TF = rownames(x), DeltaActivity = x$logFC,
                          MeanActivity = x$AveExpr, t = x$t,
                          PValue = x$P.Value, FDR = x$adj.P.Val, B = x$B,
                          stringsAsFactors = FALSE)
    rownames(results) <- results$TF
    results$Direction <- "NS"
    sig <- !is.na(results$FDR) & results$FDR < fdr_cutoff
    results$Direction[sig & results$DeltaActivity > delta_cutoff] <- paste0("Up_", group2)
    results$Direction[sig & results$DeltaActivity < -delta_cutoff] <- paste0("Up_", group1)
    if (!is.null(tf$coverage)) {
        coverage_cols <- c("Targets_network", "Targets_measured", "Coverage_fraction")
        if (all(c("TF", coverage_cols) %in% names(tf$coverage))) {
            results <- cbind(results, tf$coverage[
                match(results$TF, tf$coverage$TF), coverage_cols, drop = FALSE])
        }
    }
    if (verbose) {
        message("\nComparison: ", group2, " vs ", group1)
        message(group1, ": n = ", n1, "; ", group2, ": n = ", n2)
        message("TFs tested: ", nrow(results))
        message("Constant TFs excluded: ", length(dropped_tfs))
        message("FDR < ", fdr_cutoff, ": ", sum(sig))
    }
    list(method = "limma_TF_activity", comparison = paste0(group2, "_vs_", group1),
         results = results, fit = fit, design = design, contrast = contrast,
         metadata = meta, activity_matrix = mat, dropped_tfs = dropped_tfs,
         group1 = group1, group2 = group2, n_group1 = n1, n_group2 = n2,
         covariates = covariates,
         covariate_map = if (length(covariates) > 0L) {
             stats::setNames(covariates, internal_covariates)
         } else {
             NULL
         },
         block_col = block_col, block_correlation = correlation,
         thresholds = list(fdr_cutoff = fdr_cutoff, delta_cutoff = delta_cutoff),
         session = utils::sessionInfo())
}


#' Plot all significant TFs with subtype/condition and significance annotations
#'
#' TFs are selected from de_results using the requested FDR column, regardless
#' of direction. A subtype's row annotation is Yes if ANY of its comparisons
#' passes that threshold. Scores, not DE coefficients, form the heatmap.
#' Means are calculated on raw sample scores, then each TF is z-scored across
#' the displayed columns. Columns remain in the requested biological order.
#' Rows use either correlation distance 1-r or Euclidean distance.
#' Distance is calculated from unclipped row z-scores; linkage is configurable.
#'
#' @param tf Output of infer_bulk_tf_activity.
#' @param de_results Combined TF DE data frame, e.g. DE_TF_ATM_all.
#' @param subtype_col,condition_col Metadata grouping columns.
#' @param de_subtype_col Subtype column in de_results.
#' @param subtype_order,condition_order Explicit orders; no missing groups allowed.
#' @param subtype_colors,condition_colors Named annotation colour vectors.
#' @param fdr_col,fdr_cutoff Significance criterion, e.g. FDR or FDR_global.
#' @param column_mode "mean" for condition means or "samples" for all replicates.
#' @param feature_label Character label used in the heatmap title.
#' @param clustering_distance_rows Correlation (1-r) or Euclidean distance.
#' @param clustering_method Linkage passed to hclust; average by default.
#' @param correlation_method Pearson or Spearman correlation.
#' @param color Vector of heatmap colours; any length >=2 is supported.
#' @param z_limit Colour saturation threshold only; clustering uses unclipped data.
#' @param fontsize_row,fontsize_col Label sizes.
#' @param width,height Output dimensions in inches; NULL height adapts to TF count.
#' @param save Optional PDF/PNG/TIFF filename, written by pheatmap.
#' @return Plot, raw and z-score matrices, annotations, selected TFs, row tree,
#'   per-group sample counts and dropped TFs with constant group means.
#' @export
plot_bulk_tf_heatmap <- function(
    tf,
    de_results,
    subtype_col = "ATM_subtype",
    condition_col = "Condition",
    de_subtype_col = subtype_col,
    subtype_order = c("pATM", "cATM", "sATM"),
    condition_order = c("ND", "2W", "1M", "2M"),
    subtype_colors,
    condition_colors,
    fdr_col = "FDR",
    fdr_cutoff = 0.05,
    column_mode = c("mean", "samples"),
    feature_label = "TF activities",
    clustering_distance_rows = c("correlation", "euclidean"),
    clustering_method = "average",
    correlation_method = c("pearson", "spearman"),
    color = BULK_ACTIVITY_DIVERGING_COLORS,
    z_limit = 2.5,
    fontsize_row = 9,
    fontsize_col = 10,
    width = 9,
    height = NULL,
    save = NULL
) {
    if (!requireNamespace("pheatmap", quietly = TRUE)) stop("pheatmap is required.")
    column_mode <- match.arg(column_mode)
    if (!is.character(feature_label) || length(feature_label) != 1L ||
        is.na(feature_label) || feature_label == "") stop("Invalid feature_label.")
    clustering_distance_rows <- match.arg(clustering_distance_rows)
    correlation_method <- match.arg(correlation_method)
    allowed_linkages <- c("ward.D", "ward.D2", "single", "complete", "average",
                          "mcquitty", "median", "centroid")
    if (!is.character(clustering_method) || length(clustering_method) != 1L ||
        is.na(clustering_method) || !clustering_method %in% allowed_linkages) {
        stop("Invalid clustering_method for hclust.")
    }
    if (!is.character(color) || length(color) < 2L || anyNA(color)) {
        stop("color must be a vector of at least two valid R colours.")
    }
    tryCatch(grDevices::col2rgb(color), error = function(e) {
        stop("Invalid heatmap color: ", conditionMessage(e), call. = FALSE)
    })
    if (!is.list(tf) || !all(c("activity_matrix", "metadata") %in% names(tf))) {
        stop("tf must contain activity_matrix and metadata.")
    }
    if (!is.data.frame(de_results) ||
        !all(c("TF", de_subtype_col, fdr_col) %in% names(de_results))) {
        stop("de_results must contain TF, subtype and requested FDR columns.")
    }
    if (!is.numeric(fdr_cutoff) || length(fdr_cutoff) != 1L ||
        !is.finite(fdr_cutoff) || fdr_cutoff < 0 || fdr_cutoff > 1) stop("Invalid FDR cutoff.")
    if (!is.numeric(z_limit) || length(z_limit) != 1L ||
        !is.finite(z_limit) || z_limit <= 0) stop("z_limit must be positive.")
    for (x in list(subtype_order, condition_order)) {
        if (!is.character(x) || !length(x) || anyNA(x) ||
            any(x == "") || anyDuplicated(x)) stop("Orders must contain unique nonblank labels.")
    }
    mat <- as.matrix(tf$activity_matrix)
    meta <- as.data.frame(tf$metadata)
    if (!is.numeric(mat) || any(!is.finite(mat)) ||
        is.null(rownames(mat)) || is.null(colnames(mat)) ||
        anyDuplicated(rownames(mat)) || anyDuplicated(colnames(mat)) ||
        anyDuplicated(rownames(meta)) || !setequal(colnames(mat), rownames(meta))) {
        stop("Activity matrix and metadata must have matching unique identifiers.")
    }
    meta <- meta[colnames(mat), , drop = FALSE]
    if (!all(c(subtype_col, condition_col) %in% names(meta))) stop("Missing metadata columns.")
    subtype <- as.character(meta[[subtype_col]])
    condition <- as.character(meta[[condition_col]])
    if (anyNA(subtype) || anyNA(condition)) stop("Missing subtype/condition labels.")
    selected_samples <- subtype %in% subtype_order & condition %in% condition_order
    meta <- meta[selected_samples, , drop = FALSE]
    mat <- mat[, rownames(meta), drop = FALSE]
    subtype <- as.character(meta[[subtype_col]])
    condition <- as.character(meta[[condition_col]])
    if (!ncol(mat)) stop("No samples match the requested groups.")
    for (i in seq_along(subtype_order)) {
        if (!subtype_order[i] %in% names(subtype_colors)) stop("Missing subtype colour.")
    }
    if (!all(condition_order %in% names(condition_colors))) stop("Missing condition colours.")

    # ------------------------------------------------------------
    # Union of all significant up/down TFs across comparisons
    # ------------------------------------------------------------
    fdr <- de_results[[fdr_col]]
    if (!is.numeric(fdr) || any(!is.na(fdr) & (!is.finite(fdr) | fdr < 0 | fdr > 1))) {
        stop("The FDR column must be numeric, with values between zero and one.")
    }
    sig <- de_results[!is.na(fdr) & fdr < fdr_cutoff &
                       de_results[[de_subtype_col]] %in% subtype_order, , drop = FALSE]
    selected_tfs <- unique(as.character(sig$TF))
    if (!length(selected_tfs)) stop("No significant TFs at this cutoff.")
    if (anyNA(selected_tfs) || any(selected_tfs == "")) stop("Invalid significant TF names.")
    if (!all(selected_tfs %in% rownames(mat))) stop("Significant TFs are absent from the score matrix.")
    mat <- mat[selected_tfs, , drop = FALSE]

    # ------------------------------------------------------------
    # Build columns in subtype-major, condition-minor order
    # ------------------------------------------------------------
    pieces <- list()
    column_annotations <- list()
    counts <- list()
    for (ct in subtype_order) {
        for (cond in condition_order) {
            ids <- rownames(meta)[subtype == ct & condition == cond]
            if (!length(ids)) stop("Missing group: ", ct, " / ", cond)
            tag <- paste(ct, cond, sep = "__")
            counts[[tag]] <- data.frame(Subtype = ct, Condition = cond, N = length(ids))
            if (column_mode == "mean") {
                block <- matrix(rowMeans(mat[, ids, drop = FALSE]), ncol = 1L,
                                dimnames = list(rownames(mat), tag))
            } else {
                block <- mat[, ids, drop = FALSE]
            }
            pieces[[tag]] <- block
            column_annotations[[tag]] <- data.frame(
                Subtype = rep(ct, ncol(block)), Condition = rep(cond, ncol(block)),
                row.names = colnames(block), stringsAsFactors = FALSE
            )
        }
    }
    raw <- do.call(cbind, pieces)
    annotation_col <- do.call(rbind, unname(column_annotations))
    annotation_col <- annotation_col[colnames(raw), , drop = FALSE]
    names(annotation_col)[1] <- subtype_col
    annotation_col[[subtype_col]] <- factor(annotation_col[[subtype_col]], levels = subtype_order)
    annotation_col$Condition <- factor(annotation_col$Condition, levels = condition_order)

    row_sd <- apply(raw, 1L, stats::sd)
    dropped_tfs <- rownames(raw)[!is.finite(row_sd) | row_sd == 0]
    if (length(dropped_tfs)) {
        warning("Constant displayed profiles omitted: ", paste(dropped_tfs, collapse = ", "))
        raw <- raw[!rownames(raw) %in% dropped_tfs, , drop = FALSE]
    }
    if (!nrow(raw)) stop("No variable significant TF profiles remain.")
    z <- sweep(sweep(raw, 1L, rowMeans(raw), "-"), 1L, apply(raw, 1L, stats::sd), "/")

    # ------------------------------------------------------------
    # Independent row bars: a TF may be significant in several subtypes
    # ------------------------------------------------------------
    annotation_row <- data.frame(row.names = rownames(raw))
    annotation_colors <- list()
    annotation_colors[[subtype_col]] <- subtype_colors[subtype_order]
    annotation_colors$Condition <- condition_colors[condition_order]
    for (ct in subtype_order) {
        tf_ct <- as.character(sig$TF[sig[[de_subtype_col]] == ct])
        nm <- paste0("Sig_", ct)
        annotation_row[[nm]] <- factor(ifelse(rownames(raw) %in% tf_ct, "Yes", "No"),
                                      levels = c("No", "Yes"))
        annotation_colors[[nm]] <- c(No = "#F0F0F0", Yes = unname(subtype_colors[ct]))
    }
    tree <- FALSE
    if (nrow(z) > 1L) {
        if (clustering_distance_rows == "correlation") {
            r <- stats::cor(t(z), method = correlation_method)
            if (any(!is.finite(r))) stop("Nonfinite row correlations.")
            distance <- 1 - r
            distance[distance < 0] <- 0
            diag(distance) <- 0
            row_distance <- stats::as.dist(distance)
        } else {
            row_distance <- stats::dist(z, method = "euclidean")
        }
        tree <- stats::hclust(row_distance, method = clustering_method)
    }
    displayed <- z
    displayed[displayed > z_limit] <- z_limit
    displayed[displayed < -z_limit] <- -z_limit
    group_sizes <- as.integer(table(factor(annotation_col[[subtype_col]], levels = subtype_order)))
    gaps_col <- head(cumsum(group_sizes), -1L)
    if (is.null(height)) height <- max(5, 2.3 + 0.16 * nrow(raw))
    labels_col <- as.character(annotation_col$Condition)
    if (column_mode == "samples") {
        labels_col <- paste(labels_col, ave(seq_len(ncol(raw)),
                           interaction(annotation_col[[subtype_col]], annotation_col$Condition),
                           FUN = seq_along), sep = "_")
    }
    args <- list(
        mat = displayed, scale = "none", cluster_rows = tree, cluster_cols = FALSE,
        annotation_row = annotation_row, annotation_col = annotation_col,
        annotation_colors = annotation_colors, drop_levels = FALSE,
        color = color,
        breaks = seq(-z_limit, z_limit, length.out = length(color) + 1L), border_color = NA,
        labels_col = labels_col, gaps_col = gaps_col,
        fontsize_row = fontsize_row, fontsize_col = fontsize_col,
        angle_col = "45", treeheight_row = 45,
        main = paste0("Significant ", feature_label, ": ", fdr_col, " < ", fdr_cutoff,
                       "\n", if (column_mode == "mean") "Condition means" else "Individual samples",
                       "; row z-score"),
        legend_breaks = c(-z_limit, 0, z_limit),
        legend_labels = c(paste0("<= -", z_limit), "0", paste0(">= ", z_limit)),
        silent = TRUE
    )
    if (!is.null(save)) {
        if (!is.character(save) || length(save) != 1L || is.na(save) || save == "") {
            stop("save must be a filename or NULL.")
        }
        if (!dir.exists(dirname(save))) dir.create(dirname(save), recursive = TRUE)
        args$filename <- save
        args$width <- width
        args$height <- height
    }
    plot <- do.call(pheatmap::pheatmap, args)
    grid::grid.newpage()
    grid::grid.draw(plot$gtable)
    list(plot = plot, raw_matrix = raw, z_matrix = z,
         annotation_row = annotation_row, annotation_col = annotation_col,
         significant_tfs = selected_tfs, plotted_tfs = rownames(raw),
         dropped_tfs = dropped_tfs, row_tree = tree,
         sample_counts = do.call(rbind, unname(counts)),
         settings = list(fdr_col = fdr_col, fdr_cutoff = fdr_cutoff,
                          column_mode = column_mode, z_limit = z_limit,
                          clustering_distance_rows = clustering_distance_rows,
                          clustering_method = clustering_method,
                          correlation_method = correlation_method,
                          color = color))
}


#' Build ligand-receptor-target links from a custom LR table
#'
#' @param lr_table Data frame containing ligand, receptor, and numeric LR score columns.
#' @param AT2_target_genes Character vector of receiver target genes.
#' @param ligand_target_matrix Numeric target-by-ligand NicheNet prior matrix.
#' @param lr_score_col Character scalar naming the LR score column.
#' @param n_target_candidates Positive integer number of top prior targets considered per ligand.
#' @param n_targets_per_ligand Positive integer maximum retained targets per ligand.
#' @param n_receptors_per_ligand NULL or a positive integer maximum retained receptors per ligand.
#' @return A list containing retained ligands, weighted ligand-target and
#'   ligand-receptor tables, target and receptor assignments, and the original
#'   unmodified LR input table for provenance.
#' @details This prioritization helper is not a statistical communication test; its links depend on the supplied LR scores and species-matched prior.
#' @export
build_lrt_from_custom_lr <- function(
  lr_table,
  AT2_target_genes,
  ligand_target_matrix,
  lr_score_col = "lr_potential",
  n_target_candidates = 250,
  n_targets_per_ligand = 5,
  n_receptors_per_ligand = NULL
) {

  `%>%` <- dplyr::`%>%`

  ## ------------------------------------------------------------
  ## 1. Validate input
  ## ------------------------------------------------------------

  required_lr_columns <- c(
    "ligand",
    "receptor",
    lr_score_col
  )

  missing_lr_columns <- setdiff(
    required_lr_columns,
    colnames(lr_table)
  )

  if (length(missing_lr_columns) > 0) {
    stop(
      "lr_table is missing: ",
      paste(
        missing_lr_columns,
        collapse = ", "
      )
    )
  }

  if (nrow(lr_table) == 0) {
    stop("lr_table contains no ligand-receptor pairs.")
  }

  if (length(AT2_target_genes) == 0) {
    stop("AT2_target_genes is empty.")
  }

  positive_integer_arguments <- list(
    n_target_candidates = n_target_candidates,
    n_targets_per_ligand = n_targets_per_ligand
  )

  for (argument_name in names(positive_integer_arguments)) {
    argument_value <- positive_integer_arguments[[argument_name]]

    if (
      length(argument_value) != 1 ||
        !is.numeric(argument_value) ||
        !is.finite(argument_value) ||
        argument_value < 1 ||
        argument_value != as.integer(argument_value)
    ) {
      stop(argument_name, " must be a positive integer.")
    }
  }

  if (
    !is.null(n_receptors_per_ligand) &&
      (
        length(n_receptors_per_ligand) != 1 ||
          !is.numeric(n_receptors_per_ligand) ||
          !is.finite(n_receptors_per_ligand) ||
          n_receptors_per_ligand < 1 ||
          n_receptors_per_ligand != as.integer(n_receptors_per_ligand)
      )
  ) {
    stop("n_receptors_per_ligand must be NULL or a positive integer.")
  }

  if (
    is.null(rownames(ligand_target_matrix)) ||
      is.null(colnames(ligand_target_matrix))
  ) {
    stop(
      "ligand_target_matrix must have gene row names ",
      "and ligand column names."
    )
  }

  ## ------------------------------------------------------------
  ## 2. Prepare the custom ligand-receptor links
  ##
  ## Here, weight is your expression-based lr_potential.
  ## ------------------------------------------------------------

  ligand_receptor_links <- lr_table %>%
    dplyr::transmute(
      ligand = as.character(ligand),
      receptor = as.character(receptor),
      weight = as.numeric(
        .data[[lr_score_col]]
      )
    ) %>%
    dplyr::filter(
      !is.na(ligand),
      !is.na(receptor),
      !is.na(weight),
      is.finite(weight),
      weight > 0
    ) %>%
    dplyr::group_by(
      ligand,
      receptor
    ) %>%
    dplyr::summarise(
      weight = max(
        weight,
        na.rm = TRUE
      ),
      .groups = "drop"
    )

  if (nrow(ligand_receptor_links) == 0) {
    stop(
      "No positive finite ligand-receptor ",
      "weights remain."
    )
  }

  ## Optionally limit the number of receptors per ligand.
  ## NULL retains every LR pair supplied in lr_table.

  if (!is.null(n_receptors_per_ligand)) {

    ligand_receptor_links <-
      ligand_receptor_links %>%
      dplyr::group_by(ligand) %>%
      dplyr::slice_max(
        order_by = weight,
        n = n_receptors_per_ligand,
        with_ties = FALSE
      ) %>%
      dplyr::ungroup()
  }

  ## ------------------------------------------------------------
  ## 3. Rank ligands by their strongest custom LR potential
  ## ------------------------------------------------------------

  ligand_scores <- ligand_receptor_links %>%
    dplyr::group_by(ligand) %>%
    dplyr::summarise(
      ligand_lr_score = max(
        weight,
        na.rm = TRUE
      ),
      n_receptors = dplyr::n_distinct(
        receptor
      ),
      .groups = "drop"
    ) %>%
    dplyr::arrange(
      dplyr::desc(ligand_lr_score),
      dplyr::desc(n_receptors),
      ligand
    )

  ligand_order <- ligand_scores %>%
    dplyr::pull(ligand)

  ## Only ligands represented in the NicheNet
  ## ligand-target matrix can receive predicted targets.

  ligands_in_target_matrix <- intersect(
    ligand_order,
    colnames(ligand_target_matrix)
  )

  dropped_from_target_matrix <- setdiff(
    ligand_order,
    ligands_in_target_matrix
  )

  if (length(dropped_from_target_matrix) > 0) {
    message(
      "Dropping ligands absent from ligand_target_matrix: ",
      paste(
        dropped_from_target_matrix,
        collapse = ", "
      )
    )
  }

  if (length(ligands_in_target_matrix) == 0) {
    stop(
      "None of the selected LR ligands are present ",
      "in ligand_target_matrix."
    )
  }

  ## Restrict the receiver target set to genes represented
  ## in the NicheNet ligand-target matrix.

  target_genes_use <- intersect(
    unique(
      as.character(
        AT2_target_genes
      )
    ),
    rownames(ligand_target_matrix)
  )

  if (length(target_genes_use) == 0) {
    stop(
      "None of AT2_target_genes are represented ",
      "in ligand_target_matrix."
    )
  }

  ## ------------------------------------------------------------
  ## 4. Get NicheNet downstream targets for each selected ligand
  ## ------------------------------------------------------------

  ligand_target_links <- purrr::map_dfr(
    ligands_in_target_matrix,
    function(ligand_i) {

      nichenetr::get_weighted_ligand_target_links(
        ligand = ligand_i,
        geneset = target_genes_use,
        ligand_target_matrix =
          ligand_target_matrix,
        n = n_target_candidates
      )
    }
  ) %>%
    dplyr::filter(
      !is.na(ligand),
      !is.na(target),
      !is.na(weight),
      is.finite(weight),
      weight > 0
    ) %>%
    dplyr::group_by(
      ligand,
      target
    ) %>%
    dplyr::summarise(
      weight = max(
        weight,
        na.rm = TRUE
      ),
      .groups = "drop"
    ) %>%
    dplyr::group_by(ligand) %>%
    dplyr::slice_max(
      order_by = weight,
      n = n_targets_per_ligand,
      with_ties = FALSE
    ) %>%
    dplyr::ungroup()

  if (nrow(ligand_target_links) == 0) {
    stop(
      "No positive ligand-target links were found."
    )
  }

  ## ------------------------------------------------------------
  ## 5. Retain ligands having both LR and target links
  ## ------------------------------------------------------------

  ligands_with_receptors <- unique(
    ligand_receptor_links$ligand
  )

  ligands_with_targets <- unique(
    ligand_target_links$ligand
  )

  usable_ligands <- ligand_order[
    ligand_order %in%
      intersect(
        ligands_with_receptors,
        ligands_with_targets
      )
  ]

  if (length(usable_ligands) == 0) {
    stop(
      "No selected ligand has both receptor ",
      "and downstream-target links."
    )
  }

  dropped_ligands <- setdiff(
    ligand_order,
    usable_ligands
  )

  if (length(dropped_ligands) > 0) {
    message(
      "Dropping ligands without both link types: ",
      paste(
        dropped_ligands,
        collapse = ", "
      )
    )
  }

  ligand_receptor_links <-
    ligand_receptor_links %>%
    dplyr::filter(
      ligand %in% usable_ligands
    ) %>%
    dplyr::mutate(
      ligand = factor(
        ligand,
        levels = usable_ligands
      )
    ) %>%
    dplyr::arrange(
      ligand,
      dplyr::desc(weight)
    ) %>%
    dplyr::mutate(
      ligand = as.character(ligand)
    )

  ligand_target_links <-
    ligand_target_links %>%
    dplyr::filter(
      ligand %in% usable_ligands
    ) %>%
    dplyr::mutate(
      ligand = factor(
        ligand,
        levels = usable_ligands
      )
    ) %>%
    dplyr::arrange(
      ligand,
      dplyr::desc(weight)
    ) %>%
    dplyr::mutate(
      ligand = as.character(ligand)
    )

  ## ------------------------------------------------------------
  ## 6. Assign target sectors for the circos layout
  ##
  ## A target linked to multiple ligands is placed under the
  ## ligand with the highest regulatory-potential weight.
  ## All ligand-target links remain in ligand_target_links.
  ## ------------------------------------------------------------

  target_assignment <- ligand_target_links %>%
    dplyr::group_by(target) %>%
    dplyr::arrange(
      dplyr::desc(weight),
      match(
        ligand,
        usable_ligands
      ),
      .by_group = TRUE
    ) %>%
    dplyr::slice_head(
      n = 1
    ) %>%
    dplyr::ungroup() %>%
    dplyr::transmute(
      target,
      assigned_ligand = ligand
    )

  ## ------------------------------------------------------------
  ## 7. Assign receptor sectors
  ##
  ## The same receptor may be retained for several ligands.
  ## This preserves the actual custom LR pairs.
  ## ------------------------------------------------------------

  receptor_assignment <- ligand_receptor_links %>%
    dplyr::transmute(
      receptor,
      assigned_ligand = ligand,
      weight
    ) %>%
    dplyr::distinct(
      assigned_ligand,
      receptor,
      .keep_all = TRUE
    )

  ## ------------------------------------------------------------
  ## 8. Diagnostic messages
  ## ------------------------------------------------------------

  message(
    "Usable ligands: ",
    length(usable_ligands)
  )

  message(
    "Custom ligand-receptor pairs: ",
    nrow(ligand_receptor_links)
  )

  message(
    "Predicted ligand-target links: ",
    nrow(ligand_target_links)
  )

  message(
    "Unique receptors: ",
    dplyr::n_distinct(
      ligand_receptor_links$receptor
    )
  )

  message(
    "Unique target genes: ",
    dplyr::n_distinct(
      ligand_target_links$target
    )
  )

  ligands_without_assigned_targets <- setdiff(
    usable_ligands,
    unique(
      target_assignment$assigned_ligand
    )
  )

  if (
    length(ligands_without_assigned_targets) > 0
  ) {
    message(
      "These ligands have target links but no uniquely ",
      "assigned target sector: ",
      paste(
        ligands_without_assigned_targets,
        collapse = ", "
      )
    )
  }

  ## ------------------------------------------------------------
  ## 9. Return object compatible with plot_lrt_circos()
  ## ------------------------------------------------------------

  list(
    ligands = usable_ligands,
    ligand_target = ligand_target_links,
    ligand_receptor = ligand_receptor_links,
    target_assignment = target_assignment,
    receptor_assignment = receptor_assignment,
    ligand_scores = ligand_scores,
    lr_input = lr_table,
    lr_score_name = lr_score_col
  )
}


#' Plot a ligand-receptor-target circos diagram
#'
#' @param lrt_result List returned by [build_lrt_from_custom_lr()].
#' @param sender_label Character scalar naming the sender population.
#' @param sender_colour Valid R colour for ligand sectors and links.
#' @param title_text Character scalar plot title.
#' @param common_lt_range,common_lr_range Finite increasing numeric length-two ranges used to scale ligand-target and ligand-receptor weights.
#' @param lr_order_table NULL or a ligand-receptor table controlling ligand and receptor-pair order.
#' @param receptor_gene_colours NULL or a named receptor-colour vector.
#' @param receptor_macaron_palette Colour vector assigned to receptors without explicit colours.
#' @param target_colour_fallback,receptor_colour_fallback Fallback target and receptor colours.
#' @param ligand_target_cex,receptor_cex Positive label-size multipliers.
#' @param receptor_ring_offset Numeric radial receptor-ring offset.
#' @param target_line_lengths,ligand_line_lengths,receptor_line_lengths Numeric length-two label-guide ranges.
#' @param target_label_gap,ligand_label_gap,receptor_label_gap Non-negative label-spacing controls.
#' @param target_line_lwd,ligand_line_lwd,receptor_line_lwd Positive guide-line widths.
#' @param target_border_lwd Positive target-sector border width.
#' @param ligand_label_colour,target_label_colour,receptor_label_colour Valid label colours.
#' @return Invisibly returns visualization inputs, links, ordering, assignments, resolved colours, and sector metadata.
#' @details Draws on the active graphics device and clears circlize state on exit.
#' @export
plot_lrt_circos <- function(
  lrt_result,
  sender_label,
  sender_colour,
  title_text,
  common_lt_range,
  common_lr_range,
  lr_order_table = NULL,
  receptor_gene_colours = NULL,
  receptor_macaron_palette = LRT_RECEPTOR_MACARON_COLORS,
  target_colour_fallback = "#D9BE9B",
  receptor_colour_fallback = "#A9825C",
  ligand_target_cex = 0.65,
  receptor_cex = 0.60,
  receptor_ring_offset = 0.00,
  target_line_lengths = c(0.08, 0.30),
  ligand_line_lengths = c(0.08, 0.30),
  receptor_line_lengths = c(0.035, 0.075),
  target_label_gap = 0.05,
  ligand_label_gap = 0.05,
  receptor_label_gap = 0.012,
  target_line_lwd = 0.75,
  ligand_line_lwd = 0.75,
  receptor_line_lwd = 0.75,
  target_border_lwd = 2.5,
  ligand_label_colour = "black",
  target_label_colour = "black",
  receptor_label_colour = "black"
) {

  `%>%` <- dplyr::`%>%`

  ## ============================================================
  ## 1. Validate input
  ## ============================================================

  required_elements <- c(
    "ligands",
    "ligand_target",
    "ligand_receptor",
    "target_assignment",
    "receptor_assignment"
  )

  missing_elements <- setdiff(
    required_elements,
    names(lrt_result)
  )

  if (length(missing_elements) > 0) {
    stop(
      "lrt_result is missing: ",
      paste(missing_elements, collapse = ", ")
    )
  }

  if (length(lrt_result$ligands) == 0) {
    stop("No usable ligands are present in lrt_result.")
  }

  if (nrow(lrt_result$ligand_target) == 0) {
    stop("No ligand-target links are present.")
  }

  if (nrow(lrt_result$ligand_receptor) == 0) {
    stop("No ligand-receptor links are present.")
  }

  validate_two_lengths <- function(
    x,
    argument_name
  ) {

    if (
      length(x) != 2 ||
        any(!is.finite(x)) ||
        any(x < 0)
    ) {
      stop(
        argument_name,
        " must contain two non-negative numeric values."
      )
    }
  }

  validate_two_lengths(
    target_line_lengths,
    "target_line_lengths"
  )

  validate_two_lengths(
    ligand_line_lengths,
    "ligand_line_lengths"
  )

  validate_two_lengths(
    receptor_line_lengths,
    "receptor_line_lengths"
  )

  validate_increasing_range <- function(
    x,
    argument_name
  ) {
    if (
      length(x) != 2 ||
        !is.numeric(x) ||
        any(!is.finite(x)) ||
        x[2] <= x[1]
    ) {
      stop(
        argument_name,
        " must contain two finite numeric values in increasing order."
      )
    }
  }

  validate_increasing_range(
    common_lt_range,
    "common_lt_range"
  )

  validate_increasing_range(
    common_lr_range,
    "common_lr_range"
  )

  sender_colour <- unname(
    sender_colour[1]
  )

  old_xpd <- graphics::par("xpd")

  graphics::par(
    xpd = NA
  )

  on.exit(
    graphics::par(
      xpd = old_xpd
    ),
    add = TRUE
  )

  ## ============================================================
  ## 2. Prepare ligand-target links
  ## ============================================================

  circos_links <- lrt_result$ligand_target %>%
    dplyr::left_join(
      lrt_result$target_assignment,
      by = "target"
    ) %>%
    dplyr::filter(
      !is.na(ligand),
      !is.na(target),
      !is.na(weight),
      !is.na(assigned_ligand),
      is.finite(weight),
      weight > 0
    ) %>%
    dplyr::mutate(
      ligand = as.character(ligand),
      target = as.character(target),
      assigned_ligand = as.character(assigned_ligand),
      ligand_type = sender_label,
      target_type = assigned_ligand
    ) %>%
    dplyr::select(
      ligand,
      target,
      weight,
      target_type,
      ligand_type
    ) %>%
    dplyr::distinct(
      ligand,
      target,
      .keep_all = TRUE
    )

  if (nrow(circos_links) == 0) {
    stop(
      "No ligand-target links remain after filtering."
    )
  }

  ## ============================================================
  ## 3. Preserve every LR pair
  ## ============================================================

  receptor_assignments <-
    lrt_result$receptor_assignment %>%
    dplyr::transmute(
      original_order = dplyr::row_number(),
      assigned_ligand = as.character(assigned_ligand),
      receptor = as.character(receptor),
      weight = as.numeric(weight)
    )

  if (!is.null(lr_order_table)) {

    required_lr_columns <- c(
      "ligand",
      "receptor"
    )

    missing_lr_columns <- setdiff(
      required_lr_columns,
      colnames(lr_order_table)
    )

    if (length(missing_lr_columns) > 0) {
      stop(
        "lr_order_table must contain: ",
        paste(missing_lr_columns, collapse = ", ")
      )
    }

    order_lookup <- lr_order_table %>%
      dplyr::transmute(
        assigned_ligand = as.character(ligand),
        receptor = as.character(receptor),
        requested_order = dplyr::row_number()
      ) %>%
      dplyr::filter(
        !is.na(assigned_ligand),
        !is.na(receptor)
      ) %>%
      dplyr::group_by(
        assigned_ligand,
        receptor
      ) %>%
      dplyr::summarise(
        requested_order = min(requested_order),
        .groups = "drop"
      )

    last_requested_order <- max(
      c(
        order_lookup$requested_order,
        0L
      )
    )

    receptor_assignments <- receptor_assignments %>%
      dplyr::left_join(
        order_lookup,
        by = c(
          "assigned_ligand",
          "receptor"
        )
      ) %>%
      dplyr::mutate(
        pair_order = dplyr::if_else(
          is.na(requested_order),
          last_requested_order + original_order,
          requested_order
        )
      ) %>%
      dplyr::arrange(
        pair_order,
        original_order
      )

  } else {

    receptor_assignments <- receptor_assignments %>%
      dplyr::mutate(
        pair_order = original_order
      )
  }

  receptor_assignments <-
    receptor_assignments %>%
    dplyr::filter(
      !is.na(assigned_ligand),
      !is.na(receptor),
      !is.na(weight),
      is.finite(weight),
      weight > 0
    ) %>%
    dplyr::select(
      pair_order,
      assigned_ligand,
      receptor,
      weight
    )

  # Do not use distinct() here. Repeated LR pairs are retained.

  if (nrow(receptor_assignments) == 0) {
    stop(
      "No valid ligand-receptor pairs remain."
    )
  }

  ## ============================================================
  ## 4. Obtain ligand and LR-pair order
  ## ============================================================

  if (!is.null(lr_order_table)) {

    ligand_order <- lr_order_table %>%
      dplyr::pull(ligand) %>%
      as.character() %>%
      unique()

  } else {

    ligand_order <- as.character(
      lrt_result$ligands
    )
  }

  retained_ligands <- unique(
    circos_links$ligand
  )

  ligand_order <- unique(
    c(
      ligand_order[ligand_order %in% retained_ligands],
      setdiff(retained_ligands, ligand_order)
    )
  )

  circos_links <- circos_links %>%
    dplyr::mutate(
      ligand_order_number = match(
        ligand,
        ligand_order
      )
    ) %>%
    dplyr::arrange(
      ligand_order_number
    ) %>%
    dplyr::select(
      -ligand_order_number
    )

  receptor_assignments <-
    receptor_assignments %>%
    dplyr::mutate(
      ligand_order_number = match(
        assigned_ligand,
        ligand_order
      )
    ) %>%
    dplyr::arrange(
      ligand_order_number,
      pair_order
    ) %>%
    dplyr::select(
      -ligand_order_number
    )

  ## ============================================================
  ## 5. Gene names
  ## ============================================================

  target_names <- trimws(
    unique(
      circos_links$target
    )
  )

  ligand_names <- trimws(
    unique(
      circos_links$ligand
    )
  )

  receptor_names <- unique(
    receptor_assignments$receptor
  )

  ## ============================================================
  ## 6. Generate receptor colors
  ## ============================================================

  if (is.null(receptor_gene_colours)) {

    receptor_gene_colours <- stats::setNames(
      rep(
        receptor_macaron_palette,
        length.out = length(receptor_names)
      ),
      receptor_names
    )

  } else {

    if (is.null(names(receptor_gene_colours))) {
      stop(
        "receptor_gene_colours must be a named vector."
      )
    }

    missing_receptors <- setdiff(
      receptor_names,
      names(receptor_gene_colours)
    )

    if (length(missing_receptors) > 0) {

      additional_colours <- stats::setNames(
        rep(
          receptor_macaron_palette,
          length.out = length(missing_receptors)
        ),
        missing_receptors
      )

      receptor_gene_colours <- c(
        receptor_gene_colours,
        additional_colours
      )
    }
  }

  ## ============================================================
  ## 7. Initial NicheNet colors
  ## ============================================================

  ligand_colors <- stats::setNames(
    sender_colour,
    sender_label
  )

  target_groups <- unique(
    circos_links$target_type
  )

  initial_target_colors <- stats::setNames(
    rep(
      target_colour_fallback,
      length(target_groups)
    ),
    target_groups
  )

  widths <- list(
    width_same_cell_same_ligand_type = 0.6,
    width_different_cell = 4.5,
    width_ligand_target = 12,
    width_same_cell_same_target_type = 0.6
  )

  ## ============================================================
  ## 8. Prepare circos data
  ## ============================================================

  vis <- nichenetr::prepare_circos_visualization(
    circos_links = circos_links,
    ligand_colors = ligand_colors,
    target_colors = initial_target_colors,
    widths = widths,
    celltype_order = sender_label
  )

  if (nrow(vis$links_circle) == 0) {
    stop(
      "prepare_circos_visualization returned no links."
    )
  }

  ## ============================================================
  ## 9. Construct exact valid sector order
  ## ============================================================

  link_source_sectors <- unique(
    as.character(
      vis$links_circle[[1]]
    )
  )

  link_target_sectors <- unique(
    as.character(
      vis$links_circle[[2]]
    )
  )

  all_link_sectors <- unique(
    c(
      link_source_sectors,
      link_target_sectors
    )
  )

  original_vis_order <- as.character(
    vis$order
  )

  original_vis_order <- original_vis_order[
    original_vis_order %in%
      all_link_sectors
  ]

  original_vis_order <- unique(
    c(
      original_vis_order,
      setdiff(
        all_link_sectors,
        original_vis_order
      )
    )
  )

  ligand_sector_lookup <- tibble::tibble(
    exact_sector = link_source_sectors,
    ligand = trimws(link_source_sectors)
  ) %>%
    dplyr::filter(
      ligand %in% ligand_names
    ) %>%
    dplyr::distinct(
      exact_sector,
      .keep_all = TRUE
    )

  desired_ligand_sectors <- vapply(
    ligand_order,
    function(ligand_i) {

      matching_sectors <-
        ligand_sector_lookup %>%
        dplyr::filter(
          ligand == ligand_i
        ) %>%
        dplyr::pull(
          exact_sector
        )

      if (length(matching_sectors) == 0) {
        return(
          NA_character_
        )
      }

      matching_sectors[1]
    },
    character(1)
  )

  desired_ligand_sectors <-
    desired_ligand_sectors[
      !is.na(desired_ligand_sectors)
    ]

  desired_ligand_sectors <- unique(
    c(
      desired_ligand_sectors,
      setdiff(
        ligand_sector_lookup$exact_sector,
        desired_ligand_sectors
      )
    )
  )

  ligand_positions <- which(
    original_vis_order %in%
      ligand_sector_lookup$exact_sector
  )

  candidate_order <- original_vis_order

  if (
    length(ligand_positions) ==
      length(desired_ligand_sectors)
  ) {

    candidate_order[ligand_positions] <-
      desired_ligand_sectors

  } else {

    non_ligand_sectors <- original_vis_order[
      !original_vis_order %in%
        ligand_sector_lookup$exact_sector
    ]

    candidate_order <- c(
      desired_ligand_sectors,
      non_ligand_sectors
    )
  }

  candidate_order <- candidate_order[
    candidate_order %in%
      all_link_sectors
  ]

  candidate_order <- unique(
    c(
      candidate_order,
      setdiff(
        all_link_sectors,
        candidate_order
      )
    )
  )

  if (
    length(candidate_order) !=
      length(all_link_sectors) ||
      !setequal(
        candidate_order,
        all_link_sectors
      ) ||
      anyDuplicated(candidate_order)
  ) {

    stop(
      "Could not construct a valid circos sector order."
    )
  }

  vis$order <- candidate_order

  ## ============================================================
  ## 10. Exact sector lookup tables
  ## ============================================================

  target_sector_lookup <- tibble::tibble(
    exact_sector = link_target_sectors,
    target = trimws(link_target_sectors)
  ) %>%
    dplyr::filter(
      target %in% target_names
    ) %>%
    dplyr::distinct(
      exact_sector,
      .keep_all = TRUE
    )

  ligand_sector_lookup <- tibble::tibble(
    exact_sector = link_source_sectors,
    ligand = trimws(link_source_sectors)
  ) %>%
    dplyr::filter(
      ligand %in% ligand_names
    ) %>%
    dplyr::distinct(
      exact_sector,
      .keep_all = TRUE
    )

  target_sector_order <- vis$order[
    vis$order %in%
      target_sector_lookup$exact_sector
  ]

  ligand_sector_order <- vis$order[
    vis$order %in%
      ligand_sector_lookup$exact_sector
  ]

  ## ============================================================
  ## 11. Ligand-target link colors
  ## ============================================================

  link_weights <- as.numeric(
    vis$links_circle$weight
  )

  link_alpha <- scales::rescale(
    link_weights,
    to = c(0.20, 0.85),
    from = common_lt_range
  )

  link_alpha <- pmin(
    pmax(
      link_alpha,
      0.20
    ),
    0.85
  )

  link_colours <- vapply(
    link_alpha,
    function(alpha_i) {

      grDevices::adjustcolor(
        sender_colour,
        alpha.f = alpha_i
      )
    },
    character(1)
  )

  ## ============================================================
  ## 12. Initialize circos plot
  ## ============================================================

  circlize::circos.clear()

  on.exit(
    circlize::circos.clear(),
    add = TRUE
  )

  circlize::circos.par(
    start.degree = 90,
    gap.degree = vis$gaps,
    track.margin = c(
      0.005,
      0.005
    ),
    points.overflow.warning = FALSE
  )

  actual_sectors <- unique(
    c(
      as.character(vis$links_circle[[1]]),
      as.character(vis$links_circle[[2]])
    )
  )

  if (
    length(vis$order) != length(actual_sectors) ||
      !setequal(vis$order, actual_sectors) ||
      anyDuplicated(vis$order)
  ) {
    stop(
      "vis$order does not exactly match the circos sectors."
    )
  }

  circlize::chordDiagram(
    x = vis$links_circle,
    directional = 1,
    order = vis$order,
    link.visible = rep(
      TRUE,
      nrow(vis$links_circle)
    ),
    col = link_colours,
    grid.col = vis$ligand_colors,
    grid.border = NA,
    transparency = 0,
    link.sort = TRUE,
    link.decreasing = FALSE,
    diffHeight = 0.005,
    direction.type = c(
      "diffHeight",
      "arrows"
    ),
    link.arr.type = "big.arrow",
    annotationTrack = "grid",
    reduce = -1,
    preAllocateTracks = list(
      list(
        track.height = 0.025
      ),
      list(
        track.height = 0.25
      )
    )
  )

  ## ============================================================
  ## 13. Angular helper functions
  ## ============================================================

  clockwise_width <- function(
    start_degree,
    end_degree
  ) {

    (
      start_degree -
        end_degree
    ) %% 360
  }

  clockwise_midpoint <- function(
    start_degree,
    end_degree
  ) {

    (
      start_degree -
        clockwise_width(
          start_degree,
          end_degree
        ) /
        2
    ) %% 360
  }

  angle_inside_clockwise_arc <- function(
    angle,
    start_degree,
    end_degree,
    tolerance = 1e-7
  ) {

    arc_width <- clockwise_width(
      start_degree,
      end_degree
    )

    distance_from_start <- (
      start_degree -
        angle
    ) %% 360

    distance_from_start <=
      arc_width +
      tolerance
  }

  ## ============================================================
  ## 14. Calculate receptor arcs without removing LR pairs
  ## ============================================================

  receptor_padding <- 0.05
  receptor_arc_layout_list <- list()
  receptor_arc_counter <- 0L

  for (
    ligand_i in ligand_order
  ) {

    target_gene_order <-
      lrt_result$target_assignment %>%
      dplyr::filter(
        assigned_ligand == ligand_i
      ) %>%
      dplyr::pull(target) %>%
      as.character()

    target_sectors <- vapply(
      target_gene_order,
      function(target_i) {

        matching_sector <-
          target_sector_lookup %>%
          dplyr::filter(
            target == target_i
          ) %>%
          dplyr::pull(
            exact_sector
          )

        if (length(matching_sector) == 0) {
          return(
            NA_character_
          )
        }

        matching_sector[1]
      },
      character(1)
    )

    target_sectors <- target_sectors[
      !is.na(target_sectors)
    ]

    target_sectors <- target_sectors[
      order(
        match(
          target_sectors,
          vis$order
        )
      )
    ]

    receptor_table <-
      receptor_assignments %>%
      dplyr::filter(
        assigned_ligand == ligand_i
      ) %>%
      dplyr::arrange(
        pair_order
      )

    if (
      length(target_sectors) == 0 ||
        nrow(receptor_table) == 0
    ) {
      next
    }

    theta_start <- as.numeric(
      circlize::get.cell.meta.data(
        "cell.start.degree",
        sector.index = target_sectors[1],
        track.index = 1
      )
    )

    theta_end <- as.numeric(
      circlize::get.cell.meta.data(
        "cell.end.degree",
        sector.index = target_sectors[length(target_sectors)],
        track.index = 1
      )
    )

    total_angle <- clockwise_width(
      theta_start,
      theta_end
    )

    if (
      !is.finite(total_angle) ||
        total_angle <= 0
    ) {
      next
    }

    receptor_table <- receptor_table %>%
      dplyr::mutate(
        scaled_weight =
          weight /
            sum(weight) *
            total_angle
      )

    current_theta <- theta_start

    for (
      receptor_i in seq_len(
        nrow(receptor_table)
      )
    ) {

      receptor_angle <-
        receptor_table$scaled_weight[receptor_i]

      end_theta <- (
        current_theta -
          receptor_angle
      ) %% 360

      receptor_arc_counter <-
        receptor_arc_counter +
        1L

      receptor_arc_layout_list[[receptor_arc_counter]] <-
        tibble::tibble(
          pair_order =
            receptor_table$pair_order[receptor_i],

          ligand =
            ligand_i,

          receptor =
            receptor_table$receptor[receptor_i],

          weight =
            receptor_table$weight[receptor_i],

          start_degree =
            current_theta %% 360,

          end_degree =
            end_theta
        )

      current_theta <- end_theta
    }
  }

  receptor_arc_layout <- dplyr::bind_rows(
    receptor_arc_layout_list
  ) %>%
    dplyr::arrange(
      pair_order
    )

  if (nrow(receptor_arc_layout) == 0) {
    stop(
      "No receptor arcs could be constructed."
    )
  }

  ## ============================================================
  ## 15. Assign targets by physical receptor position
  ## ============================================================

  target_receptor_list <- list()
  target_assignment_counter <- 0L

  for (
    target_sector in target_sector_order
  ) {

    target_gene <-
      target_sector_lookup %>%
      dplyr::filter(
        exact_sector == target_sector
      ) %>%
      dplyr::pull(target) %>%
      utils::head(1)

    if (length(target_gene) == 0) {
      target_gene <- trimws(
        target_sector
      )
    }

    target_ligand <-
      lrt_result$target_assignment %>%
      dplyr::filter(
        target == target_gene
      ) %>%
      dplyr::pull(
        assigned_ligand
      ) %>%
      utils::head(1)

    target_start <- as.numeric(
      circlize::get.cell.meta.data(
        "cell.start.degree",
        sector.index = target_sector,
        track.index = 1
      )
    )

    target_end <- as.numeric(
      circlize::get.cell.meta.data(
        "cell.end.degree",
        sector.index = target_sector,
        track.index = 1
      )
    )

    target_midpoint <- clockwise_midpoint(
      target_start,
      target_end
    )

    candidate_arcs <- receptor_arc_layout %>%
      dplyr::filter(
        ligand == target_ligand
      )

    matching_arcs <- candidate_arcs %>%
      dplyr::rowwise() %>%
      dplyr::mutate(
        contains_target =
          angle_inside_clockwise_arc(
            angle = target_midpoint,
            start_degree = start_degree,
            end_degree = end_degree
          )
      ) %>%
      dplyr::ungroup() %>%
      dplyr::filter(
        contains_target
      )

    if (nrow(matching_arcs) > 0) {

      assigned_receptor <-
        matching_arcs$receptor[1]

      assigned_pair_order <-
        matching_arcs$pair_order[1]

    } else if (nrow(candidate_arcs) > 0) {

      nearest_arc <- candidate_arcs %>%
        dplyr::rowwise() %>%
        dplyr::mutate(
          arc_midpoint = clockwise_midpoint(
            start_degree,
            end_degree
          ),

          direct_distance = abs(
            target_midpoint -
              arc_midpoint
          ),

          angular_distance = min(
            direct_distance,
            360 -
              direct_distance
          )
        ) %>%
        dplyr::ungroup() %>%
        dplyr::arrange(
          angular_distance,
          pair_order
        ) %>%
        dplyr::slice_head(
          n = 1
        )

      assigned_receptor <-
        nearest_arc$receptor[1]

      assigned_pair_order <-
        nearest_arc$pair_order[1]

    } else {

      assigned_receptor <- NA_character_
      assigned_pair_order <- NA_integer_
    }

    target_assignment_counter <-
      target_assignment_counter +
      1L

    target_receptor_list[[target_assignment_counter]] <-
      tibble::tibble(
        target = as.character(target_gene),
        exact_sector = as.character(target_sector),
        assigned_ligand = as.character(target_ligand),
        receptor = as.character(assigned_receptor),
        pair_order = as.integer(assigned_pair_order),
        target_midpoint = target_midpoint
      )
  }

  target_receptor_assignment <-
    dplyr::bind_rows(
      target_receptor_list
    )

  ## ============================================================
  ## 16. Assign target colors
  ## ============================================================

  target_gene_colours <- stats::setNames(
    rep(
      target_colour_fallback,
      length(target_names)
    ),
    target_names
  )

  for (
    target_i in target_names
  ) {

    receptor_i <-
      target_receptor_assignment %>%
      dplyr::filter(
        target == target_i
      ) %>%
      dplyr::pull(
        receptor
      ) %>%
      utils::head(1)

    if (
      length(receptor_i) == 1 &&
        !is.na(receptor_i) &&
        receptor_i %in%
          names(receptor_gene_colours)
    ) {

      target_gene_colours[[target_i]] <-
        receptor_gene_colours[[receptor_i]]
    }
  }

  ## ============================================================
  ## 17. Repaint target sectors
  ## ============================================================

  target_track_index <- 3

  for (
    target_sector in target_sector_order
  ) {

    target_gene <-
      target_sector_lookup %>%
      dplyr::filter(
        exact_sector == target_sector
      ) %>%
      dplyr::pull(target) %>%
      utils::head(1)

    if (length(target_gene) == 0) {
      target_gene <- trimws(
        target_sector
      )
    }

    target_block_colour <- target_gene_colours[[target_gene]]

    if (
      is.null(target_block_colour) ||
        is.na(target_block_colour)
    ) {
      target_block_colour <-
        target_colour_fallback
    }

    target_xlim <-
      circlize::get.cell.meta.data(
        "xlim",
        sector.index = target_sector,
        track.index = target_track_index
      )

    target_ylim <-
      circlize::get.cell.meta.data(
        "ylim",
        sector.index = target_sector,
        track.index = target_track_index
      )

    circlize::circos.rect(
      xleft = target_xlim[1],
      ybottom = target_ylim[1],
      xright = target_xlim[2],
      ytop = target_ylim[2],
      sector.index = target_sector,
      track.index = target_track_index,
      col = target_block_colour,
      border = target_block_colour,
      lwd = target_border_lwd
    )
  }

  ## ============================================================
  ## 18. Prepare staggered labels
  ## ============================================================

  target_label_layer <- stats::setNames(
    rep(
      c(1, 2),
      length.out = length(target_sector_order)
    ),
    target_sector_order
  )

  ligand_label_layer <- stats::setNames(
    rep(
      c(1, 2),
      length.out = length(ligand_sector_order)
    ),
    ligand_sector_order
  )

  ligand_line_colour <-
    grDevices::adjustcolor(
      sender_colour,
      alpha.f = 0.85
    )

  ## ============================================================
  ## 19. Draw target and ligand labels
  ## ============================================================

  circlize::circos.track(
    track.index = 2,

    panel.fun = function(x, y) {

      sector_name <-
        circlize::get.cell.meta.data(
          "sector.index"
        )

      xcenter <-
        circlize::get.cell.meta.data(
          "xcenter"
        )

      ylim <-
        circlize::get.cell.meta.data(
          "ylim"
        )

      track_height <- diff(
        ylim
      )

      is_target <- sector_name %in%
        target_sector_order

      if (is_target) {

        target_gene <-
          target_sector_lookup %>%
          dplyr::filter(
            exact_sector == sector_name
          ) %>%
          dplyr::pull(target) %>%
          utils::head(1)

        if (length(target_gene) == 0) {
          target_gene <- trimws(
            sector_name
          )
        }

        target_block_colour <-
          target_gene_colours[[target_gene]]

        if (
          is.null(target_block_colour) ||
            is.na(target_block_colour)
        ) {
          target_block_colour <-
            target_colour_fallback
        }

        target_line_colour <-
          grDevices::adjustcolor(
            target_block_colour,
            alpha.f = 0.85
          )

        layer_i <- target_label_layer[[sector_name]]

        line_start_y <- ylim[1] +
          0.015 *
            track_height

        line_end_y <- line_start_y +
          target_line_lengths[layer_i] *
            track_height

        label_y <- line_end_y +
          target_label_gap *
            track_height

        circlize::circos.lines(
          x = c(
            xcenter,
            xcenter
          ),
          y = c(
            line_start_y,
            line_end_y
          ),
          col = target_line_colour,
          lwd = target_line_lwd
        )

        circlize::circos.points(
          x = xcenter,
          y = line_start_y,
          pch = 16,
          cex = 0.22,
          col = target_block_colour
        )

        circlize::circos.text(
          x = xcenter,
          y = label_y,
          labels = target_gene,
          facing = "clockwise",
          niceFacing = TRUE,
          adj = c(
            0,
            0.55
          ),
          cex = ligand_target_cex,
          col = target_label_colour
        )

      } else {

        if (
          sector_name %in%
            names(ligand_label_layer)
        ) {

          layer_i <- ligand_label_layer[[sector_name]]

        } else {

          layer_i <- 1
        }

        ligand_gene <-
          ligand_sector_lookup %>%
          dplyr::filter(
            exact_sector == sector_name
          ) %>%
          dplyr::pull(ligand) %>%
          utils::head(1)

        if (length(ligand_gene) == 0) {
          ligand_gene <- trimws(
            sector_name
          )
        }

        line_start_y <- ylim[1] +
          0.015 *
            track_height

        line_end_y <- line_start_y +
          ligand_line_lengths[layer_i] *
            track_height

        label_y <- line_end_y +
          ligand_label_gap *
            track_height

        circlize::circos.lines(
          x = c(
            xcenter,
            xcenter
          ),
          y = c(
            line_start_y,
            line_end_y
          ),
          col = ligand_line_colour,
          lwd = ligand_line_lwd
        )

        circlize::circos.points(
          x = xcenter,
          y = line_start_y,
          pch = 16,
          cex = 0.22,
          col = sender_colour
        )

        circlize::circos.text(
          x = xcenter,
          y = label_y,
          labels = ligand_gene,
          facing = "clockwise",
          niceFacing = TRUE,
          adj = c(
            0,
            0.55
          ),
          cex = ligand_target_cex,
          font = 2,
          col = ligand_label_colour
        )
      }
    },

    bg.border = NA
  )

  ## ============================================================
  ## 20. Draw receptor arcs and labels
  ## ============================================================

  radial_position <- circlize::circlize(
    c(0, 1),
    c(0, 1),
    track.index = 1
  )

  rou1 <- radial_position[1, "rou"] -
    receptor_ring_offset

  rou2 <- radial_position[2, "rou"] -
    receptor_ring_offset

  receptor_label_counter <- 0L

  for (
    receptor_i in seq_len(
      nrow(receptor_arc_layout)
    )
  ) {

    receptor_label_counter <-
      receptor_label_counter +
      1L

    receptor_name <-
      receptor_arc_layout$receptor[receptor_i]

    receptor_weight <-
      receptor_arc_layout$weight[receptor_i]

    current_theta <-
      receptor_arc_layout$start_degree[receptor_i]

    end_theta <-
      receptor_arc_layout$end_degree[receptor_i]

    angle_width <- clockwise_width(
      current_theta,
      end_theta
    )

    receptor_alpha <- scales::rescale(
      receptor_weight,
      to = c(
        0.55,
        0.95
      ),
      from = common_lr_range
    )

    receptor_alpha <- pmin(
      pmax(
        receptor_alpha,
        0.55
      ),
      0.95
    )

    receptor_base_colour <-
      receptor_gene_colours[[receptor_name]]

    if (
      is.null(receptor_base_colour) ||
        is.na(receptor_base_colour)
    ) {
      receptor_base_colour <-
        receptor_colour_fallback
    }

    receptor_fill <-
      grDevices::adjustcolor(
        receptor_base_colour,
        alpha.f = receptor_alpha
      )

    circlize::draw.sector(
      start.degree =
        current_theta -
          angle_width *
            receptor_padding,

      end.degree =
        end_theta +
          angle_width *
            receptor_padding,

      rou1 = rou1,
      rou2 = rou2,
      clock.wise = TRUE,
      col = receptor_fill,
      border = NA
    )

    middle_theta <- clockwise_midpoint(
      current_theta,
      end_theta
    )

    theta_normalized <-
      middle_theta %% 360

    receptor_layer <- (
      (
        receptor_label_counter -
          1L
      ) %% 2L
    ) + 1L

    receptor_line_length <-
      receptor_line_lengths[receptor_layer]

    line_start_radius <- rou2

    line_end_radius <- rou2 +
      receptor_line_length

    label_radius <- line_end_radius +
      receptor_label_gap

    theta_radians <-
      theta_normalized *
      pi /
      180

    line_start_x <-
      line_start_radius *
      cos(theta_radians)

    line_start_y <-
      line_start_radius *
      sin(theta_radians)

    line_end_x <-
      line_end_radius *
      cos(theta_radians)

    line_end_y <-
      line_end_radius *
      sin(theta_radians)

    label_x <-
      label_radius *
      cos(theta_radians)

    label_y <-
      label_radius *
      sin(theta_radians)

    receptor_line_colour <-
      grDevices::adjustcolor(
        receptor_base_colour,
        alpha.f = 0.90
      )

    graphics::segments(
      x0 = line_start_x,
      y0 = line_start_y,
      x1 = line_end_x,
      y1 = line_end_y,
      col = receptor_line_colour,
      lwd = receptor_line_lwd
    )

    graphics::points(
      x = line_start_x,
      y = line_start_y,
      pch = 16,
      cex = 0.22,
      col = receptor_base_colour
    )

    receptor_text_rotation <-
      theta_normalized

    receptor_text_flipped <- (
      theta_normalized > 90 &&
        theta_normalized < 270
    )

    if (receptor_text_flipped) {

      receptor_text_rotation <- (
        theta_normalized +
          180
      ) %% 360

      receptor_text_adj <- c(
        1,
        0.5
      )

    } else {

      receptor_text_adj <- c(
        0,
        0.5
      )
    }

    graphics::text(
      x = label_x,
      y = label_y,
      labels = receptor_name,
      srt = receptor_text_rotation,
      adj = receptor_text_adj,
      cex = receptor_cex,
      col = receptor_label_colour
    )
  }

  ## ============================================================
  ## 21. Add title
  ## ============================================================

  graphics::title(
    main = title_text,
    line = 2,
    cex.main = 1.15
  )

  ## ============================================================
  ## 22. Return plot information
  ## ============================================================

  invisible(
    list(
      visualization = vis,
      circos_links = circos_links,
      ligand_order = ligand_order,
      receptor_assignments = receptor_assignments,
      receptor_arc_layout = receptor_arc_layout,
      target_receptor_assignment =
        target_receptor_assignment,
      target_gene_colours = target_gene_colours,
      receptor_gene_colours = receptor_gene_colours,
      target_sectors = target_sector_order,
      ligand_sectors = ligand_sector_order
    )
  )
}


#' Run GO enrichment for NicheNet gene groups
#'
#' @param gene_list Named list of gene-symbol vectors to test.
#' @param background_symbols Character vector defining the tested universe.
#' @param comparison_name Character scalar recorded in returned results.
#' @param OrgDb AnnotationDb object used for conversion and enrichment.
#' @param from_type,key_type Character identifier types passed to clusterProfiler.
#' @param ontology Gene Ontology branch, usually "BP".
#' @param p_adjust_method Multiple-testing method.
#' @param pvalue_cutoff,qvalue_cutoff Numeric cutoffs in [0, 1].
#' @param min_gene_set_size,max_gene_set_size Positive gene-set size bounds.
#' @param readable Logical scalar controlling readable result identifiers.
#' @param pool Logical scalar passed to compareCluster/enrichGO.
#' @return A list containing `comparison_name`, the clusterProfiler
#'   `enrichment_object`, combined `result_table`, identifier
#'   `conversion_table` and `conversion_summary`, mapped `entrez_gene_list`,
#'   and `background_entrez` universe.
#' @details The background must represent genes eligible for upstream selection; enrichment does not establish signaling causality.
#' @export
run_nichenet_gobp <- function(
  gene_list,
  background_symbols,
  comparison_name = "NicheNet",
  OrgDb = NULL,
  from_type = "SYMBOL",
  key_type = "ENTREZID",
  ontology = "BP",
  p_adjust_method = "BH",
  pvalue_cutoff = 0.05,
  qvalue_cutoff = 0.05,
  min_gene_set_size = 3,
  max_gene_set_size = 500,
  readable = TRUE,
  pool = TRUE
) {

  `%>%` <- dplyr::`%>%`
  if (is.null(OrgDb)) OrgDb <- org.Mm.eg.db::org.Mm.eg.db

  if (!is.list(gene_list)) {
    stop(
      "gene_list must be a named list of gene-symbol vectors."
    )
  }

  if (is.null(names(gene_list))) {
    stop(
      "gene_list must have group names."
    )
  }

  gene_list <- lapply(
    gene_list,
    function(x) {
      unique(
        as.character(
          stats::na.omit(x)
        )
      )
    }
  )

  background_symbols <- unique(
    as.character(
      stats::na.omit(
        background_symbols
      )
    )
  )

  if (length(background_symbols) == 0) {
    stop(
      "No background genes were supplied."
    )
  }

  all_symbols <- unique(
    c(
      unlist(
        gene_list,
        use.names = FALSE
      ),
      background_symbols
    )
  )

  message(
    "Converting ",
    length(all_symbols),
    " unique gene symbols to Entrez IDs."
  )

  conversion_table <- clusterProfiler::bitr(
    all_symbols,
    fromType = from_type,
    toType = key_type,
    OrgDb = OrgDb
  ) %>%
    dplyr::distinct(
      .data[[from_type]],
      .data[[key_type]]
    )

  if (nrow(conversion_table) == 0) {
    stop(
      "No genes could be converted to ",
      key_type,
      "."
    )
  }

  background_entrez <- conversion_table %>%
    dplyr::filter(
      .data[[from_type]] %in%
        background_symbols
    ) %>%
    dplyr::pull(
      .data[[key_type]]
    ) %>%
    unique()

  if (length(background_entrez) == 0) {
    stop(
      "No background genes could be converted to ",
      key_type,
      "."
    )
  }

  mapped_entrez_gene_list <- lapply(
    gene_list,
    function(symbols_i) {

      conversion_table %>%
        dplyr::filter(
          .data[[from_type]] %in%
            symbols_i
        ) %>%
        dplyr::pull(
          .data[[key_type]]
        ) %>%
        unique()
    }
  )

  entrez_gene_list <- lapply(
    mapped_entrez_gene_list,
    intersect,
    y = background_entrez
  )

  conversion_summary <- tibble::tibble(
    Cluster = names(gene_list),

    input_symbols = vapply(
      gene_list,
      length,
      integer(1)
    ),

    mapped_entrez = vapply(
      mapped_entrez_gene_list,
      length,
      integer(1)
    ),

    eligible_entrez = vapply(
      entrez_gene_list,
      length,
      integer(1)
    ),

    dropped_outside_background =
      mapped_entrez - eligible_entrez
  )

  message(
    "Gene conversion summary:"
  )

  print(
    conversion_summary
  )

  empty_groups <- names(
    entrez_gene_list
  )[
    lengths(entrez_gene_list) == 0
  ]

  if (length(empty_groups) > 0) {
    stop(
      "No converted genes remain inside the background universe for: ",
      paste(
        empty_groups,
        collapse = ", "
      )
    )
  }

  message(
    "Running compareCluster GO ",
    ontology,
    " enrichment."
  )

  enrichment_object <- clusterProfiler::compareCluster(
    geneCluster = entrez_gene_list,
    fun = "enrichGO",
    OrgDb = OrgDb,
    keyType = key_type,
    ont = ontology,
    universe = background_entrez,
    pAdjustMethod = p_adjust_method,
    pvalueCutoff = pvalue_cutoff,
    qvalueCutoff = qvalue_cutoff,
    minGSSize = min_gene_set_size,
    maxGSSize = max_gene_set_size,
    readable = readable,
    pool = pool
  )

  result_table <- as.data.frame(
    enrichment_object
  )

  if (nrow(result_table) == 0) {

    warning(
      "No significantly enriched GO terms were found."
    )

    return(
      list(
        comparison_name = comparison_name,
        enrichment_object = enrichment_object,
        result_table = result_table,
        conversion_table = conversion_table,
        conversion_summary = conversion_summary,
        entrez_gene_list = entrez_gene_list,
        background_entrez = background_entrez
      )
    )
  }

  result_table <- result_table %>%
    dplyr::mutate(
      comparison = comparison_name,
      Cluster = as.character(Cluster),
      Description = as.character(Description),
      GeneRatio_numeric = vapply(
        GeneRatio,
        function(x) {

          ratio_parts <- strsplit(
            as.character(x),
            "/",
            fixed = TRUE
          )[[1]]

          if (length(ratio_parts) != 2) {
            return(
              NA_real_
            )
          }

          as.numeric(ratio_parts[1]) /
            as.numeric(ratio_parts[2])
        },
        numeric(1)
      ),
      BgRatio_numeric = vapply(
        BgRatio,
        function(x) {

          ratio_parts <- strsplit(
            as.character(x),
            "/",
            fixed = TRUE
          )[[1]]

          if (length(ratio_parts) != 2) {
            return(
              NA_real_
            )
          }

          as.numeric(ratio_parts[1]) /
            as.numeric(ratio_parts[2])
        },
        numeric(1)
      ),
      FoldEnrichment =
        GeneRatio_numeric /
        BgRatio_numeric,
      logFDR = -log10(
        pmax(
          p.adjust,
          1e-300
        )
      )
    ) %>%
    dplyr::arrange(
      Cluster,
      p.adjust,
      dplyr::desc(Count)
    )

  list(
    comparison_name = comparison_name,
    enrichment_object = enrichment_object,
    result_table = result_table,
    conversion_table = conversion_table,
    conversion_summary = conversion_summary,
    entrez_gene_list = entrez_gene_list,
    background_entrez = background_entrez
  )
}


#' Run mouse CellChat from normalized expression and cell metadata
#'
#' @param expr Non-negative, normalized gene-by-cell matrix with unique mouse
#'   gene symbols as row names and unique cell IDs as column names. Sparse
#'   matrices are supported. Use the unscaled RNA expression.
#' @param meta Data frame with cell-ID row names and a non-missing `CellType`
#'   column. Its rows can select a subset of expression columns.
#' @param folder Run output directory. Use a fresh directory for each run.
#' @param run_name Filename stem for the saved CellChat object.
#' @param min_cells Positive integer cutoff. Eligible groups must have strictly
#'   more cells than this value. Also passed to CellChat gene and network filters.
#' @param keep_celltypes Optional character vector of cell types to retain.
#'   Required sender types are included in this selection automatically.
#' @param required_senders Sender labels to check after cell-count filtering.
#'   Use `character(0)` to disable sender checks.
#' @param require_all_senders Whether all required senders must be eligible.
#'   If false, at least one must qualify when a sender list is supplied.
#' @param variable_both Whether both ligand and receptor must pass CellChat's
#'   overexpression screen.
#' @param type CellChat group-expression summary method, default `"triMean"`.
#' @param population_size Whether to weight by the abundance of cell groups.
#' @param n_boot Positive integer number of CellChat permutations.
#' @param seed RNG seed passed to CellChat communication probability estimation.
#' @param alpha Significance threshold in (0, 1) for pathway and network summaries.
#' @return A fitted CellChat object, also saved as `<run_name>_cellchat.rds`.
#'   Returns `NULL` and writes `skipped.txt` when there are too few eligible
#'   populations or the sender requirement fails.
#' @details Writes `group_sizes.csv` with the counts and inclusion status of
#'   populations after optional cell-type selection. Requires CellChat with
#'   support for the gene-screening `min.cells` and `variable.both` arguments.
#'   Communication scores are exploratory and should be interpreted with
#'   biological-replicate information.
#' @export
run_cellchat_matrix <- function(
    expr,
    meta,
    folder,
    run_name,

    # Cell filtering
    min_cells = 10L,
    keep_celltypes = NULL,

    # Required sender populations
    required_senders = c("sATM/cATM", "pATM"),
    require_all_senders = TRUE,

    # Ligand-receptor screening
    variable_both = FALSE,

    # Communication probability
    type = "triMean",
    population_size = FALSE,
    n_boot = 100L,
    seed = 1234L,

    # Significance
    alpha = 0.05
) {

    if (!requireNamespace("CellChat", quietly = TRUE)) {
        stop("Package 'CellChat' is required.")
    }
    if (!is.character(run_name) || length(run_name) != 1L ||
        is.na(run_name) || !grepl("^[A-Za-z0-9_-][A-Za-z0-9_.-]*$", run_name)) {
        stop("run_name must be a filename stem using letters, digits, _, - or .")
    }
    if (!is.character(folder) || length(folder) != 1L ||
        is.na(folder) || !nzchar(folder)) {
        stop("folder must be a non-empty path.")
    }
    if (!is.data.frame(meta) || !length(dim(expr)) || length(dim(expr)) != 2L) {
        stop("Provide a two-dimensional expression matrix and metadata data frame.")
    }
    if (!is.numeric(n_boot) || length(n_boot) != 1L || !is.finite(n_boot) ||
        n_boot < 1 || n_boot != floor(n_boot)) {
        stop("n_boot must be a positive integer.")
    }

    # Validate input
    if (is.null(rownames(expr)) || is.null(colnames(expr))) {
        stop(run_name, ": expr must have gene and cell names.")
    }

    if (is.null(rownames(meta))) {
        stop(run_name, ": meta must have cell IDs as rownames.")
    }

    if (anyDuplicated(rownames(meta))) {
        stop(run_name, ": duplicated cell IDs in metadata.")
    }

    if (anyDuplicated(colnames(expr))) {
        stop(run_name, ": duplicated cell IDs in expression matrix.")
    }

    if (anyDuplicated(rownames(expr))) {
        stop(run_name, ": duplicated gene names in expression matrix.")
    }

    if (!"CellType" %in% colnames(meta)) {
        stop(run_name, ": CellType missing from metadata.")
    }

    if (!all(rownames(meta) %in% colnames(expr))) {
        stop(run_name, ": some metadata cells are absent from expr.")
    }

    if (anyNA(meta$CellType) || any(!nzchar(trimws(as.character(meta$CellType))))) {
        stop(run_name, ": missing CellType annotations.")
    }

    if (!is.numeric(alpha) || length(alpha) != 1L ||
        !is.finite(alpha) ||
        alpha <= 0 || alpha >= 1) {
        stop("alpha must be between 0 and 1.")
    }

    if (!is.numeric(min_cells) || length(min_cells) != 1L ||
        !is.finite(min_cells) ||
        min_cells < 1 || min_cells != floor(min_cells)) {
        stop("min_cells must be a positive integer.")
    }

    meta$CellType <- as.character(meta$CellType)

    # Optional cell-type selection
    # Useful for focused analyses:
    # sender populations + selected receiver populations

    if (!is.null(keep_celltypes)) {

        keep_celltypes <- unique(
            c(required_senders, keep_celltypes)
        )

        meta <- meta[
            meta$CellType %in% keep_celltypes,
            ,
            drop = FALSE
        ]
    }

    # Cell number QC
    counts <- table(meta$CellType)

    group_sizes <- data.frame(
        CellType = names(counts),
        n_cells = as.integer(counts),
        included = as.integer(counts) > min_cells
    )

    # Keep reports and models from different runs in separate directories.
    if (!dir.exists(folder) && !dir.create(folder, recursive = TRUE)) {
        stop("Could not create run folder: ", folder)
    }
    output_files <- file.path(
        folder, c("group_sizes.csv", "skipped.txt", paste0(run_name, "_cellchat.rds"))
    )
    if (any(file.exists(output_files))) {
        stop("Run outputs already exist. Use a fresh run folder.")
    }

    utils::write.csv(
        group_sizes,
        file.path(folder, "group_sizes.csv"),
        row.names = FALSE
    )

    # CellChat filterCommunication removes groups with
    # n_cells <= min.cells.
    # Therefore, use strictly greater than min_cells here.

    eligible <- group_sizes$CellType[
        group_sizes$included
    ]

    # Check required sender populations
    sender_present <- intersect(
        required_senders,
        eligible
    )

    valid_senders <- if (length(required_senders) == 0L) {

        TRUE

    } else if (require_all_senders) {

        all(required_senders %in% eligible)

    } else {

        length(sender_present) > 0L
    }

    if (!valid_senders || length(eligible) < 2L) {

        reason <- paste0(
            "Insufficient eligible populations. ",
            "Required senders: ",
            paste(required_senders, collapse = ", "),
            "; present: ",
            paste(sender_present, collapse = ", "),
            "; eligible groups: ",
            length(eligible),
            "; min_cells = ",
            min_cells
        )

        writeLines(
            reason,
            file.path(folder, "skipped.txt")
        )

        message(run_name, ": ", reason)

        return(NULL)
    }

    # Subset metadata and expression
    meta <- meta[
        meta$CellType %in% eligible,
        ,
        drop = FALSE
    ]

    meta$CellType <- droplevels(
        factor(meta$CellType)
    )

    data_input <- expr[
        ,
        rownames(meta),
        drop = FALSE
    ]

    stopifnot(
        identical(
            colnames(data_input),
            rownames(meta)
        )
    )

    # Check expression values
    if (inherits(data_input, "sparseMatrix") && "x" %in% methods::slotNames(data_input)) {
        values <- data_input@x
    } else {
        values <- as.numeric(data_input)
    }

    if (any(!is.finite(values))) {
        stop(run_name, ": non-finite expression values.")
    }

    if (any(values < 0)) {
        stop(
            run_name,
            ": negative expression detected. ",
            "Use non-regressed normalized expression."
        )
    }

    # Create CellChat object
    cc <- CellChat::createCellChat(
        object = data_input,
        meta = meta,
        group.by = "CellType"
    )

    # Mouse database
    cc@DB <- CellChat::CellChatDB.mouse

    # Subset signaling genes
    cc <- CellChat::subsetData(cc)

    if (nrow(cc@data.signaling) == 0L) {

        stop(
            run_name,
            ": no signaling genes matched CellChatDB.mouse."
        )
    }

    # Identify overexpressed signaling genes
    cc <- CellChat::identifyOverExpressedGenes(
        cc,
        min.cells = min_cells
    )

    # Identify overexpressed ligand-receptor pairs
    cc <- CellChat::identifyOverExpressedInteractions(
        cc,
        variable.both = variable_both
    )

    if (is.null(cc@LR$LRsig) ||
        nrow(cc@LR$LRsig) == 0L) {

        stop(
            run_name,
            ": no ligand-receptor pairs identified."
        )
    }

    # Compute communication probability
    cc <- CellChat::computeCommunProb(
        cc,
        type = type,
        raw.use = TRUE,
        population.size = population_size,
        nboot = n_boot,
        seed.use = seed
    )

    # Filter communication
    cc <- CellChat::filterCommunication(
        cc,
        min.cells = min_cells
    )

    # Pathway-level communication
    cc <- CellChat::computeCommunProbPathway(
        cc,
        thresh = alpha
    )

    # Aggregate communication network
    cc <- CellChat::aggregateNet(
        cc,
        thresh = alpha
    )

    # Save CellChat object
    saveRDS(
        cc,
        file.path(
            folder,
            paste0(run_name, "_cellchat.rds")
        )
    )

    message(
        run_name,
        ": completed successfully. ",
        length(levels(cc@idents)),
        " cell populations."
    )

    return(cc)
}


#' Run a condition-specific CellChat analysis from a Seurat object
#'
#' @param seurat_object A Seurat object containing an RNA assay.
#' @param condition Character scalar selecting cells from `condition_col`.
#' @param condition_col Character scalar naming condition metadata.
#' @param group_col Character scalar naming cell-type/group metadata.
#' @param database NULL or a CellChat ligand-receptor database; NULL uses the
#'   mouse database.
#' @param min_cells Positive integer minimum cells per retained group and
#'   communication filter.
#' @param population_size Logical scalar passed to `computeCommunProb()`.
#' @return A fitted CellChat object with pathway probabilities and aggregated
#'   interaction networks. The input Seurat object is not modified.
#' @details CellChat probabilities are exploratory cell-level communication
#'   scores. Biological replication and condition-level inference require
#'   appropriately replicated sample-aware comparisons.
#' @export
run_cellchat <- function(
    seurat_object,
    condition,
    condition_col = "sample",
    group_col = "cell_type_subtype",
    database = NULL,
    min_cells = 10,
    population_size = TRUE
) {
    if (!is.character(condition) || length(condition) != 1L || is.na(condition)) {
        stop("condition must be a non-missing character scalar.")
    }
    if (!all(c(condition_col, group_col) %in% colnames(seurat_object@meta.data))) {
        stop("condition_col and group_col must exist in Seurat metadata.")
    }
    if (length(min_cells) != 1L || !is.numeric(min_cells) || !is.finite(min_cells) ||
        min_cells < 1 || min_cells != as.integer(min_cells)) {
        stop("min_cells must be a positive integer.")
    }
    if (!is.logical(population_size) || length(population_size) != 1L || is.na(population_size)) {
        stop("population_size must be a non-missing logical scalar.")
    }
    if (is.null(database)) database <- CellChat::CellChatDB.mouse
    message("Running CellChat for: ", condition)
    condition_values <- as.character(seurat_object@meta.data[[condition_col]])
    cells_use <- colnames(seurat_object)[
        !is.na(condition_values) & condition_values == condition
    ]
    if (length(cells_use) == 0L) stop("No cells found for condition: ", condition)
    seu <- subset(seurat_object, cells = cells_use)
    annotated <- rownames(seu@meta.data)[!is.na(seu@meta.data[[group_col]])]
    if (length(annotated) == 0L) stop("No selected cells have group annotations.")
    seu <- subset(seu, cells = annotated)
    seu@meta.data[[group_col]] <- droplevels(factor(seu@meta.data[[group_col]]))
    message("Initial cell numbers:")
    print(table(seu@meta.data[[group_col]]))
    group_counts <- table(seu@meta.data[[group_col]])
    valid_groups <- names(group_counts[group_counts >= min_cells])
    removed_groups <- names(group_counts[group_counts < min_cells])
    if (length(valid_groups) == 0L) stop("No groups meet min_cells.")
    if (length(removed_groups)) {
        message("Removing groups with fewer than ", min_cells, " cells: ",
                paste(removed_groups, collapse = ", "))
    }
    cells_keep <- rownames(seu@meta.data)[
        as.character(seu@meta.data[[group_col]]) %in% valid_groups
    ]
    seu <- subset(seu, cells = cells_keep)
    seu@meta.data[[group_col]] <- droplevels(factor(seu@meta.data[[group_col]]))
    message("Final cell numbers:")
    print(table(seu@meta.data[[group_col]]))

    SeuratObject::DefaultAssay(seu) <- "RNA"
    if (inherits(seu[["RNA"]], "Assay5")) {
        message("Assay5 detected; joining RNA layers.")
        seu <- SeuratObject::JoinLayers(seu, assay = "RNA")
    }
    if (!"data" %in% SeuratObject::Layers(seu[["RNA"]])) {
        message("Normalized RNA data layer absent; running NormalizeData().")
        seu <- Seurat::NormalizeData(
            seu, assay = "RNA", normalization.method = "LogNormalize",
            scale.factor = 10000, verbose = FALSE
        )
    }
    data_input <- SeuratObject::LayerData(seu, assay = "RNA", layer = "data")
    meta_input <- seu@meta.data[, group_col, drop = FALSE]
    colnames(meta_input) <- "cell_type"
    meta_input <- meta_input[colnames(data_input), , drop = FALSE]
    if (!identical(rownames(meta_input), colnames(data_input))) {
        stop("CellChat metadata and expression columns are not aligned.")
    }
    message("Expression matrix: ", nrow(data_input), " genes × ", ncol(data_input), " cells")
    cellchat <- CellChat::createCellChat(data_input, meta = meta_input, group.by = "cell_type")
    cellchat@DB <- database
    cellchat <- CellChat::subsetData(cellchat)
    cellchat <- CellChat::identifyOverExpressedGenes(cellchat)
    cellchat <- CellChat::identifyOverExpressedInteractions(cellchat)
    cellchat <- CellChat::computeCommunProb(
        cellchat, type = "triMean", trim = 0.1, raw.use = TRUE,
        population.size = population_size
    )
    cellchat <- CellChat::filterCommunication(cellchat, min.cells = min_cells)
    cellchat <- CellChat::computeCommunProbPathway(cellchat)
    CellChat::aggregateNet(cellchat)
}


#' Summarize expression within a selected cell population
#'
#' @param counts_mat Gene-by-cell raw-count matrix with row and column names.
#' @param data_mat Gene-by-cell normalized-expression matrix aligned exactly to
#'   `counts_mat`.
#' @param cells Character vector of cell names to summarize.
#' @param population_name Character scalar recorded in the output.
#' @return A data frame containing gene, population, detected-cell fraction,
#'   mean normalized expression, and cell count.
#' @export
calculate_expression_summary <- function(
    counts_mat,
    data_mat,
    cells,
    population_name
) {
    if (length(cells) == 0L) stop("No cells provided for: ", population_name)
    if (is.null(rownames(counts_mat)) || is.null(colnames(counts_mat)) ||
        !identical(rownames(counts_mat), rownames(data_mat)) ||
        !identical(colnames(counts_mat), colnames(data_mat))) {
        stop("counts_mat and data_mat must have identical gene and cell names.")
    }
    missing_cells <- setdiff(cells, colnames(counts_mat))
    if (length(missing_cells)) stop("Unknown cells: ", paste(missing_cells, collapse = ", "))
    counts_subset <- counts_mat[, cells, drop = FALSE]
    data_subset <- data_mat[, cells, drop = FALSE]
    data.frame(
        gene = rownames(counts_subset), population = population_name,
        pct_expr = as.numeric(Matrix::rowMeans(counts_subset > 0)),
        mean_expr = as.numeric(Matrix::rowMeans(data_subset)),
        n_cells = length(cells), stringsAsFactors = FALSE
    )
}


#' Draw a ligand-receptor chord diagram
#'
#' @param lr_table Data frame with ligand, receptor, and numeric `lr_potential`.
#' @param title Character scalar plot title.
#' @param ligand_color,receptor_color Valid R colours for ligand and receptor sectors.
#' @param common_max NULL or positive shared maximum used for comparable link alpha.
#' @param label_cex Positive sector-label size.
#' @return Invisibly returns chord input, node colours, and link colours; returns
#'   NULL after drawing an empty-state panel when no links are supplied.
#' @export
plot_lr_chord <- function(
    lr_table, title, ligand_color, receptor_color = "#D9BE9B",
    common_max = NULL, label_cex = 0.75
) {
    required <- c("ligand", "receptor", "lr_potential")
    if (!all(required %in% colnames(lr_table))) stop("lr_table is missing required columns.")
    lr_table$lr_potential <- suppressWarnings(as.numeric(lr_table$lr_potential))
    lr_table <- lr_table[
        !is.na(lr_table$ligand) & nzchar(trimws(as.character(lr_table$ligand))) &
        !is.na(lr_table$receptor) & nzchar(trimws(as.character(lr_table$receptor))) &
        is.finite(lr_table$lr_potential) & lr_table$lr_potential > 0,
        , drop = FALSE
    ]
    if (nrow(lr_table) == 0L) {
        graphics::plot.new(); graphics::title(main = title)
        graphics::text(0.5, 0.5, "No positive finite LR pairs passed the filters")
        return(invisible(NULL))
    }
    if (is.null(common_max)) common_max <- max(lr_table$lr_potential, na.rm = TRUE)
    if (!is.finite(common_max) || common_max <= 0) stop("common_max must be positive and finite.")
    chord_data <- data.frame(
        from = paste0("Ligand: ", lr_table$ligand),
        to = paste0("Receptor: ", lr_table$receptor),
        value = lr_table$lr_potential, stringsAsFactors = FALSE
    )
    ligand_nodes <- unique(chord_data$from); receptor_nodes <- unique(chord_data$to)
    node_order <- c(ligand_nodes, receptor_nodes)
    grid_colours <- c(
        stats::setNames(rep(ligand_color, length(ligand_nodes)), ligand_nodes),
        stats::setNames(rep(receptor_color, length(receptor_nodes)), receptor_nodes)
    )
    edge_alpha <- 0.25 + 0.60 * pmin(lr_table$lr_potential / common_max, 1)
    link_colours <- vapply(edge_alpha, function(a) {
        grDevices::adjustcolor(ligand_color, alpha.f = a)
    }, character(1))
    circlize::circos.clear()
    on.exit(circlize::circos.clear(), add = TRUE)
    circlize::circos.par(
        start.degree = 90,
        gap.after = c(rep(2, max(length(ligand_nodes) - 1, 0)), 8,
                      rep(2, max(length(receptor_nodes) - 1, 0)), 8),
        track.margin = c(0.005, 0.005), points.overflow.warning = FALSE
    )
    circlize::chordDiagram(
        x = chord_data, order = node_order, grid.col = grid_colours,
        col = link_colours, transparency = 0, annotationTrack = "grid",
        preAllocateTracks = list(track.height = 0.14), directional = 1,
        direction.type = c("arrows", "diffHeight"), diffHeight = -0.03,
        link.arr.type = "big.arrow", link.sort = TRUE, link.largest.ontop = TRUE,
        reduce = -1
    )
    circlize::circos.trackPlotRegion(
        track.index = 1, bg.border = NA,
        panel.fun = function(x, y) {
            sector_name <- circlize::get.cell.meta.data("sector.index")
            xlim <- circlize::get.cell.meta.data("xlim")
            ylim <- circlize::get.cell.meta.data("ylim")
            label <- sub("^(Ligand|Receptor): ", "", sector_name)
            circlize::circos.text(
                mean(xlim), ylim[1] + 0.1, label, facing = "clockwise",
                niceFacing = TRUE, adj = c(0, 0.5), cex = label_cex
            )
        }
    )
    graphics::title(main = title, line = -1)
    invisible(list(
        chord_data = chord_data, node_colours = grid_colours,
        link_colours = link_colours, common_max = common_max
    ))
}


#' Plot a GO-enrichment heatmap for NicheNet gene groups
#'
#' @param gobp_result GO result data frame with Cluster, Description, p.adjust,
#'   and preferably Count.
#' @param column_order Character vector of displayed group columns.
#' @param selection_column Optional column whose non-missing rows define terms.
#' @param number_terms_per_group Positive integer fallback term count per group.
#' @param heatmap_name,legend_title Character heatmap and legend titles.
#' @param row_font_size,column_font_size Positive label font sizes.
#' @param cluster_rows,cluster_columns Logical clustering controls.
#' @param draw_heatmap Logical scalar; whether to draw immediately.
#' @return Invisibly returns the ComplexHeatmap object, plotted matrix,
#'   selected long table, and colour limit. A matrix value of zero denotes a
#'   group-term combination absent from the supplied significant results.
#' @export
plot_nichenet_gobp_heatmap <- function(
    gobp_result,
    column_order = c("MHCIIhi", "MHCIIlo"),
    selection_column = "Plot.or.not",
    number_terms_per_group = 12,
    heatmap_name = "GO_FDR",
    legend_title = "-log10(FDR)",
    row_font_size = 11,
    column_font_size = 11,
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    draw_heatmap = TRUE
) {
    `%>%` <- dplyr::`%>%`
    required <- c("Cluster", "Description", "p.adjust")
    missing <- setdiff(required, colnames(gobp_result))
    if (length(missing)) stop("gobp_result is missing: ", paste(missing, collapse = ", "))
    if (nrow(gobp_result) == 0L) stop("gobp_result contains no enriched GO terms.")
    plotting_table <- gobp_result %>% dplyr::filter(
        !is.na(Cluster), !is.na(Description), !is.na(p.adjust), is.finite(p.adjust)
    )
    if (selection_column %in% colnames(plotting_table) &&
        any(!is.na(plotting_table[[selection_column]]))) {
        plotting_table <- plotting_table %>%
            dplyr::filter(!is.na(.data[[selection_column]]))
    } else {
        if (!"Count" %in% colnames(plotting_table)) plotting_table$Count <- 0
        selected <- plotting_table %>% dplyr::group_by(Cluster) %>%
            dplyr::arrange(p.adjust, dplyr::desc(Count), .by_group = TRUE) %>%
            dplyr::slice_head(n = number_terms_per_group) %>%
            dplyr::ungroup() %>% dplyr::pull(Description) %>% unique()
        plotting_table <- plotting_table %>% dplyr::filter(Description %in% selected)
    }
    if (nrow(plotting_table) == 0L) stop("No GO terms remain after selection.")
    plotting_table <- plotting_table %>%
        dplyr::mutate(logFDR = -log10(pmax(p.adjust, 1e-300)))
    heatmap_matrix <- plotting_table %>%
        dplyr::select(Cluster, Description, logFDR) %>%
        tidyr::pivot_wider(
            names_from = Cluster, values_from = logFDR,
            values_fill = 0, values_fn = max
        ) %>% tibble::column_to_rownames("Description") %>% as.matrix()
    missing_groups <- setdiff(column_order, colnames(heatmap_matrix))
    if (length(missing_groups)) {
        heatmap_matrix <- cbind(heatmap_matrix, matrix(
            0, nrow(heatmap_matrix), length(missing_groups),
            dimnames = list(rownames(heatmap_matrix), missing_groups)
        ))
    }
    heatmap_matrix <- heatmap_matrix[, column_order, drop = FALSE]
    group_max <- max.col(heatmap_matrix, ties.method = "first")
    score_max <- apply(heatmap_matrix, 1, max)
    heatmap_matrix <- heatmap_matrix[
        order(group_max, -score_max, rownames(heatmap_matrix)), , drop = FALSE
    ]
    colour_limit <- max(as.numeric(stats::quantile(
        heatmap_matrix, 0.98, na.rm = TRUE
    )), 1)
    heatmap <- ComplexHeatmap::Heatmap(
        heatmap_matrix, name = heatmap_name,
        heatmap_legend_param = list(title = legend_title),
        col = circlize::colorRamp2(
            seq(0, colour_limit, length.out = 8),
            c("#F7FCFD", "#E0ECF4", "#BFD3E6", "#9EBCDA",
              "#8C96C6", "#8C6BB1", "#88419D", "#810F7C")
        ),
        cluster_rows = cluster_rows, cluster_columns = cluster_columns,
        show_row_names = TRUE, show_column_names = TRUE,
        row_names_gp = grid::gpar(fontsize = row_font_size),
        column_names_gp = grid::gpar(fontsize = column_font_size),
        row_names_max_width = ComplexHeatmap::max_text_width(rownames(heatmap_matrix)),
        border = FALSE
    )
    if (isTRUE(draw_heatmap)) {
        ComplexHeatmap::draw(heatmap, heatmap_legend_side = "right")
    }
    invisible(list(
        heatmap = heatmap, matrix = heatmap_matrix,
        plotting_table = plotting_table, colour_limit = colour_limit
    ))
}


#' Save a NicheNet GO heatmap to a graphics file
#'
#' @param heatmap_result List returned by [plot_nichenet_gobp_heatmap()].
#' @param filename Output path ending in PDF, PNG, TIF, or TIFF.
#' @param width,height Positive device dimensions in inches.
#' @param dpi Positive raster resolution for PNG/TIFF.
#' @param heatmap_legend_side ComplexHeatmap legend position.
#' @param background Device background colour.
#' @return Invisibly returns the normalized output path after drawing and
#'   closing the graphics device.
#' @export
save_nichenet_gobp_heatmap <- function(
    heatmap_result,
    filename,
    width = 8,
    height = 9,
    dpi = 300,
    heatmap_legend_side = "right",
    background = "white"
) {
    if (is.null(heatmap_result$heatmap)) {
        stop("heatmap_result must contain a $heatmap element.")
    }
    dimensions <- c(width, height, dpi)
    if (any(!is.finite(dimensions)) || any(dimensions <= 0)) {
        stop("width, height, and dpi must be positive finite values.")
    }
    output_directory <- dirname(filename)
    if (output_directory != "." && !dir.exists(output_directory)) {
        dir.create(output_directory, recursive = TRUE, showWarnings = FALSE)
    }
    extension <- tolower(tools::file_ext(filename))
    if (extension == "pdf") {
        grDevices::pdf(filename, width = width, height = height,
                       useDingbats = FALSE, bg = background)
    } else if (extension == "png") {
        grDevices::png(
            filename, width = width, height = height, units = "in", res = dpi,
            bg = background,
            type = if (capabilities("cairo")) "cairo" else getOption("bitmapType", "Xlib")
        )
    } else if (extension %in% c("tif", "tiff")) {
        grDevices::tiff(
            filename, width = width, height = height, units = "in", res = dpi,
            compression = "lzw", bg = background
        )
    } else stop("Supported extensions are PDF, PNG, TIF and TIFF.")
    on.exit(grDevices::dev.off(), add = TRUE)
    grid::grid.newpage()
    ComplexHeatmap::draw(
        heatmap_result$heatmap, heatmap_legend_side = heatmap_legend_side
    )
    invisible(normalizePath(filename, mustWork = FALSE))
}


# =============================================================================
# Gene profiles, enrichment and condition-response analysis for bulk RNA-seq
# =============================================================================

#' Collect annotated edgeR comparisons with an explicit comparison manifest
#' @param de_list Named list of single-coefficient edgeR pairwise results.
#' @param stratum_col Metadata column identifying the analysed cell type;
#'   NULL uses a single stratum called All.
#' @param gene_col Annotation column containing symbols.
#' @param analysis_col Name of the analysis-identifier column retained from
#'   each result table when available.
#' @param condition_col,reference_col Names used for the comparison and
#'   reference-group fields in the collected output.
#' @param gene_id_col Name used for the original stable gene-row identifier.
#' @return table, comparison_info and QC. Duplicate symbols are resolved using
#'   highest logCPM, independently of significance, separately in each contrast.
#' @export
prepare_bulk_gene_de <- function(
    de_list, stratum_col = "ATM_subtype", gene_col = "gene_name",
    analysis_col = "Analysis", condition_col = "ComparisonGroup",
    reference_col = "Reference", gene_id_col = "GeneRowName"
) {
    # collect_edgeR_pairwise() retains contrast labels and gene identifiers,
    # so saved unfiltered long tables do not require the original fitted objects.
    # Sorting in that table is the first component of each analysis name.
    if (is.data.frame(de_list)) {
        long <- as.data.frame(de_list)
        required <- c(analysis_col, condition_col, reference_col, gene_id_col,
                      gene_col, "logFC", "logCPM", "F", "PValue", "FDR", stratum_col)
        if (!all(required %in% names(long))) {
            stop("Long DE table is missing: ",
                 paste(setdiff(required, names(long)), collapse = ", "),
                 ". collect_edgeR_pairwise() stores population labels in Sorting.")
        }
        if (!nrow(long)) stop("Long DE table is empty.")
        label_cols <- c(analysis_col, condition_col, reference_col, gene_id_col, stratum_col)
        for (column in label_cols) {
            labels <- as.character(long[[column]])
            if (anyNA(labels) || any(!nzchar(trimws(labels)))) {
                stop("Missing or empty long-table identifiers in ", column)
            }
        }
        analyses <- unique(as.character(long[[analysis_col]]))
        de_list <- stats::setNames(vector("list", length(analyses)), analyses)
        for (nm in analyses) {
            x <- long[as.character(long[[analysis_col]]) == nm, , drop = FALSE]
            single <- function(column) {
                value <- unique(as.character(x[[column]]))
                if (length(value) != 1L) stop("Inconsistent ", column, " within ", nm)
                value
            }
            group1 <- single(reference_col)
            group2 <- single(condition_col)
            if (group1 == group2) stop("Reference equals comparison group in ", nm)
            gene_ids <- as.character(x[[gene_id_col]])
            if (anyDuplicated(gene_ids)) stop("Repeated gene IDs within ", nm)
            rownames(x) <- gene_ids
            metadata <- if (is.null(stratum_col)) NULL else
                stats::setNames(data.frame(single(stratum_col), stringsAsFactors = FALSE), stratum_col)
            # This temporary metadata contains contrast labels only, not samples.
            de_list[[nm]] <- list(results = x, metadata = metadata,
                                  group1 = group1, group2 = group2)
        }
    }
    if (!is.list(de_list) || !length(de_list) || is.null(names(de_list)) ||
        anyNA(names(de_list)) || any(names(de_list) == "") || anyDuplicated(names(de_list))) {
        stop("de_list must be a nonempty, uniquely named list.")
    }
    tables <- infos <- qcs <- vector("list", length(de_list))
    for (i in seq_along(de_list)) {
        nm <- names(de_list)[i]
        obj <- de_list[[i]]
        x <- as.data.frame(obj$results)
        needed <- c(gene_col, "logFC", "logCPM", "F", "PValue", "FDR")
        if (!all(needed %in% names(x))) stop("Missing edgeR columns in ", nm)
        if (!is.null(obj$test$df.test) && any(obj$test$df.test != 1)) {
            stop("Directional enrichment requires one-coefficient contrasts: ", nm)
        }
        if (!all(vapply(x[c("logFC", "logCPM", "F", "PValue", "FDR")], is.numeric, logical(1)))) {
            stop("edgeR statistics must be numeric: ", nm)
        }
        if (any(!is.finite(x$F)) || any(x$F < 0) ||
            any(!is.finite(x$logFC)) || any(!is.finite(x$logCPM))) stop("Invalid statistics in ", nm)
        for (p in c("PValue", "FDR")) {
            if (any(!is.na(x[[p]]) & (!is.finite(x[[p]]) | x[[p]] < 0 | x[[p]] > 1))) {
                stop("Invalid probabilities in ", nm)
            }
        }
        if (length(obj$group1) != 1L || length(obj$group2) != 1L ||
            anyNA(c(obj$group1, obj$group2))) stop("Missing group labels in ", nm)
        if (is.null(stratum_col)) {
            stratum <- "All"
        } else {
            if (is.null(obj$metadata) || !stratum_col %in% names(obj$metadata)) {
                stop("Missing stratum metadata in ", nm)
            }
            stratum <- unique(as.character(obj$metadata[[stratum_col]]))
            if (length(stratum) != 1L || anyNA(stratum) || stratum == "") {
                stop("Each comparison must belong to exactly one stratum: ", nm)
            }
        }
        n_tested <- nrow(x)
        x$GeneID <- rownames(x)
        x$Gene <- trimws(as.character(x[[gene_col]]))
        x <- x[!is.na(x$Gene) & x$Gene != "", , drop = FALSE]
        n_annotated <- nrow(x)
        x <- x[order(-x$logCPM, x$GeneID), , drop = FALSE]
        x <- x[!duplicated(x$Gene), , drop = FALSE]
        if (!nrow(x)) stop("No annotated genes in ", nm)
        x$ResultName <- nm
        x$Subtype <- stratum
        x$Condition <- as.character(obj$group2)
        x$Reference <- as.character(obj$group1)
        x$Comparison <- paste0(obj$group2, "_vs_", obj$group1)
        rownames(x) <- NULL
        tables[[i]] <- x
        infos[[i]] <- data.frame(ResultName = nm, Subtype = stratum,
                                Condition = as.character(obj$group2),
                                Reference = as.character(obj$group1),
                                Comparison = paste0(obj$group2, "_vs_", obj$group1))
        qcs[[i]] <- data.frame(ResultName = nm, Tested_rows = n_tested,
                               Annotated_rows = n_annotated, Unique_symbols = nrow(x),
                               Duplicate_symbols_removed = n_annotated - nrow(x))
    }
    result <- list(table = do.call(rbind, tables), comparison_info = do.call(rbind, infos),
                   qc = do.call(rbind, qcs), settings = list(gene_col = gene_col, stratum_col = stratum_col))
    result$table$FDR_global <- stats::p.adjust(result$table$PValue, "BH")
    class(result) <- c("bulk_gene_de", "list")
    result
}


#' Gene-expression heatmap for the union of significant edgeR genes
#' Uses all prepared logCPM rows, avoiding selection of expression rows by DE
#' significance. Duplicate symbols use highest mean expression across samples.
#' Requires plot_bulk_tf_heatmap from the shared helper, used internally as a
#' general feature-matrix renderer. The displayed values are gene logCPM z-scores.
#'
#' @param bulk A prepared expression object returned by
#'   [prepare_bulk_expression()].
#' @param gene_de A collected differential-expression object returned by
#'   [prepare_bulk_gene_de()].
#' @param gene_col Gene-symbol column in `bulk$genes`.
#' @param subtype_col,condition_col Metadata columns defining the row strata
#'   and experimental conditions used in the display.
#' @param subtype_order,condition_order Explicit biological display orders.
#' @param subtype_colors,condition_colors Named colour vectors covering the
#'   requested subtype and condition levels.
#' @param fdr_col,fdr_cutoff Differential-expression significance column and
#'   threshold used to form the union of displayed genes.
#' @param column_mode Either `"mean"` for grouped means or `"samples"` for
#'   individual biological samples.
#' @param top_n `NULL` to retain the complete significant union or a positive
#'   integer limiting genes by their best FDR across comparisons.
#' @param ... Additional arguments forwarded to [plot_bulk_tf_heatmap()].
#'
#' @return A heatmap result list containing the plot, raw and z-score matrices,
#'   annotations, selected/plotted/dropped genes, clustering information,
#'   sample counts, settings, and the resolved `gene_map`.
#' @export
plot_bulk_gene_expression_heatmap <- function(
    bulk, gene_de, gene_col = "gene_name",
    subtype_col = "ATM_subtype", condition_col = "Condition",
    subtype_order = c("pATM", "cATM", "sATM"),
    condition_order = c("ND", "2W", "1M", "2M"),
    subtype_colors, condition_colors, fdr_col = "FDR", fdr_cutoff = 0.05,
    column_mode = "mean", top_n = NULL, ...
) {
    if (!all(c("logCPM", "genes", "metadata") %in% names(bulk)) ||
        !is.list(gene_de) || !"table" %in% names(gene_de)) stop("Invalid prepared inputs.")
    mat <- as.matrix(bulk$logCPM)
    anno <- as.data.frame(bulk$genes)
    if (!is.numeric(mat) || any(!is.finite(mat)) || is.null(rownames(mat)) ||
        anyDuplicated(rownames(mat)) || !setequal(rownames(mat), rownames(anno)) ||
        anyDuplicated(rownames(anno)) || !gene_col %in% names(anno)) stop("Invalid gene expression/annotation.")
    anno <- anno[rownames(mat), , drop = FALSE]
    symbols <- trimws(as.character(anno[[gene_col]]))
    valid <- !is.na(symbols) & symbols != ""
    map <- data.frame(GeneID = rownames(mat)[valid], Gene = symbols[valid],
                       MeanLogCPM = rowMeans(mat)[valid])
    map <- map[order(-map$MeanLogCPM, map$GeneID), , drop = FALSE]
    map <- map[!duplicated(map$Gene), , drop = FALSE]
    mat <- mat[map$GeneID, , drop = FALSE]
    rownames(mat) <- map$Gene
    de <- gene_de$table
    if (!fdr_col %in% names(de)) stop("Missing requested FDR column.")
    if (!is.null(top_n)) {
        if (!is.numeric(top_n) || length(top_n) != 1L || !is.finite(top_n) ||
            top_n < 1 || top_n != floor(top_n)) stop("Invalid top_n.")
        eligible <- de[!is.na(de[[fdr_col]]) & de[[fdr_col]] < fdr_cutoff &
                         de$Subtype %in% subtype_order, , drop = FALSE]
        ids <- unique(eligible$Gene)
        best <- vapply(ids, function(id) min(eligible[[fdr_col]][eligible$Gene == id]), numeric(1))
        ids <- head(ids[order(best, ids)], top_n)
        de <- de[de$Gene %in% ids, , drop = FALSE]
    }
    de$TF <- de$Gene
    result <- plot_bulk_tf_heatmap(
        tf = list(activity_matrix = mat, metadata = bulk$metadata),
        de_results = de, subtype_col = subtype_col, condition_col = condition_col,
        de_subtype_col = "Subtype", subtype_order = subtype_order,
        condition_order = condition_order, subtype_colors = subtype_colors,
        condition_colors = condition_colors, fdr_col = fdr_col,
        fdr_cutoff = fdr_cutoff, column_mode = column_mode,
        feature_label = "gene expression", ...
    )
    names(result)[names(result) == "significant_tfs"] <- "significant_genes"
    names(result)[names(result) == "plotted_tfs"] <- "plotted_genes"
    names(result)[names(result) == "dropped_tfs"] <- "dropped_genes"
    result$gene_map <- map
    result
}


#' GSEA and optional up/down ORA for every edgeR contrast
#' @param gene_de Output of prepare_bulk_gene_de.
#' @param OrgDb AnnotationDbi organism database; required for GO.
#' @param TERM2GENE Optional two-column custom term-to-SYMBOL mapping. When
#'   supplied, use generic GSEA/enricher; otherwise use gseGO/enrichGO.
#' @param TERM2NAME Optional two-column custom term names.
#' @param ont Gene Ontology namespace passed to `clusterProfiler` when `OrgDb`
#'   is used.
#' @param ranking Ranking statistic: signed square-root F statistic or log-fold
#'   change multiplied by negative log10 p-value.
#' @param minGSSize,maxGSSize Minimum and maximum gene-set sizes tested.
#' @param exponent Weighting exponent used by the GSEA algorithm.
#' @param run_ora Also run separate up/down ORA with each contrast's eligible
#'   measured genes as its own universe. Empty DEG sets are logged, not errors.
#' @param gene_fdr_cutoff,gene_logfc_cutoff FDR and absolute log-fold-change
#'   thresholds used to define up- and downregulated ORA gene lists.
#' @param seed Integer random seed used for reproducible GSEA execution.
#' @param verbose Logical scalar. Whether to report progress for each contrast.
#' @return All tested enrichment results, objects, rankings, universes and QC.
#'   pvalueCutoff=1 retains nonsignificant tests for cross-comparison heatmaps.
#' @export
run_bulk_gene_enrichment <- function(
    gene_de, OrgDb = NULL, ont = "BP", TERM2GENE = NULL, TERM2NAME = NULL,
    ranking = c("signed_sqrt_F", "logFC_logP"),
    minGSSize = 15L, maxGSSize = 500L, exponent = 1,
    run_ora = TRUE, gene_fdr_cutoff = 0.05, gene_logfc_cutoff = 0,
    seed = 123L, verbose = TRUE
) {
    if (!requireNamespace("clusterProfiler", quietly = TRUE)) stop("clusterProfiler is required.")
    if (!requireNamespace("AnnotationDbi", quietly = TRUE)) stop("AnnotationDbi is required.")
    ranking <- match.arg(ranking)
    if (!is.list(gene_de) || !all(c("table", "comparison_info") %in% names(gene_de))) stop("Invalid gene_de.")
    if (!ont %in% c("BP", "MF", "CC", "ALL")) stop("Invalid GO ontology.")
    if (!is.numeric(minGSSize) || length(minGSSize) != 1L || !is.finite(minGSSize) ||
        minGSSize < 2 || minGSSize != floor(minGSSize) ||
        !is.numeric(maxGSSize) || length(maxGSSize) != 1L || !is.finite(maxGSSize) ||
        maxGSSize < minGSSize || maxGSSize != floor(maxGSSize)) stop("Invalid gene-set sizes.")
    if (!is.numeric(exponent) || length(exponent) != 1L || !is.finite(exponent) || exponent < 0) stop("Invalid exponent.")
    for (x in list(run_ora, verbose)) {
        if (!is.logical(x) || length(x) != 1L || is.na(x)) stop("run_ora/verbose must be logical scalars.")
    }
    if (!is.numeric(gene_fdr_cutoff) || length(gene_fdr_cutoff) != 1L ||
        !is.finite(gene_fdr_cutoff) || gene_fdr_cutoff < 0 || gene_fdr_cutoff > 1 ||
        !is.numeric(gene_logfc_cutoff) || length(gene_logfc_cutoff) != 1L ||
        !is.finite(gene_logfc_cutoff) || gene_logfc_cutoff < 0) stop("Invalid DEG thresholds.")
    custom <- !is.null(TERM2GENE)
    if (custom) {
        if (!is.data.frame(TERM2GENE) || ncol(TERM2GENE) != 2L || !nrow(TERM2GENE) || anyNA(TERM2GENE)) {
            stop("TERM2GENE must be a nonempty two-column term-to-gene-SYMBOL data frame.")
        }
        TERM2GENE[] <- lapply(TERM2GENE, as.character)
        if (any(TERM2GENE[[1]] == "") || any(TERM2GENE[[2]] == "")) stop("Blank term/gene IDs.")
        TERM2GENE <- unique(TERM2GENE)
        if (!is.null(TERM2NAME) && (!is.data.frame(TERM2NAME) || ncol(TERM2NAME) != 2L || anyNA(TERM2NAME))) {
            stop("TERM2NAME must have two columns with no missing values.")
        }
        eligible_symbols <- unique(TERM2GENE[[2]])
    } else {
        if (is.null(OrgDb) || !inherits(OrgDb, "OrgDb")) stop("Supply an organism OrgDb for GO enrichment.")
        eligible_symbols <- AnnotationDbi::keys(OrgDb, keytype = "SYMBOL")
    }
    objects <- rankings <- universes <- ora_objects <- list()
    tables <- ora_tables <- qcs <- list()
    info <- gene_de$comparison_info
    add_info <- function(x, i) {
        if (!nrow(x)) return(NULL)
        for (nm in names(info)) x[[nm]] <- info[[nm]][i]
        x
    }
    for (i in seq_len(nrow(info))) {
        nm <- info$ResultName[i]
        if (verbose) message("\nEnrichment: ", nm)
        x <- gene_de$table[gene_de$table$ResultName == nm, , drop = FALSE]
        n_input <- nrow(x)
        x <- x[x$Gene %in% eligible_symbols, , drop = FALSE]
        if (!nrow(x)) stop("No genes match annotation in ", nm, "; check species/namespace.")
        if (anyDuplicated(x$Gene)) stop("Duplicated ranked symbols in ", nm)
        if (ranking == "signed_sqrt_F") {
            stat <- sign(x$logFC) * sqrt(x$F)
        } else {
            if (any(!is.finite(x$PValue))) stop("Nonfinite P values for ranking.")
            stat <- x$logFC * -log10(pmax(x$PValue, .Machine$double.xmin))
        }
        if (any(!is.finite(stat)) || stats::sd(stat) == 0) stop("Invalid ranking in ", nm)
        geneList <- stats::setNames(stat, x$Gene)
        # Deterministic tie order; tied statistics are retained without jitter.
        geneList <- geneList[order(-geneList, names(geneList))]
        if (!any(geneList > 0) || !any(geneList < 0)) {
            warning("Ranking is one-sided in ", nm, "; inspect this comparison.")
        }
        rankings[[nm]] <- geneList
        universes[[nm]] <- names(geneList)
        base_args <- list(geneList = geneList, exponent = exponent,
                          minGSSize = minGSSize, maxGSSize = maxGSSize,
                          pvalueCutoff = 1, pAdjustMethod = "BH", eps = 0,
                          verbose = verbose, seed = FALSE, by = "fgsea")
        # Preserve the caller's RNG state while making this analysis reproducible.
        had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
        old_seed <- if (had_seed) get(".Random.seed", envir = .GlobalEnv) else NULL
        restore_rng <- function() {
            if (had_seed) assign(".Random.seed", old_seed, envir = .GlobalEnv)
            else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
                rm(".Random.seed", envir = .GlobalEnv)
            }
        }
        set.seed(seed)
        obj <- tryCatch({
            if (custom) {
                do.call(clusterProfiler::GSEA, c(base_args, list(TERM2GENE = TERM2GENE, TERM2NAME = TERM2NAME)))
            } else {
                do.call(clusterProfiler::gseGO, c(base_args, list(OrgDb = OrgDb, keyType = "SYMBOL", ont = ont)))
            }
        }, finally = restore_rng())
        if (is.null(obj)) stop("No eligible gene sets for GSEA in ", nm, "; adjust set-size bounds.")
        objects[[nm]] <- obj
        g <- as.data.frame(obj)
        tables[[nm]] <- add_info(g, i)
        up <- x$Gene[!is.na(x$FDR) & x$FDR < gene_fdr_cutoff & x$logFC > gene_logfc_cutoff]
        down <- x$Gene[!is.na(x$FDR) & x$FDR < gene_fdr_cutoff & x$logFC < -gene_logfc_cutoff]
        qcs[[nm]] <- data.frame(ResultName = nm, Tested_symbols = n_input,
                                Annotated_symbols = nrow(x), Unmatched_symbols = n_input - nrow(x),
                                Ranking_ties = sum(duplicated(stat)), Up_genes = length(up),
                                Down_genes = length(down), GSEA_terms_returned = nrow(g))
        if (run_ora) {
            ora_objects[[nm]] <- list()
            for (direction in c("Up", "Down")) {
                genes <- if (direction == "Up") up else down
                if (!length(genes)) next
                args <- list(gene = genes, universe = universes[[nm]],
                             minGSSize = minGSSize, maxGSSize = maxGSSize,
                             pvalueCutoff = 1, qvalueCutoff = 1, pAdjustMethod = "BH")
                if (custom) {
                    o <- do.call(clusterProfiler::enricher, c(args, list(TERM2GENE = TERM2GENE, TERM2NAME = TERM2NAME)))
                } else {
                    o <- do.call(clusterProfiler::enrichGO, c(args, list(OrgDb = OrgDb, keyType = "SYMBOL", ont = ont)))
                }
                if (is.null(o)) next
                ora_objects[[nm]][[direction]] <- o
                t <- add_info(as.data.frame(o), i)
                if (!is.null(t)) {
                    t$Direction <- direction
                    ora_tables[[paste(nm, direction, sep = "__")]] <- t
                }
            }
        }
    }
    gsea <- do.call(rbind, tables)
    ora <- do.call(rbind, ora_tables)
    if (is.null(gsea)) gsea <- data.frame()
    if (is.null(ora)) ora <- data.frame()
    if (nrow(gsea)) gsea$FDR_global <- stats::p.adjust(gsea$pvalue, "BH")
    if (nrow(ora)) ora$FDR_global <- stats::p.adjust(ora$pvalue, "BH")
    list(gsea = gsea, ora = ora, gsea_objects = objects, ora_objects = ora_objects,
         rankings = rankings, universes = universes, qc = do.call(rbind, qcs),
         comparison_info = info, annotation = if (custom) list(TERM2GENE = TERM2GENE, TERM2NAME = TERM2NAME)
             else list(OrgDb_metadata = AnnotationDbi::metadata(OrgDb), ont = ont),
         settings = list(ranking = ranking, minGSSize = minGSSize, maxGSSize = maxGSSize,
                          exponent = exponent, run_ora = run_ora, seed = seed,
                          gene_fdr_cutoff = gene_fdr_cutoff, gene_logfc_cutoff = gene_logfc_cutoff),
         session = utils::sessionInfo())
}


#' Plot gene logFC or pathway NES over an explicit comparison manifest
#' Missing/untested cells remain NA (grey), never zero. Selection uses the union
#' of significant features; top_n=NULL keeps all. Row clustering uses 1-Pearson-r
#' with average linkage. If some distances are undefined, all rows are preserved
#' and clustering is disabled with an explicit warning.
#'
#' @param results Data frame containing one row per feature and comparison,
#'   including effect values and multiple-testing results.
#' @param comparison_info Data frame defining the expected subtype-condition
#'   comparison grid and its display order.
#' @param feature_col,value_col,fdr_col Columns containing feature identifiers,
#'   displayed effect values, and adjusted p-values.
#' @param fdr_cutoff Numeric significance threshold used to select the union of
#'   displayed features.
#' @param label_col `NULL` or a column containing alternative row labels.
#' @param subtype_order,condition_order Explicit column-annotation orders.
#' @param subtype_colors,condition_colors Named annotation colour vectors.
#' @param top_n `NULL` for all significant features or a positive integer
#'   limiting rows by their best FDR.
#' @param row_zscore Logical scalar. Whether each feature is standardized across
#'   comparison columns before display.
#' @param color Heatmap colour vector with at least two valid colours.
#' @param value_limit `NULL` or a positive symmetric display limit.
#' @param label_width Positive integer used to wrap long row labels.
#' @param fontsize_row Row-label font size.
#' @param width,height Saved figure dimensions in inches; `NULL` height adapts
#'   to the number of selected features.
#' @param save `NULL` or a PDF/PNG/TIFF output filename.
#' @param subtype_col,condition_col Column names in `comparison_info` containing
#'   subtype and condition labels.
#'
#' @return A list containing the `pheatmap` object, raw and displayed matrices,
#'   FDR matrix, row and column annotations, optional row tree, selected
#'   features, and aligned comparison manifest.
#' @export
plot_bulk_comparison_heatmap <- function(
    results,
    comparison_info,
    feature_col = "Gene",
    value_col = "logFC",
    fdr_col = "FDR",
    fdr_cutoff = 0.05,
    label_col = NULL,

    subtype_order = c("pATM", "cATM", "sATM"),
    condition_order = c("2W", "1M", "2M"),
    subtype_colors,
    condition_colors,

    top_n = NULL,
    row_zscore = FALSE,

    color = BULK_ACTIVITY_DIVERGING_COLORS,

    value_limit = NULL,
    label_width = 55L,
    fontsize_row = 9,
    width = 11,
    height = NULL,
    save = NULL,

    subtype_col = "Subtype",
    condition_col = "Condition"
) {

    # -------------------------------------------------------------------------
    # Validate inputs
    # -------------------------------------------------------------------------

    if (!requireNamespace("pheatmap", quietly = TRUE)) {
        stop("Package `pheatmap` is required.")
    }

    for (column in list(subtype_col, condition_col)) {
        if (!is.character(column) ||
            length(column) != 1L ||
            is.na(column) ||
            !nzchar(column)) {
            stop("subtype_col and condition_col must be column names.")
        }
    }

    if (subtype_col == condition_col) {
        stop("subtype_col and condition_col must be different.")
    }

    needed_results <- c(
        feature_col, value_col, fdr_col, "ResultName"
    )

    needed_info <- c(
        "ResultName", subtype_col, condition_col, "Reference"
    )

    if (!is.data.frame(results) ||
        !all(needed_results %in% names(results))) {
        stop(
            "Missing result columns: ",
            paste(setdiff(needed_results, names(results)), collapse = ", ")
        )
    }

    if (!is.data.frame(comparison_info) ||
        !all(needed_info %in% names(comparison_info))) {
        stop(
            "Missing comparison manifest columns: ",
            paste(setdiff(needed_info, names(comparison_info)), collapse = ", ")
        )
    }

    if (!is.numeric(results[[value_col]]) ||
        !is.numeric(results[[fdr_col]])) {
        stop("Values and FDR must be numeric.")
    }

    observed_fdr <- results[[fdr_col]][!is.na(results[[fdr_col]])]

    if (any(!is.finite(observed_fdr)) ||
        any(observed_fdr < 0 | observed_fdr > 1)) {
        stop("Observed FDR values must be finite and between 0 and 1.")
    }

    if (!is.numeric(fdr_cutoff) ||
        length(fdr_cutoff) != 1L ||
        !is.finite(fdr_cutoff) ||
        fdr_cutoff < 0 ||
        fdr_cutoff > 1) {
        stop("Invalid FDR cutoff.")
    }

    if (!is.logical(row_zscore) ||
        length(row_zscore) != 1L ||
        is.na(row_zscore)) {
        stop("Invalid row_zscore.")
    }

    subtype_order <- as.character(subtype_order)
    condition_order <- as.character(condition_order)

    if (!length(subtype_order) ||
        !length(condition_order) ||
        anyDuplicated(subtype_order) ||
        anyDuplicated(condition_order) ||
        anyNA(c(subtype_order, condition_order)) ||
        any(!nzchar(c(subtype_order, condition_order)))) {
        stop("Invalid subtype or condition orders.")
    }

    if (!is.character(color) ||
        length(color) < 2L ||
        anyNA(color)) {
        stop("Invalid heatmap color vector.")
    }

    invisible(grDevices::col2rgb(color))

    # Allow named vectors or named lists of annotation colors.
    subtype_colors <- unlist(subtype_colors)
    condition_colors <- unlist(condition_colors)

    if (anyDuplicated(names(subtype_colors)) ||
        anyDuplicated(names(condition_colors)) ||
        !all(subtype_order %in% names(subtype_colors)) ||
        !all(condition_order %in% names(condition_colors))) {
        stop("Missing or duplicated annotation color names.")
    }

    invisible(
        grDevices::col2rgb(
            c(
                subtype_colors[subtype_order],
                condition_colors[condition_order]
            )
        )
    )

    # -------------------------------------------------------------------------
    # Select and order the comparison manifest
    # -------------------------------------------------------------------------

    keep_info <- (
        as.character(comparison_info[[subtype_col]]) %in% subtype_order &
        as.character(comparison_info[[condition_col]]) %in% condition_order
    )

    info <- comparison_info[keep_info, , drop = FALSE]

    if (!nrow(info) ||
        anyNA(info[, needed_info, drop = FALSE]) ||
        anyDuplicated(info$ResultName) ||
        anyDuplicated(info[, c(subtype_col, condition_col), drop = FALSE])) {
        stop("Invalid or ambiguous comparison manifest.")
    }

    info <- info[
        order(
            match(as.character(info[[subtype_col]]), subtype_order),
            match(as.character(info[[condition_col]]), condition_order)
        ),
        ,
        drop = FALSE
    ]

    if (nrow(info) != length(subtype_order) * length(condition_order) ||
        length(unique(info$Reference)) != 1L) {
        stop("Require a full comparison grid with one reference.")
    }

    # -------------------------------------------------------------------------
    # Select the union of significant features
    # -------------------------------------------------------------------------

    x <- results[
        results$ResultName %in% info$ResultName,
        ,
        drop = FALSE
    ]

    if (anyDuplicated(x[, c(feature_col, "ResultName"), drop = FALSE]) ||
        anyNA(x[[feature_col]]) ||
        any(!nzchar(as.character(x[[feature_col]])))) {
        stop("Duplicated or missing feature-comparison identifiers.")
    }

    sig <- x[
        !is.na(x[[fdr_col]]) & x[[fdr_col]] < fdr_cutoff,
        ,
        drop = FALSE
    ]

    ids <- unique(as.character(sig[[feature_col]]))

    if (!length(ids)) {
        stop("No significant features for the selected comparisons.")
    }

    best_fdr <- vapply(
        ids,
        function(id) {
            min(
                sig[[fdr_col]][
                    as.character(sig[[feature_col]]) == id
                ]
            )
        },
        numeric(1)
    )

    ids <- ids[order(best_fdr, ids)]

    if (!is.null(top_n)) {

        if (!is.numeric(top_n) ||
            length(top_n) != 1L ||
            !is.finite(top_n) ||
            top_n < 1 ||
            top_n != floor(top_n)) {
            stop("Invalid top_n.")
        }

        ids <- head(ids, top_n)
    }

    x <- x[
        as.character(x[[feature_col]]) %in% ids,
        ,
        drop = FALSE
    ]

    # -------------------------------------------------------------------------
    # Assemble value and FDR matrices
    # Missing/untested combinations remain NA.
    # -------------------------------------------------------------------------

    raw <- matrix(
        NA_real_,
        nrow = length(ids),
        ncol = nrow(info),
        dimnames = list(ids, as.character(info$ResultName))
    )

    fdr_mat <- raw

    indices <- cbind(
        match(as.character(x[[feature_col]]), ids),
        match(as.character(x$ResultName), as.character(info$ResultName))
    )

    raw[indices] <- x[[value_col]]
    fdr_mat[indices] <- x[[fdr_col]]

    raw[!is.finite(raw)] <- NA_real_

    display <- raw

    if (row_zscore) {

        means <- rowMeans(raw, na.rm = TRUE)
        sds <- apply(raw, 1L, stats::sd, na.rm = TRUE)

        if (any(!is.finite(sds) | sds == 0)) {
            stop("Cannot z-score a constant or sparsely observed feature.")
        }

        display <- sweep(
            sweep(raw, 1L, means, "-"),
            1L,
            sds,
            "/"
        )
    }

    # -------------------------------------------------------------------------
    # Row clustering: 1 - Pearson correlation, average linkage
    # Require at least three shared observations for every row pair.
    # -------------------------------------------------------------------------

    row_tree <- FALSE

    if (nrow(display) > 1L) {

        correlation_matrix <- suppressWarnings(
            stats::cor(
                t(display),
                use = "pairwise.complete.obs"
            )
        )

        overlap <- tcrossprod(
            1L * is.finite(display)
        )

        valid <- is.finite(correlation_matrix) & overlap >= 3L
        diag(valid) <- TRUE

        if (all(valid)) {

            distance_matrix <- 1 - correlation_matrix
            distance_matrix[distance_matrix < 0] <- 0
            diag(distance_matrix) <- 0

            row_tree <- stats::hclust(
                stats::as.dist(distance_matrix),
                method = "average"
            )

        } else {

            warning(
                "Undefined or insufficient row correlations; ",
                "showing all selected features without a dendrogram. ",
                "Missing values remain NA.",
                call. = FALSE
            )
        }
    }

    # -------------------------------------------------------------------------
    # Dynamic column annotations
    # -------------------------------------------------------------------------

    ann_col <- data.frame(
        row.names = as.character(info$ResultName)
    )

    ann_col[[subtype_col]] <- factor(
        as.character(info[[subtype_col]]),
        levels = subtype_order
    )

    ann_col[[condition_col]] <- factor(
        as.character(info[[condition_col]]),
        levels = condition_order
    )

    ann_row <- data.frame(row.names = ids)

    ann_colors <- list()

    ann_colors[[subtype_col]] <- subtype_colors[subtype_order]
    ann_colors[[condition_col]] <- condition_colors[condition_order]

    # Binary row annotation for significance in each subtype.
    for (subtype in subtype_order) {

        subtype_columns <- as.character(
            info$ResultName[
                as.character(info[[subtype_col]]) == subtype
            ]
        )

        significant_in_subtype <- rowSums(
            fdr_mat[, subtype_columns, drop = FALSE] < fdr_cutoff,
            na.rm = TRUE
        ) > 0

        annotation_name <- paste0("Sig_", subtype)

        ann_row[[annotation_name]] <- factor(
            ifelse(significant_in_subtype, "Yes", "No"),
            levels = c("No", "Yes")
        )

        ann_colors[[annotation_name]] <- c(
            No = "#F0F0F0",
            Yes = unname(subtype_colors[subtype])
        )
    }

    # -------------------------------------------------------------------------
    # Row labels
    # -------------------------------------------------------------------------

    labels <- ids

    if (!is.null(label_col)) {

        if (!label_col %in% names(x)) {
            stop("Missing label_col.")
        }

        labels <- as.character(
            x[[label_col]][
                match(ids, as.character(x[[feature_col]]))
            ]
        )

        # Fall back to the stable feature ID for missing descriptions.
        missing_labels <- is.na(labels) | !nzchar(labels)
        labels[missing_labels] <- ids[missing_labels]

        labels <- vapply(
            labels,
            function(label) {
                paste(
                    strwrap(label, width = label_width),
                    collapse = "\n"
                )
            },
            character(1)
        )
    }

    # -------------------------------------------------------------------------
    # Color limits and significance stars
    # -------------------------------------------------------------------------

    if (is.null(value_limit)) {

        if (!any(is.finite(display))) {
            stop("No finite values are available for the selected features.")
        }

        value_limit <- max(abs(display), na.rm = TRUE)
    }

    if (!is.numeric(value_limit) ||
        length(value_limit) != 1L ||
        !is.finite(value_limit) ||
        value_limit < 0) {
        stop("Invalid value_limit.")
    }

    if (value_limit == 0) {
        value_limit <- 1
    }

    clipped <- display

    clipped[
        !is.na(clipped) & clipped > value_limit
    ] <- value_limit

    clipped[
        !is.na(clipped) & clipped < -value_limit
    ] <- -value_limit

    stars <- ifelse(
        !is.na(fdr_mat) & fdr_mat < fdr_cutoff,
        "*",
        ""
    )

    if (is.null(height)) {
        height <- max(
            5,
            2.5 + 0.18 * sum(
                vapply(
                    strsplit(labels, "\n"),
                    length,
                    integer(1)
                )
            )
        )
    }

    subtype_counts <- as.integer(
        table(
            factor(
                as.character(info[[subtype_col]]),
                levels = subtype_order
            )
        )
    )

    gaps_col <- if (length(subtype_counts) > 1L) {
        head(cumsum(subtype_counts), -1L)
    } else {
        NULL
    }

    # -------------------------------------------------------------------------
    # Plot and optionally save
    # -------------------------------------------------------------------------

    args <- list(
        mat = clipped,
        scale = "none",

        cluster_rows = row_tree,
        cluster_cols = FALSE,

        annotation_col = ann_col,
        annotation_row = ann_row,
        annotation_colors = ann_colors,
        drop_levels = FALSE,

        color = color,
        na_col = "#D9D9D9",
        border_color = NA,

        breaks = seq(
            -value_limit,
            value_limit,
            length.out = length(color) + 1L
        ),

        labels_row = labels,
        labels_col = paste(
            as.character(info[[condition_col]]),
            "vs",
            as.character(info$Reference)
        ),

        gaps_col = gaps_col,

        display_numbers = stars,
        number_color = "black",
        fontsize_number = 8,
        fontsize_row = fontsize_row,
        fontsize_col = 10,
        angle_col = "45",

        main = paste0(
            "Significant features: ",
            value_col,
            if (row_zscore) " (row z-score)" else "",
            "\n* ",
            fdr_col,
            " < ",
            fdr_cutoff
        ),

        silent = TRUE
    )

    if (!is.null(save)) {

        if (!is.character(save) ||
            length(save) != 1L ||
            is.na(save) ||
            !nzchar(save)) {
            stop("Invalid save filename.")
        }

        if (!dir.exists(dirname(save))) {
            dir.create(dirname(save), recursive = TRUE)
        }

        args$filename <- save
        args$width <- width
        args$height <- height
    }

    plot <- do.call(
        pheatmap::pheatmap,
        args
    )

    grid::grid.newpage()
    grid::grid.draw(plot$gtable)

    list(
        plot = plot,
        raw_matrix = raw,
        display_matrix = display,
        fdr_matrix = fdr_mat,
        annotation_row = ann_row,
        annotation_col = ann_col,
        row_tree = row_tree,
        selected_features = ids,
        comparison_info = info
    )
}


#' Test an overall condition response or a numerical-duration trend with edgeR
#' All selected samples are fitted together. Omnibus F statistics are unsigned;
#' never pass them to a signed enrichment ranking without an actual contrast.
#' @param test Omnibus tests all non-reference condition coefficients jointly;
#'   linear tests one numerical duration coefficient.
#' @param duration_col Required for linear mode, with verified numerical units.
#' @param covariates Optional categorical/numeric adjustment columns. A verified
#'   subject column can be supplied as a fixed-effect covariate when estimable.
#' @param dat A featureCounts project containing aligned raw counts, metadata,
#'   and gene annotations.
#' @param group_col Metadata column defining the experimental conditions.
#' @param group_order Explicit factor order with the reference condition first.
#' @param subset Optional unquoted expression evaluated within sample metadata.
#' @param robust Logical scalar passed to edgeR dispersion and quasi-likelihood
#'   fitting functions.
#' @param verbose Logical scalar. Whether to print group counts and result totals.
#'
#' @return A list containing the method label, complete edgeR result table,
#'   filtered normalized `DGEList`, fit, quasi-likelihood test, design matrix,
#'   tested coefficients, selected metadata, condition order, duration and
#'   covariate settings, gene filter, and session information.
#' @export
edgeR_condition_response <- function(
    dat, group_col = "Condition", group_order = c("ND", "2W", "1M", "2M"),
    subset = NULL, test = c("omnibus", "linear"), duration_col = NULL,
    covariates = NULL, robust = TRUE, verbose = TRUE
) {
    if (!requireNamespace("edgeR", quietly = TRUE)) stop("edgeR is required.")
    test <- match.arg(test)
    if (!is.list(dat) || !all(c("counts", "metadata", "genes") %in% names(dat))) stop("Invalid dat.")
    meta <- as.data.frame(dat$metadata)
    counts <- as.matrix(dat$counts)
    anno <- as.data.frame(dat$genes)
    if (!is.numeric(counts) || any(!is.finite(counts)) || any(counts < 0) ||
        anyDuplicated(rownames(counts)) || anyDuplicated(colnames(counts)) ||
        !identical(colnames(counts), rownames(meta)) || !identical(rownames(counts), rownames(anno))) {
        stop("Counts, metadata and genes must be finite, nonnegative and aligned.")
    }
    if (!group_col %in% names(meta) || anyDuplicated(group_order) || anyNA(group_order) || length(group_order) < 2L) stop("Invalid condition specification.")
    for (value in list(robust, verbose)) {
        if (!is.logical(value) || length(value) != 1L || is.na(value)) stop("robust/verbose must be logical scalars.")
    }
    expr <- substitute(subset)
    selected <- rep(TRUE, nrow(meta))
    if (!identical(expr, quote(NULL))) {
        selected <- eval(expr, envir = meta, enclos = parent.frame())
        if (!is.logical(selected) || length(selected) != nrow(meta) || anyNA(selected)) stop("Invalid subset expression.")
    }
    selected <- selected & !is.na(meta[[group_col]]) & as.character(meta[[group_col]]) %in% group_order
    meta <- meta[selected, , drop = FALSE]
    counts <- counts[, rownames(meta), drop = FALSE]
    group <- factor(as.character(meta[[group_col]]), levels = group_order)
    if (any(table(group) < 2L)) stop("At least two samples are required in every requested condition.")
    if (!is.null(covariates) && (!is.character(covariates) || anyNA(covariates) ||
        anyDuplicated(covariates) || !all(covariates %in% names(meta)))) stop("Invalid covariates.")
    if (group_col %in% covariates || (!is.null(duration_col) && duration_col %in% covariates)) stop("Do not duplicate the main predictor as a covariate.")
    model_data <- data.frame(row.names = rownames(meta))
    if (test == "omnibus") {
        model_data$.group <- group
        predictor <- ".group"
    } else {
        if (is.null(duration_col) || length(duration_col) != 1L || !duration_col %in% names(meta)) {
            stop("Linear trends require a verified numerical duration_col.")
        }
        duration <- meta[[duration_col]]
        if (!is.numeric(duration) || any(!is.finite(duration)) || length(unique(duration)) < 2L) stop("Invalid numerical durations.")
        model_data$.duration <- duration
        predictor <- ".duration"
    }
    adjustment <- character()
    for (i in seq_along(covariates)) {
        value <- meta[[covariates[i]]]
        if (anyNA(value) || length(unique(value)) < 2L) stop("Missing or constant covariate: ", covariates[i])
        if (is.character(value) || is.factor(value) || is.logical(value)) {
            value <- droplevels(factor(value))
        } else if (!is.numeric(value) || any(!is.finite(value))) {
            stop("Invalid covariate type.")
        }
        nm <- paste0(".cov", i)
        model_data[[nm]] <- value
        adjustment <- c(adjustment, nm)
    }
    design <- stats::model.matrix(stats::reformulate(c(predictor, adjustment)), model_data)
    if (qr(design)$rank < ncol(design)) stop("Rank-deficient design: check condition/batch/subject confounding.")
    if (nrow(design) <= ncol(design)) stop("No residual degrees of freedom.")
    dge <- edgeR::DGEList(counts = counts, genes = anno)
    keep <- edgeR::filterByExpr(dge, design = design)
    if (!any(keep)) stop("No genes passed expression filtering.")
    dge <- dge[keep, , keep.lib.sizes = FALSE]
    dge <- edgeR::calcNormFactors(dge, method = "TMM")
    dge <- edgeR::estimateDisp(dge, design = design, robust = robust)
    fit <- edgeR::glmQLFit(dge, design = design, robust = robust)
    coef <- if (test == "omnibus") which(startsWith(colnames(design), ".group")) else match(".duration", colnames(design))
    qlf <- edgeR::glmQLFTest(fit, coef = coef)
    results <- edgeR::topTags(qlf, n = Inf)$table
    if (verbose) {
        message("\nCondition analysis: ", test)
        print(table(group))
        message("Tested genes: ", nrow(results), "; FDR < 0.05: ", sum(results$FDR < 0.05, na.rm = TRUE))
    }
    list(method = paste0("edgeR_condition_", test), results = results,
         dge = dge, fit = fit, qlf = qlf, design = design, tested_coefficients = coef,
         metadata = meta, group_order = group_order, duration_col = duration_col,
         covariates = covariates, keep_genes = keep, session = utils::sessionInfo())
}


#' Plot bulk expression values with optional within-subject pairing
#'
#' Display observations across an ordered categorical axis, optionally connect
#' repeated measurements belonging to the same verified subject, and facet by
#' an experimental variable. This function expects tidy, already-normalized
#' expression data and does not perform normalization or statistical testing.
#'
#' @param df Data frame containing the plotting, grouping, and optional pairing
#'   columns.
#' @param x,y Column names used for the categorical x-axis and numeric
#'   expression y-axis.
#' @param pair_by `NULL` for unconnected observations or a column containing
#'   subject/pair identifiers to connect within facets.
#' @param facet_by `NULL` or a column used to create facet panels.
#' @param x_order `NULL` or an explicit character order for x-axis levels.
#' @param colors `NULL`, an unnamed colour vector assigned in level order, or a
#'   named vector covering every displayed x-axis level.
#' @param point_size,point_alpha,point_stroke Point size, opacity, and outline
#'   width.
#' @param line_width,line_alpha,line_color Appearance of optional paired lines.
#' @param facet_nrow Positive integer giving the number of facet rows.
#' @param facet_scales Facet scale mode passed to [ggplot2::facet_wrap()].
#' @param rotate_x Numeric x-axis label angle in degrees.
#' @param y_title,x_title,title ggplot2-compatible axis and plot titles.
#' @param show_mean Logical scalar. Whether to overlay group mean markers.
#' @param mean_size Positive numeric size for mean markers.
#' @param width,height Saved figure dimensions in inches.
#' @param save `NULL` or a figure output path. PDF output uses Cairo and other
#'   formats use 300 dpi.
#'
#' @return A [ggplot2::ggplot()] object containing the paired or unpaired
#'   expression display.
#' @export
plot_bulk_paired_expression <- function(
    df,
    x = "Sorting",
    y = "Expression",
    pair_by = NULL,
    facet_by = "Condition",
    x_order = NULL,
    colors = NULL,
    point_size = 3.2,
    point_alpha = 0.95,
    point_stroke = 0.45,
    line_width = 0.55,
    line_alpha = 0.55,
    line_color = "grey55",
    facet_nrow = 1,
    facet_scales = "fixed",
    rotate_x = 35,
    y_title = expression(TMM ~ normalized ~ log[2] ~ CPM),
    x_title = NULL,
    title = NULL,
    show_mean = FALSE,
    mean_size = 4,
    width = 8,
    height = 4,
    save = NULL
) {

    if (!requireNamespace("ggplot2", quietly = TRUE)) {
        stop("Package `ggplot2` is required.", call. = FALSE)
    }

    # ============================================================
    # Check columns
    # ============================================================

    required_cols <- c(
        x,
        y,
        pair_by,
        facet_by
    )

    missing_cols <- setdiff(
        required_cols,
        colnames(df)
    )

    if (length(missing_cols) > 0) {
        stop(
            "Missing columns: ",
            paste(missing_cols, collapse = ", ")
        )
    }

    df_plot <- df

    # ============================================================
    # X-axis order
    # ============================================================

    if (!is.null(x_order)) {

        df_plot[[x]] <- factor(
            as.character(df_plot[[x]]),
            levels = x_order
        )

    } else if (!is.factor(df_plot[[x]])) {

        df_plot[[x]] <- factor(
            df_plot[[x]],
            levels = unique(df_plot[[x]])
        )
    }

    x_levels <- levels(
        droplevels(df_plot[[x]])
    )

    # ============================================================
    # Macaron colors
    # ============================================================

    if (is.null(colors)) {

        macaron_colors <- BULK_PAIRED_EXPRESSION_COLORS

        if (length(x_levels) > length(macaron_colors)) {
            stop(
                "More groups than available default colors."
            )
        }

        colors <- macaron_colors[
            seq_along(x_levels)
        ]

        names(colors) <- x_levels

    } else {

        if (!is.character(colors) || anyNA(colors) || any(!nzchar(colors))) {
            stop("colors must contain valid non-missing colour strings.")
        }

        if (is.null(names(colors))) {

            if (length(colors) < length(x_levels)) {
                stop("Not enough colors supplied for the displayed groups.")
            }

            colors <- colors[
                seq_along(x_levels)
            ]

            names(colors) <- x_levels

        } else {

            missing_colors <- setdiff(x_levels, names(colors))

            if (length(missing_colors) > 0L) {
                stop(
                    "Missing colors for group(s): ",
                    paste(missing_colors, collapse = ", ")
                )
            }
        }

        colors <- colors[x_levels]
    }

    tryCatch(
        grDevices::col2rgb(colors),
        error = function(error) {
            stop("colors contains an invalid R colour value.", call. = FALSE)
        }
    )

    # ============================================================
    # Plot
    # ============================================================

    p <- ggplot2::ggplot(
        df_plot,
        ggplot2::aes(
            x = .data[[x]],
            y = .data[[y]]
        )
    )

    # ------------------------------------------------------------
    # Pairing lines
    # ------------------------------------------------------------

    if (!is.null(pair_by)) {

        if (!is.character(pair_by) || length(pair_by) != 1L ||
            is.na(pair_by) || pair_by == "") {
            stop("pair_by must be one subject-ID column name or NULL.")
        }
        if (anyNA(df_plot[[pair_by]]) ||
            any(trimws(as.character(df_plot[[pair_by]])) == "")) {
            stop("Missing or blank pairing IDs.")
        }
        if (anyDuplicated(df_plot[unique(c(facet_by, pair_by, x))])) {
            stop("Multiple observations for one subject, facet and x group; resolve replicates before pairing.")
        }

        line_mapping <- if (is.null(facet_by)) {
            ggplot2::aes(group = .data[[pair_by]])
        } else {
            ggplot2::aes(
                group = interaction(
                    .data[[facet_by]],
                    .data[[pair_by]]
                )
            )
        }

        p <- p + ggplot2::geom_line(
            mapping = line_mapping,
            colour = line_color,
            linewidth = line_width,
            alpha = line_alpha
        )
    }

    # ------------------------------------------------------------
    # Individual mice
    # ------------------------------------------------------------

    p <- p +
        ggplot2::geom_point(
            ggplot2::aes(
                fill = .data[[x]]
            ),
            shape = 21,
            size = point_size,
            stroke = point_stroke,
            colour = "black",
            alpha = point_alpha
        )

    # ============================================================
    # Optional group mean
    # ============================================================

    if (show_mean) {

        p <- p +
            ggplot2::stat_summary(
                ggplot2::aes(
                    group = .data[[x]]
                ),
                fun = mean,
                geom = "point",
                shape = 23,
                size = mean_size,
                stroke = 0.7,
                fill = "white",
                colour = "black"
            )
    }

    # ============================================================
    # Facets
    # ============================================================

    if (!is.null(facet_by)) {
        facet_formula <- stats::reformulate(facet_by)
        p <- p + ggplot2::facet_wrap(
            facet_formula,
            nrow = facet_nrow,
            scales = facet_scales
        )
    }

    # ============================================================
    # Colors
    # ============================================================

    p <- p +
        ggplot2::scale_fill_manual(
            values = colors,
            drop = FALSE
        )

    # ============================================================
    # Labels
    # ============================================================

    p <- p +
        ggplot2::labs(
            x = x_title,
            y = y_title,
            title = title
        )

    # ============================================================
    # Cell-style theme
    # ============================================================

    p <- p +
        ggplot2::theme_classic(
            base_size = 10
        ) +
        ggplot2::theme(

            panel.grid =
                ggplot2::element_blank(),

            axis.line =
                ggplot2::element_line(
                    colour = "black",
                    linewidth = 0.5
                ),

            axis.ticks =
                ggplot2::element_line(
                    colour = "black",
                    linewidth = 0.45
                ),

            axis.ticks.length =
                grid::unit(
                    1.6,
                    "mm"
                ),

            axis.text =
                ggplot2::element_text(
                    colour = "black",
                    size = 9
                ),

            axis.text.x =
                ggplot2::element_text(
                    angle = rotate_x,
                    hjust = ifelse(
                        rotate_x == 0,
                        0.5,
                        1
                    ),
                    vjust = 1
                ),

            axis.title.x =
                ggplot2::element_text(
                    colour = "black",
                    size = 10
                ),

            axis.title.y =
                ggplot2::element_text(
                    colour = "black",
                    size = 10
                ),

            strip.background =
                ggplot2::element_blank(),

            strip.text =
                ggplot2::element_text(
                    colour = "black",
                    face = "bold",
                    size = 10
                ),

            panel.spacing.x =
                grid::unit(
                    5,
                    "mm"
                ),

            legend.position =
                "none",

            plot.title =
                ggplot2::element_text(
                    colour = "black",
                    face = "bold",
                    size = 11,
                    hjust = 0.5
                ),

            plot.margin =
                ggplot2::margin(
                    5.5,
                    8,
                    5.5,
                    5.5
                )
        )

    # ============================================================
    # Save
    # ============================================================

    if (!is.null(save)) {

        save_args <- list(
            filename = save,
            plot = p,
            width = width,
            height = height,
            units = "in"
        )

        if (
            grepl(
                "\\.pdf$",
                save,
                ignore.case = TRUE
            )
        ) {
            save_args$device <-
                grDevices::cairo_pdf
        } else {
            save_args$dpi <- 300
        }

        do.call(
            ggplot2::ggsave,
            save_args
        )
    }

    return(p)
}


#' Prepare bulk expression for ligand/receptor availability checks
#' CPM has no log prior count. Duplicate symbols use the same representative
#' row in CPM and logCPM, selected by mean logCPM before consulting DE results.
#'
#' @param bulk A prepared expression object returned by
#'   [prepare_bulk_expression()] containing `dge`, `logCPM`, `genes`, and
#'   `metadata` components in matching orders.
#' @param gene_col Gene-symbol column in `bulk$genes`.
#'
#' @return A list containing symbol-indexed `logCPM` and unlogged `cpm`
#'   matrices, aligned sample metadata, and a stable-ID-to-symbol mapping.
#' @export
prepare_bulk_signaling_expression <- function(bulk, gene_col = "gene_name") {
    if (!requireNamespace("edgeR", quietly = TRUE)) stop("Package edgeR is required.")
    if (!all(c("dge", "logCPM", "genes", "metadata") %in% names(bulk))) {
        stop("Use the output of prepare_bulk_expression().")
    }
    x <- bulk$logCPM
    if (!is.matrix(x) || !is.numeric(x) || any(!is.finite(x)) ||
        is.null(rownames(x)) || is.null(colnames(x)) ||
        anyDuplicated(rownames(x)) || anyDuplicated(colnames(x))) stop("Invalid logCPM matrix.")
    if (!gene_col %in% names(bulk$genes)) stop("Missing gene annotation: ", gene_col)
    if (is.null(rownames(bulk$metadata)) || anyDuplicated(rownames(bulk$metadata)) ||
        !all(colnames(x) %in% rownames(bulk$metadata))) stop("Sample metadata do not match expression.")
    if (!all(rownames(x) %in% rownames(bulk$genes))) stop("Gene annotation does not match expression.")
    cpm <- edgeR::cpm(bulk$dge, log = FALSE)
    if (!all(rownames(x) %in% rownames(cpm)) || !all(colnames(x) %in% colnames(cpm))) {
        stop("DGEList does not match logCPM.")
    }
    cpm <- cpm[rownames(x), colnames(x), drop = FALSE]
    if (any(!is.finite(cpm)) || any(cpm < 0)) stop("Invalid CPM values.")
    symbols <- trimws(as.character(bulk$genes[rownames(x), gene_col]))
    keep <- which(!is.na(symbols) & nzchar(symbols))
    keep <- keep[order(-rowMeans(x)[keep], rownames(x)[keep])]
    keep <- keep[!duplicated(symbols[keep])]
    if (!length(keep)) stop("No valid gene symbols.")
    mapping <- data.frame(GeneID = rownames(x)[keep], Gene = symbols[keep])
    x <- x[keep, , drop = FALSE]
    cpm <- cpm[keep, , drop = FALSE]
    rownames(x) <- rownames(cpm) <- mapping$Gene
    list(logCPM = x, cpm = cpm,
         metadata = bulk$metadata[colnames(x), , drop = FALSE], mapping = mapping)
}


#' Bulk NicheNet: receiver responses followed by separate sender evidence
#' receiver_de/sender_de are outputs of prepare_bulk_gene_de(). Contrast
#' orientation must be Condition versus Reference. All identifiers must use
#' symbols matching the supplied species-specific NicheNet model.
#' Activity scores have no significance/FDR interpretation. The prior is unsigned;
#' a down-response analysis does not establish ligand-mediated repression.
#'
#' @param sender_bulk,receiver_bulk Prepared sender and receiver expression
#'   objects returned by [prepare_bulk_expression()].
#' @param sender_de,receiver_de Collected sender and receiver differential-
#'   expression objects returned by [prepare_bulk_gene_de()].
#' @param ligand_target_matrix Species-matched NicheNet ligand-target matrix.
#' @param lr_network Species-matched ligand-receptor network containing `from`
#'   and `to` identifiers or equivalent recognized columns.
#' @param sender_col,receiver_col Metadata columns identifying sender and
#'   receiver cell populations.
#' @param condition_col Metadata and DE-table column identifying conditions.
#' @param gene_col Gene-symbol annotation column in both prepared objects.
#' @param reference Reference condition used to validate contrast orientation.
#' @param directions Character subset of `"up"` and `"down"` receiver
#'   responses to analyse.
#' @param cpm_cutoff,min_fraction,min_replicates Expression-availability
#'   threshold, required sample fraction, and minimum replicates per context.
#' @param fdr_cutoff,logfc_cutoff Receiver and sender DE thresholds used to
#'   define responsive genes and annotate evidence.
#' @param min_targets,min_background Minimum responsive target-set and measured
#'   background sizes required for a context.
#' @param top_ligands Maximum ligand rankings retained per context.
#' @param prior_top_n Number of prior-weighted targets requested from NicheNet
#'   before final truncation.
#' @param targets_per_ligand Maximum weighted target links retained per ligand.
#' @param verbose Logical scalar. Whether to report progress and context QC.
#'
#' @return A list containing ligand activities, sender-expression evidence,
#'   receptor evidence, weighted targets, QC, receiver gene sets and
#'   backgrounds, sender/receiver gene mappings, and complete settings.
#' @export
run_bulk_nichenet <- function(
    sender_bulk, receiver_bulk, sender_de, receiver_de,
    ligand_target_matrix, lr_network,
    sender_col = "ATM_subtype", receiver_col = "Sorting",
    condition_col = "Condition", gene_col = "gene_name", reference = "ND",
    directions = c("up", "down"), cpm_cutoff = 1, min_fraction = 0.5,
    min_replicates = 2L, fdr_cutoff = 0.05, logfc_cutoff = 0,
    min_targets = 10L, min_background = 100L, top_ligands = 30L,
    prior_top_n = 250L, targets_per_ligand = 20L, verbose = TRUE
) {
    if (!requireNamespace("nichenetr", quietly = TRUE)) stop("Package nichenetr is required.")
    scalar <- function(x, lower, upper = Inf, integer = FALSE) {
        is.numeric(x) && length(x) == 1L && is.finite(x) &&
            x >= lower && x <= upper && (!integer || x == floor(x))
    }
    if (!scalar(cpm_cutoff, 0) || cpm_cutoff == 0 || !scalar(min_fraction, 0, 1) ||
        min_fraction == 0 || !scalar(fdr_cutoff, 0, 1) || !scalar(logfc_cutoff, 0) ||
        !all(vapply(list(min_replicates, min_targets, min_background, top_ligands,
                        prior_top_n, targets_per_ligand), scalar, logical(1), lower = 1, integer = TRUE))) {
        stop("Invalid expression, DE, or size thresholds.")
    }
    if (length(reference) != 1L || is.na(reference) || !nzchar(reference) ||
        !length(directions) || anyNA(directions) || !all(directions %in% c("up", "down"))) {
        stop("Supply a reference and directions chosen from up/down.")
    }
    directions <- unique(directions)
    if (!is.matrix(ligand_target_matrix) || !is.numeric(ligand_target_matrix) ||
        is.null(rownames(ligand_target_matrix)) || is.null(colnames(ligand_target_matrix)) ||
        anyDuplicated(rownames(ligand_target_matrix)) || anyDuplicated(colnames(ligand_target_matrix))) {
        stop("ligand_target_matrix must be numeric, with unique targets in rows and ligands in columns.")
    }
    if (!all(c("from", "to") %in% names(lr_network))) stop("lr_network needs from/to columns.")
    lr <- unique(data.frame(Ligand = as.character(lr_network$from),
                            Receptor = as.character(lr_network$to)))
    lr <- lr[!is.na(lr$Ligand) & !is.na(lr$Receptor) &
             nzchar(lr$Ligand) & nzchar(lr$Receptor), , drop = FALSE]
    s <- prepare_bulk_signaling_expression(sender_bulk, gene_col)
    r <- prepare_bulk_signaling_expression(receiver_bulk, gene_col)
    validate_metadata <- function(x, population_col) {
        cols <- c(population_col, condition_col)
        if (!all(cols %in% names(x$metadata))) stop("Missing metadata: ", paste(cols, collapse = ", "))
        if (anyNA(x$metadata[, cols, drop = FALSE]) ||
            any(vapply(x$metadata[, cols, drop = FALSE], function(z) any(!nzchar(as.character(z))), logical(1)))) {
            stop("Population/condition metadata contain missing labels.")
        }
    }
    validate_metadata(s, sender_col)
    validate_metadata(r, receiver_col)
    validate_de <- function(z) {
        needed <- c("Gene", "Subtype", "Condition", "Reference", "logFC", "FDR", "ResultName")
        if (!is.list(z) || !all(c("table", "comparison_info") %in% names(z)) ||
            !all(needed %in% names(z$table)) ||
            !all(c("Subtype", "Condition", "Reference", "ResultName") %in% names(z$comparison_info))) {
            stop("DE inputs must come from prepare_bulk_gene_de().")
        }
        key <- z$comparison_info[, c("Subtype", "Condition", "Reference"), drop = FALSE]
        if (anyDuplicated(key)) stop("Duplicate population/condition/reference contrasts.")
        if (anyDuplicated(z$table[, c("ResultName", "Gene"), drop = FALSE])) stop("Duplicate DE gene symbols.")
    }
    validate_de(sender_de)
    validate_de(receiver_de)
    info <- receiver_de$comparison_info
    info <- info[info$Reference == reference & info$Condition != reference, , drop = FALSE]
    if (!nrow(info)) stop("No receiver contrasts against ", reference)
    senders <- unique(as.character(s$metadata[[sender_col]]))
    # Validate every requested group before making any predictions.
    group_summary <- function(x, population_col, population, condition) {
        take <- as.character(x$metadata[[population_col]]) == population &
            as.character(x$metadata[[condition_col]]) == condition
        n <- sum(take)
        if (n < min_replicates) stop("Insufficient samples: ", population, " / ", condition)
        fraction <- rowMeans(x$cpm[, take, drop = FALSE] >= cpm_cutoff)
        data.frame(Gene = rownames(x$cpm), MeanLogCPM = rowMeans(x$logCPM[, take, drop = FALSE]),
                   Fraction = fraction, Expressed = fraction >= min_fraction, N = n,
                   row.names = rownames(x$cpm))
    }
    sender_summaries <- list()
    for (condition in unique(c(reference, as.character(info$Condition)))) {
        sender_summaries[[condition]] <- setNames(lapply(senders, function(population) {
            group_summary(s, sender_col, population, condition)
        }), senders)
    }
    for (i in seq_len(nrow(info))) {
        group_summary(r, receiver_col, as.character(info$Subtype[i]), reference)
        group_summary(r, receiver_col, as.character(info$Subtype[i]), as.character(info$Condition[i]))
        for (sender in senders) {
            si <- sender_de$comparison_info
            if (sum(si$Subtype == sender & si$Condition == info$Condition[i] & si$Reference == reference) != 1L) {
                stop("Missing sender DE contrast: ", sender, " / ", info$Condition[i], " vs ", reference)
            }
        }
    }
    activities <- sender_evidence <- receptor_evidence <- targets <- qcs <- list()
    gene_sets <- backgrounds <- list()
    bind <- function(z) if (length(z)) { out <- do.call(rbind, z); rownames(out) <- NULL; out } else data.frame()
    add_de <- function(x, de, prefix) {
        j <- match(x$Gene, de$Gene)
        x[[paste0(prefix, "_logFC")]] <- de$logFC[j]
        x[[paste0(prefix, "_FDR")]] <- de$FDR[j]
        x
    }
    for (i in seq_len(nrow(info))) {
        receiver <- as.character(info$Subtype[i])
        condition <- as.character(info$Condition[i])
        result_name <- as.character(info$ResultName[i])
        rn <- group_summary(r, receiver_col, receiver, reference)
        rc <- group_summary(r, receiver_col, receiver, condition)
        rd <- receiver_de$table[receiver_de$table$ResultName == result_name, , drop = FALSE]
        background <- intersect(rd$Gene, rownames(rn)[rn$Expressed | rc$Expressed])
        background <- intersect(background, rownames(ligand_target_matrix))
        receptors <- rownames(rn)[rn$Expressed | rc$Expressed]
        expressed_ligands <- unique(unlist(lapply(senders, function(sender) {
            sn <- sender_summaries[[reference]][[sender]]
            sc <- sender_summaries[[condition]][[sender]]
            rownames(sn)[sn$Expressed | sc$Expressed]
        }), use.names = FALSE))
        potential <- intersect(intersect(lr$Ligand[lr$Receptor %in% receptors], expressed_ligands),
                               colnames(ligand_target_matrix))
        for (direction in directions) {
            key <- paste(result_name, direction, sep = "::")
            significant <- !is.na(rd$FDR) & rd$FDR < fdr_cutoff &
                (if (direction == "up") rd$logFC > logfc_cutoff else rd$logFC < -logfc_cutoff)
            selected <- rd$Gene[significant]
            geneset <- intersect(selected, background)
            gene_sets[[key]] <- geneset
            backgrounds[[key]] <- background
            reason <- if (length(background) < min_background) "insufficient_background" else
                if (length(geneset) < min_targets) "insufficient_targets" else
                if (!length(potential)) "no_potential_ligands" else "ok"
            qcs[[length(qcs) + 1L]] <- data.frame(Receiver = receiver, Condition = condition,
                Reference = reference, Response = direction, ResultName = result_name,
                Selected_DE = length(selected), Targets = length(geneset),
                Excluded_DE = length(setdiff(selected, geneset)), Background = length(background),
                Potential_ligands = length(potential), Status = reason)
            if (verbose) message(receiver, " / ", condition, " / ", direction, ": ", reason,
                                 " (", length(geneset), " targets; ", length(potential), " ligands)")
            if (reason != "ok") next
            if (any(!is.finite(ligand_target_matrix[background, potential, drop = FALSE]))) {
                stop("Non-finite ligand-target weights in requested model subset.")
            }
            a <- as.data.frame(nichenetr::predict_ligand_activities(
                geneset = geneset, background_expressed_genes = background,
                ligand_target_matrix = ligand_target_matrix, potential_ligands = potential, single = TRUE))
            if (!all(c("test_ligand", "aupr_corrected") %in% names(a))) stop("Unexpected NicheNet activity columns.")
            a <- a[order(-a$aupr_corrected, as.character(a$test_ligand), na.last = TRUE), , drop = FALSE]
            a$Ligand <- as.character(a$test_ligand)
            a$Rank <- seq_len(nrow(a))
            a$Receiver <- receiver
            a$Condition <- condition
            a$Reference <- reference
            a$Response <- direction
            a$ResultName <- result_name
            activities[[length(activities) + 1L]] <- a
            for (sender in senders) {
                sn <- sender_summaries[[reference]][[sender]]
                sc <- sender_summaries[[condition]][[sender]]
                present <- a$Ligand %in% rownames(sn)[sn$Expressed | sc$Expressed]
                se <- a[present, , drop = FALSE]
                if (!nrow(se)) next
                se$Sender <- sender
                se$Gene <- se$Ligand
                j <- match(se$Ligand, sn$Gene)
                se$Ligand_mean_logCPM_reference <- sn$MeanLogCPM[j]
                se$Ligand_mean_logCPM_condition <- sc$MeanLogCPM[j]
                se$Ligand_fraction_reference <- sn$Fraction[j]
                se$Ligand_fraction_condition <- sc$Fraction[j]
                se$Ligand_expressed_reference <- sn$Expressed[j]
                se$Ligand_expressed_condition <- sc$Expressed[j]
                sd <- sender_de$table[sender_de$table$Subtype == sender &
                    sender_de$table$Condition == condition & sender_de$table$Reference == reference, , drop = FALSE]
                se <- add_de(se, sd, "Ligand")
                sender_evidence[[length(sender_evidence) + 1L]] <- se
            }
            links <- lr[lr$Ligand %in% a$Ligand & lr$Receptor %in% receptors, , drop = FALSE]
            links$Gene <- links$Receptor
            j <- match(links$Receptor, rn$Gene)
            links$Receptor_mean_logCPM_reference <- rn$MeanLogCPM[j]
            links$Receptor_mean_logCPM_condition <- rc$MeanLogCPM[j]
            links$Receptor_fraction_reference <- rn$Fraction[j]
            links$Receptor_fraction_condition <- rc$Fraction[j]
            links$Receptor_expressed_reference <- rn$Expressed[j]
            links$Receptor_expressed_condition <- rc$Expressed[j]
            links <- add_de(links, rd, "Receptor")
            links$Receiver <- receiver
            links$Condition <- condition
            links$Reference <- reference
            links$Response <- direction
            links$ResultName <- result_name
            receptor_evidence[[length(receptor_evidence) + 1L]] <- links
            for (ligand in head(a$Ligand, top_ligands)) {
                lt <- as.data.frame(nichenetr::get_weighted_ligand_target_links(
                    ligand = ligand, geneset = geneset, ligand_target_matrix = ligand_target_matrix,
                    n = prior_top_n))
                if (!all(c("target", "weight") %in% names(lt))) stop("Unexpected NicheNet target columns.")
                lt <- lt[!is.na(lt$target) & is.finite(lt$weight), , drop = FALSE]
                lt <- head(lt[order(-lt$weight), , drop = FALSE], targets_per_ligand)
                if (!nrow(lt)) next
                lt$Ligand <- ligand
                lt$Gene <- as.character(lt$target)
                lt <- add_de(lt, rd, "Target")
                lt$Receiver <- receiver
                lt$Condition <- condition
                lt$Reference <- reference
                lt$Response <- direction
                lt$ResultName <- result_name
                targets[[length(targets) + 1L]] <- lt
            }
        }
    }
    list(activities = bind(activities), sender_evidence = bind(sender_evidence),
         receptor_evidence = bind(receptor_evidence), targets = bind(targets), qc = bind(qcs),
         gene_sets = gene_sets, backgrounds = backgrounds,
         gene_mapping = list(sender = s$mapping, receiver = r$mapping),
         settings = list(sender_col = sender_col, receiver_col = receiver_col,
             condition_col = condition_col, reference = reference, directions = directions,
             cpm_cutoff = cpm_cutoff, min_fraction = min_fraction, min_replicates = min_replicates,
             fdr_cutoff = fdr_cutoff, logfc_cutoff = logfc_cutoff, min_targets = min_targets,
             min_background = min_background, top_ligands = top_ligands,
             prior_top_n = prior_top_n, targets_per_ligand = targets_per_ligand,
             nichenetr_version = as.character(utils::packageVersion("nichenetr"))))
}


#' Heatmap of receiver-level ligand rankings; missing contexts remain NA
#' No FDR stars: corrected AUPR is a prediction score, not a DE test.
#'
#' @param result Output returned by [run_bulk_nichenet()].
#' @param response Receiver response direction, either `"up"` or `"down"`.
#' @param receiver_order `NULL` or an explicit receiver display order.
#' @param condition_order Explicit condition display order.
#' @param top_n Positive integer limiting ligands by their best corrected AUPR.
#' @param color Heatmap colour vector with at least two colours.
#' @param receiver_colors,condition_colors `NULL` or named annotation colour
#'   vectors covering the displayed receiver and condition levels.
#' @param save `NULL` or a filename written by `pheatmap`.
#' @param width,height Saved heatmap dimensions in inches.
#'
#' @return Invisibly returns a list containing the activity matrix, column
#'   annotation data frame, and `pheatmap` plot object.
#' @export
plot_bulk_nichenet_activity <- function(
    result, response = c("up", "down"), receiver_order = NULL,
    condition_order = c("2W", "1M", "2M"), top_n = 25L,
    color = BULK_NICHENET_ACTIVITY_COLORS,
    receiver_colors = NULL, condition_colors = NULL, save = NULL,
    width = 11, height = 8
) {
    if (!requireNamespace("pheatmap", quietly = TRUE)) stop("Package pheatmap is required.")
    response <- match.arg(response)
    a <- result$activities
    if (!all(c("Receiver", "Condition", "Response", "Ligand", "aupr_corrected") %in% names(a))) {
        stop("No activity results; inspect result$qc.")
    }
    if (length(top_n) != 1L || !is.finite(top_n) || top_n < 1 || top_n != floor(top_n)) stop("Invalid top_n.")
    if (!is.character(color) || length(color) < 2L) stop("color must be a vector of colors.")
    a <- a[a$Response == response, , drop = FALSE]
    if (is.null(receiver_order)) receiver_order <- unique(as.character(result$qc$Receiver))
    if (anyDuplicated(receiver_order) || anyDuplicated(condition_order)) stop("Duplicate display labels.")
    info <- expand.grid(Condition = condition_order, Receiver = receiver_order,
                        stringsAsFactors = FALSE)
    info$Key <- paste(info$Receiver, info$Condition, sep = " / ")
    a$Key <- paste(a$Receiver, a$Condition, sep = " / ")
    a <- a[a$Key %in% info$Key & is.finite(a$aupr_corrected), , drop = FALSE]
    if (!nrow(a)) stop("No finite activity scores for requested contexts.")
    best <- tapply(a$aupr_corrected, a$Ligand, max)
    ligands <- head(names(sort(best, decreasing = TRUE)), top_n)
    mat <- matrix(NA_real_, length(ligands), nrow(info), dimnames = list(ligands, info$Key))
    take <- a$Ligand %in% ligands
    if (anyDuplicated(a[take, c("Ligand", "Key"), drop = FALSE])) stop("Duplicate activity contexts.")
    mat[cbind(match(a$Ligand[take], ligands), match(a$Key[take], info$Key))] <- a$aupr_corrected[take]
    annotation <- info[, c("Receiver", "Condition"), drop = FALSE]
    rownames(annotation) <- info$Key
    anno_colors <- list()
    if (!is.null(receiver_colors)) anno_colors$Receiver <- receiver_colors
    if (!is.null(condition_colors)) anno_colors$Condition <- condition_colors
    if (!length(anno_colors)) anno_colors <- NA
    p <- pheatmap::pheatmap(mat, color = color, cluster_rows = FALSE, cluster_cols = FALSE,
        annotation_col = annotation, annotation_colors = anno_colors, na_col = "#DDDDDD",
        main = paste0("NicheNet corrected AUPR: ASC ", response, " response"),
        border_color = NA, filename = if (is.null(save)) NA else save, width = width, height = height)
    invisible(list(matrix = mat, annotation = annotation, plot = p))
}


#' General gene-name heatmap from prepare_bulk_expression() output
#' Uses existing normalized logCPM; never recalculates normalization or DE.
#' Means are means of logCPM, calculated before optional row standardization.
#' Duplicate symbols use highest mean logCPM across all input samples.
#' color accepts a color vector or a numeric-to-color function (colorRamp2).
#'
#' @param bulk A prepared expression object returned by
#'   [prepare_bulk_expression()].
#' @param genes Character vector of requested gene symbols in display order.
#' @param gene_col Gene-symbol column in `bulk$genes`.
#' @param samples `NULL` for all samples or a character vector of sample IDs.
#' @param column_mode `"samples"` for individual columns or `"mean"` for
#'   metadata-group means.
#' @param group_by Metadata columns defining mean-expression groups.
#' @param column_order Named list defining level order for grouping variables.
#' @param annotation_cols Metadata columns displayed above sample columns.
#' @param annotation_colors `NULL` or a named list of annotation colour maps.
#' @param annotation_row `NULL` or a data frame aligned to resolved gene rows.
#' @param scale Either `"row"` for gene-wise z-scores or `"none"` for logCPM.
#' @param cluster_rows,cluster_cols Logical scalars controlling hierarchical
#'   clustering of rows and columns.
#' @param distance Correlation or Euclidean clustering distance.
#' @param correlation_method Pearson or Spearman method used for correlation
#'   distance.
#' @param clustering_method Linkage method passed to [stats::hclust()].
#' @param color A colour vector or numeric-to-colour mapping function.
#' @param value_limit `NULL` or a positive symmetric colour-scale limit.
#' @param show_colnames Logical scalar. Whether to display column labels.
#' @param fontsize_row,fontsize_col Row and column label sizes.
#' @param title `NULL` or a heatmap title.
#' @param width,height Saved figure dimensions in inches; `NULL` height adapts
#'   to the number of genes.
#' @param save `NULL` or a PDF, PNG, TIFF, JPEG, or BMP output path.
#' @param legend_extra_width_mm Non-negative extra width reserved for legends.
#' @param genes_of_interest `NULL` or requested genes to emphasize in row labels.
#' @param show_rownames Logical scalar. Whether to display gene labels.
#' @param show_row_dendrogram,show_col_dendrogram Logical scalars controlling
#'   dendrogram visibility independently of clustering.
#'
#' @return Invisibly returns a list containing the `pheatmap` object and, when
#'   requested and computable, row and column `hclust` trees.
#' @export
plot_bulk_expression_heatmap <- function(
    bulk,
    genes,
    gene_col = "gene_name",
    samples = NULL,
    column_mode = c("samples", "mean"),
    group_by = NULL,
    column_order = list(),
    annotation_cols = group_by,
    annotation_colors = NULL,
    annotation_row = NULL,
    scale = c("row", "none"),
    cluster_rows = TRUE,
    cluster_cols = FALSE,
    distance = c("correlation", "euclidean"),
    correlation_method = c("pearson", "spearman"),
    clustering_method = "ward.D2",
    color = BULK_ACTIVITY_DIVERGING_COLORS,
    value_limit = NULL,
    show_colnames = TRUE,
    fontsize_row = 9,
    fontsize_col = 9,
    title = NULL,
    width = 10,
    height = NULL,
    save = NULL,
    legend_extra_width_mm = 8,
    genes_of_interest = NULL,
    show_rownames = TRUE,
    show_row_dendrogram = TRUE,
    show_col_dendrogram = TRUE
) {

    if (!requireNamespace("pheatmap", quietly = TRUE)) {
        stop("Package pheatmap is required.")
    }

    column_mode <- match.arg(column_mode)
    scale <- match.arg(scale)
    distance <- match.arg(distance)
    correlation_method <- match.arg(correlation_method)

    if (!clustering_method %in% c(
        "ward.D", "ward.D2", "single", "complete",
        "average", "mcquitty", "median", "centroid"
    )) {
        stop("Invalid clustering_method.")
    }

    for (flag in list(
        cluster_rows, cluster_cols, show_colnames, show_rownames,
        show_row_dendrogram, show_col_dendrogram
    )) {
        if (!is.logical(flag) || length(flag) != 1L || is.na(flag)) {
            stop("Clustering/display flags must be TRUE/FALSE.")
        }
    }

    if (
        !is.character(genes) ||
        !length(genes) ||
        anyNA(genes) ||
        any(!nzchar(trimws(genes)))
    ) {
        stop("genes must be a nonempty character vector of gene names.")
    }

    genes <- unique(trimws(genes))

    # Optional highlighting; these genes must also be included in `genes`.
    # A character vector or a list of character vectors is accepted.
    if (!is.null(genes_of_interest)) {
        genes_of_interest <- unlist(genes_of_interest, use.names = FALSE)
        if (!is.character(genes_of_interest) ||
            anyNA(genes_of_interest) ||
            any(!nzchar(trimws(genes_of_interest)))) {
            stop("genes_of_interest must contain nonempty gene names.")
        }
        genes_of_interest <- unique(trimws(genes_of_interest))
    }

    if (
        !is.numeric(width) ||
        length(width) != 1L ||
        !is.finite(width) ||
        width <= 0
    ) {
        stop("width must be a positive number in inches.")
    }

    if (!is.null(height)) {
        if (
            !is.numeric(height) ||
            length(height) != 1L ||
            !is.finite(height) ||
            height <= 0
        ) {
            stop("height must be a positive number in inches.")
        }
    }

    if (
        !is.numeric(legend_extra_width_mm) ||
        length(legend_extra_width_mm) != 1L ||
        !is.finite(legend_extra_width_mm) ||
        legend_extra_width_mm < 0
    ) {
        stop("legend_extra_width_mm must be a nonnegative number.")
    }

    if (!is.null(save)) {
        if (
            !is.character(save) ||
            length(save) != 1L ||
            is.na(save) ||
            !nzchar(save)
        ) {
            stop("save must be a single file path.")
        }

        extension <- tolower(tools::file_ext(save))

        if (!extension %in% c(
            "pdf", "png", "tiff", "tif", "jpeg", "jpg", "bmp"
        )) {
            stop(
                "save must end in .pdf, .png, .tiff, ",
                ".tif, .jpeg, .jpg or .bmp."
            )
        }
    }

    # Validate expression data and annotation
    if (!all(c("logCPM", "metadata", "genes") %in% names(bulk))) {
        stop("Use prepare_bulk_expression() output.")
    }

    x <- bulk$logCPM

    if (
        !is.matrix(x) ||
        !is.numeric(x) ||
        any(!is.finite(x)) ||
        is.null(rownames(x)) ||
        is.null(colnames(x)) ||
        anyDuplicated(rownames(x)) ||
        anyDuplicated(colnames(x))
    ) {
        stop("Invalid logCPM matrix.")
    }

    if (
        !gene_col %in% names(bulk$genes) ||
        !all(rownames(x) %in% rownames(bulk$genes)) ||
        anyDuplicated(rownames(bulk$genes))
    ) {
        stop("Invalid gene annotation alignment.")
    }

    meta <- as.data.frame(bulk$metadata)

    if (
        anyDuplicated(rownames(meta)) ||
        !all(colnames(x) %in% rownames(meta))
    ) {
        stop("Metadata sample IDs do not match.")
    }

    # Select and order samples
    if (is.null(samples)) {
        samples <- colnames(x)
    }

    if (
        !is.character(samples) ||
        !length(samples) ||
        anyNA(samples) ||
        anyDuplicated(samples) ||
        !all(samples %in% colnames(x))
    ) {
        stop("samples must contain unique, available sample IDs.")
    }

    meta <- meta[samples, , drop = FALSE]

    if (column_mode == "mean" && !length(group_by)) {
        stop("Mean columns require group_by.")
    }

    if (
        !is.list(column_order) ||
        (
            length(column_order) &&
            (
                is.null(names(column_order)) ||
                anyDuplicated(names(column_order)) ||
                any(!nzchar(names(column_order)))
            )
        )
    ) {
        stop("column_order must be a named list of metadata level orders.")
    }

    needed <- unique(c(
        group_by,
        annotation_cols,
        names(column_order)
    ))

    if (!all(needed %in% names(meta))) {
        stop(
            "Missing metadata columns: ",
            paste(setdiff(needed, names(meta)), collapse = ", ")
        )
    }

    for (column in unique(c(group_by, names(column_order)))) {
        if (anyNA(meta[[column]])) {
            stop("Missing grouping/ordering labels in ", column)
        }
    }

    for (column in names(column_order)) {

        levels <- as.character(column_order[[column]])

        if (
            !length(levels) ||
            anyNA(levels) ||
            anyDuplicated(levels) ||
            !all(as.character(meta[[column]]) %in% levels)
        ) {
            stop("Incomplete or invalid column_order for ", column)
        }

        meta[[column]] <- factor(
            as.character(meta[[column]]),
            levels = levels
        )
    }

    order_cols <- unique(c(names(column_order), group_by))

    if (length(order_cols)) {
        ord <- do.call(
            order,
            c(
                unname(as.list(meta[, order_cols, drop = FALSE])),
                list(na.last = TRUE)
            )
        )

        meta <- meta[ord, , drop = FALSE]
    }

    # Match gene symbols
    # For duplicated symbols, retain the gene ID with highest mean logCPM
    symbols <- trimws(
        as.character(bulk$genes[rownames(x), gene_col])
    )

    idx <- which(!is.na(symbols) & symbols %in% genes)

    idx <- idx[
        order(-rowMeans(x)[idx], rownames(x)[idx])
    ]

    idx <- idx[!duplicated(symbols[idx])]

    missing <- setdiff(genes, symbols[idx])

    if (length(missing)) {
        warning(
            "Genes not found: ",
            paste(missing, collapse = ", "),
            call. = FALSE
        )
    }

    if (!length(idx)) {
        stop("None of the requested gene names were found.")
    }

    idx <- idx[
        match(
            genes[genes %in% symbols[idx]],
            symbols[idx]
        )
    ]

    mapping <- data.frame(
        Gene = symbols[idx],
        GeneID = rownames(x)[idx]
    )

    mat <- x[idx, rownames(meta), drop = FALSE]
    rownames(mat) <- symbols[idx]

    sample_groups <- data.frame(
        Sample = rownames(meta),
        Column = rownames(meta)
    )

    # Optionally average samples within metadata groups
    if (column_mode == "mean") {

        codes <- lapply(
            meta[, group_by, drop = FALSE],
            function(z) {
                match(as.character(z), unique(as.character(z)))
            }
        )

        key <- do.call(
            interaction,
            c(codes, list(drop = TRUE, lex.order = TRUE))
        )

        groups <- unique(as.character(key))

        positions <- lapply(
            groups,
            function(z) which(as.character(key) == z)
        )

        mat <- do.call(
            cbind,
            lapply(
                positions,
                function(j) {
                    rowMeans(mat[, j, drop = FALSE])
                }
            )
        )

        rownames(mat) <- mapping$Gene

        labels <- vapply(
            positions,
            function(j) {
                paste(
                    as.character(
                        unlist(meta[j[1], group_by, drop = FALSE])
                    ),
                    collapse = " / "
                )
            },
            character(1)
        )

        labels <- make.unique(labels)
        colnames(mat) <- labels

        for (column in annotation_cols) {

            varies <- vapply(
                positions,
                function(j) {
                    length(unique(meta[[column]][j])) != 1L
                },
                logical(1)
            )

            if (any(varies)) {
                stop(
                    "Annotation ", column,
                    " varies within groups; include it in ",
                    "group_by or remove it."
                )
            }
        }

        sample_groups$Column <- labels[
            match(as.character(key), groups)
        ]

        meta <- meta[
            vapply(positions, `[`, integer(1), 1L),
            ,
            drop = FALSE
        ]

        rownames(meta) <- labels
    }

    expression_matrix <- mat

    # Remove constant genes when scaling/correlation requires variation
    constant <- if (ncol(mat) > 1L) {
        rownames(mat)[apply(mat, 1, stats::sd) == 0]
    } else {
        character()
    }

    if (
        scale == "row" ||
        (cluster_rows && distance == "correlation")
    ) {
        if (length(constant)) {
            warning(
                "Constant genes excluded: ",
                paste(constant, collapse = ", "),
                call. = FALSE
            )

            mat <- mat[
                !rownames(mat) %in% constant,
                ,
                drop = FALSE
            ]
        }
    }

    if (!nrow(mat)) {
        stop("No variable genes remain for this heatmap.")
    }

    # Row z-scores
    if (scale == "row") {

        if (ncol(mat) < 2L) {
            stop("Row scaling requires at least two columns.")
        }

        mat <- t(base::scale(t(mat)))
    }

    # Construct clustering trees
    make_tree <- function(z, enabled) {

        if (!enabled || nrow(z) < 2L) {
            return(FALSE)
        }

        if (distance == "euclidean") {

            d <- stats::dist(z)

        } else {

            if (
                ncol(z) < 2L ||
                any(apply(z, 1, stats::sd) == 0)
            ) {
                warning(
                    "Correlation clustering disabled for profiles ",
                    "with insufficient variation.",
                    call. = FALSE
                )

                return(FALSE)
            }

            rho <- stats::cor(
                t(z),
                method = correlation_method
            )

            dmat <- 1 - rho
            dmat[dmat < 0] <- 0
            diag(dmat) <- 0

            d <- stats::as.dist(dmat)
        }

        if (any(!is.finite(d))) {
            stop("Non-finite clustering distances.")
        }

        stats::hclust(d, method = clustering_method)
    }

    row_tree <- make_tree(mat, cluster_rows)
    col_tree <- make_tree(t(mat), cluster_cols)

    # Color limits
    if (!is.null(value_limit)) {

        if (
            !is.numeric(value_limit) ||
            length(value_limit) != 1L ||
            !is.finite(value_limit) ||
            value_limit <= 0
        ) {
            stop("Invalid value_limit.")
        }

        limits <- c(-value_limit, value_limit)

    } else {

        limits <- range(mat)
    }

    if (diff(limits) == 0) {
        limits <- limits + c(-0.5, 0.5)
    }

    if (is.function(color)) {
        color <- color(
            seq(limits[1], limits[2], length.out = 100)
        )
    }

    if (
        !is.character(color) ||
        length(color) < 2L ||
        anyNA(color)
    ) {
        stop("Supply a color vector or color function.")
    }

    grDevices::col2rgb(color)

    # Clip displayed values only; clustering uses the unclipped matrix
    displayed <- mat
    displayed[] <- pmax(
        limits[1],
        pmin(limits[2], mat)
    )

    # Align row annotations
    if (!is.null(annotation_row)) {

        if (
            !is.data.frame(annotation_row) ||
            anyDuplicated(rownames(annotation_row)) ||
            !all(rownames(mat) %in% rownames(annotation_row))
        ) {
            stop(
                "annotation_row must have gene-name rownames ",
                "covering plotted genes."
            )
        }

        annotation_row <- annotation_row[
            rownames(mat),
            ,
            drop = FALSE
        ]
    }

    anno <- if (length(annotation_cols)) {
        meta[, annotation_cols, drop = FALSE]
    } else {
        NA
    }

    if (is.null(height)) {
        height <- max(4, 2 + 0.18 * nrow(mat))
    }

    # An interest list overrides show_rownames: only matching genes are labelled.
    interest_provided <- !is.null(genes_of_interest)
    row_labels_to_show <- rownames(mat)
    if (interest_provided) {
        row_labels_to_show[!rownames(mat) %in% genes_of_interest] <- ""
    }

    # Build without drawing/exporting, so the legend can be adjusted first
    p <- pheatmap::pheatmap(
        displayed,
        scale = "none",
        color = color,
        breaks = seq(
            limits[1],
            limits[2],
            length.out = length(color) + 1L
        ),
        cluster_rows = row_tree,
        cluster_cols = col_tree,
        treeheight_row = if (show_row_dendrogram) 50 else 0,
        treeheight_col = if (show_col_dendrogram) 50 else 0,
        show_rownames = if (interest_provided) TRUE else show_rownames,
        labels_row = row_labels_to_show,
        annotation_col = anno,
        annotation_row = if (is.null(annotation_row)) {
            NA
        } else {
            annotation_row
        },
        annotation_colors = if (is.null(annotation_colors)) {
            NA
        } else {
            annotation_colors
        },
        border_color = NA,
        show_colnames = show_colnames,
        fontsize_row = fontsize_row,
        fontsize_col = fontsize_col,
        main = if (is.null(title)) NA else title,
        filename = NA,
        silent = TRUE
    )

    # Colour the labels in their FINAL displayed order, after clustering.
    # Editing the gtable ensures the colours are preserved in saved files.
    gt <- p$gtable
    if (interest_provided) {
        row_label_idx <- which(gt$layout$name == "row_names")
        if (length(row_label_idx) != 1L) {
            stop("Could not locate the heatmap row labels.")
        }
        row_labels <- gt$grobs[[row_label_idx]]
        row_labels$gp$col <- ifelse(
            as.character(row_labels$label) %in% genes_of_interest,
            "red",
            "black"
        )
        gt$grobs[[row_label_idx]] <- row_labels
    }

    # Reserve additional width for the annotation legend

    legend_col <- unique(
        gt$layout$l[gt$layout$name == "annotation_legend"]
    )

    matrix_col <- unique(
        gt$layout$l[gt$layout$name == "matrix"]
    )

    if (
        legend_extra_width_mm > 0 &&
        length(legend_col) == 1L &&
        length(matrix_col) == 1L &&
        legend_col != matrix_col
    ) {

        extra_space <- grid::unit(
            legend_extra_width_mm,
            "mm"
        )

        gt$widths[legend_col] <-
            gt$widths[legend_col] + extra_space

        gt$widths[matrix_col] <-
            gt$widths[matrix_col] - extra_space
    }

    p$gtable <- gt

    # Export the adjusted layout
    if (!is.null(save)) {

        export_plot <- function() {

            switch(
                extension,
                pdf = grDevices::pdf(
                    file = save,
                    width = width,
                    height = height,
                    useDingbats = FALSE
                ),
                png = grDevices::png(
                    filename = save,
                    width = width,
                    height = height,
                    units = "in",
                    res = 300
                ),
                tiff =,
                tif = grDevices::tiff(
                    filename = save,
                    width = width,
                    height = height,
                    units = "in",
                    res = 300,
                    compression = "lzw"
                ),
                jpeg =,
                jpg = grDevices::jpeg(
                    filename = save,
                    width = width,
                    height = height,
                    units = "in",
                    res = 300,
                    quality = 100
                ),
                bmp = grDevices::bmp(
                    filename = save,
                    width = width,
                    height = height,
                    units = "in",
                    res = 300
                )
            )

            on.exit(grDevices::dev.off(), add = TRUE)

            grid::grid.newpage()
            grid::grid.draw(gt)
        }

        export_plot()

    } else {

        grid::grid.newpage()
        grid::grid.draw(gt)
    }

    # Return only the plot and the requested clustering results.
    # Trees are hclust objects: use cutree() to choose the number of groups.
    # NULL means clustering was requested but could not be computed.
    out <- list(plot = p)
    if (cluster_rows) {
        out["row_tree"] <- list(
            if (inherits(row_tree, "hclust")) row_tree else NULL
        )
    }
    if (cluster_cols) {
        out["column_tree"] <- list(
            if (inherits(col_tree, "hclust")) col_tree else NULL
        )
    }
    invisible(out)
}

# =============================================================================
# Prepare ligand–receptor evidence for plotting
# =============================================================================

#' Prepare NicheNet ligand-receptor evidence for plotting
#'
#' Join ranked ligand activities, sender availability, and receiver receptor
#' evidence for one receiver and response direction across selected senders and
#' conditions. Only links involving the top-ranked ligands are retained.
#'
#' @param result Output returned by [run_bulk_nichenet()].
#' @param receiver Single receiver population to retain.
#' @param response Receiver response direction, either `"up"` or `"down"`.
#' @param senders `NULL` for all available senders or a character vector of
#'   sender populations.
#' @param conditions Character vector of experimental conditions.
#' @param top_n Positive integer number of ranked ligands retained per context.
#'
#' @return A long data frame containing ligand-receptor pairs, context keys,
#'   activity rank and corrected AUPR, sender/receiver expression availability,
#'   log-fold changes, adjusted p-values, and a printable `Pair` label.
#' @export
prepare_bulk_nichenet_lr_plot_data <- function(
    result,
    receiver,
    response = c("up", "down"),
    senders = NULL,
    conditions = c("2W", "1M", "2M"),
    top_n = 10
) {

    response <- match.arg(response)

    if (!is.character(receiver) || length(receiver) != 1L ||
        is.na(receiver) || !nzchar(receiver)) {
        stop("Specify one ASC receiver label.")
    }

    if (!is.numeric(top_n) || length(top_n) != 1L ||
        !is.finite(top_n) || top_n < 1 || top_n != floor(top_n)) {
        stop("top_n must be a positive integer.")
    }

    if (!length(conditions) || anyNA(conditions) ||
        anyDuplicated(conditions)) {
        stop("Provide unique condition labels.")
    }

    keys <- c(
        "Ligand", "Receiver", "Condition",
        "Reference", "Response", "ResultName"
    )

    sender_columns <- c(
        keys, "Sender", "Rank", "aupr_corrected",
        "Ligand_mean_logCPM_condition",
        "Ligand_expressed_reference",
        "Ligand_expressed_condition",
        "Ligand_logFC", "Ligand_FDR"
    )

    receptor_columns <- c(
        keys, "Receptor",
        "Receptor_mean_logCPM_condition",
        "Receptor_expressed_reference",
        "Receptor_expressed_condition",
        "Receptor_logFC", "Receptor_FDR"
    )

    se <- result$sender_evidence
    re <- result$receptor_evidence

    if (!is.data.frame(se) ||
        !all(sender_columns %in% names(se))) {
        stop("Missing fields in result$sender_evidence.")
    }

    if (!is.data.frame(re) ||
        !all(receptor_columns %in% names(re))) {
        stop("Missing fields in result$receptor_evidence.")
    }

    if (is.null(senders)) {
        senders <- unique(as.character(se$Sender))
    }

    if (!length(senders) || anyNA(senders) || anyDuplicated(senders)) {
        stop("Provide unique sender labels.")
    }

    se <- se[
        se$Receiver == receiver &
            se$Response == response &
            se$Condition %in% conditions &
            se$Sender %in% senders &
            !is.na(se$Rank) &
            se$Rank <= top_n,
        sender_columns,
        drop = FALSE
    ]

    re <- re[
        re$Receiver == receiver &
            re$Response == response &
            re$Condition %in% conditions,
        receptor_columns,
        drop = FALSE
    ]

    if (!nrow(se) || !nrow(re)) {
        stop(
            "No matching evidence. Check receiver, response, ",
            "sender labels, conditions, and top_n."
        )
    }

    if (anyDuplicated(se[, c(keys, "Sender"), drop = FALSE])) {
        stop("Duplicate sender evidence identifiers.")
    }

    if (anyDuplicated(re[, c(keys, "Receptor"), drop = FALSE])) {
        stop("Duplicate receptor evidence identifiers.")
    }

    # Each ligand can connect to several receptors and several ATM senders.
    out <- merge(
        se,
        re,
        by = keys,
        all = FALSE,
        sort = FALSE
    )

    if (!nrow(out)) {
        stop("No ligand–receptor links matched the selected sender evidence.")
    }

    numeric_columns <- c(
        "Rank", "aupr_corrected",
        "Ligand_mean_logCPM_condition",
        "Receptor_mean_logCPM_condition",
        "Ligand_logFC", "Receptor_logFC",
        "Ligand_FDR", "Receptor_FDR"
    )

    if (!all(vapply(out[numeric_columns], is.numeric, logical(1)))) {
        stop("Scores, expression, logFC, and FDR fields must be numeric.")
    }

    out$Pair <- paste(out$Ligand, out$Receptor, sep = " → ")

    out
}


# =============================================================================
# Dot plot: separate ligand and receptor expression evidence over HFD
# =============================================================================

#' Plot NicheNet ligand-receptor expression evidence as paired dot panels
#'
#' Display sender ligand and receiver receptor expression evidence for the
#' top-ranked ligand-receptor pairs, with dot size representing expression and
#' colour representing differential-expression effect.
#'
#' @param result Output returned by [run_bulk_nichenet()].
#' @param receiver Single receiver population to plot.
#' @param response Receiver response direction, either `"up"` or `"down"`.
#' @param sender_order,condition_order Explicit sender and condition orders.
#' @param top_n Positive integer number of ranked ligands retained per context.
#' @param fdr_cutoff Numeric FDR threshold used to distinguish supported DE
#'   evidence in the plotting data.
#' @param logfc_limit `NULL` or a positive symmetric colour-scale limit.
#' @param dot_size_range Numeric length-two vector giving minimum and maximum
#'   dot sizes.
#' @param color Three-colour vector for negative, neutral, and positive logFC.
#' @param fontsize Base ggplot2 font size.
#' @param width,height Saved figure dimensions in inches; `NULL` height adapts
#'   to the number of pairs and senders.
#' @param save `NULL` or a figure output path.
#' @param draw Logical scalar. Whether to print the plot on the active device.
#'
#' @return Invisibly returns a list containing the ggplot object, long plotting
#'   data, joined ligand-receptor evidence, and displayed pair order.
#' @export
plot_bulk_nichenet_lr_dotplot <- function(
    result,
    receiver,
    response = c("up", "down"),
    sender_order = c("pATM", "cATM", "sATM"),
    condition_order = c("2W", "1M", "2M"),
    top_n = 10,

    fdr_cutoff = 0.05,
    logfc_limit = NULL,
    dot_size_range = c(1.5, 6),

    color = BULK_SIGNALING_DIVERGING_COLORS,

    fontsize = 10,
    width = 11,
    height = NULL,
    save = NULL,
    draw = TRUE
) {

    if (!requireNamespace("ggplot2", quietly = TRUE)) {
        stop("Package ggplot2 is required.")
    }

    response <- match.arg(response)

    if (!is.numeric(fdr_cutoff) || length(fdr_cutoff) != 1L ||
        !is.finite(fdr_cutoff) || fdr_cutoff < 0 || fdr_cutoff > 1) {
        stop("Invalid fdr_cutoff.")
    }

    if (length(dot_size_range) != 2L ||
        any(!is.finite(dot_size_range)) ||
        any(dot_size_range <= 0) ||
        dot_size_range[1] > dot_size_range[2]) {
        stop("Invalid dot_size_range.")
    }

    if (!is.character(color) || length(color) < 2L) {
        stop("Provide a vector of heatmap colors.")
    }

    invisible(grDevices::col2rgb(color))

    lr <- prepare_bulk_nichenet_lr_plot_data(
        result = result,
        receiver = receiver,
        response = response,
        senders = sender_order,
        conditions = condition_order,
        top_n = top_n
    )

    # Order pairs by their highest ligand activity across selected conditions.
    pair_score <- tapply(
        lr$aupr_corrected,
        lr$Pair,
        function(z) {
            z <- z[is.finite(z)]
            if (length(z)) max(z) else -Inf
        }
    )

    pair_order <- names(pair_score)[
        order(-pair_score, names(pair_score))
    ]

    # Two evidence panels, retaining the same ligand–receptor row identifiers.
    ligand_data <- lr
    ligand_data$Evidence <- "ATM ligand"
    ligand_data$LogFC <- ligand_data$Ligand_logFC
    ligand_data$FDR <- ligand_data$Ligand_FDR
    ligand_data$MeanLogCPM <- ligand_data$Ligand_mean_logCPM_condition

    receptor_data <- lr
    receptor_data$Evidence <- "ASC receptor"
    receptor_data$LogFC <- receptor_data$Receptor_logFC
    receptor_data$FDR <- receptor_data$Receptor_FDR
    receptor_data$MeanLogCPM <- receptor_data$Receptor_mean_logCPM_condition

    plot_data <- rbind(ligand_data, receptor_data)

    plot_data$Pair <- factor(
        plot_data$Pair,
        levels = rev(pair_order)
    )

    plot_data$Condition <- factor(
        plot_data$Condition,
        levels = condition_order
    )

    plot_data$Sender <- factor(
        plot_data$Sender,
        levels = sender_order
    )

    plot_data$Evidence <- factor(
        plot_data$Evidence,
        levels = c("ATM ligand", "ASC receptor")
    )

    plot_data$Significant <- factor(
        ifelse(
            !is.na(plot_data$FDR) &
                plot_data$FDR < fdr_cutoff,
            "Yes",
            "No / not tested"
        ),
        levels = c("No / not tested", "Yes")
    )

    plot_data$LogFC[!is.finite(plot_data$LogFC)] <- NA_real_

    if (is.null(logfc_limit)) {
        finite_fc <- plot_data$LogFC[is.finite(plot_data$LogFC)]
        logfc_limit <- if (length(finite_fc)) max(abs(finite_fc)) else 1
        if (logfc_limit == 0) logfc_limit <- 1
    }

    if (!is.numeric(logfc_limit) || length(logfc_limit) != 1L ||
        !is.finite(logfc_limit) || logfc_limit <= 0) {
        stop("logfc_limit must be positive.")
    }

    # Clip color values only; original logFC remains in returned data.
    plot_data$PlotLogFC <- pmax(
        -logfc_limit,
        pmin(logfc_limit, plot_data$LogFC)
    )

    p <- ggplot2::ggplot(
        plot_data,
        ggplot2::aes(
            x = Condition,
            y = Pair
        )
    ) +
        ggplot2::geom_point(
            ggplot2::aes(
                fill = PlotLogFC,
                size = MeanLogCPM,
                colour = Significant
            ),
            shape = 21,
            stroke = 0.65
        ) +
        ggplot2::facet_grid(
            Sender ~ Evidence,
            drop = FALSE
        ) +
        ggplot2::scale_fill_gradientn(
            colours = color,
            limits = c(-logfc_limit, logfc_limit),
            na.value = "#D9D9D9",
            name = "Gene logFC"
        ) +
        ggplot2::scale_size_continuous(
            range = dot_size_range,
            name = "Mean log2 CPM\n(HFD condition)"
        ) +
        ggplot2::scale_colour_manual(
            values = c(
                "No / not tested" = "#B8B8B8",
                "Yes" = "#000000"
            ),
            name = paste0("Gene FDR < ", fdr_cutoff)
        ) +
        ggplot2::scale_x_discrete(drop = FALSE) +
        ggplot2::labs(
            x = NULL,
            y = "Ligand → receptor",
            title = paste0(
                receiver, ": ", response, " response"
            ),
            subtitle = paste0(
                "Top ", top_n,
                " ligands per condition by NicheNet rank; ",
                "color shows gene expression change"
            )
        ) +
        ggplot2::theme_classic(base_size = fontsize) +
        ggplot2::theme(
            panel.grid = ggplot2::element_blank(),
            panel.border = ggplot2::element_rect(
                colour = "black",
                fill = NA,
                linewidth = 0.4
            ),
            strip.background = ggplot2::element_rect(
                fill = "#F3F3F3",
                colour = "black"
            ),
            axis.text.x = ggplot2::element_text(
                angle = 45,
                hjust = 1
            ),
            axis.text.y = ggplot2::element_text(
                colour = "black"
            ),
            legend.position = "right"
        )

    if (is.null(height)) {
        height <- max(
            6,
            2 + length(sender_order) * (0.18 * length(pair_order) + 0.7)
        )
    }

    if (!is.null(save)) {

        dir.create(
            dirname(save),
            recursive = TRUE,
            showWarnings = FALSE
        )

        ggplot2::ggsave(
            filename = save,
            plot = p,
            width = width,
            height = height,
            units = "in",
            dpi = 300,
            limitsize = FALSE
        )
    }

    if (draw) print(p)

    invisible(
        list(
            plot = p,
            data = plot_data,
            lr_evidence = lr,
            pair_order = pair_order
        )
    )
}


# =============================================================================
# Connectivity heatmap for one ASC subtype and one HFD condition
# =============================================================================

#' Plot NicheNet ligand-receptor prior connectivity
#'
#' Build a binary ligand-by-receptor matrix for one receiver, condition, and
#' response direction, with row annotations showing which sender populations
#' meet the requested ligand-availability rule.
#'
#' @param result Output returned by [run_bulk_nichenet()].
#' @param receiver Single receiver population to display.
#' @param condition Single experimental condition to display.
#' @param response Receiver response direction, either `"up"` or `"down"`.
#' @param sender_order Explicit sender-population order.
#' @param sender_colors Named colour vector covering `sender_order`.
#' @param top_n Positive integer number of ranked ligands retained.
#' @param availability `"condition"` to require condition-specific sender
#'   expression or `"either"` to allow reference or condition expression.
#' @param color Two-colour vector for absent and present prior links.
#' @param fontsize_row,fontsize_col Heatmap row and column label sizes.
#' @param width,height Saved heatmap dimensions in inches; `NULL` height adapts
#'   to the number of ligand rows.
#' @param save `NULL` or a filename written by `pheatmap`.
#' @param draw Logical scalar. Whether to draw the heatmap on the active device.
#'
#' @return Invisibly returns a list containing the `pheatmap` object, binary
#'   connectivity matrix, sender-availability row annotation, joined evidence,
#'   and the selected availability rule.
#' @export
plot_bulk_nichenet_lr_connectivity <- function(
    result,
    receiver,
    condition,
    response = c("up", "down"),

    sender_order = c("pATM", "cATM", "sATM"),
    sender_colors = BULK_NICHENET_SENDER_COLORS,

    top_n = 10,
    availability = c("condition", "either"),

    color = BULK_NICHENET_CONNECTIVITY_COLORS,
    fontsize_row = 10,
    fontsize_col = 10,
    width = 10,
    height = NULL,
    save = NULL,
    draw = TRUE
) {

    if (!requireNamespace("pheatmap", quietly = TRUE)) {
        stop("Package pheatmap is required.")
    }

    response <- match.arg(response)
    availability <- match.arg(availability)

    if (!is.character(condition) || length(condition) != 1L ||
        is.na(condition) || !nzchar(condition)) {
        stop("Specify one condition.")
    }

    sender_colors <- unlist(sender_colors)

    if (anyDuplicated(names(sender_colors)) ||
        !all(sender_order %in% names(sender_colors))) {
        stop("sender_colors must have unique names covering sender_order.")
    }

    if (!is.character(color) || length(color) != 2L || anyNA(color)) {
        stop("Provide two colors: no link, prior link.")
    }

    invisible(grDevices::col2rgb(c(color, sender_colors)))

    lr <- prepare_bulk_nichenet_lr_plot_data(
        result = result,
        receiver = receiver,
        response = response,
        senders = sender_order,
        conditions = condition,
        top_n = top_n
    )

    as_flag <- function(z) {
        z <- as.logical(z)
        !is.na(z) & z
    }

    if (availability == "condition") {

        ligand_available <- as_flag(
            lr$Ligand_expressed_condition
        )

        receptor_available <- as_flag(
            lr$Receptor_expressed_condition
        )

    } else {

        ligand_available <- (
            as_flag(lr$Ligand_expressed_condition) |
                as_flag(lr$Ligand_expressed_reference)
        )

        receptor_available <- (
            as_flag(lr$Receptor_expressed_condition) |
                as_flag(lr$Receptor_expressed_reference)
        )
    }

    lr <- lr[
        ligand_available & receptor_available,
        ,
        drop = FALSE
    ]

    if (!nrow(lr)) {
        stop(
            "No links satisfy the selected availability rule. ",
            "Try availability = 'either' or increase top_n."
        )
    }

    ligand_rank <- tapply(
        lr$Rank,
        lr$Ligand,
        min
    )

    ligands <- names(ligand_rank)[
        order(ligand_rank, names(ligand_rank))
    ]

    receptors <- sort(unique(as.character(lr$Receptor)))

    mat <- matrix(
        0,
        nrow = length(ligands),
        ncol = length(receptors),
        dimnames = list(ligands, receptors)
    )

    pairs <- unique(lr[, c("Ligand", "Receptor")])

    mat[
        cbind(
            match(pairs$Ligand, ligands),
            match(pairs$Receptor, receptors)
        )
    ] <- 1

    # Ligand activity is one value per ligand/receiver response,
    # shared across the possible ATM sources.
    activity <- vapply(
        ligands,
        function(ligand) {
            values <- unique(
                lr$aupr_corrected[lr$Ligand == ligand]
            )

            if (length(values) != 1L) {
                stop("Inconsistent ligand activity values for ", ligand)
            }

            values
        },
        numeric(1)
    )

    ann_row <- data.frame(
        Activity = activity,
        row.names = ligands
    )

    ann_colors <- list()

    for (sender in sender_order) {

        available_ligands <- unique(
            lr$Ligand[lr$Sender == sender]
        )

        annotation_name <- paste0("Source_", sender)

        ann_row[[annotation_name]] <- factor(
            ifelse(
                ligands %in% available_ligands,
                "Yes",
                "No"
            ),
            levels = c("No", "Yes")
        )

        ann_colors[[annotation_name]] <- c(
            No = "#F0F0F0",
            Yes = unname(sender_colors[sender])
        )
    }

    if (is.null(height)) {
        height <- max(4, 2 + 0.25 * length(ligands))
    }

    args <- list(
        mat = mat,
        color = color,
        breaks = c(-0.5, 0.5, 1.5),

        cluster_rows = FALSE,
        cluster_cols = FALSE,

        annotation_row = ann_row,
        annotation_colors = ann_colors,
        drop_levels = FALSE,

        legend_breaks = c(0, 1),
        legend_labels = c(
            "No prior link",
            "Prior link"
        ),

        border_color = "#FFFFFF",
        fontsize_row = fontsize_row,
        fontsize_col = fontsize_col,
        angle_col = "45",

        main = paste0(
            receiver, " / ", condition,
            "\nLigand–receptor connectivity: ", response, " response"
        ),

        silent = TRUE
    )

    if (!is.null(save)) {

        dir.create(
            dirname(save),
            recursive = TRUE,
            showWarnings = FALSE
        )

        args$filename <- save
        args$width <- width
        args$height <- height
    }

    p <- do.call(
        pheatmap::pheatmap,
        args
    )

    if (draw) {
        grid::grid.newpage()
        grid::grid.draw(p$gtable)
    }

    invisible(
        list(
            plot = p,
            matrix = mat,
            annotation_row = ann_row,
            lr_evidence = lr,
            availability = availability
        )
    )
}
