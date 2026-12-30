##' @title sc_dot
##' @rdname sc-dot-methods
##' @param object Seurat or SingleCellExperiment object
##' @param features selected features
##' @param group.by grouping factor
##' @param split.by additional split factor
##' @param cols colors of the points
##' @param col.min minimum scaled averaged expression threshold
##' @param col.max maximum scaled averaged expression threshold
##' @param dot.min the threshold of percentage of cells for the the smallest dot
##' @param dot.scale Scaling factor for size of points
##' @param scale whether to scale the expression value (default to TRUE)
##' @param scale.by scale the size of the points by `size` or `radius`
##' @param scale.min lower limit of scaling
##' @param scale.max upper limit of scaling
##' @param cluster.idents Order identities by hierarchical clusters based on average expression and perventage of expression (default is FALSE)
##' @param slot slot to pull expression data from (e.g., 'count' or 'data')
##' @param .fun user defined function that will be applied to selected features (default is NULL and there is no data operation)
##' @param mapping aesthetic mapping
##' @param ... additional parameters pass to 'ggplot2::geom_point()'
##' @seealso
##'  [DotPlot][Seurat::DotPlot]; 
##' @return dot plot to visualize feature expression distribution
##' @importFrom utils modifyList
##' @importFrom ggplot2 ggplot
##' @importFrom ggplot2 geom_point
##' @importFrom ggplot2 facet_wrap
##' @importFrom tidyr pivot_longer
##' @export
##' @examples
##' library(scuttle)
##' library(scater)
##' library(scran)
##' library(ggplot2)
##' sce <- mockSCE()
##' sce <- suppressWarnings(logNormCounts(sce))
##' set.seed(123)
##' genes <- rownames(sce) |> sample(6) 
##' sc_dot(sce, genes[1:5], 'Treatment', slot = 'logcounts')
##' 
setGeneric('sc_dot', function(object, features, group.by=NULL, split.by = NULL,
	                             cols = c("lightgrey", "blue"),
	                             col.min = -2.5, col.max = 2.5,
	                             dot.min = 0, dot.scale = 6,
                                 slot = "data", .fun = NULL, mapping = NULL,
                                 scale = TRUE, scale.by = 'radius',
                                 scale.min = NA, scale.max = NA,
                                 cluster.idents = FALSE,
                                 ...)
    standardGeneric('sc_dot')
)

##' @rdname sc-dot-methods
##' @aliases sc_dot,Seurat
##' @exportMethod sc_dot
setMethod("sc_dot", 'Seurat', function(object, features, 
                    group.by=NULL, split.by = NULL, cols = c("lightgrey", "blue"),
                    col.min = -2.5, col.max = 2.5,
                    dot.min = 0, dot.scale = 6,
                    slot = "data", .fun = NULL,
                    mapping = NULL,
                    scale = TRUE, scale.by = 'radius',
                    scale.min = NA, scale.max = NA,
                    cluster.idents = FALSE,
                    ...) {
    feature_group <- NULL
    if (is.list(features)) {
        feature_group <- lapply(names(features), function(feat_name) {
            rep(feat_name, length(features[[feat_name]])) |> setNames(features[[feat_name]])
        }) |> unlist()
        features <- unlist(features)
    }
    d <- get_dim_data(object, dims=NULL, features=features, slot=slot)
    feat_cols <- attr(d, "features_extracted")
    if (is.null(feat_cols)){
        feat_cols <- colnames(d)[seq(ncol(d) - length(features) + 1, ncol(d))]
    }
    d <- tidyr::pivot_longer(d, cols = dplyr::all_of(feat_cols), names_to = "features")
    d$features <- factor(d$features, levels = feat_cols)

    if (!is.null(.fun)) {
        d <- .fun(d)
    }
    if (is.null(group.by)) {
    	group.by <- "ident"
    }
    return(.ReturnDotPlot(d, feat_cols, group.by, split.by, cols,
	col.min, col.max, dot.min, dot.scale, mapping, scale, scale.by,
	scale.min, scale.max, cluster.idents, feature_group, ...))
})

##' @rdname sc-dot-methods
##' @aliases sc_dot,SingleCellExperiment
##' @exportMethod sc_dot
setMethod('sc_dot', 'SingleCellExperiment', 
          function(
             object, features, group.by=NULL, split.by = NULL,
             cols = c("lightgrey", "blue"),
             col.min=-2.5, col.max=2.5, dot.min=0, dot.scale=6,
             slot = 'data', .fun = NULL, mapping = NULL,
             scale = TRUE, scale.by = 'radius',
             scale.min = NA, scale.max = NA,
             cluster.idents = FALSE,
             ...){
    feature_group <- NULL
    if (is.list(features)) {
        feature_group <- lapply(names(features), function(feat_name) {
            rep(feat_name, length(features[[feat_name]])) |> setNames(features[[feat_name]])
        }) |> unlist()
        features <- unlist(features)
    }
    if (is.null(group.by)) {
    	group.by <- "label"
    }
    if (identical(slot, 'data')){
        slot <- if ('logcounts' %in% assayNames(object)) 'logcounts' else 1
    }

    ## Fast O(nnz) sparse matrix aggregation path bypasses multi-million-row
    ## pivot_longer() + dplyr::summarise() when no custom .fun is supplied.
    if (is.null(.fun)){
        feat_mat <- .FetchDataFromSCE(object, features, assay.type = slot)
        feat_cols <- rownames(feat_mat)
        meta <- colData(object)
        if (!group.by %in% colnames(meta)){
            cli::cli_abort("Column {.val {group.by}} not found in `colData(object)`.")
        }
        g_vec <- meta[[group.by]]
        s_vec <- if (!is.null(split.by)) {
            if (!split.by %in% colnames(meta)){
                cli::cli_abort("Column {.val {split.by}} not found in `colData(object)`.")
            }
            meta[[split.by]]
        } else {
            NULL
        }
        agg <- .aggregate_dot_matrix(feat_mat, g_vec, s_vec)
        return(.ReturnDotPlotFromAgg(
            avg.exp = agg$avg.exp,
            features = feat_cols,
            group.by = group.by,
            split.by = split.by,
            id.levels = agg$id.levels,
            unique.splits = agg$unique.splits,
            cols = cols, col.min = col.min, col.max = col.max,
            dot.min = dot.min, dot.scale = dot.scale, mapping = mapping,
            scale = scale, scale.by = scale.by, scale.min = scale.min,
            scale.max = scale.max, cluster.idents = cluster.idents,
            feature_group = feature_group, ...
        ))
    }

    d <- .extract_sce_data(object, dims = NULL, features = features, slot = slot)
    feat_cols <- attr(d, "features_extracted")
    if (is.null(feat_cols)){
        if (is.numeric(features)){
            features <- rownames(object)[features]
        }
        feat_cols <- intersect(unique(as.character(features)), colnames(d))
    }
    d <- tidyr::pivot_longer(d, dplyr::all_of(feat_cols), names_to = "features")
    d$features <- factor(d$features, levels = feat_cols)
    d <- .fun(d)
    return(.ReturnDotPlot(d, feat_cols, group.by, split.by, cols,
	col.min, col.max, dot.min, dot.scale, mapping, scale, scale.by,
	scale.min, scale.max, cluster.idents, feature_group, ...))
})

## Vectorized sparse/dense O(nnz) dot-plot aggregator
.aggregate_dot_matrix <- function(feat_mat, g_vec, s_vec = NULL){
    n_feat <- nrow(feat_mat)
    n_cell <- ncol(feat_mat)
    g_chr <- as.character(g_vec)
    base_levels <- if (is.factor(g_vec)) {
        levels(droplevels(g_vec))
    } else {
        unique(g_chr[!is.na(g_chr)])
    }

    if (!is.null(s_vec)){
        s_chr <- as.character(s_vec)
        unique_splits <- if (is.factor(s_vec)) {
            levels(droplevels(s_vec))
        } else {
            unique(s_chr[!is.na(s_chr)])
        }
        valid <- !is.na(g_chr) & !is.na(s_chr)
        ## Use an unambiguous internal separator so underscores inside group or
        ## split names never collide or corrupt split-color lookup.
        key_raw <- paste(g_chr, s_chr, sep = "\r")
        label_grid <- expand.grid(s = unique_splits, g = base_levels,
                                  KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
        id_keys <- paste(label_grid$g, label_grid$s, sep = "\r")
        id_levels <- paste(label_grid$g, label_grid$s, sep = "_")
        split_lookup <- stats::setNames(label_grid$s, id_levels)
    } else {
        unique_splits <- NULL
        valid <- !is.na(g_chr)
        key_raw <- g_chr
        id_keys <- base_levels
        id_levels <- base_levels
        split_lookup <- NULL
    }

    if (!any(valid) || n_cell == 0L || n_feat == 0L){
        return(list(
            avg.exp = tibble::tibble(),
            id.levels = character(0),
            unique.splits = unique_splits
        ))
    }

    g_idx <- match(key_raw[valid], id_keys)
    keep_obs <- !is.na(g_idx)
    cell_idx <- which(valid)[keep_obs]
    g_idx <- g_idx[keep_obs]
    n_grp <- length(id_keys)

    ## Sparse indicator matrix G (n_obs x n_grp): G[c, k] = 1 iff cell c in group k
    grp_counts <- tabulate(g_idx, nbins = n_grp)
    present <- grp_counts > 0L
    G <- Matrix::sparseMatrix(
        i = seq_along(cell_idx),
        j = g_idx,
        x = 1,
        dims = c(length(cell_idx), n_grp)
    )

    M_sub <- feat_mat[, cell_idx, drop = FALSE]
    if (inherits(M_sub, "sparseMatrix")){
        M_exp <- M_sub
        M_exp@x <- expm1(M_exp@x)
        M_bin <- M_sub
        M_bin@x <- as.numeric(M_bin@x > 0)
        avg_mat <- as.matrix(M_exp %*% G)
        pct_mat <- as.matrix(M_bin %*% G)
    } else {
        M_dense <- as.matrix(M_sub)
        avg_mat <- expm1(M_dense) %*% G
        pct_mat <- (M_dense > 0) %*% G
        avg_mat <- as.matrix(avg_mat)
        pct_mat <- as.matrix(pct_mat)
    }

    denom <- matrix(pmax(grp_counts, 1L), nrow = n_feat, ncol = n_grp, byrow = TRUE)
    avg_mat <- avg_mat / denom
    pct_mat <- pct_mat / denom

    ## Restrict to observed groups while keeping exact level ordering
    obs_idx <- which(present)
    avg_mat <- avg_mat[, obs_idx, drop = FALSE]
    pct_mat <- pct_mat[, obs_idx, drop = FALSE]
    obs_labels <- id_levels[obs_idx]
    feat_nms <- rownames(feat_mat)

    out_df <- tibble::tibble(
        .group = rep(obs_labels, each = n_feat),
        features = factor(rep(feat_nms, times = length(obs_idx)), levels = feat_nms),
        avg.exp = as.numeric(avg_mat),
        pct.exp = as.numeric(pct_mat)
    )
    if (!is.null(split_lookup)){
        out_df[[".split"]] <- unname(split_lookup[out_df$.group])
    }
    list(
        avg.exp = out_df,
        id.levels = obs_labels,
        unique.splits = unique_splits
    )
}

.ReturnDotPlotFromAgg <- function(avg.exp, features, group.by, split.by,
                                  id.levels, unique.splits, cols,
                                  col.min, col.max, dot.min, dot.scale, mapping,
                                  scale, scale.by, scale.min, scale.max,
                                  cluster.idents, feature_group, ...) {
    colnames(avg.exp)[colnames(avg.exp) == ".group"] <- group.by
    split.colors <- !is.null(split.by) && !any(cols %in% rownames(RColorBrewer::brewer.pal.info))
    scale.func <- switch(
        EXPR = scale.by,
        'size' = ggplot2::scale_size,
        'radius' = ggplot2::scale_radius,
        stop("'scale.by' must be either 'size' or 'radius'")
    )

    if (!is.null(split.by) && split.colors) {
        if (length(unique.splits) > length(cols)) {
            stop(paste0("Need to specify at least ", length(unique.splits), " colors using the cols parameter"))
        }
        cols <- cols[seq_along(unique.splits)]
        names(cols) <- unique.splits
    }

    if (cluster.idents && length(id.levels) > 1L) {
        mat <- avg.exp |>
            dplyr::select(dplyr::all_of(c(group.by, "features", "avg.exp", "pct.exp"))) |>
            tidyr::pivot_wider(names_from = .data$features, values_from = c(.data$avg.exp, .data$pct.exp))
        grp_order <- mat[[group.by]]
        mat[[group.by]] <- NULL
        mat <- scale(mat)
        mat[!is.finite(mat)] <- 0
        id.levels <- as.character(grp_order[hclust(dist(mat))$order])
    }
    if (!is.null(id.levels) && length(id.levels) > 0L) {
        avg.exp[[group.by]] <- factor(avg.exp[[group.by]], levels = id.levels)
    }

    ngroup <- length(id.levels)
    if (ngroup == 1L) {
        scale <- FALSE
        warning(
            "Only one identity present, the expression values will be not scaled",
            call. = FALSE,
            immediate. = TRUE
        )
    } else if (ngroup < 5L && scale) {
        warning(
            "Scaling data with a low number of groups may produce misleading results",
            call. = FALSE,
            immediate. = TRUE
        )
    }

    .scale.fun <- function(x) {
        if (scale) {
            scaled <- as.numeric(scale(log1p(x)))
            scaled[!is.finite(scaled)] <- 0
            scaled <- .MinMax(scaled, min = col.min, max = col.max)
        } else {
            scaled <- log1p(x)
        }
        return(scaled)
    }

    avg.exp <- avg.exp |>
        dplyr::group_by(.data$features) |>
        dplyr::mutate(avg.exp.scaled = .scale.fun(.data$avg.exp)) |>
        dplyr::ungroup()

    if (split.colors) {
        avg.exp <- avg.exp |>
            dplyr::mutate(avg.exp.scaled = as.numeric(cut(.data$avg.exp.scaled, breaks = 20)))
    }
    avg.exp$pct.exp[avg.exp$pct.exp < dot.min] <- NA
    avg.exp$pct.exp <- avg.exp$pct.exp * 100

    if (split.colors) {
        splits.use <- as.character(avg.exp[[".split"]])
        pal_list <- lapply(cols, function(color) {
            colorRampPalette(colors = c('grey', color))(20)
        })
        avg.exp$colors <- vapply(seq_len(nrow(avg.exp)), function(idx) {
            sp <- splits.use[idx]
            val <- avg.exp$avg.exp.scaled[idx]
            if (is.na(sp) || is.na(val)) return(NA_character_)
            pal_list[[sp]][val]
        }, character(1))
    }
    color.by <- ifelse(test = split.colors, yes = 'colors', no = 'avg.exp.scaled')
    if (!is.na(x = scale.min)) {
        avg.exp$pct.exp[avg.exp$pct.exp < scale.min] <- scale.min
    }
    if (!is.na(x = scale.max)) {
        avg.exp$pct.exp[avg.exp$pct.exp > scale.max] <- scale.max
    }

    default_mapping <- aes(color = !!rlang::sym(color.by), size = !!rlang::sym("pct.exp"))
    mapping <- .merge_aes(default_mapping, mapping)
    if (!is.null(feature_group)) {
        avg.exp[["feat.group"]] <- feature_group[as.character(avg.exp[["features"]])]
    }
    p <- ggplot(avg.exp, aes(x = .data$features, y = .data[[group.by]])) +
        geom_point(mapping, ...) +
        scale.func(range = c(0, dot.scale), limits = c(scale.min, scale.max)) +
        theme(axis.title.x = element_blank(), axis.title.y = element_blank()) +
        guides(size = guide_legend(title = 'Percent Expressed')) +
        labs(
            x = 'Features',
            y = ifelse(test = is.null(x = split.by), yes = 'Identity', no = 'Split Identity')
        ) +
        theme_minimal()

    if (!is.null(feature_group)) {
        p <- p + facet_grid(
            facets = ~feat.group,
            scales = "free_x",
            space = "free_x",
            switch = "y"
        ) + theme(
            panel.spacing = unit(x = 1, units = "lines"),
            strip.background = element_blank()
        )
    }
    if (split.colors) {
        p <- p + scale_color_identity()
    } else if (length(x = cols) == 1) {
        p <- p + scale_color_distiller(palette = cols)
    } else {
        p <- p + scale_color_gradient(low = cols[1], high = cols[2])
    }
    if (!split.colors) {
        p <- p + guides(color = guide_colorbar(title = 'Average Expression'))
    }
    return(p)
}


##' @importFrom RColorBrewer brewer.pal.info
##' @importFrom grDevices colorRampPalette
##' @importFrom stats hclust dist
##' @importFrom ggplot2 guides guide_legend labs scale_color_identity scale_color_distiller guide_colorbar
.ReturnDotPlot <- function(d, features, group.by, split.by, cols,
	col.min, col.max, dot.min, dot.scale, mapping, scale, scale.by,
	scale.min, scale.max, cluster.idents, feature_group, ...) {
    #Some parts in the function is adapted from Seurat::DotPlot
    g_raw <- d[[group.by]]
    g_chr <- as.character(g_raw)
    id.levels <- if (is.factor(g_raw)) {
        levels(droplevels(g_raw))
    } else {
        unique(g_chr[!is.na(g_chr)])
    }

    unique.splits <- NULL
    if (!is.null(split.by)) {
        splits <- d[[split.by]]
        s_chr <- as.character(splits)
        unique.splits <- if (is.factor(splits)) {
            levels(droplevels(splits))
        } else {
            unique(s_chr[!is.na(s_chr)])
        }
        d[[".split"]] <- s_chr
        d[[group.by]] <- paste(g_chr, s_chr, sep = '_')
        grid_df <- expand.grid(s = unique.splits, g = id.levels,
                               KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
        id.levels <- paste(grid_df$g, grid_df$s, sep = '_')
        split_lookup <- stats::setNames(grid_df$s, id.levels)
        avg.exp <- d |>
            dplyr::filter(!is.na(.data$.split), !is.na(.data[[group.by]])) |>
            dplyr::group_by(.data[[group.by]], .data$features) |>
            dplyr::summarise(avg.exp = mean(expm1(.data$value)),
                             pct.exp = .PercentAbove(.data$value, 0),
                             .groups = "drop")
        avg.exp[[".split"]] <- unname(split_lookup[avg.exp[[group.by]]])
    } else {
        avg.exp <- d |>
            dplyr::filter(!is.na(.data[[group.by]])) |>
            dplyr::group_by(.data[[group.by]], .data$features) |>
            dplyr::summarise(avg.exp = mean(expm1(.data$value)),
                             pct.exp = .PercentAbove(.data$value, 0),
                             .groups = "drop")
    }
    id.levels <- id.levels[id.levels %in% unique(as.character(avg.exp[[group.by]]))]
    colnames(avg.exp)[colnames(avg.exp) == group.by] <- ".group"

    .ReturnDotPlotFromAgg(
        avg.exp = avg.exp, features = features, group.by = group.by,
        split.by = split.by, id.levels = id.levels, unique.splits = unique.splits,
        cols = cols, col.min = col.min, col.max = col.max,
        dot.min = dot.min, dot.scale = dot.scale, mapping = mapping,
        scale = scale, scale.by = scale.by, scale.min = scale.min,
        scale.max = scale.max, cluster.idents = cluster.idents,
        feature_group = feature_group, ...
    )
}

.PercentAbove <- function(x, threshold) {
    return(length(x = x[x > threshold]) / length(x = x))
}

.MinMax <- function(data, min, max) {
    data2 <- data
    data2[data2 > max] <- max
    data2[data2 < min] <- min
    return(data2)
}
