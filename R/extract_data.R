## Convert a 'DataFrame' or 'matrix' into a 'data.frame' without touching
## the column names (i.e. what `check.names = FALSE` used to do).
##
## `as.data.frame()` no longer accepts `check.names` for 'DataFrame' objects
## (recent S4Vectors uses `make.names` instead and raises an error for
## `check.names`), so the original column names are restored afterwards,
## which works with all S4Vectors versions.
.as_data_frame <- function(x){
    nms <- colnames(x)
    df <- as.data.frame(x)
    if (!is.null(nms) && length(nms) == ncol(df)){
        colnames(df) <- nms
    }
    df
}

##' @importFrom methods as
##' @importFrom SingleCellExperiment reducedDims reducedDimNames
##' @importFrom SummarizedExperiment assay colData assayNames
##' @importFrom cli cli_abort
.extract_sce_data <- function(object, features = NULL, dims = c(1, 2),
                              reduction = NULL, cells = NULL, slot = 1,
                              plot.pie = FALSE, density=FALSE, grid.n = 400,
                              joint = FALSE, joint.fun = prod, sp.coords=NULL){
    if (!is.null(cells)){
        object <- object[, cells]
    }

    xx <- colData(object) |> .as_data_frame() |> suppressWarnings()
    if (nrow(xx) == 0L && ncol(object) > 0L){
        xx <- data.frame(row.names = colnames(object) %||% as.character(seq_len(ncol(object))))
    }
    reduced.dat <- NULL
    if (!is.null(dims)){
        if (length(reducedDimNames(object)) == 0){
            cli::cli_abort(c("The {.cls {class(object)}} didn't contain the results of reduction."))
        }
        if (is.null(reduction)){
            reduction <- 1
        }
        reduced.dat <- reducedDims(object)[[reduction]][, dims, drop = FALSE] |>
            .as_data_frame()
        xx <- cbind(reduced.dat, xx)
    }

    extracted_features <- NULL
    if (!is.null(features)){
        if (identical(slot, 'data')){
            if ('logcounts' %in% assayNames(object)){
                slot <- 'logcounts'
            }else{
                slot <- 1
            }
        }

        tmp <- .FetchDataFromSCE(object, features, assay.type = slot)

        if (density && !is.null(reduced.dat) && !plot.pie){
          tmp <- .buildWkde(w = tmp, coords = reduced.dat, n = grid.n,
                            joint = joint, joint.fun = joint.fun) |>
                 .as_data_frame()
        }else if (density && !is.null(sp.coords) && !plot.pie){
          tmp <- .buildWkde(w = tmp, coords = sp.coords, n = grid.n,
                            joint = joint, joint.fun = joint.fun) |>
                 .as_data_frame()
        }else{
          feat_nms <- rownames(tmp)
          cell_nms <- colnames(tmp)
          mat <- t(as.matrix(tmp))
          colnames(mat) <- feat_nms
          if (!is.null(cell_nms) && length(cell_nms) == nrow(mat)){
              rownames(mat) <- cell_nms
          }
          tmp <- .as_data_frame(mat)
        }
        extracted_features <- colnames(tmp)
        xx <- cbind(xx[, !colnames(xx) %in% colnames(tmp), drop = FALSE], tmp)
    }
    bc <- rownames(xx)
    if (is.null(bc)){
        bc <- if (nrow(xx) == 0L) character(0) else as.character(seq_len(nrow(xx)))
    }
    xx <- cbind(data.frame(.BarcodeID = bc, stringsAsFactors = FALSE), xx)
    attr(xx, "features_extracted") <- extracted_features
    return(xx)
}	

get_dim_data <- function(object, features = NULL,
                    dims=c(1,2), reduction=NULL,
                    cells=NULL, slot = "data",
                    plot.pie=FALSE, density = FALSE,
                    grid.n = 400, joint = FALSE,
                    joint.fun = prod, sp.coords = NULL
                    ) {
    rlang::check_installed('SeuratObject', 'for the internal function `get_dim_data()`.')
    reduced.dat <- NULL

    if (is.null(cells)) {
        cells <- colnames(object)
    }
    xx <- cbind(
        data.frame(ident = SeuratObject::Idents(object)[cells]),
        object@meta.data[cells, , drop = FALSE]
    )

    if (!is.null(dims)) {
        if (is.null(reduction)) {
            reduction <- SeuratObject::DefaultDimReduc(object)
        }
        dims <- paste0(SeuratObject::Key(object = object[[reduction]]), dims)
        reduced.dat <- .as_data_frame(
            SeuratObject::Embeddings(object[[reduction]])[cells, dims, drop = FALSE]
        )
    }

    extracted_features <- NULL
    if (!is.null(features)){
        if (is.numeric(features)){
            features <- features[features >= 1 & features <= nrow(object)]
            features <- rownames(object)[features]
        }
        features <- unique(as.character(features[!is.na(features)]))
        if ('layer' %in% names(formals(utils::getS3method('FetchData', 'Seurat', envir = asNamespace('SeuratObject'))))) {
            tmp <- SeuratObject::FetchData(object, vars = features, cells = cells, layer = slot)
        } else {
            tmp <- SeuratObject::FetchData(object, vars = features, cells = cells, slot = slot)
        }
        xx <- xx[, !colnames(xx) %in% colnames(tmp), drop = FALSE]
        if (density && !is.null(reduced.dat) && !plot.pie){
            tmp <- .buildWkde(t(tmp), reduced.dat, grid.n, joint, joint.fun) |>
                   .as_data_frame()
            xx <- cbind(reduced.dat, xx, tmp)
        }else if(density && !is.null(sp.coords) && !plot.pie){
            tmp <- .buildWkde(t(tmp), sp.coords, grid.n, joint, joint.fun) |>
                   .as_data_frame()
            xx <- cbind(xx, tmp)
        }else if (!is.null(reduced.dat) && !density){
            xx <- cbind(reduced.dat, xx, tmp)
        }else{
            xx <- cbind(xx, tmp)
        }
        extracted_features <- colnames(tmp)
    }else{
        if (!is.null(reduced.dat)){
            xx <- cbind(reduced.dat, xx)
        }
    }
    bc <- rownames(xx)
    if (is.null(bc)){
        bc <- if (nrow(xx) == 0L) character(0) else as.character(seq_len(nrow(xx)))
    }
    xx <- cbind(data.frame(.BarcodeID = bc, stringsAsFactors = FALSE), xx)
    attr(xx, "features_extracted") <- extracted_features
    return(xx)
}


.FetchDataFromSCE <- function(x, features, assay.type = 1){
    if (is.numeric(features)){
        features <- features[!is.na(features) & features >= 1 & features <= nrow(x)]
        features <- rownames(x)[features]
    }
    req_features <- unique(as.character(features[!is.na(features)]))
    if (length(req_features) == 0L){
        cli::cli_abort("No valid {.var features} were supplied for {.cls {class(x)}}.")
    }

    remaining <- req_features
    f1 <- intersect(remaining, rownames(x))
    y <- NULL
    if (length(f1) > 0L){
        y <- assay(x, assay.type)[f1, , drop = FALSE]
    }
    remaining <- setdiff(remaining, f1)

    if (length(remaining) > 0L){
        meta.data <- colData(x) |>
                     .as_data_frame() |>
                     suppressWarnings()
        if (ncol(meta.data) > 0L){
            is_num <- vapply(seq_len(ncol(meta.data)),
                             function(i) is.numeric(meta.data[[i]]),
                             logical(1))
            nm2 <- colnames(meta.data)[is_num]
            f2 <- intersect(remaining, nm2)
            if (length(f2) > 0L){
                y2 <- t(as.matrix(meta.data[, f2, drop = FALSE]))
                rownames(y2) <- f2
                y <- if (is.null(y)) y2 else rbind(y, y2)
                remaining <- setdiff(remaining, f2)
            }
        }
    }

    if (length(remaining) > 0L && length(reducedDimNames(x)) > 0L){
        rds <- reducedDims(x)
        rdsnm <- lapply(rds, colnames)
        f3 <- intersect(remaining, unlist(rdsnm))
        if (length(f3) > 0L){
            ind2 <- vapply(rdsnm, function(nms) any(f3 %in% nms), logical(1))
            y3_list <- lapply(rds[ind2], function(mat){
                mat[, colnames(mat) %in% f3, drop = FALSE]
            })
            y3_mat <- do.call('cbind', y3_list)
            y3_mat <- y3_mat[, !duplicated(colnames(y3_mat)), drop = FALSE]
            y3 <- t(as.matrix(y3_mat[, intersect(f3, colnames(y3_mat)), drop = FALSE]))
            y <- if (is.null(y)) y3 else rbind(y, y3)
            remaining <- setdiff(remaining, rownames(y3))
        }
    }

    if (is.null(y) || nrow(y) == 0L){
        cli::cli_abort("The requested {.var features} ({.val {req_features}}) are not present in {.cls {class(x)}}.")
    }
    if (length(remaining) > 0L){
        cli::cli_warn("The following {.var features} were not found in {.cls {class(x)}} and were skipped: {.val {remaining}}.")
    }

    found_ordered <- intersect(req_features, rownames(y))
    y <- y[found_ordered, , drop = FALSE]
    return(y)
}
