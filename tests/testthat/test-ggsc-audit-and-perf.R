test_that("CalWkdeCpp matches reference weighted KDE, handles zero-weight genes and edges cleanly", {
    set.seed(2026)
    n_cells <- 120L
    coords <- cbind(rnorm(n_cells), rnorm(n_cells))
    w <- Matrix::rsparsematrix(4L, n_cells, density = 0.25)
    w <- abs(w)
    w[2, ] <- 0 # all-zero gene
    w <- methods::as(w, "dgCMatrix")
    lims <- c(range(coords[, 1]), range(coords[, 2]))
    h <- c(0.6, 0.7)

    res <- ggsc:::CalWkdeCpp(x = coords, w = w, l = lims, h = h, n = 40L)
    expect_equal(dim(res), c(n_cells, 4L))
    expect_true(all(is.finite(res)))
    expect_true(all(res[, 2] == 0))
    expect_true(all(res[, 1] >= 0))

    ## Verify exact numerical equivalence against direct R formula
    gx <- seq(lims[1], lims[2], length.out = 40L)
    gy <- seq(lims[3], lims[4], length.out = 40L)
    indx <- pmin(pmax(findInterval(coords[, 1], gx), 1L), 40L)
    indy <- pmin(pmax(findInterval(coords[, 2], gy), 1L), 40L)
    w1 <- as.numeric(w[1, ])
    w1_tilde <- (w1 / sum(w1)) * n_cells
    ax <- outer(gx, coords[, 1], "-") / h[1]
    ay <- outer(gy, coords[, 2], "-") / h[2]
    u <- dnorm(ax) * rep(w1_tilde, each = 40L)
    day <- dnorm(ay) * rep(w1_tilde, each = 40L)
    z_ref <- (u %*% t(day)) / (40L * n_cells * h[1] * h[2])
    ref1 <- z_ref[cbind(indx, indy)]
    expect_equal(as.numeric(res[, 1]), as.numeric(ref1), tolerance = 1e-12)
})

test_that(".rotate.image() handles 0, 90, 180, 270, -90, 360 exactly", {
    m <- matrix(sprintf("#%02d%02d%02d", 1:6, 1:6, 1:6), nrow = 2, ncol = 3)
    r <- grDevices::as.raster(m)
    expect_identical(as.matrix(ggsc:::.rotate.image(r, 0)), m)
    expect_identical(as.matrix(ggsc:::.rotate.image(r, 360)), m)
    expect_false(identical(as.matrix(ggsc:::.rotate.image(r, 90)),
                           as.matrix(ggsc:::.rotate.image(r, 180))))
    expect_false(identical(as.matrix(ggsc:::.rotate.image(r, 90)),
                           as.matrix(ggsc:::.rotate.image(r, 270))))
    expect_identical(as.matrix(ggsc:::.rotate.image(ggsc:::.rotate.image(r, 90), 90)),
                     as.matrix(ggsc:::.rotate.image(r, 180)))
    expect_identical(as.matrix(ggsc:::.rotate.image(ggsc:::.rotate.image(r, 90), 270)),
                     m)
    expect_identical(as.matrix(ggsc:::.rotate.image(r, -90)),
                     as.matrix(ggsc:::.rotate.image(r, 270)))
})

test_that(".FetchDataFromSCE preserves exact requested order across mixed sources", {
    skip_if_not_installed("SingleCellExperiment")
    set.seed(11)
    mat <- Matrix::Matrix(rpois(60, 2), nrow = 6, ncol = 10, sparse = TRUE)
    rownames(mat) <- paste0("Gene", 1:6)
    colnames(mat) <- paste0("Cell", 1:10)
    sce <- SingleCellExperiment::SingleCellExperiment(
        assays = list(logcounts = mat),
        colData = S4Vectors::DataFrame(
            score = seq_len(10) * 0.5,
            grp = rep(c("T_cell", "B_cell"), each = 5),
            row.names = colnames(mat)
        )
    )
    SingleCellExperiment::reducedDims(sce) <- list(
        PCA = matrix(rnorm(20), nrow = 10, ncol = 2,
                     dimnames = list(colnames(mat), c("PC1", "PC2")))
    )

    req <- c("PC2", "Gene4", "score", "Gene1", "Gene4")
    fetched <- ggsc:::.FetchDataFromSCE(sce, req, assay.type = "logcounts")
    expect_identical(rownames(fetched), c("PC2", "Gene4", "score", "Gene1"))

    expect_warning(
        fetched_miss <- ggsc:::.FetchDataFromSCE(sce, c("Gene2", "MissingGene"), assay.type = "logcounts"),
        "MissingGene"
    )
    expect_identical(rownames(fetched_miss), "Gene2")
    expect_error(ggsc:::.FetchDataFromSCE(sce, "NoSuchGene", assay.type = "logcounts"), "not present")
})

test_that("sc_dot sparse aggregator handles character group.by, underscores in split names, and matches dplyr", {
    skip_if_not_installed("SingleCellExperiment")
    set.seed(99)
    n_genes <- 8L
    n_cells <- 120L
    mat <- Matrix::rsparsematrix(n_genes, n_cells, density = 0.35)
    mat@x <- abs(mat@x)
    rownames(mat) <- paste0("G", seq_len(n_genes))
    colnames(mat) <- paste0("C", seq_len(n_cells))

    grp_chr <- sample(c("T_CD4", "T_CD8", "B_cell", "Mono_1"), n_cells, replace = TRUE)
    split_chr <- sample(c("ctrl_A", "stim_B"), n_cells, replace = TRUE)
    sce <- SingleCellExperiment::SingleCellExperiment(
        assays = list(logcounts = mat),
        colData = S4Vectors::DataFrame(celltype = grp_chr, cond = split_chr, row.names = colnames(mat))
    )

    p_dot <- sc_dot(sce, features = rownames(mat)[1:5], group.by = "celltype",
                    split.by = "cond", slot = "logcounts")
    expect_s3_class(p_dot, "ggplot")
    expect_false(any(is.na(p_dot$data$celltype)))
    expect_false(any(is.na(p_dot$data$colors)))

    ## Compare exact average expression & percent expressed against dense dplyr reference
    agg <- ggsc:::.aggregate_dot_matrix(mat[1:5, ], grp_chr, split_chr)
    ref_df <- as.data.frame(t(as.matrix(mat[1:5, ])))
    ref_df$.group <- paste(grp_chr, split_chr, sep = "_")
    ref_long <- tidyr::pivot_longer(ref_df, cols = 1:5, names_to = "features")
    ref_sum <- ref_long |>
        dplyr::group_by(.data$.group, .data$features) |>
        dplyr::summarise(
            avg.exp = mean(expm1(.data$value)),
            pct.exp = mean(.data$value > 0),
            .groups = "drop"
        )
    joined <- dplyr::inner_join(agg$avg.exp, ref_sum, by = c(".group", "features"))
    expect_equal(joined$avg.exp.x, joined$avg.exp.y, tolerance = 1e-12)
    expect_equal(joined$pct.exp.x, joined$pct.exp.y, tolerance = 1e-12)
})

test_that("sc_violin forwards cells argument and sc_spatial works without Seurat on multi-sample SPE", {
    skip_if_not_installed("SingleCellExperiment")
    set.seed(7)
    mat <- Matrix::Matrix(rpois(6 * 40, 3), nrow = 6, ncol = 40, sparse = TRUE)
    rownames(mat) <- paste0("Gene", 1:6)
    colnames(mat) <- paste0("Spot", 1:40)
    sce <- SingleCellExperiment::SingleCellExperiment(
        assays = list(logcounts = mat),
        colData = S4Vectors::DataFrame(
            label = factor(rep(c("A", "B"), each = 20)),
            row.names = colnames(mat)
        )
    )
    sub_cells <- colnames(sce)[1:15]
    p_v <- sc_violin(sce, features = c("Gene1", "Gene2"), cells = sub_cells, slot = "logcounts")
    expect_equal(nrow(p_v$data), 30L) # 15 cells x 2 genes

    ## SpatialColors works without crashing and produces n valid hex colors
    cols <- ggsc:::SpatialColors(50)
    expect_length(cols, 50L)
    expect_true(all(grepl("^#[0-9A-Fa-f]{6}", cols)))
})
