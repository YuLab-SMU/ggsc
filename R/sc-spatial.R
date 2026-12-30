##' @title sc_spatial
##' @rdname sc-spatial-methods
##' @param object Seurat object
##' @param features selected features to be visualized
##' @param sample.id the index name of sample id, which only 
##' work with SingleCellExperiment or SpatialExperiment.
##' @param image.id the index name of image id, which only work 
##' with SingleCellExperiment or SpatialExperiment.
##' @param slot if plotting a feature, which data will be used 
##' (e.g., 'data', 'counts'), the assay name if object
##' is SingleCellExperiment or SpatialExperiment.
##' @param plot.pie logical whether plot the features with pie, default is \code{FALSE}.
##' @param pie.radius.scale numeric scale to the radius of pie only work with \code{plot.pie=TRUE},
##' default is 0.3.
##' @param image.plot whether to display the issue image as background.
##' @param image.first.operation character which the first operation to 
##' image, 'rotate' or 'mirror', default is 'rotate'.
##' @param image.rotate.degree integer the degree to ratate image, default is NULL.
##' @param image.mirror.axis character the direction to mirror the image, default is 'h'.
##' @param remove.point whether to remove the spot points, it is nice 
##' if your just view the issue image, default is FALSE.
##' @param mapping aesthetic mapping, default is NULL.
##' @param ncol integer number of facet columns if 'length(features) > 1', default is 6.
##' @param density whether plot the 2D weighted kernel density, default is FALSE.
##' @param grid.n number of grid points in the two directions to estimate 2D
##' weighted kernel density, default is 100.
##' @param joint whether joint the multiple features with \code{joint.fun},
##' default is FALSE.
##' @param joint.fun how to joint the multiple features if \code{joint = TRUE},
##' default is prod.
##' @param common.legend whether to use \code{facet_wrap} to display the multiple
##' \code{features}, default is TRUE.
##' @param pointsize the size of point, default is 5.
##' @param geom the layer of point, default is \code{sc_geom_point}, other option is
##' \code{geom_bgpoint}.
##' @param reduction, reduction method name, default is NULL and will use the
##' spatial coordinates. 
##' @param dims selected dimensions (must be a two-length vector) that
##' are used in visualization, which works with \code{reduction} argument.
##' @param ... additional parameters, see also \code{geom_scattermore2()}.
##' \itemize{
##'     \item \code{bg_colour} the colour of background point, default is \code{NA}.
##'      this character also can be set in \code{mappint}.
##'     \item \code{gap_colour} the colour of gap background, default is \code{'white'}.
##'     \item \code{bg_line_width} the line width of background point,
##'      default is \code{.3}.
##'     \item \code{gap_line_width} the gap line width of background point,
##'      default is \code{.1}.
##'     \item \code{alpha} the transparency of colour, default is 1.
##'     \item \code{subset} subset the data frame which meet conditions to display.
##'      this should be set in \code{mapping}.
##'  }
##' @return ggplot object
##' @importFrom grid rasterGrob unit
##' @importFrom ggplot2 facet_grid annotation_custom
##' @importFrom ggplot2 xlab ylab geom_blank coord_fixed 
##' @importFrom ggplot2 scale_color_gradientn
##' @importClassesFrom SeuratObject Seurat
##' @export
##' @examples
##' \dontrun{
##' library(STexampleData)
##' # create ExperimentHub instance
##' eh <- ExperimentHub()
##' # query STexampleData datasets
##' myfiles <- query(eh, "STexampleData")
##' ah_id <- myfiles$ah_id[myfiles$title == 'Visium_humanDLPFC']
##' spe <- myfiles[[ah_id]]
##' spe <- spe[, colData(spe)$in_tissue == 1]
##' set.seed(123)
##' genes <- rownames(spe) |> sample(6) 
##' p <- sc_spatial(spe, features = genes, 
##'                 image.rotate.degree = -90, 
##'                 image.mirror.axis = NULL, 
##'                 ncol = 3)
##' # The features also can be specified 
##' # the variables from colData or reducedDims.
##' p1 <- sc_spatial(spe, features = 'cell_count', 
##'                  image.rotate.degree = -90, image.mirror.axis = NULL)
##' }
setGeneric('sc_spatial', function(object, 
                                  features = NULL, 
                                  sample.id = NULL, 
                                  image.id = NULL, 
                                  slot = "data", 
                                  plot.pie = FALSE, 
                                  pie.radius.scale = 0.3,
                                  image.plot = TRUE, 
                                  image.first.operation = 'rotate',
                                  image.rotate.degree = NULL,
                                  image.mirror.axis = NULL,
                                  remove.point = FALSE,
                                  mapping = NULL,
                                  ncol = 6,
                                  density = FALSE,
                                  grid.n = 100,
                                  joint = FALSE,
                                  joint.fun = prod,
                                  common.legend = TRUE,
                                  pointsize = 5,
                                  geom = sc_geom_point,
                                  reduction = NULL,
                                  dims = NULL,
                                  ...) 
           standardGeneric('sc_spatial')
)

##' @importFrom rlang sym
##' @importFrom grDevices as.raster
##' @rdname sc-spatial-methods
##' @aliases sc_spatial,Seurat
##' @exportMethod sc_spatial
setMethod("sc_spatial", 'Seurat', 
          function(object, features = NULL, slot = "data", 
                   plot.pie = FALSE, pie.radius.scale = .3,
                   image.plot = TRUE, image.first.operation = 'rotate', 
                   image.rotate.degree = NULL, image.mirror.axis = 'v', 
                   remove.point = FALSE, mapping = NULL, ncol = 6, 
                   density=FALSE, grid.n = 100, joint = FALSE, 
                   joint.fun = prod, common.legend = TRUE, pointsize = 5, 
                   geom = sc_geom_point, reduction = NULL, dims = NULL,
                   ...) {
    images <- SeuratObject::Images(object = object, 
                    assay = SeuratObject::DefaultAssay(object = object)
                )
    img <- object@images[[images]]@image 
    if (!is.null(img)) img <- as.raster(img)
    
    if (!is.null(reduction)){
        if (is.null(dims)) dims <- seq(2)
        dims <- paste0(SeuratObject::Key(object = object[[reduction]]), dims)
        coords.da <- .as_data_frame(SeuratObject::Embeddings(object[[reduction]])[, dims,drop=FALSE])
    }else{
        coords.da <- SeuratObject::GetTissueCoordinates(object = object[[images]])
    }


    if (is.numeric(features)){
        features <- rownames(object)[features]
    }

    d <- get_dim_data(object = object, features = features, dims = NULL, 
                      density = density, grid.n = grid.n, joint = joint,
                      joint.fun = joint.fun, sp.coords=coords.da)

    feat_cols <- attr(d, "features_extracted")
    if (is.null(feat_cols) && !is.null(features)){
        feat_cols <- colnames(d)[seq(ncol(d) - length(features) + 1, ncol(d))]
    }

    if (density){
       valnm <- 'density'
    }else{
       valnm <- slot
    }
    if (!is.null(features) && !all(features %in% rownames(object))){
       valnm <- "data"
    }
    d <- cbind(coords.da, d)

    default_mapping <- aes(x = !!sym(colnames(coords.da)[2]), y = !!sym(colnames(coords.da)[1]))

    if (!is.null(features)){
        features <- feat_cols
        if (plot.pie){
            d <- d[rowSums(d[, features, drop = FALSE]) != 0, , drop = FALSE]
        }
        d <- tidyr::pivot_longer(
               d,
               dplyr::all_of(feat_cols),
               names_to = 'features',
               values_to = valnm
             )
        d$features <- factor(d$features, levels = features)
        if (!plot.pie){
           default_mapping <- .merge_aes(default_mapping, aes(color = !!sym(valnm)))
        }else{
           colnames(d)[colnames(d) == valnm] <- 'value'
        }
    }

    mapping <- .merge_aes(default_mapping, mapping)


    if (!plot.pie){
        p <- ggplot(d, mapping)
    }else{
        p <- ggplot()
    }    

    if (image.plot && !is.null(img)){
        img.annot <- .build_img_annot_layer(img, 
                                            image.first.operation, 
                                            image.rotate.degree, 
                                            image.mirror.axis)
        p <- p + img.annot
    }

    if ((!remove.point && (!is.null(features) || (any(names(mapping) %in% c('color', 'colour')) && is.null(features))) && !plot.pie)){
        params <- list(...)
        params$pointsize <- pointsize
        pointlayer <- do.call(geom, params)
        p <- p + pointlayer
    }else if (!remove.point && plot.pie){
        rlang::check_installed('scatterpie', 'is required when `plot.pie=TRUE`')
        p <- p + scatterpie::geom_scatterpie(data=d, mapping=mapping, cols='features', long_format=TRUE, pie_scale=pie.radius.scale, ...)
    }else{
        p <- p + geom_blank()
    }

    p <- p +
         .feature_setting(features, ncol, plot.pie) +
         ylab(NULL) +
         xlab(NULL) +
         coord_fixed() +
         theme_bw2() 

    color.aes <- .check_aes_exits(p$mapping, c('color', 'colour'))
    if (!is.null(color.aes)) {
        type.color.value <- p$data |> dplyr::pull(!!color.aes)
        if (inherits(type.color.value, 'numeric')) {
            p <- p + scale_color_gradientn(colours = SpatialColors(n=100))
        }
    }

    if (plot.pie){
        Type.cols <- .set_default_cols(length(features))
        p <- p + scale_fill_manual(values=Type.cols, name='Type')
    }    

    if (!common.legend && length(features) > 1 && !plot.pie){
        ncol <- min(length(features), ncol)
        p <- .split.by.feature(p, ncol, joint)
    }
    p <- .add_class(p, "ggsc") 
    return(p)    
})

#' @importFrom SingleCellExperiment int_metadata
#' @importFrom ggplot2 scale_fill_manual
#' @rdname sc-spatial-methods
#' @aliases sc_spatial,SingleCellExperiment
#' @exportMethod sc_spatial
setMethod('sc_spatial', 'SingleCellExperiment', function(object, 
                                                         features = NULL, 
                                                         sample.id = NULL, 
                                                         image.id = NULL, 
                                                         slot = 1,
                                                         plot.pie = FALSE,
                                                         pie.radius.scale = .3,
                                                         image.plot = TRUE,
                                                         image.first.operation = 'rotate',
                                                         image.rotate.degree = NULL,
                                                         image.mirror.axis = 'v',
                                                         remove.point = FALSE,
                                                         mapping = NULL,
                                                         ncol = 6,
                                                         density = FALSE,
                                                         grid.n = 100,
                                                         joint = FALSE,
                                                         joint.fun = prod,
                                                         common.legend = TRUE,
                                                         pointsize = 5,
                                                         geom = sc_geom_point,
                                                         reduction = NULL,
                                                         dims = NULL,
                                                         ...
                                                        ){
    if (!"imgData" %in% names(int_metadata(object))){
        cli::cli_abort(c("The {.cls {class(object)}} didn't have the image data."))
    }
    
    img.da <- .extract_img_data(object, sample.id = sample.id, image.id = image.id)

    ## Filter multi-sample objects to the active image's sample_id so spots
    ## from different tissue sections (which may share Visium barcodes) are
    ## never merged or overlaid onto the wrong histology image.
    if (!is.null(img.da) && nrow(img.da) > 0L && "sample_id" %in% colnames(colData(object))){
        active_sample <- if (!is.null(sample.id)) sample.id else img.da$sample_id[[1]]
        keep_sample <- colData(object)$sample_id == active_sample
        if (any(keep_sample) && !all(keep_sample)){
            object <- object[, keep_sample]
        }
    }
    
    if (!is.null(reduction)){
       if (is.null(dims)) dims <- seq(2)
       coords.da <- reducedDims(object)[[reduction]][, dims, drop = FALSE] |>
                    .as_data_frame()
    }else{
       coords.da <- .extract_coords(object, img.da) |> .as_data_frame()
    }

    if (is.numeric(features)){
        features <- rownames(object)[features]
    }

    features.da <- .extract_sce_data(object, features = features, dims = NULL, 
                                     cells = NULL, slot = slot, plot.pie = plot.pie, density = density, 
                                     grid.n = grid.n, joint = joint, joint.fun = joint.fun, 
                                     sp.coords = coords.da)
    feat_cols <- attr(features.da, "features_extracted")

    ## Direct O(N) column binding preserves exact cell order even when
    ## colnames(spe) is NULL or duplicate barcodes exist across samples.
    dup_cols <- intersect(colnames(coords.da), colnames(features.da))
    if (length(dup_cols) > 0L){
        features.da <- features.da[, setdiff(colnames(features.da), dup_cols), drop = FALSE]
    }
    d <- cbind(coords.da, features.da)

    default_mapping <- aes(x = !!sym(colnames(coords.da)[2]), y = !!sym(colnames(coords.da)[1]))
    if (!is.null(features)){
        if (is.null(feat_cols)){
            feat_cols <- colnames(d)[seq(ncol(d) - length(features) + 1, ncol(d))]
        }
        features <- feat_cols
        if (plot.pie){
            d <- d[rowSums(d[, features, drop = FALSE]) != 0, , drop = FALSE]
        }
        if (density){
           valnm <- 'density'
        }else{
           if (is.numeric(slot)){
               slot <- assayNames(object)[slot]
           }
           valnm <- slot %||% "data"
        }

        if (!all(features %in% rownames(object))){
           valnm <- 'data'
        }
        
        d <- tidyr::pivot_longer(d, dplyr::all_of(feat_cols),
                                 names_to = 'features', values_to = valnm)
        d$features <- factor(d$features, levels = features)
        if (!plot.pie){
           default_mapping <- .merge_aes(default_mapping, aes(color = !!sym(valnm)))
        }else{
           colnames(d)[colnames(d) == valnm] <- 'value' 
        }
    }

    mapping <- .merge_aes(default_mapping, mapping)

    if (!plot.pie){
        p <- ggplot(d, mapping)
    }else{
        p <- ggplot()
    }

    if (image.plot && !is.null(img.da)){
        img.annot <- .build_img_annot_layer(img.da, 
                                            image.first.operation, 
                                            image.rotate.degree, 
                                            image.mirror.axis)
        p <- p + img.annot
    }

    if ((!remove.point && (!is.null(features) || (any(names(mapping) %in% c('color', 'colour')) && is.null(features))) && !plot.pie)){
        params <- list(...)
        params$pointsize <- pointsize
        pointlayer <- do.call(geom, params)
        p <- p + pointlayer
    }else if (!remove.point && plot.pie){
        rlang::check_installed('scatterpie', 'is required when `plot.pie=TRUE`')
        p <- p + scatterpie::geom_scatterpie(data=d, mapping=mapping, cols='features', long_format=TRUE, pie_scale = pie.radius.scale, ...)
    }else{
        p <- p + geom_blank()
    }
    
    p <- p +
         .feature_setting(features, ncol, plot.pie) +
         ylab(NULL) +
         xlab(NULL) +
         coord_fixed() +
         theme_bw2() 

    color.aes <- .check_aes_exits(p$mapping, c('color', 'colour'))
    if (!is.null(color.aes)) {
        type.color.value <- p$data |> dplyr::pull(!!color.aes)
        if (inherits(type.color.value, 'numeric')) {
            p <- p + scale_color_gradientn(colours = SpatialColors(n=100))
        }
    }
    if (plot.pie){
        Type.cols <- .set_default_cols(length(features)) 
        p <- p + scale_fill_manual(values=Type.cols, name='Type')
    }

    if (!common.legend && length(features) > 1 && !plot.pie){
        ncol <- min(length(features), ncol)
        p <- .split.by.feature(p, ncol, joint)
    }
    p <- .add_class(p, "ggsc")
    return(p)
})

#' @importFrom SingleCellExperiment int_metadata int_colData
.extract_img_data <- function(x, sample.id = NULL, image.id = NULL){
    img.da <- int_metadata(x)[['imgData']]
    if (is.null(img.da) || nrow(img.da) == 0L){
        return(NULL)
    }    
    if (is.null(sample.id)){
        sample.id <- unique(img.da$sample_id)[1]
    }
    img.da <- img.da[img.da$sample_id == sample.id, , drop = FALSE]
    if (nrow(img.da) == 0L){
        return(NULL)
    }

    if (is.null(image.id)){
        img.da <- img.da[1, , drop = FALSE]
    }else{
        img.da <- img.da[img.da$image_id == image.id, , drop = FALSE]
        if (nrow(img.da) == 0L){
            return(NULL)
        }
    }
    return(img.da)
}

.extract_coords <- function(x, image.da){
    if (is.null(image.da)){
        scaleFactor <- 1.0
    }else{
        scaleFactor <- image.da$scaleFactor
    }
    x <- int_colData(x)
    x <- x[['spatialCoords']] * scaleFactor
    return(x)
}

.build_img_annot_layer <- function(image.da, 
                                   image.first.operation = NULL, 
                                   image.rotate.degree = NULL, 
                                   image.mirror.axis = NULL){
    if (!is.null(image.first.operation)){
        image.first.operation <- match.arg(image.first.operation, c('rotate', 'mirror'))
    }else{
        image.first.operation <- 'rotate'
    }

    if (inherits(image.da, 'raster')){
        img <- image.da
    }else{
        img <- image.da[['data']][[1]] |> as.raster()
    }

    if (image.first.operation == 'rotate'){
        if (!is.null(image.rotate.degree)){
            img <- .rotate.image(img, image.rotate.degree)
        } 
        if (!is.null(image.mirror.axis)){
            img <- .mirror.image(img, image.mirror.axis)
        } 
    }else{
        if (!is.null(image.mirror.axis)){
            img <- .mirror.image(img, image.mirror.axis)
        }
        if (!is.null(image.rotate.degree)){
            img <- .rotate.image(img, image.rotate.degree)
        }
    }


    annotation_custom(grob = grid::rasterGrob(img),
                      xmin = 1,
                      ymin = 1,
                      xmax = dim(img)[2],
                      ymax = dim(img)[1]
    )
}

# Exact clockwise/counter-clockwise rotation via vectorized index slicing.
# Normalizes arbitrary multiples of 90 (including 0, -90, 180, 270, 360) so
# every quadrant is mathematically exact and avoids iterative apply() copies.
.rotate.image <- function(img.raster, degrees){
    stopifnot(length(degrees) == 1L, is.numeric(degrees), is.finite(degrees),
              degrees %% 90 == 0)
    m <- as.matrix(img.raster)
    nr <- nrow(m)
    nc <- ncol(m)
    deg_norm <- ((as.integer(degrees) %% 360L) + 360L) %% 360L
    out <- switch(as.character(deg_norm),
        "0"   = m,
        "90"  = t(m[rev(seq_len(nr)), , drop = FALSE]),
        "180" = m[rev(seq_len(nr)), rev(seq_len(nc)), drop = FALSE],
        "270" = t(m)[rev(seq_len(nc)), , drop = FALSE]
    )
    as.raster(out)
}

.mirror.image <- function(img.raster, mirror.axis){
    mirror.axis <- match.arg(mirror.axis, c('h', 'v'))
    m <- as.matrix(img.raster)
    out <- switch(mirror.axis,
        v = m[rev(seq_len(nrow(m))), , drop = FALSE],
        h = m[, rev(seq_len(ncol(m))), drop = FALSE]
    )
    as.raster(out)
}

.check_aes_exits <- function(mapping, aesthetic){
    x <- match(aesthetic, names(mapping))
    x <- x[!is.na(x)]
    if (length(x)==0){
        return(NULL)
    }else{
        x <- names(mapping)[x]
        x <- mapping[[x]]
        return(x)
    }
}

##' @importFrom yulab.utils get_fun_from_pkg
## Prefer Seurat::SpatialColors when Seurat is installed; otherwise use the
## equivalent reversed Spectral ramp via RColorBrewer (already in Imports) so
## SpatialExperiment/SingleCellExperiment plots work without Seurat.
SpatialColors <- function(n = 100) {
    if (requireNamespace('Seurat', quietly = TRUE)){
        return(yulab.utils::get_fun_from_pkg('Seurat', 'SpatialColors')(n = n))
    }
    grDevices::colorRampPalette(rev(RColorBrewer::brewer.pal(11, 'Spectral')))(n)
}
